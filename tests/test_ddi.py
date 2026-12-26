"""End-to-end, protocol validation and numerical checks for DDI evaluation."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pkpdsim import pbpk as pb
from pkpdsim.ddi import Evaluator, Protocol, couple, evaluate
from pkpdsim.ddi.evaluation import _factor, _grid, _summary


def definition(sid: str, ka: float) -> pb.PBPKDefinition:
    return pb.PBPKDefinition(
        sid + "_body",
        [pb.Substance(sid, sid, 250.0, distribution=pb.Kp(value=1.0, ftissue=20.0))],
        chemistry=[
            pb.Metabolism(
                "MET" + sid.upper(),
                pb.Organ.LIVER,
                sid,
                {},
                pb.FirstOrder(0.1),
                protein="CYP3A4" if sid == "vic" else None,
            )
        ],
        routes=[pb.Route.oral(sid), pb.Route.iv(sid)],
        variants=pb.Variants(
            organs={pb.Organ.SMALL_INTESTINE: pb.SegmentedIntestine(ka=ka)}
        ),
    )


@pytest.fixture
def models() -> dict[str, pb.PBPKDefinition]:
    return {"victim": definition("vic", 1.3), "perpetrator": definition("per", 2.4)}


@pytest.fixture
def protocol() -> dict:
    return {
        "version": 1,
        "id": "paired",
        "reference": "test fixture",
        "victim": "victim",
        "victim_sid": "vic",
        "perpetrator": "perpetrator",
        "perpetrator_sid": "per",
        "window_min": [0, 480],
        "weight_kg": 70.0,
        "victim_doses": [{"route": "po", "mg": 10.0, "times_min": [0, 240]}],
        "perpetrator_doses": [
            {
                "route": "iv",
                "mg": 80.0,
                "duration_min": 30,
                "times_min": [-60, -30, 180],
            }
        ],
        "effects": [
            {
                "kind": "competitive",
                "protein": "CYP3A4",
                "ki_umol_l": 0.01,
                "source": "test hypothesis",
            }
        ],
        "unit": "ng/ml",
        "reported": {"auc": 2.0},
        "observations": {"treatment": [[20, 1], [540, 3]], "control": [[30, 1]]},
        "metadata": {"study": "Example 2001", "n": 12},
    }


def test_compiled_pair(protocol: dict, models: dict, tmp_path: Path) -> None:
    from pkpdsim.report import Evidence, interactions

    protocol["errors"] = {
        "treatment": {"kind": "95% CI", "distances": [[0.2, 0.5], None]}
    }
    runner = Evaluator(models, tmp_path / "build")
    output = tmp_path / "report"
    summary = runner.evaluate(protocol, output)
    assert Protocol.load(output / "protocol.json").data == protocol
    assert summary["n_points"] == 3
    assert summary["ratios"][0]["predicted"] > 1.1
    assert summary["ratios"][1]["status"] == "prediction only"
    assert summary["ratios"][1]["fold_error"] is None
    profiles = pd.read_csv(output / "profiles.tsv", sep="\t")
    assert set(profiles.time_min) == {20, 30, 540}
    assert (profiles.predicted > 0).all()
    assert profiles.loc[profiles.time_min == 20, "error_high"].item() == 0.5
    assert profiles.error_low.isna().sum() == 2
    evidence = Evidence(protocol["victim"], "Test", "Test")
    interactions(evidence, [output], tmp_path / "plots")
    spec = evidence.figures[0][1].with_suffix(".json").read_text(encoding="utf-8")
    assert "95% CI" in spec and "yerr" in spec
    assert "Example 2001 · n=12" in evidence.figures[0][0]
    assert "2 × 10 mg PO" in evidence.figures[0][0]
    assert "80 mg IV" in spec and "paired" in spec
    curves = pd.read_csv(output / "curves.tsv", sep="\t")
    assert curves.time_min.min() == -60
    assert (curves.loc[curves.time_min < 0, "predicted"] == 0).all()
    auc = {}
    for arm in ("control", "treatment"):
        d = curves[(curves.arm == arm) & curves.time_min.between(0, 480)]
        auc[arm] = np.trapezoid(d.predicted, d.time_min)
    assert summary["ratios"][0]["predicted"] == pytest.approx(
        auc["treatment"] / auc["control"]
    )
    # Change dose rather than the mechanism. The control must stay unchanged.
    weaker = {
        **protocol,
        "perpetrator_doses": [{"route": "po", "mg": 0.001, "times_min": [-10]}],
    }
    other = runner.evaluate(weaker, tmp_path / "other")
    assert len(runner.cache) == 1
    assert other["ratios"][0]["control"] == pytest.approx(
        summary["ratios"][0]["control"], rel=1e-5
    )
    assert other["ratios"][0]["predicted"] < summary["ratios"][0]["predicted"]
    assert other["sbml_sha256"] == summary["sbml_sha256"]
    # A paper reporting raw, dose-confounded ratios should not be silently
    # converted to the effect expected at the same victim exposure.
    altered = {
        **protocol,
        "control_victim_doses": [{"route": "po", "mg": 20.0, "times_min": [0, 240]}],
    }
    raw = runner.evaluate(altered, tmp_path / "different_doses")
    assert not raw["ratios"][0]["matched_doses"]
    assert raw["ratios"][0]["predicted"] == pytest.approx(
        summary["ratios"][0]["predicted"] / 2, rel=1e-5
    )


def test_coupling_multiple_models(models: dict) -> None:
    joint = couple(
        {**models, "third": definition("other", 4.0)},
        interactions={
            "per": [
                pb.Induction("CYP3A4", 2.0, 0.001),
                pb.Inhibition("CYP3A4", "mixed", 0.01, 0.02),
            ]
        },
    )
    gut = joint.variants.organs[pb.Organ.SMALL_INTESTINE]
    assert isinstance(gut, pb.SegmentedIntestine)
    assert gut.ka == {"vic": 1.3, "per": 2.4, "other": 4.0}
    assert len(joint.routes) == 6
    assert not models["perpetrator"].substances[0].induces
    assert not models["perpetrator"].substances[0].inhibits
    with pytest.raises(ValueError, match="At least two"):
        couple({"single": models["victim"]})
    with pytest.raises(ValueError, match="Conflicting"):
        couple(
            {
                **models,
                "third": replace(definition("other", 4.0), bile_transit=1.0),
                "fourth": replace(definition("more", 3.0), bile_transit=5.0),
            }
        )


@pytest.mark.parametrize(
    ("fields", "message"),
    [
        ({"version": 2}, "version"),
        ({"weight_kg": False}, "weight"),
        ({"timse_min": [0]}, "Unknown"),
        ({"window_min": [50, 50]}, "window_min"),
        ({"reported": {"auc": -1}}, "auc"),
        ({"observations": {"treatment": [[0, -5]]}}, "Negative"),
        ({"errors": {"control": {"kind": "SD", "distances": []}}}, "one uncertainty"),
        ({"errors": {"control": {"kind": "SD", "distances": [[-1, 1]]}}}, "Negative"),
        (
            {"victim_doses": [{"route": "po", "mg": 1.0, "times_min": [1, 1]}]},
            "Duplicate",
        ),
        (
            {
                "perpetrator_doses": [
                    {"route": "iv", "mg": 2.0, "times_min": [0, 5], "duration_min": 10}
                ]
            },
            "Overlapping",
        ),
        ({"victim_doses": [{"route": "po", "mg": 0, "times_min": [0]}]}, "mg"),
        (
            {
                "effects": [
                    {
                        "kind": "mixed",
                        "source": "test",
                        "ki_umol_l": 1.0,
                        "protein": "CYP3A4",
                    }
                ]
            },
            "kiu_umol_l",
        ),
        (
            {
                "effects": [
                    {
                        "kind": "competitive",
                        "source": "test",
                        "ki_umol_l": 1.0,
                        "protein": "typo",
                    }
                ]
            },
            "Unknown protein",
        ),
        (
            {
                "effects": [
                    {
                        "kind": "induction",
                        "source": "test",
                        "ec50_umol_l": 1.0,
                        "protein": "CYP3A4",
                    }
                ]
            },
            "emax",
        ),
    ],
)
def test_bad_inputs(protocol: dict, fields: dict, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        Protocol.parse({**protocol, **fields})


def test_reject_inactive_targets(protocol: dict, models: dict, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="No matching"):
        evaluate({**protocol, "effects": []}, models, tmp_path)
    with pytest.raises(ValueError, match="No process for ABCB1"):
        evaluate(
            {**protocol, "effects": [dict(protocol["effects"][0], protein="ABCB1")]},
            models,
            tmp_path,
        )
    with pytest.raises(ValueError, match="no po route"):
        evaluate({**protocol, "victim_sid": "unknown"}, models, tmp_path)


def test_units_mechanisms_and_terminal_tail(protocol: dict) -> None:
    assert _factor("mmol/l", "ng/ml", 250.0) == pytest.approx(250000.0)
    assert _factor("µmol/l", "mmol/l", 250.0) == pytest.approx(0.001)
    protocol.update(
        victim_doses=[{"route": "iv", "mg": 1.0, "times_min": [0]}],
        window_min=[0, "inf"],
        effects=[
            {
                "kind": "mechanism",
                "ki_umol_l": 0.5,
                "kinact_per_min": 0.02,
                "protein": "CYP3A4",
                "source": "test",
            },
            {
                "kind": "induction",
                "ec50_umol_l": 1.0,
                "emax": 3.0,
                "protein": "CYP3A4",
                "source": "test",
            },
        ],
    )
    p = Protocol.parse(protocol)
    assert p.effects == (
        pb.Inhibition("CYP3A4", "mechanism", 0.0005, kinact=0.02),
        pb.Induction("CYP3A4", 3.0, 0.001),
    )
    t = _grid(p)
    curve = np.exp(-t / 60.0)
    resolved = _summary(p, t, {"control": curve, "treatment": 2 * curve}, "µmol/l")
    assert resolved[0]["predicted"] == pytest.approx(2.0)
    assert resolved[0]["fold_error"] == pytest.approx(1.0)
    assert resolved[0]["control"] == pytest.approx(60.0, rel=0.0001)
    missing = _summary(p, t, {"control": curve, "treatment": np.ones_like(t)}, "µmol/l")
    assert missing[0]["status"] == "unresolved terminal tail"
    assert missing[0]["predicted"] is None
    assert missing[1]["predicted"] == pytest.approx(1.0)


def test_separate_control_window(protocol: dict) -> None:
    protocol.update(
        victim_doses=[{"route": "po", "mg": 1.0, "times_min": [0]}],
        window_min=[0, 60],
        control_window_min=[0, "inf"],
    )
    p = Protocol.parse(protocol)
    t = _grid(p)
    curve = np.exp(-t / 60.0)
    res = _summary(p, t, {"control": curve, "treatment": 2 * curve}, "µmol/l")
    assert not res[0]["matched_window"]
    assert res[0]["predicted"] == pytest.approx(2 * (1 - np.exp(-1)), rel=1e-4)
    assert res[0]["control_end_min"] == "inf"
    assert res[0]["treatment_end_min"] == 60
    with pytest.raises(ValueError, match="Align"):
        Protocol.parse({**protocol, "control_window_min": [-24, 60]})


def test_shared_transit_is_explicit(models: dict) -> None:
    def gut(t: float) -> pb.Variants:
        return pb.Variants(
            organs={pb.Organ.SMALL_INTESTINE: pb.SegmentedIntestine(t_stomach=t)}
        )

    models.update(
        victim=replace(models["victim"], variants=gut(12.0)),
        perpetrator=replace(models["perpetrator"], variants=gut(25.0)),
        third=definition("third", 0.25),
    )
    with pytest.raises(ValueError, match="t_stomach"):
        couple(models, gastric_emptying_from="third")
    combo = couple(models, gastric_emptying_from="perpetrator")
    intestine = combo.variants.organs[pb.Organ.SMALL_INTESTINE]
    assert isinstance(intestine, pb.SegmentedIntestine)
    assert intestine.t_stomach == 25.0
    assert [s.sid for s in combo.substances] == ["vic", "per", "third"]
