"""Numerical and SBML checks of the Berezhkovskiy partition method."""

from dataclasses import replace
from pathlib import Path

import pytest

from pkpdsim.pbpk import (
    Binding,
    Excretion,
    Formula,
    KpMethod,
    Mode,
    Organ,
    Route,
    Sex,
    U,
    build,
    ids,
)
from pkpdsim.pbpk.kp import berezhkovskiy, kp_sources, kp_values

from .conftest import definition, dose_amount, individual, simple_drug, total_amount
from .conftest import load as load_model

_NEUTRAL = KpMethod("berezhkovskiy", logp=2.0, pka=(), compound="neutral", ftissue=1.0)


def test_reference_composition() -> None:
    """Check all tissues against an independent evaluation on the source CSV.

    Utsey 2020, Eqs. 2a and 2b, file data/PKSim_tissue_comp_PT_Berez.csv
    at 75a5944, logP 2, neutral, fu 0.1. The reference calculation used
    unscaled water/fu terms as printed. These are predictions, not measurements.
    """
    expected = {
        Organ.BONE: 0.992708109683,
        Organ.BRAIN: 1.115813442923,
        Organ.ADIPOSE: 0.733077224613,
        Organ.HEART: 0.587526371866,
        Organ.KIDNEY: 0.692884812527,
        Organ.STOMACH: 0.939398887770,
        Organ.SMALL_INTESTINE: 0.939398887770,
        Organ.LARGE_INTESTINE: 0.939398887770,
        Organ.LIVER: 0.845123434950,
        Organ.LUNG: 0.507710715369,
        Organ.MUSCLE: 0.683530549029,
        Organ.PANCREAS: 0.832869047367,
        Organ.SKIN: 0.718682621331,
        Organ.SPLEEN: 0.700749248282,
    }
    # The published table lacks gonads. The library substitutes muscle.
    expected[Organ.GONADS] = expected[Organ.MUSCLE]
    assert set(expected) == set(Organ)
    drug = replace(simple_drug(), distribution=_NEUTRAL)
    for sex in Sex:
        result = kp_values(drug, sex)
        assert {o: v.value for o, v in result.items()} == pytest.approx(
            expected, rel=1e-10
        )
    assert "ModelChoice" in kp_sources(Organ.GONADS, _NEUTRAL)
    assert "ModelChoice" not in kp_sources(Organ.MUSCLE, _NEUTRAL)


def test_binding_only_scales_water() -> None:
    """For unit partition the two lipid terms simplify to the sum of fractions."""
    method = replace(_NEUTRAL, logp=0)
    # Plasma fu=0.25 gives tissue fu=1/(1+0.5*3)=0.4.
    tissue = 0.751 / 0.4 + 0.0348 + 0.0252
    plasma = 0.950 / 0.25 + 0.0035 + 0.0023
    assert berezhkovskiy(method, Organ.LIVER, 0.25) == pytest.approx(tissue / plasma)
    assert berezhkovskiy(method, Organ.LIVER, 1) == pytest.approx(
        (0.751 + 0.0348 + 0.0252) / (0.950 + 0.0035 + 0.0023)
    )


def test_ionisation_changes_only_adipose() -> None:
    """Nonadipose tissues use octanol P for both acids and bases."""
    acid = replace(_NEUTRAL, compound="acid", pka=(4.0,))
    base = replace(_NEUTRAL, compound="base", pka=(8.5,))
    for method, adipose in [(acid, 0.104591253563), (base, 0.150750778735)]:
        drug = replace(simple_drug(), distribution=method)
        definition(substances=[drug], chemistry=[]).validate()
        assert berezhkovskiy(method, Organ.ADIPOSE, 0.1) == pytest.approx(
            adipose, rel=1e-10
        )
        assert berezhkovskiy(method, Organ.LIVER, 0.1) == pytest.approx(0.845123434950)
    equal = replace(acid, pka=(6.3,))
    assert berezhkovskiy(equal, Organ.ADIPOSE, 0.1) == pytest.approx(
        berezhkovskiy(base, Organ.ADIPOSE, 0.1)
    )


def test_invalid_inputs() -> None:
    """Missing pKa, nonfinite logP and nonnumeric fu cannot define coefficients."""
    for method in (
        replace(_NEUTRAL, compound="acid"),
        replace(_NEUTRAL, logp=float("nan")),
        replace(_NEUTRAL, compound="base", pka=(float("inf"),)),
    ):
        drug = replace(simple_drug(), distribution=method)
        with pytest.raises(ValueError, match="pKa"):
            definition(substances=[drug], chemistry=[]).validate()
        with pytest.raises(ValueError, match="pKa"):
            berezhkovskiy(method, Organ.ADIPOSE, 0.1)
    for fu in (0, -0.5, 1.1, float("nan")):
        with pytest.raises(ValueError, match="fu"):
            berezhkovskiy(_NEUTRAL, Organ.LIVER, fu)
    drug = replace(
        simple_drug(),
        distribution=_NEUTRAL,
        binding=Binding(fu=Formula("fu_ref", U.dimensionless)),
    )
    with pytest.raises(ValueError, match="must be numbers"):
        definition(substances=[drug], chemistry=[]).validate()


@pytest.mark.parametrize("mode", list(Mode))
def test_sbml_and_mass_balance(mode: Mode, tmp_path: Path) -> None:
    """A strong base needs no BP input and a single factor scales all organs."""
    import libsbml

    method = replace(_NEUTRAL, mode=mode, factor=2.0, compound="base", pka=(8.5,))
    drug = replace(simple_drug(), distribution=method, excretion=Excretion())
    d = definition(substances=[drug], chemistry=[], routes=[Route.iv("drg")])
    paths = build(d, tmp_path)
    r = load_model(paths)
    liver = ids.kp_organ(Organ.LIVER, "drg")
    assert r[liver] == pytest.approx(2 * 0.845123434950)
    r[ids.iv_dose("drg")] = 10.0
    start = total_amount(r, "drg") + dose_amount(r, "drg")
    r.simulate(0, 1440, 50)
    assert start > 0
    assert total_amount(r, "drg") + dose_amount(r, "drg") == pytest.approx(
        start, rel=1e-6
    )
    if mode == Mode.TISSUE:
        changed = individual(paths.flat_path, **{ids.fkp("drg"): 3.0})
        assert changed[liver] == pytest.approx(3 * 0.845123434950)
        doc = libsbml.readSBMLFromFile(str(paths.flat_path))
        notes = doc.getModel().getParameter(liver).getNotesString()
        assert "10.1002/jps.20073" in notes
        assert "10.1124/dmd.120.090498" in notes
        assert "Rodgers &amp; Rowland Kp" not in notes


@pytest.mark.parametrize("pka", [(9.12, 6.78), (13.38, 6.93)])
def test_ordinary_ampholyte(pka: tuple[float, float]) -> None:
    """Both charged species contribute to water. Only neutral molecules enter oil."""
    from pkpdsim.pbpk.kp import rodgers_rowland

    method = replace(_NEUTRAL, compound="ampholyte", pka=pka)
    acidic, basic = pka
    y = 1 + 10 ** (basic - 7.4) + 10 ** (7.4 - acidic)
    x = 1 + 10 ** (basic - 7.0) + 10 ** (7.0 - acidic)
    # Utsey 2020, Eq. 2b. fu 0.1 gives tissue fu 1 / 5.5.
    oil = 10 ** (1.115 * 2 - 1.35) / y
    adipose = (oil * (0.79 + 0.3 * 0.002) + 0.18 * 5.5 + 0.7 * 0.002) / (
        oil * (0.0035 + 0.3 * 0.0023) + 0.95 * 10 + 0.7 * 0.0023
    )
    assert berezhkovskiy(method, Organ.ADIPOSE, 0.1) == pytest.approx(adipose)
    rr = replace(method, method="rodgers_rowland")
    # Weak-base branch with muscle albumin ratio 0.064.
    muscle = 0.1 * (
        x * 0.63 / y
        + 0.118
        + (100 * 0.01 + 30.7 * 0.0072) / y
        + (9 - (100 * 0.0023 + 30.7 * 0.0013) / y) * 0.064
    )
    assert rodgers_rowland(rr, Organ.MUSCLE, 0.1, None, 0.45) == pytest.approx(muscle)
    drug = replace(simple_drug(), distribution=rr)
    assert "ModelChoice" in kp_sources(Organ.LIVER, rr)
    definition(substances=[drug], chemistry=[]).validate()
    with pytest.raises(ValueError, match="acidic > basic"):
        berezhkovskiy(replace(method, pka=(basic, acidic)), Organ.ADIPOSE, 0.1)


def test_ampholyte_charged_binding() -> None:
    """Only the cation contributes to acidic phospholipid binding."""
    from pkpdsim.pbpk.kp import rodgers_rowland

    rr = replace(
        _NEUTRAL, method="rodgers_rowland", compound="ampholyte", pka=(7.8, 7.2)
    )
    drug = replace(simple_drug(), distribution=rr)
    with pytest.raises(ValueError, match="blood to plasma"):
        definition(substances=[drug], chemistry=[]).validate()

    # Increasing BP by 0.45 at HCT 0.45 increases the red-cell coefficient
    # by 1. The transfer to muscle scales with AP and cation ratios only.
    def muscle(bp: float) -> float:
        return rodgers_rowland(rr, Organ.MUSCLE, 0.1, bp, 0.45)

    assert muscle(2.45) - muscle(2.0) == pytest.approx(
        (1.53 / 0.5) * 10 ** (7.22 - 7.0)
    )
