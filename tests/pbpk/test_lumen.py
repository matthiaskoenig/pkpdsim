"""Tests of the conversions in the lumen and the regional absorption profile.

`LumenConversion` converts a substance into another in chosen lumen segments
of the segmented intestine, first order on the dissolved concentration;
`RegionalAbsorption` scales the absorption `ka*f_area` of chosen segments
of a substance. Neither creates an element of the model unless it is set.
"""

import dataclasses
import math
import re
from pathlib import Path
from typing import TYPE_CHECKING

import libsbml
import numpy as np
import pytest
from sbmlsim.domains import DOMAIN
from sbmlutils.factory import Uncertainty, UncertParameter

from pkpdsim.pbpk import (
    Excretion,
    FirstOrder,
    FirstOrderDissolution,
    Formula,
    LumenConversion,
    ModelParameter,
    Organ,
    PBPKDefinition,
    Pool,
    RegionalAbsorption,
    Route,
    SegmentedIntestine,
    SingleLumen,
    Substance,
    U,
    Value,
    Variants,
    build,
    ids,
)
from pkpdsim.pbpk.chemistry import Direction, Membrane, Transport
from pkpdsim.pbpk.data import value
from pkpdsim.pbpk.impairment import GASTRIC_EMPTYING
from pkpdsim.pbpk.variants.segments import DATA, SEGMENTS
from pkpdsim.sbml.domains import FRACTION

from .conftest import (
    assert_reference_sbml,
    chemistry_reference_definition,
    dateless,
    dose_amount,
    individuals,
    load,
    reference_definition,
    simple_drug,
    total_amount,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from core_runner import CoreRunner

S, M = "drg", "drg_m"
DAY = 24 * 60.0
SMALL = ("du", "jej1", "jej2", "ile1", "ile2")
COLON = ("cae", "asc", "tra", "des", "sig", "rec")


def _gu(local: str) -> str:
    """The flat id of a local id of the intestine."""
    return ids.flat(Organ.SMALL_INTESTINE, local)


def _transit(seg: str) -> float:
    """The transit time (min, fasted) of a lumen segment of the data."""
    return value(DATA, SEGMENTS[seg], "transit_time").value


def _definition(
    sid: str,
    intestine: SegmentedIntestine | SingleLumen,
    routes: list[Route] | None = None,
    chemistry: tuple[Transport, ...] = (),
) -> PBPKDefinition:
    """The drug (no elimination) and its product (renal excretion), the oral solution of the drug."""
    return PBPKDefinition(
        sid=sid,
        substances=[
            dataclasses.replace(simple_drug(), excretion=Excretion()),
            Substance(M, name="product", mr=316.0, excretion=Excretion(urine=True)),
        ],
        chemistry=list(chemistry),
        variants=Variants(organs={Organ.SMALL_INTESTINE: intestine}),
        routes=routes if routes is not None else [Route.oral_solution(S)],
    )


def _sbml_ids(path: Path) -> set[str]:
    """The ids of the parameters, species and reactions of a flat model."""
    model = libsbml.readSBMLFromFile(str(path)).getModel()
    return {
        x.getId()
        for xs in (
            model.getListOfParameters(),
            model.getListOfSpecies(),
            model.getListOfReactions(),
        )
        for x in xs
    }


def _law(path: Path, rid: str) -> str:
    """The rate law of a reaction of the flat model as L3 text."""
    model = libsbml.readSBMLFromFile(str(path)).getModel()
    return libsbml.formulaToL3String(model.getReaction(rid).getKineticLaw().getMath())


# --- the conversion in the lumen --------------------------------------------


def _converted(r: CoreRunner, route: str, dose_mg: float) -> float:
    """The fraction of an oral dose of the drug converted, with no absorption.

    Neither substance is absorbed (`ka = 0`), so after a week both are in
    the feces: the product there per dose (in mmole).
    """
    r[route] = dose_mg
    r.simulate(0, 7 * DAY, 50)
    return r[ids.feces(M)] / (dose_mg / r[ids.mr(S)])


_NO_ABSORPTION = {S: 0.0, M: 0.0}
"""The absorption of neither substance, the conversion is all that acts in the lumen."""


def test_the_converted_fraction_of_a_solution_in_the_stomach(tmp_path: Path) -> None:
    """A solution in the stomach: `f = k*T/(1 + k*T)` with the gastric transit `T`.

    The stomach does not absorb, the dissolved drug leaves it with the
    transit `V*C/T` and converts with `k/60*V*C` (`k` in 1/hr), so the
    converted fraction is `k/60*T/(1 + k/60*T)`; in the fed state with the
    transit time of the fed stomach.
    """
    k = 0.5
    intestine = SegmentedIntestine(
        ka=_NO_ABSORPTION, conversions=[LumenConversion(S, M, k, ["st"])]
    )
    result = build(_definition("conv_sol", intestine), tmp_path)
    fed_transit = value(DATA, "stomach", "transit_time_fed").value
    for fed, t in ((0.0, _transit("st")), (1.0, fed_transit)):
        r = load(result)
        r[ids.FED] = fed
        assert r[ids.lumen_conversion_rate(S, M)] == k
        kt = k / 60 * t
        assert _converted(r, ids.sol_dose(S), 10.0) == pytest.approx(
            kt / (1 + kt), rel=1e-5
        )


def test_the_converted_fraction_over_several_segments(tmp_path: Path) -> None:
    """Over several segments the drug survives each with `1/(1 + k*T_seg)`.

    The converted fraction of a solution is `1 - prod(1/(1 + k/60*T_seg))`
    over the segments of the conversion (no absorption).
    """
    k, segments = 0.2, ("st", "du", "jej1", "cae")
    intestine = SegmentedIntestine(
        ka=_NO_ABSORPTION, conversions=[LumenConversion(S, M, k, segments)]
    )
    r = load(build(_definition("conv_segments", intestine), tmp_path))
    survives = math.prod(1 / (1 + k / 60 * _transit(seg)) for seg in segments)
    assert _converted(r, ids.sol_dose(S), 10.0) == pytest.approx(1 - survives, rel=1e-5)


def test_the_converted_fraction_of_a_tablet_in_the_stomach(tmp_path: Path) -> None:
    """A tablet: only the drug dissolved in the stomach converts there.

    With the first order dissolution `Ka_dis` (1/hr) the fraction which
    dissolves in the stomach is `g = Ka_dis/60*T/(1 + Ka_dis/60*T)`, the
    undissolved rest moves on; the converted fraction is
    `g * k/60*T/(1 + k/60*T)`.
    """
    k, ka_dis = 0.5, 6.0
    intestine = SegmentedIntestine(
        ka=_NO_ABSORPTION, conversions=[LumenConversion(S, M, k, ("st",))]
    )
    d = _definition(
        "conv_tablet",
        intestine,
        routes=[Route.oral(S, FirstOrderDissolution(k=ka_dis))],
    )
    r = load(build(d, tmp_path))
    t = _transit("st")
    g = ka_dis / 60 * t / (1 + ka_dis / 60 * t)
    kt = k / 60 * t
    assert _converted(r, ids.po_dose(S), 10.0) == pytest.approx(
        g * kt / (1 + kt), rel=1e-5
    )


def test_the_conversion_conserves_the_amount(tmp_path: Path) -> None:
    """Dose = both substances in body, lumen, mucosa, feces and urine.

    Both absorbed, the conversion in every segment, tablet and solution; the
    product is excreted into the urine.
    """
    intestine = SegmentedIntestine(
        ka={S: 1.0, M: 0.5},
        conversions=[LumenConversion(S, M, 0.3, ids.GUT_SEGMENTS)],
    )
    d = _definition(
        "conv_balance", intestine, routes=[Route.oral(S), Route.oral_solution(S)]
    )
    r = load(build(d, tmp_path))
    mr = r[ids.mr(S)]
    r[ids.po_dose(S)] = 10.0
    r[ids.sol_dose(S)] = 5.0
    r.simulate(0, 120, 10)
    assert r[f"[{_gu(ids.lumen(M, 'du'))}]"] > 0
    r.simulate(120, 3 * DAY, 50)
    total = sum(total_amount(r, s) + dose_amount(r, s) for s in (S, M))
    assert total == pytest.approx(15.0 / mr, rel=1e-6)
    assert r[ids.urine(M)] > 0
    assert r[ids.feces(M)] > 0


def test_the_conversion_reactions(tmp_path: Path) -> None:
    """One reaction per segment, `Clumen_<seg>_<s> -> Clumen_<seg>_<p>`, `k/60*V*C`.

    The rate constant `kconv_<s>_<p>` (1/hr) is a parameter of the top model
    with its provenance; the product without an oral route gets lumen
    species (and no absorption, its `ka` is 0).
    """
    k = Value(0.02, U.per_hr, source="ModelChoice", notes="a test value")
    intestine = SegmentedIntestine(conversions=[LumenConversion(S, M, k, ("st", "du"))])
    result = build(_definition("conv_ids", intestine), tmp_path)
    found = _sbml_ids(result.flat_path)
    rate = ids.lumen_conversion_rate(S, M)
    assert rate == "kconv_drg_drg_m"
    assert rate in found
    reactions = {
        seg: _gu(ids.lumen_conversion_reaction(S, M, seg)) for seg in ("st", "du")
    }
    assert reactions["st"] == "GU__J_conv_st_drg_drg_m"
    assert set(reactions.values()) <= found
    assert not {i for i in found if "J_conv_" in i} - set(reactions.values())
    assert _gu(ids.lumen(M, "rec")) in found
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    for seg, rid in reactions.items():
        reaction = model.getReaction(rid)
        assert [x.getSpecies() for x in reaction.getListOfReactants()] == [
            _gu(ids.lumen(S, seg))
        ]
        assert [x.getSpecies() for x in reaction.getListOfProducts()] == [
            _gu(ids.lumen(M, seg))
        ]
        assert reaction.getSBOTermID() == "SBO:0000176"
    parameter = model.getParameter(rate)
    assert parameter.getUnits() == "per_hr"
    assert "a test value" in parameter.getNotesString()
    r = load(result)
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 30, 10)
    for seg, rid in reactions.items():
        expected = (
            0.02 / 60 * r[_gu(ids.lumen_volume(seg))] * r[f"[{_gu(ids.lumen(S, seg))}]"]
        )
        assert expected > 0
        assert r[rid] == pytest.approx(expected, rel=1e-9)
    assert r[ids.absorption(M)] == 0.0


def test_a_substrate_which_reaches_the_lumen_by_the_bile_converts(
    tmp_path: Path,
) -> None:
    """The substrate of a conversion may reach the lumen by its biliary excretion.

    A chain: the product of the first conversion is the substrate of the
    second, which reaches the lumen only through the first.
    """
    bile = Transport(
        "DRGMBILE",
        Organ.LIVER,
        M,
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(k=0.1),
    )
    intestine = SegmentedIntestine(conversions=[LumenConversion(M, S, 0.1, ("du",))])
    d = _definition("conv_bile", intestine, routes=[Route.iv(M)], chemistry=(bile,))
    found = _sbml_ids(build(d, tmp_path).flat_path)
    assert _gu(ids.lumen_conversion_reaction(M, S, "du")) in found
    assert _gu(ids.lumen(S, "du")) in found


@pytest.mark.parametrize(
    ("conversions", "message"),
    [
        (lambda: [LumenConversion(S, S, 0.1, ("st",))], "converts 'drg' into itself"),
        (lambda: [LumenConversion(S, "xyz", 0.1, ("st",))], "'xyz' is no substance"),
        (lambda: [LumenConversion(S, M, 0.1, ())], "no segments"),
        (lambda: [LumenConversion(S, M, 0.1, ("st", "st"))], "more than once"),
        (lambda: [LumenConversion(S, M, 0.1, ("colon",))], "unknown segments"),
        (lambda: [LumenConversion(S, M, -0.1, ("st",))], "must not be negative"),
        (
            lambda: [LumenConversion(S, M, Value(0.1, U.per_min), ("st",))],
            "must be in 1/hr",
        ),
        (
            lambda: [
                LumenConversion(S, M, 0.1, ("st",)),
                LumenConversion(S, M, 0.2, ("du",)),
            ],
            "twice",
        ),
        (
            lambda: [LumenConversion(M, S, 0.1, ("st",))],
            "'drg_m' does not reach the lumen",
        ),
    ],
)
def test_an_invalid_conversion_is_refused(
    conversions: Callable[[], list[LumenConversion]],
    message: str,
    tmp_path: Path,
) -> None:
    """A conversion of the same substance, of an unknown substance or segment, a negative k, a twin, or a substrate which never reaches the lumen."""
    with pytest.raises(ValueError, match=message):
        intestine = SegmentedIntestine(conversions=conversions())
        build(_definition("conv_bad", intestine), tmp_path)


# --- the regional absorption ------------------------------------------------


def _absorption_rate(r: CoreRunner, sid: str, seg: str) -> float:
    """`ka/60*f_area*V*C` of a segment without factors."""
    return (
        r[ids.absorption(sid)]
        / 60
        * r[_gu(ids.area_factor(seg))]
        * r[_gu(ids.lumen_volume(seg))]
        * r[f"[{_gu(ids.lumen(sid, seg))}]"]
    )


def test_the_regional_profile_scales_the_absorption_of_its_segments(
    tmp_path: Path,
) -> None:
    """A factor `f_ka_<seg>_<s>` multiplies the absorption of its segment only."""
    profile = RegionalAbsorption({"ile2": 0.5, "asc": 0.2, "rec": 0.0})
    intestine = SegmentedIntestine(regional=profile)
    result = build(_definition("regional", intestine), tmp_path)
    found = _sbml_ids(result.flat_path)
    factors = {i for i in found if i.startswith("f_ka_")}
    assert factors == {
        ids.regional_absorption_factor(S, seg) for seg in ("ile2", "asc", "rec")
    }
    assert ids.regional_absorption_factor(S, "asc") == "f_ka_asc_drg"
    r = load(result)
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 8 * 60.0, 20)
    for seg, factor in (("jej1", 1.0), ("ile2", 0.5), ("asc", 0.2), ("rec", 0.0)):
        rate = _absorption_rate(r, S, seg)
        assert r[_gu(ids.absorption_reaction(S, seg))] == pytest.approx(
            factor * rate, rel=1e-9, abs=1e-18
        )
    assert r[f"[{_gu(ids.lumen(S, 'asc'))}]"] > 0


def test_a_profile_of_ones_equals_the_default(tmp_path: Path) -> None:
    """With every factor 1 the model simulates as without the profile."""
    selections = [
        "time",
        *(f"[{_gu(ids.lumen(S, seg))}]" for seg in SMALL + COLON),
        f"[{ids.pool_species(Pool.VENOUS, S)}]",
    ]
    runs = []
    for name, regional in (
        ("default", None),
        ("ones", RegionalAbsorption(dict.fromkeys(SMALL + COLON, 1.0))),
    ):
        d = _definition(f"regional_{name}", SegmentedIntestine(regional=regional))
        r = load(build(d, tmp_path / name))
        r[ids.sol_dose(S)] = 10.0
        runs.append(np.asarray(r.simulate(0, DAY, 100, selections=selections)))
    np.testing.assert_allclose(runs[1], runs[0], rtol=1e-8, atol=1e-16)


def test_a_profile_per_substance(tmp_path: Path) -> None:
    """A mapping gives the profile to the substances in it, the others keep `ka*f_area`."""
    intestine = SegmentedIntestine(
        regional={S: RegionalAbsorption({"cae": Value(0.3, U.dimensionless)})}
    )
    d = _definition(
        "regional_map", intestine, routes=[Route.oral_solution(S), Route.oral(M)]
    )
    result = build(d, tmp_path)
    found = _sbml_ids(result.flat_path)
    assert ids.regional_absorption_factor(S, "cae") in found
    assert not {i for i in found if i.startswith("f_ka_") and i.endswith(f"_{M}")}
    assert "f_ka_cae_drg" in _law(
        result.flat_path, _gu(ids.absorption_reaction(S, "cae"))
    )
    assert "f_ka_" not in _law(result.flat_path, _gu(ids.absorption_reaction(M, "cae")))


def test_a_profile_and_the_colon_factor_multiply_outside_the_colon(
    tmp_path: Path,
) -> None:
    """`f_ka_colon` with a profile of the small intestine: both act, each on its segments."""
    intestine = SegmentedIntestine(
        f_ka_colon=0.4, regional=RegionalAbsorption({"ile1": 0.5})
    )
    path = build(_definition("regional_colon", intestine), tmp_path).flat_path
    assert "f_ka_ile1_drg" in _law(path, _gu(ids.absorption_reaction(S, "ile1")))
    law = _law(path, _gu(ids.absorption_reaction(S, "asc")))
    assert "f_ka_colon_drg" in law
    assert "f_ka_asc" not in law


@pytest.mark.parametrize(
    ("make", "message"),
    [
        (lambda: RegionalAbsorption({"st": 0.5}), "stomach does not absorb"),
        (lambda: RegionalAbsorption({"xyz": 0.5}), "unknown segments"),
        (
            lambda: RegionalAbsorption({"colon": 0.5, "asc": 0.2}),
            r"segments \['asc'\] have a factor of their own and of the group",
        ),
        (lambda: RegionalAbsorption({}), "no segments"),
        (lambda: RegionalAbsorption({"asc": -0.1}), "must not be negative"),
        (
            lambda: RegionalAbsorption({"asc": Value(0.1, U.per_hr)}),
            "must be in dimensionless",
        ),
    ],
)
def test_an_invalid_profile_is_refused(
    make: Callable[[], RegionalAbsorption], message: str
) -> None:
    """A segment which does not absorb or is unknown, no segment, a negative factor or a unit."""
    with pytest.raises(ValueError, match=message):
        make()


@pytest.mark.parametrize(
    ("intestine", "message"),
    [
        (
            SegmentedIntestine(regional={M: RegionalAbsorption({"asc": 0.5})}),
            "'drg_m' has no oral route",
        ),
        (
            SegmentedIntestine(regional={"xyz": RegionalAbsorption({"asc": 0.5})}),
            "'xyz' is no substance",
        ),
        (
            SegmentedIntestine(
                f_ka_colon=0.4, regional=RegionalAbsorption({"asc": 0.5})
            ),
            "both f_ka_colon and a regional factor of the large intestine",
        ),
        (
            SegmentedIntestine(
                f_ka_colon=0.4, regional=RegionalAbsorption({"colon": 0.5})
            ),
            "both f_ka_colon and a regional factor of the large intestine",
        ),
        (
            SegmentedIntestine(
                ka={M: 1.0},
                regional={M: RegionalAbsorption({"asc": 0.5})},
                conversions=[LumenConversion(S, M, 0.1, ("st",))],
            ),
            "'drg_m' has no oral route",
        ),
    ],
)
def test_an_invalid_regional_mapping_is_refused(
    intestine: SegmentedIntestine, message: str, tmp_path: Path
) -> None:
    """A key without oral route or no substance, the colon factor twice.

    The product of a conversion without an oral route takes no profile,
    even with a `ka`, as `fabs` and `f_ka_colon`.
    """
    with pytest.raises(ValueError, match=message):
        build(_definition("regional_bad", intestine), tmp_path)


def test_the_group_colon_is_f_ka_colon(tmp_path: Path) -> None:
    """`RegionalAbsorption({"colon": x})` and `f_ka_colon=x` build the same model.

    One shared parameter `f_ka_colon_<s>` of every segment of the large
    intestine, with a segment factor of the small intestine beside it.
    """
    texts = []
    for name, intestine in (
        (
            "shorthand",
            SegmentedIntestine(
                f_ka_colon=0.3, regional=RegionalAbsorption({"ile2": 0.5})
            ),
        ),
        (
            "group",
            SegmentedIntestine(
                regional=RegionalAbsorption({"ile2": 0.5, "colon": 0.3})
            ),
        ),
    ):
        result = build(_definition("colon_group", intestine), tmp_path / name)
        texts.append(
            [
                dateless(p.read_text(encoding="utf-8"))
                for p in (result.comp_path, result.flat_path)
            ]
        )
    assert texts[0] == texts[1]
    found = _sbml_ids(tmp_path / "group" / "colon_group_flat.xml")
    assert {i for i in found if i.startswith("f_ka_")} == {
        "f_ka_colon_drg",
        "f_ka_ile2_drg",
    }


def test_fitted_factors_keep_their_uncertainty(tmp_path: Path) -> None:
    """A fitted rate constant and a fitted factor are parameters with their distribution."""
    k = _fitted(0.05, U.per_hr, "uniform(0.01, 0.1)")
    factor = _fitted(0.4, U.dimensionless, "uniform(0.1, 1)")
    intestine = SegmentedIntestine(
        regional=RegionalAbsorption({"ile2": factor}),
        conversions=[LumenConversion(S, M, k, ("st",))],
    )
    result = build(_definition("fitted", intestine), tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    for pid, number in (
        (ids.lumen_conversion_rate(S, M), 0.05),
        (ids.regional_absorption_factor(S, "ile2"), 0.4),
    ):
        p = model.getParameter(pid)
        assert p.getValue() == number
        plugin = p.getPlugin("distrib")
        assert plugin is not None
        # the fit, then the domain of the kind
        assert [
            plugin.getUncertainty(i).getName()
            for i in range(plugin.getNumUncertainties())
        ] == ["fit F1", DOMAIN]
        assert "Fitted value." in p.getNotesString()


def _fitted(number: float, unit: object, distribution: str) -> Value:
    """A fitted value with the uncertainty of a fit."""
    return Value(
        number,
        unit,  # ty: ignore[invalid-argument-type]
        source="fit",
        uncertainties=[
            Uncertainty(
                uncertParameters=[
                    UncertParameter(
                        type=libsbml.DISTRIB_UNCERTTYPE_DISTRIBUTION,
                        math=distribution,
                        name="distribution of the draws",
                    )
                ],
                name="fit F1",
            )
        ],
    )


@pytest.mark.parametrize(
    "fields",
    [
        {"regional": RegionalAbsorption({"asc": 0.5})},
        {"conversions": [LumenConversion(S, M, 0.1, ("st",))]},
    ],
)
def test_the_single_lumen_refuses_the_options_of_the_segments(
    fields: dict[str, object],
) -> None:
    """`SingleLumen` has no segments: a profile or a conversion is refused with a message."""
    with pytest.raises(ValueError, match="need the lumen segments"):
        SingleLumen(**fields)  # ty: ignore[invalid-argument-type]


def _absorbed_from(r: CoreRunner, amount: float) -> float:
    """The absorbed part of an amount (mmole) in the lumen after two weeks."""
    r.simulate(0, 14 * DAY, 100)
    left = r[ids.feces(S)] + sum(
        r[f"[{_gu(ids.lumen(S, seg))}]"] * r[_gu(ids.lumen_volume(seg))]
        for seg in ids.GUT_SEGMENTS
    )
    return (amount - left) / amount


def test_the_colon_absorption_of_the_docs(tmp_path: Path) -> None:
    """The colonic absorption stated in the docs: 70 % (caecum), 64 % (colon ascendens).

    A solution put into the lumen of the caecum or the colon ascendens is
    absorbed to these fractions of the fraction absorbed of an oral solution,
    at the default `ka` (1/hr) and the area factors of the data, no profile.
    """
    result = build(_definition("colon_docs", SegmentedIntestine()), tmp_path)
    r = load(result)
    assert r[ids.absorption(S)] == 1.0
    r[ids.sol_dose(S)] = 10.0
    oral = _absorbed_from(r, 10.0 / r[ids.mr(S)])
    ratios = {}
    for seg in ("cae", "asc"):
        r = load(result)
        r[f"[{_gu(ids.lumen(S, seg))}]"] = 1.0
        ratios[seg] = _absorbed_from(r, r[_gu(ids.lumen_volume(seg))]) / oral
    page = (Path(__file__).parents[2] / "docs" / "pbpk" / "intestine.md").read_text(
        encoding="utf-8"
    )
    stated = re.search(
        r"released in the caecum is absorbed to (\d+) % \(in the colon ascendens "
        r"(\d+) %\)",
        page,
    )
    assert stated is not None
    assert round(100 * ratios["cae"]) == int(stated[1])
    assert round(100 * ratios["asc"]) == int(stated[2])


# --- the defaults ----------------------------------------------------------


def test_the_options_are_hashable_and_compare_by_value() -> None:
    """The intestine with a profile and conversions keeps its hash and equality."""

    def make() -> SegmentedIntestine:
        return SegmentedIntestine(
            regional={S: RegionalAbsorption({"asc": 0.2, "cae": 0.3})},
            conversions=[LumenConversion(S, M, 0.1, ["st"])],
        )

    assert make() == make()
    assert hash(make()) == hash(make())
    assert make().conversions == (LumenConversion(S, M, 0.1, ("st",)),)
    assert RegionalAbsorption({"asc": 0.2, "cae": 0.3}) == RegionalAbsorption(
        {"cae": 0.3, "asc": 0.2}
    )


def test_unset_options_create_nothing(tmp_path: Path) -> None:
    """Without a profile and a conversion the intestine has no factor, rate or reaction of them."""
    found = _sbml_ids(
        build(_definition("unset", SegmentedIntestine()), tmp_path).flat_path
    )
    assert not {i for i in found if i.startswith(("f_ka_", "kconv_")) or "J_conv_" in i}


def test_unset_options_leave_the_reference_sbml(tmp_path: Path) -> None:
    """The stored references, with the intestine options given explicitly unset."""
    explicit = Variants(
        organs={
            Organ.SMALL_INTESTINE: SegmentedIntestine(regional=None, conversions=())
        }
    )
    assert_reference_sbml(
        build(
            dataclasses.replace(reference_definition(), variants=explicit),
            tmp_path / "base",
        )
    )
    chemistry = chemistry_reference_definition()
    organs = {**chemistry.variants.organs, **explicit.organs}
    assert_reference_sbml(
        build(
            dataclasses.replace(chemistry, variants=Variants(organs=organs)),
            tmp_path / "chemistry",
        )
    )


@pytest.mark.parametrize(
    ("factor", "says"),
    [
        (Value(0.06, U.dimensionless, source="Byon2018"), "the value of its source"),
        (0.06, "a model fits it"),
        (_fitted(0.06, U.dimensionless, "uniform(0.01, 0.1)"), "a model fits it"),
    ],
    ids=["sourced", "number", "fitted"],
)
def test_the_notes_of_the_colon_factor_name_a_source(
    tmp_path: Path, factor: Value | float, says: str
) -> None:
    """A sourced colon factor of a profile names its source, not a fit."""
    intestine = SegmentedIntestine(regional=RegionalAbsorption({"colon": factor}))
    result = build(_definition("colon_notes", intestine), tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    notes = model.getParameter(ids.colon_absorption_factor(S)).getNotesString()
    assert says in notes
    if says == "a model fits it":
        assert "Byon2018" not in notes
    else:
        assert "its source Byon2018, not fitted" in notes
        assert "a model fits it" not in notes
        assert "Byon W" in notes  # the citation of the source


def test_the_transit_of_the_stomach_is_an_id_of_the_top_model(tmp_path: Path) -> None:
    """`T_st_eff`: the transit time of the stomach of the condition.

    Fasted `T_st`, fed `T_st_fed`, times the factor of the gastric emptying
    of chronic kidney disease, the time the transit of the stomach reads;
    the single lumen has no stomach and no `T_st_eff`.
    """
    result = build(_definition("transit", SegmentedIntestine()), tmp_path)
    fasted, fed = _transit("st"), value(DATA, "stomach", "transit_time_fed").value
    person = individuals(result.flat_path)
    for changes, expected in (
        ({}, fasted),
        ({ids.FED: 1.0}, fed),
        ({GASTRIC_EMPTYING: 1.5}, 1.5 * fasted),
        ({ids.FED: 1.0, GASTRIC_EMPTYING: 2.0}, 2.0 * fed),
    ):
        r = person(**changes)
        assert r[ids.T_STOMACH] == pytest.approx(expected, rel=1e-14)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert ids.T_STOMACH in {p.getId() for p in model.getListOfParameters()}
    single = build(_definition("transit1", SingleLumen()), tmp_path / "single")
    assert ids.T_STOMACH not in _sbml_ids(single.flat_path)


def test_a_conversion_reads_the_transit_of_the_stomach(tmp_path: Path) -> None:
    """A rate of a conversion in the stomach from `T_st_eff` keeps its fraction fed and fasted.

    `kconv = 60*f/((1 - f)*T_st_eff)` converts the fraction `f` of a
    solution in the stomach whatever the prandial state (creatinine's
    conversion of creatine copied the fasted 22.79 min instead).
    """
    f = 0.2
    k = Formula(
        f"60 min_per_hr * f_conv / ((1 dimensionless - f_conv) * {ids.T_STOMACH})",
        U.per_hr,
    )
    intestine = SegmentedIntestine(
        ka=_NO_ABSORPTION, conversions=[LumenConversion(S, M, k, ["st"])]
    )
    d = dataclasses.replace(
        _definition("conv_transit", intestine),
        parameters=[ModelParameter("f_conv", f, U.dimensionless, domain=FRACTION)],
    )
    result = build(d, tmp_path)
    person = individuals(result.flat_path)
    for changes in ({}, {ids.FED: 1.0}, {GASTRIC_EMPTYING: 1.5}):
        r = person(**changes)
        assert _converted(r, ids.sol_dose(S), 10.0) == pytest.approx(f, rel=1e-5)
