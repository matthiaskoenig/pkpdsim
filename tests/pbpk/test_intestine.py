"""Tests of the intestine variants and the oral routes.

The segmented intestine (default) and the single lumen replace small and
large intestine with the submodel `GU`: lumen segments with transit,
dissolution and absorption, the mucosa for a substance with chemistry of the
intestine, the bile into the duodenum, the feces.
"""

import dataclasses
import itertools
import math
from collections.abc import Mapping
from pathlib import Path

import libsbml
import numpy as np
import pytest
from core_runner import CoreRunner

from pkpdsim.pbpk import (
    CustomReaction,
    DoseDependentDissolution,
    Excretion,
    FirstOrder,
    FirstOrderDissolution,
    Formula,
    Induction,
    Inhibition,
    Kp,
    Metabolism,
    ModelParameter,
    Organ,
    Part,
    PBPKDefinition,
    Pool,
    Route,
    SegmentedIntestine,
    SingleLumen,
    Substance,
    Transport,
    U,
    Value,
    Variants,
    WeibullDissolution,
    build,
    compose,
    ids,
)
from pkpdsim.pbpk.chemistry import Direction, Membrane
from pkpdsim.pbpk.impairment import GASTRIC_EMPTYING, SI_TRANSIT
from pkpdsim.pbpk.routes import WEIBULL_ONSET
from pkpdsim.pbpk.variants import lookup, names
from pkpdsim.pbpk.variants.intestine import PerSubstance
from pkpdsim.sbml.domains import NONNEGATIVE

from .conftest import (
    definition,
    dose_amount,
    individuals,
    load,
    simple_drug,
    total_amount,
)

S, M = "drg", "drg_m"
DAY = 24 * 60.0
SMALL = ("du", "jej1", "jej2", "ile1", "ile2")
"""The segments of the small intestine."""
COLON = ("cae", "asc", "tra", "des", "sig", "rec")
"""The segments of the large intestine."""


def _gu(local: str) -> str:
    """The flat id of a local id of the intestine."""
    return ids.flat(Organ.SMALL_INTESTINE, local)


def _drug() -> Substance:
    """The simple drug without renal excretion (eliminated by the chemistry only)."""
    return dataclasses.replace(simple_drug(), excretion=Excretion())


def _metabolite() -> Substance:
    """The metabolite: no distribution, renal excretion."""
    return Substance(
        sid=M, name="metabolite", mr=316.0, excretion=Excretion(urine=True)
    )


def _gut_metabolism(k: float = 0.5) -> Metabolism:
    """A CYP3A4 metabolism of the small intestine, first order (l/min)."""
    return Metabolism(
        sid="DRG2M_GU",
        organ=Organ.SMALL_INTESTINE,
        substrate=S,
        products={M: 1.0},
        kinetics=FirstOrder(k=k, per_volume=False),
        protein="CYP3A4",
    )


def _efflux(k: float = 0.5) -> Transport:
    """The apical P-gp efflux of the small intestine, first order (l/min)."""
    return Transport(
        sid="PGP_DRG",
        organ=Organ.SMALL_INTESTINE,
        substance=S,
        direction=Direction.EFFLUX,
        membrane=Membrane.APICAL,
        kinetics=FirstOrder(k=k, per_volume=False),
        protein="ABCB1",
    )


def _definition(sid: str, **overrides: object) -> PBPKDefinition:
    """The drug and its metabolite with the routes of the drug, no chemistry."""
    fields: dict[str, object] = {
        "sid": sid,
        "substances": [_drug(), _metabolite()],
        "chemistry": [],
        "routes": [Route.oral(S), Route.oral_solution(S)],
    }
    fields.update(overrides)
    return definition(**fields)


def _build(tmp_path: Path, d: PBPKDefinition) -> CoreRunner:
    """Build a definition and load its flat model."""
    return load(build(d, tmp_path))


def _flat_species(r: CoreRunner) -> set[str]:
    """The species ids of the flat model."""
    return set(r.model.getFloatingSpeciesIds()) | set(r.model.getBoundarySpeciesIds())


def _lumen_amount(r: CoreRunner, sid: str, segments: tuple[str, ...]) -> float:
    """The dissolved and undissolved amount (mmole) of a substance in lumen segments."""
    species = _flat_species(r)
    total = 0.0
    for seg in segments:
        total += r[f"[{_gu(ids.lumen(sid, seg))}]"] * r[_gu(ids.lumen_volume(seg))]
        if _gu(ids.solid(sid, seg)) in species:
            total += r[_gu(ids.solid(sid, seg))]
    return total


def _fraction_absorbed(r: CoreRunner, dose_mg: float) -> float:
    """The fraction of an oral solution absorbed after a day: 1 - (lumen + feces)/dose."""
    r[ids.sol_dose(S)] = dose_mg
    r.simulate(0, DAY, 50)
    left = _lumen_amount(r, S, ids.GUT_SEGMENTS) + r[ids.feces(S)]
    return 1.0 - left / (dose_mg / r[ids.mr(S)])


def test_cat_fraction_absorbed(tmp_path: Path) -> None:
    """Uniform absorption in the small intestine reproduces the CAT model.

    `Fa = 1 - (1 + ka*T_si/n)^-n` (Yu & Amidon 1999) with the n = 5 segments
    of the small intestine of equal transit time, no absorption in the
    colon (and none in the stomach) and no gut chemistry.
    """
    r = _build(tmp_path, _definition("cat", routes=[Route.oral_solution(S)]))
    t_si, ka = 200.0, 0.6
    for seg in SMALL:
        r[_gu(ids.transit_time(seg))] = t_si / 5
        assert r[_gu(ids.area_factor(seg))] == 1.0
    for seg in COLON:
        r[_gu(ids.area_factor(seg))] = 0.0
    r[ids.absorption(S)] = ka
    fa = _fraction_absorbed(r, 10.0)
    expected = 1 - (1 + ka / 60 * t_si / 5) ** -5
    assert fa == pytest.approx(expected, abs=1e-3)


def test_mass_balance_oral(tmp_path: Path) -> None:
    """Dose = body + lumen (dissolved and undissolved) + mucosa + feces + urine.

    Tablet and solution of the drug with gut wall metabolism (mucosa),
    biliary excretion of the metabolite (bile into the duodenum, transit into
    the feces) and the liver metabolism.
    """
    bile = Transport(
        sid="DRGMBILE",
        organ=Organ.LIVER,
        substance=M,
        direction=Direction.EFFLUX,
        membrane=Membrane.APICAL,
        kinetics=FirstOrder(k=0.1),
    )
    base = definition()
    d = _definition("balance", chemistry=[*base.chemistry, _gut_metabolism(), bile])
    r = _build(tmp_path, d)
    mr = r[ids.mr(S)]
    r[ids.po_dose(S)] = 10.0
    r[ids.sol_dose(S)] = 5.0
    r.simulate(0, 60, 10)
    assert r[_gu(ids.solid(S, "du"))] > 0
    assert r[f"[{_gu(ids.mucosa(S, 'du'))}]"] > 0
    r.simulate(60, 3 * DAY, 50)
    total = sum(total_amount(r, s) + dose_amount(r, s) for s in (S, M))
    assert total == pytest.approx(15.0 / mr, rel=1e-6)
    assert r[ids.feces(S)] > 0
    assert r[ids.feces(M)] > 0
    assert r[ids.urine(M)] > 0


def test_single_lumen_variant(tmp_path: Path) -> None:
    """The single lumen: absorption `ka`, of which `fabs` enters the body.

    The fraction of a solution which reaches the feces is
    `1 - fabs*ka/(ka + 1/T)` with the lumen transit time `T`.
    """
    d = _definition(
        "single",
        routes=[Route.oral_solution(S)],
        variants=Variants(organs={Organ.SMALL_INTESTINE: SingleLumen(fabs=0.5)}),
    )
    r = _build(tmp_path, d)
    species = _flat_species(r)
    assert _gu(ids.lumen(S)) in species
    assert not any(_gu(ids.lumen(S, seg)) in species for seg in ids.GUT_SEGMENTS)
    assert r[ids.fraction_absorbed(S)] == 0.5
    mr = r[ids.mr(S)]
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 2 * DAY, 50)
    ka, t = r[ids.absorption(S)] / 60, r[_gu(ids.T_LUMEN)]
    expected = 1 - 0.5 * ka / (ka + 1 / t)
    assert r[ids.feces(S)] / (10.0 / mr) == pytest.approx(expected, rel=1e-6)
    assert total_amount(r, S) + total_amount(r, M) + dose_amount(r, S) == (
        pytest.approx(10.0 / mr, rel=1e-6)
    )
    named = compose(
        dataclasses.replace(
            d, variants=Variants(organs={Organ.SMALL_INTESTINE: "single_lumen"})
        )
    )
    assert "single_lumen_si" in {md.sid for md in named.model_definitions or []}


def test_gut_wall_metabolism_reduces_fg(tmp_path: Path) -> None:
    """Gut wall metabolism in the mucosa reduces the drug reaching the body.

    Without chemistry of the intestine the drug has no mucosa species and is
    absorbed into the plasma of the wall; with it, the mucosa metabolizes it
    on its first pass, the metabolite forms in the mucosa.
    """
    exposure = {}
    for gut in (False, True):
        d = _definition(
            f"fg{int(gut)}",
            routes=[Route.oral_solution(S)],
            chemistry=[_gut_metabolism()] if gut else [],
        )
        r = _build(tmp_path, d)
        mucosa = {_gu(ids.mucosa(S, seg)) for seg in SMALL + COLON}
        assert bool(mucosa & _flat_species(r)) is gut
        assert (mucosa <= _flat_species(r)) is gut
        r[ids.sol_dose(S)] = 10.0
        result = r.simulate(
            0, DAY, 200, selections=["time", f"[{ids.pool_species(Pool.VENOUS, S)}]"]
        )
        exposure[gut] = float(np.trapezoid(result[:, 1], result[:, 0]))
        if gut:
            assert r[f"[{_gu(ids.mucosa(M, 'du'))}]"] > 0
    assert exposure[True] < 0.9 * exposure[False]


def test_placement_by_expression(tmp_path: Path) -> None:
    """CYP3A4 is placed by expression times mucosa volume, the shares sum to 1.

    The colon has no CYP3A4 in the data: no reaction there; the duodenum and
    the upper jejunum (31 pmol/mg both, the jejunum taken as the duodenum)
    have the highest expression per volume, equal to the last bits.
    """
    d = _definition("placement", chemistry=[_gut_metabolism()])
    result = build(d, tmp_path)
    r = load(result)
    weights = {seg: _gu(ids.placement_weight("cyp3a4", seg)) for seg in SMALL}
    total = sum(r[w] for w in weights.values())
    assert total == pytest.approx(1.0, rel=1e-12)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    reactions = {x.getId() for x in doc.getModel().getListOfReactions()}
    assert {_gu(ids.segment_process("DRG2M_GU", seg)) for seg in SMALL} <= reactions
    assert not {_gu(ids.segment_process("DRG2M_GU", seg)) for seg in COLON} & reactions
    per_volume = {
        seg: r[weights[seg]] / r[_gu(ids.mucosa_volume(seg))] for seg in SMALL
    }
    highest = max(per_volume.values())
    assert per_volume["du"] == pytest.approx(highest, rel=1e-12)
    assert per_volume["jej1"] == pytest.approx(highest, rel=1e-12)
    assert all(per_volume[seg] < 0.99 * highest for seg in SMALL[2:])


def test_first_order_per_volume_in_segments(tmp_path: Path) -> None:
    """A first order clearance per litre of small intestine is placed by mucosa volume.

    A process without protein has in every mucosa segment of the small
    intestine the share `Vmu_<seg>/sum(Vmu)` of the capacity `k*Vsi` of the
    standard organ, the colon segments carry none of it: with the same
    mucosa concentration everywhere the segments together clear
    `k*Vsi*fu/K_mu*C`, and the clearance scales with the small intestine of the
    individual (BW).
    """
    process = Metabolism("DRGG", Organ.SMALL_INTESTINE, S, {}, FirstOrder(k=0.5))
    path = build(_definition("per_volume", chemistry=[process]), tmp_path).flat_path
    doc = libsbml.readSBMLFromFile(str(path))
    reactions = {x.getId() for x in doc.getModel().getListOfReactions()}
    assert {_gu(ids.segment_process("DRGG", seg)) for seg in SMALL} <= reactions
    assert not {_gu(ids.segment_process("DRGG", seg)) for seg in COLON} & reactions
    segments = SMALL
    c = 0.005
    totals = {}
    person = individuals(path)
    for bw in (75.0, 150.0):
        r = person(BW=bw)
        for seg in segments:
            r[f"[{_gu(ids.mucosa(S, seg))}]"] = c
        rates = np.array([r[_gu(ids.segment_process("DRGG", seg))] for seg in segments])
        volumes = np.array([r[_gu(ids.mucosa_volume(seg))] for seg in segments])
        v_si = r[ids.organ_volume(Organ.SMALL_INTESTINE)]
        cu = r[ids.fu(S)] / r[_gu(ids.mucosa_coefficient(S))] * c
        assert rates.sum() == pytest.approx(0.5 * v_si * cu, rel=1e-12)
        np.testing.assert_allclose(
            rates / rates.sum(), volumes / volumes.sum(), rtol=1e-12
        )
        totals[bw] = (rates.sum(), v_si)
    assert totals[150.0][1] / totals[75.0][1] > 1.1
    assert totals[150.0][0] / totals[75.0][0] == pytest.approx(
        totals[150.0][1] / totals[75.0][1], rel=1e-12
    )


def test_efflux_returns_to_lumen(tmp_path: Path) -> None:
    """Apical P-gp efflux moves the drug from the mucosa back into the lumen of the segment."""
    fa = {}
    for efflux in (False, True):
        d = _definition(
            f"efflux{int(efflux)}",
            routes=[Route.oral_solution(S)],
            chemistry=[_efflux()] if efflux else [],
        )
        result = build(d, tmp_path)
        if efflux:
            doc = libsbml.readSBMLFromFile(str(result.flat_path))
            reaction = doc.getModel().getReaction(
                _gu(ids.segment_process("PGP_DRG", "jej1"))
            )
            assert [x.getSpecies() for x in reaction.getListOfReactants()] == [
                _gu(ids.mucosa(S, "jej1"))
            ]
            assert [x.getSpecies() for x in reaction.getListOfProducts()] == [
                _gu(ids.lumen(S, "jej1"))
            ]
        fa[efflux] = _fraction_absorbed(load(result), 10.0)
    assert fa[True] < fa[False]


def test_solution_skips_dissolution(tmp_path: Path) -> None:
    """A solution enters the stomach dissolved; a tablet dissolves and has undissolved drug."""
    r = _build(tmp_path, _definition("dissolution"))
    stomach = f"[{_gu(ids.lumen(S, 'st'))}]"
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 10, 5)
    solution = r[stomach]
    assert r[_gu(ids.solid(S, "du"))] == 0.0
    r.resetAll()
    r[ids.po_dose(S)] = 10.0
    r.simulate(0, 10, 5)
    assert r[stomach] < 0.5 * solution
    assert r[_gu(ids.solid(S, "du"))] > 0


def test_fed_slows_gastric_emptying(tmp_path: Path) -> None:
    """`FED = 1` slows the gastric emptying: more of a solution stays in the stomach."""
    r = _build(tmp_path, _definition("fed", routes=[Route.oral_solution(S)]))
    stomach = f"[{_gu(ids.lumen(S, 'st'))}]"
    left = {}
    for fed in (0.0, 1.0):
        r.resetAll()
        r[ids.FED] = fed
        r[ids.sol_dose(S)] = 10.0
        r.simulate(0, 30, 5)
        left[fed] = r[stomach]
    assert left[1.0] > 1.5 * left[0.0]


def _with_transit_factors(path: Path, factor: float) -> CoreRunner:
    """Load a flat model with the CKD factors of the transit times set to a value.

    The factors are initial assignments of the impairment (1 in every stage
    of the data); the test replaces them by a constant.
    """
    doc = libsbml.readSBMLFromFile(str(path))
    model = doc.getModel()
    for pid in (GASTRIC_EMPTYING, SI_TRANSIT):
        model.removeInitialAssignment(pid)
        model.getParameter(pid).setValue(factor)
    changed = path.with_name(f"{path.stem}_transit{factor:g}.xml")
    libsbml.writeSBMLToFile(doc, str(changed))
    return CoreRunner(changed)


def test_longer_transit_factor_slows_transit(tmp_path: Path) -> None:
    """A transit time factor of 2 doubles the transit times: the drug moves slower.

    The factor multiplies the time `T*factor` of the stomach and the small
    intestine, so the transit rate is `V*C/(T*factor)` (the precedence
    bug gave `V*C/T*factor`). After a solution the stomach keeps more drug and
    less reaches the colon.
    """
    result = build(_definition("transit", routes=[Route.oral_solution(S)]), tmp_path)
    stomach = f"[{_gu(ids.lumen(S, 'st'))}]"
    colon = f"[{_gu(ids.lumen(S, 'cae'))}]"
    left, arrived = {}, {}
    for factor in (1.0, 2.0):
        r = _with_transit_factors(result.flat_path, factor)
        r[ids.sol_dose(S)] = 10.0
        r.simulate(0, 30, 5)
        left[factor] = r[stomach]
        r.simulate(30, 240, 5)
        arrived[factor] = r[colon]
    assert left[2.0] > 1.5 * left[1.0]
    assert arrived[2.0] < arrived[1.0]


def test_add_doses_compatible(tmp_path: Path) -> None:
    """Two tablet doses `PODOSE_drg + 10.0` add up, the second on the rest of the first."""
    r = _build(tmp_path, _definition("doses", routes=[Route.oral(S)]))
    mr = r[ids.mr(S)]
    r[ids.po_dose(S)] = r[ids.po_dose(S)] + 10.0
    r.simulate(0, 15, 5)
    rest = r[ids.po_dose(S)]
    assert 0 < rest < 10.0
    r[ids.po_dose(S)] = r[ids.po_dose(S)] + 10.0
    assert r[ids.po_dose(S)] == pytest.approx(rest + 10.0)
    r.simulate(15, DAY, 50)
    total = total_amount(r, S) + total_amount(r, M) + dose_amount(r, S)
    assert total == pytest.approx(20.0 / mr, rel=1e-6)


@pytest.mark.parametrize("shape", [0.8, 1.0, 2.0])
def test_weibull_dissolution(shape: float, tmp_path: Path) -> None:
    """The undissolved fraction follows `exp(-ln2*((t - lag)/t50)^shape)` after the lag.

    The time since the dose is the mean age of the undissolved drug, exact
    for one dose: nothing dissolves during the lag, half at `lag + t50`.
    """
    lag, t50 = 20.0, 40.0
    route = Route.oral(S, WeibullDissolution(t50=t50, shape=shape, lag=lag))
    r = _build(tmp_path, _definition(f"weibull{int(shape)}", routes=[route]))
    mr = r[ids.mr(S)]
    solids = [_gu(ids.solid(S, seg)) for seg in ids.GUT_SEGMENTS[1:]]

    def undissolved() -> float:
        return r[ids.po_dose(S)] / mr + sum(r[a] for a in solids)

    r[ids.po_dose(S)] = 10.0
    r.simulate(0, lag - 1, 5)
    assert undissolved() == pytest.approx(10.0 / mr, rel=1e-9)
    r.simulate(lag - 1, lag + t50, 20)
    assert undissolved() / (10.0 / mr) == pytest.approx(0.5, abs=1e-4)
    r.simulate(lag + t50, lag + 2 * t50, 20)
    expected = math.exp(-math.log(2) * 2**shape)
    assert undissolved() / (10.0 / mr) == pytest.approx(expected, abs=1e-4)


def test_the_onset_of_a_weibull_dissolution_is_smooth(tmp_path: Path) -> None:
    """The hazard rises from 0 over the window `WEIBULL_ONSET*t50` around the lag time.

    It jumped from 0 to a pole at the end of the lag time (shape < 1), where
    CVODE stalled with `|h| = hmin` (the lenvatinib model of pkdb_models,
    16 min after a daily dose). Now it is 0 before the window, the Weibull
    hazard after it and rises without a jump in between.
    """
    lag, t50, shape = 20.0, 40.0, 0.8
    w = WEIBULL_ONSET * t50
    route = Route.oral(S, WeibullDissolution(t50=t50, shape=shape, lag=lag))
    r = _build(tmp_path, _definition("weibullonset", routes=[route]))
    rate = _gu(ids.dissolution_rate(S))
    r[ids.po_dose(S)] = 10.0
    times = [lag - w, lag - w / 2, *(lag - w / 2 + w * k / 20 for k in range(1, 21))]
    rates = []
    start = 0.0
    for t in times:
        r.simulate(start, t, 2)
        rates.append(r[rate])
        start = t
    # 0 before the window, and at its start (the age is the time up to its
    # numerical error)
    assert rates[0] == 0.0
    assert rates[1] == pytest.approx(0.0, abs=1e-20)
    assert all(math.isfinite(k) for k in rates)
    # it rises in the window to the Weibull hazard at its end, in steps
    # which are small against it and without a pole (the Weibull hazard
    # falls after the window for shape < 1, the smoothed one meets it there)
    exact = math.log(2) * shape / t50 * ((w / 2) / t50) ** (shape - 1)
    assert rates[-1] == pytest.approx(exact, rel=1e-6)
    assert max(rates) < 1.1 * exact
    assert max(abs(b - a) for a, b in itertools.pairwise(rates[1:])) < (exact / 5)


def test_the_age_of_a_weibull_dissolution_goes_to_0_with_the_solid(
    tmp_path: Path,
) -> None:
    """The mean age is `W_dis/(A + 1e-18 mmole)`, so it goes to 0 with the solid.

    The age was a piecewise which jumped to 0 below 1e-18 mmole of the
    undissolved amount. CVODE stalls at that jump, so the integration of a
    model with a Weibull dissolution failed for some parameter sets (the
    lenvatinib model of pkdb_models, a dose every 12 hr for 28 days, 0.45 hr
    after a dose, where the solid of the dose before it runs out).
    """
    lag, t50 = 20.0, 40.0
    route = Route.oral(S, WeibullDissolution(t50=t50, shape=0.8, lag=lag))
    r = _build(tmp_path, _definition("weibullage", routes=[route]))
    age = _gu(ids.dissolution_age(S))
    mr = r[ids.mr(S)]
    solids = [_gu(ids.solid(S, seg)) for seg in ids.GUT_SEGMENTS[1:]]

    def undissolved() -> float:
        return r[ids.po_dose(S)] / mr + sum(r[a] for a in solids)

    # the age is the time since the dose while the dose is undissolved
    r[ids.po_dose(S)] = 10.0
    r.simulate(0, lag, 10)
    assert r[age] == pytest.approx(lag, rel=1e-4)

    # the solid is gone, below the 1e-18 mmole the piecewise switched at, and
    # the age is still the quotient of two small numbers, not a jump to 0
    r.simulate(lag, 200 * t50, 400)
    assert undissolved() < 1e-18
    assert r[age] > 0.0
    assert math.isfinite(r[age])
    assert math.isfinite(r[_gu(ids.dissolution_rate(S))])


def test_dose_dependent_dissolution(tmp_path: Path) -> None:
    """The dissolution saturates with the undissolved dose: a large dose dissolves slower."""
    route = Route.oral(S, DoseDependentDissolution(k=2.0, dose50=50.0))
    r = _build(tmp_path, _definition("dosedep", routes=[route]))
    rate = _gu(ids.dissolution_rate(S))
    fraction = {}
    for dose in (1.0, 500.0):
        r.resetAll()
        r[ids.po_dose(S)] = dose
        r.simulate(0, 1e-3, 2)
        assert r[rate] == pytest.approx(2.0 / 60 * 50.0 / (50.0 + dose), rel=1e-3)
        r.simulate(1e-3, 30, 5)
        fraction[dose] = 1 - r[ids.po_dose(S)] / dose
    assert fraction[500.0] < fraction[1.0]


def _tablet_flux(r: CoreRunner, fed: float = 0.0, **sets: float) -> float:
    """The dissolution flux (mmole/min) of a tablet of 10 mg at its start."""
    r.resetAll()
    r[ids.FED] = fed
    for pid, v in sets.items():
        r[pid] = v
    r[ids.po_dose(S)] = 10.0
    return r[_gu(ids.dose_reaction("po", S))]


def test_the_fed_state_scales_the_dissolution(tmp_path: Path) -> None:
    """`fed=0.25`: the flux at `FED = 1` is 0.25 of that at `FED = 0` at the same amount."""
    route = Route.oral(S, FirstOrderDissolution(k=2.0, fed=0.25))
    r = _build(tmp_path, _definition("dis_fed", routes=[route]))
    assert r[ids.dissolution_fed_factor(S)] == 0.25
    assert ids.dissolution_release_factor(S) not in r.model.getGlobalParameterIds()
    fasted = _tablet_flux(r)
    assert fasted == pytest.approx(2.0 / 60 * 10.0 / r[ids.mr(S)], rel=1e-9)
    assert _tablet_flux(r, fed=1.0) == pytest.approx(0.25 * fasted, rel=1e-9)


def test_a_release_factor_slows_the_dissolution(tmp_path: Path) -> None:
    """`release=1.0`: with `f_dis_release_<s> = 0.2` the tablet dissolves at 0.2 of the rate."""
    route = Route.oral(S, FirstOrderDissolution(k=2.0, release=1.0))
    r = _build(tmp_path, _definition("dis_release", routes=[route]))
    assert r[ids.dissolution_release_factor(S)] == 1.0
    assert ids.dissolution_fed_factor(S) not in r.model.getGlobalParameterIds()
    immediate = _tablet_flux(r)
    slow = _tablet_flux(r, **{ids.dissolution_release_factor(S): 0.2})
    assert slow == pytest.approx(0.2 * immediate, rel=1e-9)


def test_both_dissolution_factors_multiply(tmp_path: Path) -> None:
    """The release factor and the fed factor act together on the rate."""
    route = Route.oral(S, FirstOrderDissolution(k=2.0, fed=0.5, release=0.2))
    r = _build(tmp_path, _definition("dis_both", routes=[route]))
    fasted = _tablet_flux(r)
    assert fasted == pytest.approx(0.2 * 2.0 / 60 * 10.0 / r[ids.mr(S)], rel=1e-9)
    assert _tablet_flux(r, fed=1.0) == pytest.approx(0.5 * fasted, rel=1e-9)


def test_a_dissolution_without_factors_is_unchanged(tmp_path: Path) -> None:
    """Neither factor: no parameter of a factor, the rate is `Ka_dis/60*PODOSE/Mr`."""
    for formulation in (None, FirstOrderDissolution(k=2.0)):
        d = _definition("dis_plain", routes=[Route.oral(S, formulation)])
        result = build(d, tmp_path)
        found = _sbml_ids(result.flat_path)
        assert not {i for i in found if i.startswith("f_dis_")}
        assert {i for i in found if "dis" in i.lower() and "Ka_" in i} == {
            ids.dissolution(S)
        }
        model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
        law = model.getReaction(_gu(ids.dose_reaction("po", S))).getKineticLaw()
        assert (
            libsbml.formulaToL3String(law.getMath())
            == f"({ids.dissolution(S)} / 60 min_per_hr) * {ids.po_dose(S)} / {ids.mr(S)}"
        )


def test_the_fed_factor_needs_the_segmented_intestine(tmp_path: Path) -> None:
    """The single lumen has no fed state: a fed factor raises."""
    route = Route.oral(S, FirstOrderDissolution(k=2.0, fed=0.5))
    d = _definition(
        "dis_single",
        routes=[route],
        variants=Variants(organs={Organ.SMALL_INTESTINE: SingleLumen()}),
    )
    with pytest.raises(ValueError, match="fed state"):
        build(d, tmp_path)
    release = Route.oral(S, FirstOrderDissolution(k=2.0, release=0.2))
    build(dataclasses.replace(d, routes=[release]), tmp_path)


def test_the_fed_state_scales_the_dose_dependent_dissolution(tmp_path: Path) -> None:
    """`fed=0.5`: the flux at `FED = 1` is half that at `FED = 0` at the same amount.

    The factor `1 + FED*(f_dis_fed - 1)` multiplies the saturating rate
    `Ka_dis*D50/(D50 + D)`, as it multiplies the first order dissolution.
    """
    route = Route.oral(S, DoseDependentDissolution(k=2.0, dose50=50.0, fed=0.5))
    r = _build(tmp_path, _definition("dosedep_fed", routes=[route]))
    assert r[ids.dissolution_fed_factor(S)] == 0.5
    fasted = _tablet_flux(r)
    expected = 2.0 / 60 * 50.0 / (50.0 + 10.0) * 10.0 / r[ids.mr(S)]
    assert fasted == pytest.approx(expected, rel=1e-9)
    assert _tablet_flux(r, fed=1.0) == pytest.approx(0.5 * fasted, rel=1e-9)
    single = _definition(
        "dosedep_fed_single",
        routes=[route],
        variants=Variants(organs={Organ.SMALL_INTESTINE: SingleLumen()}),
    )
    with pytest.raises(ValueError, match="fed state"):
        build(single, tmp_path)


@pytest.mark.parametrize(
    "formulation",
    [
        FirstOrderDissolution(k=2.0, enteric=True),
        DoseDependentDissolution(k=2.0, dose50=50.0, enteric=True),
    ],
    ids=["first_order", "dose_dependent"],
)
def test_an_enteric_tablet_does_not_dissolve_in_the_stomach(
    formulation: FirstOrderDissolution | DoseDependentDissolution, tmp_path: Path
) -> None:
    """The enteric-coated tablet empties undissolved and dissolves from the duodenum on.

    Fasted and fed: the stomach lumen stays free of the drug, the tablet in
    the stomach only empties, `PODOSE(t) = PODOSE(0)*exp(-t/T_st_eff)` with
    the transit time of the stomach of the condition, and within 24 hr after
    the dose all of it has dissolved.
    """
    route = Route.oral(S, formulation)
    name = f"enteric_{type(formulation).__name__}"
    result = build(_definition(name, routes=[route]), tmp_path)
    flat = _sbml_ids(result.flat_path)
    assert _gu(ids.dose_reaction("po", S)) not in flat
    assert _gu(ids.dissolution_reaction(S, "du")) in flat
    person = individuals(result.flat_path)
    stomach = f"[{_gu(ids.lumen(S, 'st'))}]"
    solids = [_gu(ids.solid(S, seg)) for seg in ids.GUT_SEGMENTS[1:]]
    for fed, transit in ((0.0, 22.79), (1.0, 63.48)):
        r = person(FED=fed)
        r.integrator.absolute_tolerance = 1e-12
        r.integrator.relative_tolerance = 1e-10
        assert r[ids.T_STOMACH] == pytest.approx(transit, rel=1e-12)
        mr = r[ids.mr(S)]
        r[ids.po_dose(S)] = 10.0
        r.timeCourseSelections = ["time", ids.po_dose(S), stomach]
        out = r.simulate(0, 180, 181)
        t, dose, lumen = out[:, 0], out[:, 1], out[:, 2]
        assert np.max(np.abs(lumen)) == 0.0
        assert np.allclose(dose, 10.0 * np.exp(-t / transit), rtol=1e-6, atol=1e-12)
        r.simulate(180, DAY, 50)
        undissolved = r[ids.po_dose(S)] / mr + sum(r[a] for a in solids)
        assert undissolved < 1e-9 * 10.0 / mr


def test_the_coated_tablet_does_not_saturate_the_dissolution(tmp_path: Path) -> None:
    """The saturation of an enteric tablet counts the drug outside the stomach only.

    The coated tablet in the stomach is not exposed to the intestinal fluid:
    right after the first amount reaches the duodenum its dissolution flux is
    `k*D50/(D50 + D_solid)*Asolid_du` with `D_solid` the undissolved amount
    outside the stomach (mg), not the dose in the stomach as well.
    """
    route = Route.oral(S, DoseDependentDissolution(k=2.0, dose50=50.0, enteric=True))
    r = _build(tmp_path, _definition("enteric_saturation", routes=[route]))
    mr = r[ids.mr(S)]
    solids = [_gu(ids.solid(S, seg)) for seg in ids.GUT_SEGMENTS[1:]]
    r[ids.po_dose(S)] = 500.0
    r.simulate(0, 0.5, 5)
    assert r[ids.po_dose(S)] > 480.0
    d_solid = mr * sum(r[a] for a in solids)
    assert 0 < d_solid < 20.0
    kdis = 2.0 / 60 * 50.0 / (50.0 + d_solid)
    assert r[_gu(ids.dissolution_rate(S))] == pytest.approx(kdis, rel=1e-9)
    du = _gu(ids.solid(S, "du"))
    flux = r[_gu(ids.dissolution_reaction(S, "du"))]
    assert flux == pytest.approx(kdis * r[du], rel=1e-9)


def test_the_enteric_tablet_needs_the_segmented_intestine(tmp_path: Path) -> None:
    """The single lumen has no stomach: an enteric tablet raises, naming the substance."""
    d = _definition(
        "enteric_single",
        routes=[Route.oral(S, FirstOrderDissolution(k=2.0, enteric=True))],
        variants=Variants(organs={Organ.SMALL_INTESTINE: SingleLumen()}),
    )
    with pytest.raises(ValueError, match=rf"{S}.*enteric"):
        build(d, tmp_path)
    dose_dependent = DoseDependentDissolution(k=2.0, dose50=50.0, enteric=True)
    with pytest.raises(ValueError, match=rf"{S}.*enteric"):
        build(dataclasses.replace(d, routes=[Route.oral(S, dose_dependent)]), tmp_path)


def test_variant_registry() -> None:
    """The intestine has the standard, segmented and single lumen variants, the liver the lobes; unknown names raise."""
    assert names(Organ.SMALL_INTESTINE) == ["segmented", "single_lumen", "standard"]
    assert names(Organ.LIVER) == ["lobes", "standard", "zonated"]
    with pytest.raises(ValueError, match=r"'lobular'.*'li'"):
        lookup(Organ.LIVER, "lobular")
    with pytest.raises(ValueError, match=r"'lobular'.*'li'"):
        compose(definition(variants=Variants(organs={Organ.LIVER: "lobular"})))


def test_standard_intestine(tmp_path: Path) -> None:
    """Standard organs as intestine: no lumen, oral routes raise, the bile goes into the feces."""
    standard = Variants(organs={Organ.SMALL_INTESTINE: "standard"})
    with pytest.raises(ValueError, match="Oral routes"):
        compose(definition(variants=standard))
    with pytest.raises(ValueError, match="PGP_DRG"):
        compose(
            definition(variants=standard, chemistry=[_efflux()], routes=[Route.iv(S)])
        )
    efflux = Transport(
        sid="DRGBILE",
        organ=Organ.LIVER,
        substance=S,
        direction=Direction.EFFLUX,
        membrane=Membrane.APICAL,
        kinetics=FirstOrder(k=0.5),
    )
    d = definition(
        sid="standard_gut",
        substances=[_drug()],
        chemistry=[efflux],
        routes=[Route.iv(S)],
        variants=standard,
    )
    r = _build(tmp_path, d)
    species = _flat_species(r)
    assert ids.flat(Organ.LARGE_INTESTINE, ids.species(Part.PLASMA, S)) in species
    assert not any("Clumen" in x for x in species)
    r[ids.iv_dose(S)] = 10.0
    r.simulate(0, DAY, 20)
    assert r[ids.feces(S)] > 0
    assert total_amount(r, S) + dose_amount(r, S) == pytest.approx(
        10.0 / r[ids.mr(S)], rel=1e-7
    )


def test_large_intestine_variant_with_gut_raises() -> None:
    """The segmented intestine replaces the large intestine: a variant of it raises."""
    d = definition(variants=Variants(organs={Organ.LARGE_INTESTINE: "standard"}))
    with pytest.raises(ValueError, match="replaces"):
        compose(d)


def test_chemistry_of_large_intestine_raises() -> None:
    """A process of the large intestine is refused, the small intestine is the gut organ."""
    gut = dataclasses.replace(_gut_metabolism(), organ=Organ.LARGE_INTESTINE)
    with pytest.raises(ValueError, match="large intestine"):
        compose(_definition("large", chemistry=[gut]))


def test_gut_inhibitor_acts_in_mucosa() -> None:
    """An inhibitor of a gut protein has mucosa species and acts from the mucosa of the segment."""
    inhibitor = Substance(
        sid="inh",
        name="inhibitor",
        mr=500.0,
        inhibits=(Inhibition("CYP3A4", "mechanism", 1e-3, kinact=1e-2),),
    )
    d = _definition(
        "inhibited",
        substances=[_drug(), _metabolite(), inhibitor],
        chemistry=[_gut_metabolism()],
        routes=[Route.oral(S), Route.oral("inh")],
    )
    gu = next(
        md for md in compose(d).model_definitions or [] if md.sid == "segmented_si"
    )
    species = {str(sp.sid) for sp in gu.species or []}
    assert {ids.mucosa("inh", seg) for seg in SMALL + COLON} <= species
    reaction = next(
        x for x in gu.reactions or [] if x.sid == ids.segment_process("DRG2M_GU", "du")
    )
    assert reaction.formula is not None
    assert ids.mucosa("inh", "du") in str(reaction.formula.math)
    assert ids.enzyme("CYP3A4") in {str(p.sid) for p in gu.parameters or []}


def test_large_intestine_kp_raises() -> None:
    """A Kp of the large intestine is refused: the wall has the Kp of the small intestine."""
    drug = dataclasses.replace(
        _drug(),
        distribution=Kp(2.0, ftissue=1.0, overrides={Organ.LARGE_INTESTINE: 3.0}),
    )
    with pytest.raises(ValueError, match="large intestine"):
        compose(_definition("kp", substances=[drug, _metabolite()]))


def test_mucosa_unbound_observer(tmp_path: Path) -> None:
    """`Cu_mu_<seg>_<s> = fu/K_mu*Cmu`, an observer of every mucosa segment."""
    r = _build(tmp_path, _definition("observer", chemistry=[_gut_metabolism()]))
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 60, 5)
    for seg in SMALL + COLON:
        c = r[f"[{_gu(ids.mucosa(S, seg))}]"]
        k = r[_gu(ids.mucosa_coefficient(S))]
        assert c > 0
        assert r[_gu(ids.mucosa_unbound(S, seg))] == pytest.approx(
            r[ids.fu(S)] / k * c, rel=1e-12
        )


def test_gut_turnover_steady_state(tmp_path: Path) -> None:
    """The turnover of CYP3A4 in the gut reaches the analytic steady state.

    A constant infusion of an inducer and mechanism-based inhibitor gives the
    same unbound concentration `I` in every mucosa segment;
    `E = (1 + Emax*I/(EC50 + I))/(1 + kinact/kdeg*I/(KI + I))`. Only the
    segments with CYP3A4 (not the colon) drive the state.
    """
    emax, ec50, ki, kinact = 2.0, 1e-3, 2e-3, 1e-3
    inhibitor = Substance(
        sid="inh",
        name="inhibitor",
        mr=400.0,
        excretion=Excretion(urine=True),
        inhibits=(Inhibition("CYP3A4", "mechanism", ki, kinact=kinact),),
        induces=(Induction("CYP3A4", emax, ec50),),
    )
    d = _definition(
        "turnover",
        substances=[_drug(), _metabolite(), inhibitor],
        chemistry=[_gut_metabolism()],
        routes=[Route.iv("inh")],
    )
    result = build(d, tmp_path)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    rule = doc.getModel().getRateRule(_gu(ids.enzyme("CYP3A4")))
    drive = libsbml.formulaToL3String(rule.getMath())
    assert _gu(ids.mucosa("inh", "du")) in drive
    assert not any(_gu(ids.mucosa("inh", seg)) in drive for seg in COLON)
    r = load(result)
    r[ids.infusion_rate("inh")] = 0.01
    r.simulate(0, 20 * DAY, 20)
    unbound = [r[_gu(ids.mucosa_unbound("inh", seg))] for seg in SMALL]
    assert unbound == pytest.approx([unbound[0]] * len(SMALL), rel=1e-6)
    i = unbound[0]
    kdeg = r[_gu(ids.kdeg("CYP3A4"))]
    expected = (1 + emax * i / (ec50 + i)) / (1 + kinact / kdeg * i / (ki + i))
    assert r[_gu(ids.enzyme("CYP3A4"))] == pytest.approx(expected, rel=1e-6)


def test_bile_drains_for_every_substance(tmp_path: Path) -> None:
    """The bile of a substance without lumen species drains into the feces."""
    d = _definition("bile_drain", routes=[Route.oral(S)])
    doc = libsbml.readSBMLFromFile(str(build(d, tmp_path).flat_path))
    model = doc.getModel()
    for sid, into in ((S, _gu(ids.lumen(S, "du"))), (M, ids.feces(M))):
        reaction = model.getReaction(_gu(ids.bile_reaction(sid)))
        assert [x.getSpecies() for x in reaction.getListOfReactants()] == [
            ids.bile(sid)
        ]
        assert [x.getSpecies() for x in reaction.getListOfProducts()] == [into]


def test_the_definition_sets_the_transit_of_the_bile(tmp_path: Path) -> None:
    """`bile_transit` replaces the value of the table, which a fit of the model identifies."""
    d = _definition("bile_fitted", bile_transit=0.025)
    doc = libsbml.readSBMLFromFile(str(build(d, tmp_path).flat_path))
    assert doc.getModel().getParameter(ids.K_BILE).getValue() == 0.025
    table = _definition("bile_table")
    doc = libsbml.readSBMLFromFile(str(build(table, tmp_path).flat_path))
    assert doc.getModel().getParameter(ids.K_BILE).getValue() == 0.01


def test_the_transit_of_the_bile_is_positive() -> None:
    """A transit of the bile which is no positive rate is refused."""
    with pytest.raises(ValueError, match="bile_transit: k_bile"):
        _definition("bile_zero", bile_transit=0.0).validate()


def _segmented(
    sid: str,
    *,
    chemistry: tuple[Metabolism | Transport | CustomReaction, ...] = (),
    fabs: float | None = None,
    f_ka_colon: float | None = None,
) -> PBPKDefinition:
    """The oral solution of the drug in the segmented intestine with `fabs` and `f_ka_colon`."""
    intestine = SegmentedIntestine(fabs=fabs, f_ka_colon=f_ka_colon)
    return _definition(
        sid,
        routes=[Route.oral_solution(S)],
        chemistry=list(chemistry),
        variants=Variants(organs={Organ.SMALL_INTESTINE: intestine}),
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


def _absorbed(r: CoreRunner, dose_mg: float, end: float) -> float:
    """The amount (mmole) of an oral solution absorbed until `end`: dose - lumen - feces."""
    r[ids.sol_dose(S)] = dose_mg
    r.simulate(0, end, 20)
    left = _lumen_amount(r, S, ids.GUT_SEGMENTS) + r[ids.feces(S)]
    return dose_mg / r[ids.mr(S)] - left


def test_segmented_defaults_unchanged(tmp_path: Path) -> None:
    """Without `fabs` and `f_ka_colon` the segmented intestine has neither.

    No parameter `fabs_<s>` or `f_ka_colon_<s>`, no reaction of the unabsorbed
    fraction per segment, the absorption of a colon segment `ka*f_area`.
    """
    result = build(_segmented("seg_default"), tmp_path)
    found = _sbml_ids(result.flat_path)
    assert not {i for i in found if i.startswith(("fabs_", "f_ka_colon_"))}
    assert not {i for i in found if "J_feces_" in i}
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    law = doc.getModel().getReaction(_gu(ids.absorption_reaction(S, "asc")))
    formula = libsbml.formulaToL3String(law.getKineticLaw().getMath())
    assert "f_ka_colon" not in formula
    assert "fabs" not in formula


def test_segmented_fraction_absorbed(tmp_path: Path) -> None:
    """`fabs`: the fraction of the absorbed flux which enters the body, the rest the feces.

    Every absorbing segment has the absorption `fabs*rate` and the reaction
    `(1 - fabs)*rate` into the feces; the lumen is emptied as without
    `fabs`, so the absorbed amount is `fabs` times that of `fabs = 1`.
    """
    result = build(_segmented("seg_fabs", fabs=0.5), tmp_path / "half")
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    model = doc.getModel()
    for seg in SMALL + COLON:
        for rid, into in (
            (ids.absorption_reaction(S, seg), ids.species(Part.PLASMA, S)),
            (ids.feces_reaction(S, seg), ids.feces(S)),
        ):
            reaction = model.getReaction(_gu(rid))
            assert [x.getSpecies() for x in reaction.getListOfReactants()] == [
                _gu(ids.lumen(S, seg))
            ]
            products = [x.getSpecies() for x in reaction.getListOfProducts()]
            assert products == [into if into == ids.feces(S) else _gu(into)]
    assert model.getReaction(_gu(ids.feces_reaction(S, "st"))) is None
    assert ids.feces_reaction(S) == f"J_feces_{S}"
    r = load(result)
    assert r[ids.fraction_absorbed(S)] == 0.5
    half = _absorbed(r, 10.0, 6 * 60.0)
    r.simulate(6 * 60.0, 3 * DAY, 20)
    assert total_amount(r, S) + total_amount(r, M) + dose_amount(r, S) == (
        pytest.approx(10.0 / r[ids.mr(S)], rel=1e-6)
    )
    full = _absorbed(
        _build(tmp_path / "full", _segmented("seg_fabs1", fabs=1.0)), 10.0, 6 * 60.0
    )
    assert half == pytest.approx(0.5 * full, rel=1e-6)


def test_segmented_colon_absorption(tmp_path: Path) -> None:
    """`f_ka_colon` scales the absorption of the segments of the large intestine.

    With 0 nothing is absorbed from the colon segments and the small
    intestine absorbs as without the factor; with 1 (and `fabs = 1`) the
    model equals the default.
    """
    fluxes = [_gu(ids.absorption_reaction(S, seg)) for seg in SMALL + COLON]
    lumen = [f"[{_gu(ids.lumen(S, seg))}]" for seg in COLON]
    selections = ["time", *fluxes, *lumen, f"[{ids.pool_species(Pool.VENOUS, S)}]"]
    runs = {}
    for name, fabs, f_ka_colon in (
        ("default", None, None),
        ("zero", None, 0.0),
        ("one", 1.0, 1.0),
    ):
        d = _segmented(f"seg_colon_{name}", fabs=fabs, f_ka_colon=f_ka_colon)
        r = _build(tmp_path / name, d)
        if name == "zero":
            assert r[ids.colon_absorption_factor(S)] == 0.0
        r[ids.sol_dose(S)] = 10.0
        runs[name] = np.asarray(r.simulate(0, DAY, 100, selections=selections))
    n = len(SMALL)
    zero, default = runs["zero"], runs["default"]
    assert np.all(zero[:, 1 + n : 1 + len(fluxes)] == 0.0)
    assert np.max(zero[:, 1 + len(fluxes) : 1 + len(fluxes) + len(COLON)]) > 0
    assert np.max(default[:, 1 + n : 1 + len(fluxes)]) > 0
    np.testing.assert_allclose(
        zero[:, 1 : 1 + n], default[:, 1 : 1 + n], rtol=1e-6, atol=1e-14
    )
    np.testing.assert_allclose(runs["one"], default, rtol=1e-6, atol=1e-14)


def test_segmented_factors_only_for_oral_substances(tmp_path: Path) -> None:
    """`fabs` and `f_ka_colon` act only on the substances with an oral route.

    The metabolite reaches the lumen by its biliary excretion (its `ka` is
    0): it has neither `fabs_<s>` nor `f_ka_colon_<s>` and no reaction of the
    unabsorbed fraction `J_feces_<seg>_<s>`, its absorption is `ka*f_area*V*C`;
    the oral drug has both.
    """
    bile = Transport(
        sid="DRGMBILE",
        organ=Organ.LIVER,
        substance=M,
        direction=Direction.EFFLUX,
        membrane=Membrane.APICAL,
        kinetics=FirstOrder(k=0.1),
    )
    d = _segmented(
        "seg_oral_only",
        chemistry=(*definition().chemistry, bile),
        fabs=0.5,
        f_ka_colon=0.3,
    )
    result = build(d, tmp_path)
    found = _sbml_ids(result.flat_path)
    assert {ids.fraction_absorbed(S), ids.colon_absorption_factor(S)} <= found
    assert _gu(ids.feces_reaction(S, "asc")) in found
    assert ids.fraction_absorbed(M) not in found
    assert ids.colon_absorption_factor(M) not in found
    assert not {i for i in found if "J_feces_" in i and i.endswith(f"_{M}")}
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    for seg in ("jej1", "asc"):
        law = model.getReaction(_gu(ids.absorption_reaction(M, seg)))
        formula = libsbml.formulaToL3String(law.getKineticLaw().getMath())
        assert "fabs" not in formula
        assert "f_ka_colon" not in formula


@pytest.mark.parametrize("mucosa", [False, True])
def test_segmented_fabs_and_colon(mucosa: bool, tmp_path: Path) -> None:
    """Both together, absorbed into the mucosa (gut chemistry) or the plasma of the wall.

    The absorption of a colon segment is
    `fabs*ka/60*f_area*f_ka_colon*V*C`, its unabsorbed fraction
    `(1 - fabs)*ka/60*f_area*f_ka_colon*V*C`; the mass is conserved.
    """
    fabs, f_colon = 0.6, 0.2
    d = _segmented(
        f"seg_both{int(mucosa)}",
        chemistry=(_gut_metabolism(),) if mucosa else (),
        fabs=fabs,
        f_ka_colon=f_colon,
    )
    r = _build(tmp_path, d)
    assert (_gu(ids.mucosa(S, "asc")) in _flat_species(r)) is mucosa
    assert r[ids.fraction_absorbed(S)] == fabs
    assert r[ids.colon_absorption_factor(S)] == f_colon
    r[ids.sol_dose(S)] = 10.0
    r.simulate(0, 6 * 60.0, 20)
    for seg in ("jej1", "asc"):
        factor = f_colon if seg in COLON else 1.0
        rate = (
            r[ids.absorption(S)]
            / 60
            * r[_gu(ids.area_factor(seg))]
            * factor
            * r[_gu(ids.lumen_volume(seg))]
            * r[f"[{_gu(ids.lumen(S, seg))}]"]
        )
        assert rate > 0
        absorbed = r[_gu(ids.absorption_reaction(S, seg))]
        assert absorbed == pytest.approx(fabs * rate, rel=1e-9)
        unabsorbed = r[_gu(ids.feces_reaction(S, seg))]
        assert unabsorbed == pytest.approx((1 - fabs) * rate, rel=1e-9)
    r.simulate(6 * 60.0, 3 * DAY, 20)
    assert total_amount(r, S) + total_amount(r, M) + dose_amount(r, S) == (
        pytest.approx(10.0 / r[ids.mr(S)], rel=1e-6)
    )


def _two_oral(
    sid: str,
    *,
    ka: PerSubstance | None = None,
    fabs: PerSubstance | None = None,
    f_ka_colon: PerSubstance | None = None,
    intestine: str = "segmented",
) -> PBPKDefinition:
    """The drug and its metabolite, both with an oral solution, in the intestine variant."""
    component: SegmentedIntestine | SingleLumen
    if intestine == "segmented":
        component = SegmentedIntestine(ka=ka, fabs=fabs, f_ka_colon=f_ka_colon)
    else:
        component = SingleLumen(ka=ka, fabs=fabs)
    return _definition(
        sid,
        routes=[Route.oral_solution(S), Route.oral_solution(M)],
        variants=Variants(organs={Organ.SMALL_INTESTINE: component}),
    )


def test_two_oral_substances_absorb_with_their_own_rates(tmp_path: Path) -> None:
    """A mapping gives each oral substance its ka; fabs only for the substances named."""
    d = _two_oral(
        "two_oral",
        ka={S: 2.0, M: 0.5},
        fabs={S: 0.6},
        f_ka_colon={M: 0.25},
    )
    result = build(d, tmp_path)
    r = load(result)
    assert r[ids.absorption(S)] == pytest.approx(2.0)
    assert r[ids.absorption(M)] == pytest.approx(0.5)
    assert r[ids.fraction_absorbed(S)] == pytest.approx(0.6)
    assert r[ids.colon_absorption_factor(M)] == pytest.approx(0.25)
    found = _sbml_ids(result.flat_path)
    assert ids.fraction_absorbed(M) not in found
    assert ids.colon_absorption_factor(S) not in found
    feces = {i for i in found if "J_feces_" in i}
    assert feces
    assert not {i for i in feces if i.endswith(f"_{M}")}
    assert all(i.endswith(f"_{S}") for i in feces)


def test_a_missing_ka_is_the_default_of_the_data(tmp_path: Path) -> None:
    """A substance missing from the `ka` mapping keeps the default of the data."""
    ref = load(build(_two_oral("ka_default"), tmp_path / "a"))
    r = load(build(_two_oral("ka_partial", ka={S: 2.0}), tmp_path / "b"))
    assert r[ids.absorption(S)] == pytest.approx(2.0)
    assert r[ids.absorption(M)] == pytest.approx(ref[ids.absorption(M)])


def test_the_transit_time_of_the_stomach_is_the_one_of_the_data(
    tmp_path: Path,
) -> None:
    """Without `t_stomach` the stomach keeps the transit time of the species."""
    r = load(build(_two_oral("t_st_default"), tmp_path))
    assert r[_gu(ids.transit_time("st"))] == pytest.approx(22.79)
    assert r[_gu(ids.T_STOMACH_FED)] == pytest.approx(63.48)


def test_a_model_sets_the_transit_time_of_the_stomach(tmp_path: Path) -> None:
    """`t_stomach` and `t_stomach_fed` replace the transit times of the data.

    The gastric emptying sets the time of the peak of an orally dosed drug
    which dissolves fast, and a model whose data bound it fits it.
    """
    d = _definition(
        "t_st_fitted",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    t_stomach=Value(9.0, U.min, notes="the fitted transit"),
                    t_stomach_fed=Value(44.0, U.min, notes="the fitted fed transit"),
                )
            }
        ),
    )
    r = load(build(d, tmp_path))
    assert r[_gu(ids.transit_time("st"))] == pytest.approx(9.0)
    assert r[_gu(ids.T_STOMACH_FED)] == pytest.approx(44.0)


def test_a_transit_time_of_the_stomach_is_a_number_or_a_value(
    tmp_path: Path,
) -> None:
    """A formula is no transit time of the stomach: the parameter takes a number."""
    d = _definition(
        "t_st_formula",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    t_stomach=Formula("BW / 3", U.min)
                )
            }
        ),
    )
    with pytest.raises(TypeError, match="no formula"):
        build(d, tmp_path)


def test_a_ka_for_a_substance_without_oral_route_is_allowed(tmp_path: Path) -> None:
    """The reabsorption after biliary excretion: a `ka` of a substance without oral route."""
    d = _definition(
        "reabsorb",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={Organ.SMALL_INTESTINE: SegmentedIntestine(ka={M: 0.3})}
        ),
    )
    r = load(build(d, tmp_path))
    assert r[ids.absorption(M)] == pytest.approx(0.3)


def test_the_single_lumen_takes_a_mapping(tmp_path: Path) -> None:
    """The single lumen: `ka` per substance, `fabs` 1 for a substance missing."""
    d = _two_oral(
        "lumen_two", ka={S: 2.0, M: 0.5}, fabs={S: 0.6}, intestine="single_lumen"
    )
    r = load(build(d, tmp_path))
    assert r[ids.absorption(S)] == pytest.approx(2.0)
    assert r[ids.absorption(M)] == pytest.approx(0.5)
    assert r[ids.fraction_absorbed(S)] == pytest.approx(0.6)
    assert r[ids.fraction_absorbed(M)] == pytest.approx(1.0)


@pytest.mark.parametrize("intestine", ["segmented", "single_lumen"])
def test_a_per_substance_value_names_a_substance(
    tmp_path: Path, intestine: str
) -> None:
    """A key which is no substance, or a `fabs` of a substance without oral route, raises."""
    with pytest.raises(ValueError, match="zz"):
        build(_two_oral("bad_ka", ka={"zz": 1.0}, intestine=intestine), tmp_path)
    d = _definition(
        "bad_fabs",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={Organ.SMALL_INTESTINE: SegmentedIntestine(fabs={M: 0.5})}
        ),
    )
    with pytest.raises(ValueError, match=M):
        build(d, tmp_path)
    d = _definition(
        "bad_colon",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={Organ.SMALL_INTESTINE: SegmentedIntestine(f_ka_colon={M: 0.5})}
        ),
    )
    with pytest.raises(ValueError, match=M):
        build(d, tmp_path)


def test_a_scalar_form_equals_a_mapping_of_every_oral_substance(
    tmp_path: Path,
) -> None:
    """The scalar form is the mapping which gives every oral substance the value."""
    oral_ids = (S, M)
    scalar = _two_oral("same", ka=1.5, fabs=0.7, f_ka_colon=0.4)
    mapped = _two_oral(
        "same",
        ka=dict.fromkeys(oral_ids, 1.5),
        fabs=dict.fromkeys(oral_ids, 0.7),
        f_ka_colon=dict.fromkeys(oral_ids, 0.4),
    )
    a = build(scalar, tmp_path / "a").flat_path.read_text(encoding="utf-8")
    b = build(mapped, tmp_path / "b").flat_path.read_text(encoding="utf-8")
    assert a == b


# The flat model of `_scalar_reference()` built at pbpk-library 4f01f9d (before
# the per-substance form): the ids of the parameters, the reactions of the
# intestine and the values of the parameters of the oral absorption. Pinned as
# ids and values, not as a hash of the file, which every unrelated change of
# the library would move.
_SCALAR_REFERENCE_VALUES = {
    "ka_drg": 1.5,
    "ka_drg_m": 0.0,
    "fabs_drg": 0.7,
    "f_ka_colon_drg": 0.4,
}


def test_a_scalar_form_is_unchanged_against_the_library_at_4f01f9d(
    tmp_path: Path,
) -> None:
    """The scalar form creates the parameters and values it created at 4f01f9d.

    `ka` for the oral drug only (0 for the metabolite), `fabs` and
    `f_ka_colon` only for the oral drug, the feces reactions only for it.
    """
    d = _definition(
        "scalar_ref",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka=1.5, fabs=0.7, f_ka_colon=0.4
                )
            }
        ),
    )
    result = build(d, tmp_path)
    r = load(result)
    for pid, expected in _SCALAR_REFERENCE_VALUES.items():
        assert r[pid] == pytest.approx(expected)
    found = _sbml_ids(result.flat_path)
    assert {i for i in found if i.startswith(("fabs_", "f_ka_colon_"))} == {
        "fabs_drg",
        "f_ka_colon_drg",
    }
    feces = {i for i in found if "J_feces_" in i}
    assert feces
    assert all(i.endswith("_drg") for i in feces)


def test_a_mapping_reads_back_as_a_mapping() -> None:
    """`.ka` is the mapping given, readable as a mapping."""
    intestine = SegmentedIntestine(ka={S: 2.0}, fabs={M: 0.5})
    assert isinstance(intestine.ka, Mapping)
    assert isinstance(intestine.fabs, Mapping)
    assert intestine.ka == {S: 2.0}
    assert intestine.ka[S] == 2.0
    assert dict(intestine.fabs.items()) == {M: 0.5}
    assert dataclasses.replace(intestine, ka=intestine.ka) == intestine
    reordered = SegmentedIntestine(ka={S: 2.0, M: 1.0})
    assert reordered.ka == SegmentedIntestine(ka={M: 1.0, S: 2.0}).ka
    assert hash(reordered.ka) == hash(SegmentedIntestine(ka={M: 1.0, S: 2.0}).ka)


def test_the_single_lumen_fabs_may_name_a_substance_without_oral_route(
    tmp_path: Path,
) -> None:
    """Any substance has `fabs_<s>` in the single lumen, so a key need not be oral."""
    d = _definition(
        "lumen_nonoral",
        routes=[Route.oral_solution(S)],
        variants=Variants(organs={Organ.SMALL_INTESTINE: SingleLumen(fabs={M: 0.4})}),
    )
    r = load(build(d, tmp_path))
    assert r[ids.fraction_absorbed(M)] == pytest.approx(0.4)
    assert r[ids.fraction_absorbed(S)] == pytest.approx(1.0)


def test_the_per_substance_intestine_is_hashable() -> None:
    """A mapping is stored so that the dataclass keeps its hash."""
    assert hash(SegmentedIntestine(ka={S: 1.0})) == hash(
        SegmentedIntestine(ka={S: 1.0})
    )


def test_a_transporter_carries_the_absorption(tmp_path: Path) -> None:
    """`ka_protein` puts the activity factor of the transporter on the absorption.

    An absorption which a transporter carries runs with `f_<protein>` of the
    intestine, so an inhibition or an induction of the transporter changes it
    as it changes every other process of the protein.
    """
    d = _definition(
        "ka_transported",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka_protein={S: "SLCO2B1"},
                )
            }
        ),
    )
    result = build(d, tmp_path)
    r = load(result)
    activity = _gu(ids.activity("SLCO2B1"))
    assert r[activity] == pytest.approx(1.0)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    model = doc.getModel()
    for seg in SMALL:
        reaction = model.getReaction(_gu(ids.absorption_reaction(S, seg)))
        assert reaction is not None
        assert reaction.getCompartment() == _gu(f"Vapical_{seg}")
        formula = libsbml.formulaToL3String(reaction.getKineticLaw().getMath())
        assert activity in formula


def test_an_absorption_without_a_transporter_has_no_activity_factor(
    tmp_path: Path,
) -> None:
    """A passive absorption carries no protein, so no activity factor is written."""
    d = _definition("ka_passive", routes=[Route.oral_solution(S)])
    result = build(d, tmp_path)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    model = doc.getModel()
    reaction = model.getReaction(_gu(ids.absorption_reaction(S, "du")))
    assert reaction is not None
    formula = libsbml.formulaToL3String(reaction.getKineticLaw().getMath())
    assert "f_" not in formula.replace(ids.area_factor("du"), "")
    assert not reaction.isSetCompartment()
    assert model.getCompartment(_gu("Vapical_du")) is None


def test_the_transporter_of_the_absorption_is_a_known_protein(tmp_path: Path) -> None:
    """An unknown protein of `ka_protein` is refused when the model is built."""
    d = _definition(
        "ka_unknown",
        routes=[Route.oral_solution(S)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka_protein={S: "NOTAPROTEIN"},
                )
            }
        ),
    )
    with pytest.raises(ValueError, match="unknown protein"):
        build(d, tmp_path)


def test_the_stomach_absorbs_what_a_model_gives_it(tmp_path: Path) -> None:
    """`SegmentedIntestine.ka_stomach` gives the stomach an absorption.

    The stomach of the library absorbs nothing; a substance of
    `ka_stomach` is absorbed from it at its own rate `ka_st_<s>`, which
    the area factor of the stomach does not scale - the gastric absorption
    of a peptide given with a permeation enhancer.
    """
    d = definition(
        routes=[Route.iv("drg"), Route.oral("drg")],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka_stomach=Value(2.0, U.per_hr)
                )
            }
        ),
    )
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert model.getParameter(ids.gastric_absorption("drg")).getValue() == 2.0
    reactions = {r.getId() for r in model.getListOfReactions()}
    absorbed = [r for r in reactions if "st" in r and "drg" in r]
    assert absorbed, "the stomach absorbs nothing"


def test_the_stomach_of_a_model_without_the_option_absorbs_nothing(
    tmp_path: Path,
) -> None:
    """Without `ka_stomach` the model has neither the parameter nor the reaction."""
    d = definition(routes=[Route.iv("drg"), Route.oral("drg")])
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert model.getParameter(ids.gastric_absorption("drg")) is None


def test_a_gastric_absorption_which_follows_the_lumen(tmp_path: Path) -> None:
    """A `Formula` for `ka_stomach` is an assignment rule of the intestine.

    A number is a parameter of the top model; a formula may read the lumen
    of the stomach, so it is a rule of the intestine itself - the
    enhancement of the absorption of a peptide by a permeation enhancer
    which is in the stomach with it.
    """
    d = definition(
        routes=[Route.iv("drg"), Route.oral("drg"), Route.oral("drg_m")],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka_stomach={
                        "drg": Formula(
                            "2 per_hr * Clumen_st_drg_m / (Clumen_st_drg_m + 0.1 mM)",
                            U.per_hr,
                        )
                    }
                )
            }
        ),
    )
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    pid = f"GU__{ids.gastric_absorption('drg')}"
    assert model.getParameter(pid) is not None, "the rate is no element of the gut"
    assert not model.getParameter(pid).getConstant()
    assert pid in {r.getVariable() for r in model.getListOfRules()}
    # the rate is 0 while the stomach holds no enhancer
    r = CoreRunner(result.flat_path)
    assert float(r[pid]) == pytest.approx(0.0)


def test_food_lowers_the_fraction_absorbed(tmp_path: Path) -> None:
    """`SegmentedIntestine.fabs_fed` makes the fraction absorbed follow the meal.

    Food which lowers the exposure of a drug beyond the delay of the
    gastric emptying lowers how much of it reaches the enterocyte: the
    fraction absorbed becomes `fabs_fasted*(1 + FED*(f_fabs_fed - 1))`.
    """
    d = definition(
        routes=[Route.iv("drg"), Route.oral("drg")],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    fabs=Value(0.5, U.dimensionless),
                    fabs_fed=Value(0.6, U.dimensionless),
                )
            }
        ),
    )
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert model.getParameter(ids.fraction_absorbed_fasted("drg")).getValue() == 0.5
    assert model.getParameter(ids.fraction_absorbed_fed_factor("drg")).getValue() == 0.6
    fabs = model.getParameter(ids.fraction_absorbed("drg"))
    assert not fabs.getConstant()
    assert model.getAssignmentRuleByVariable(ids.fraction_absorbed("drg")) is not None


def test_the_fraction_absorbed_without_a_fed_factor_is_a_constant(
    tmp_path: Path,
) -> None:
    """Without `fabs_fed` the fraction absorbed stays one constant parameter."""
    d = definition(
        routes=[Route.iv("drg"), Route.oral("drg")],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    fabs=Value(0.5, U.dimensionless)
                )
            }
        ),
    )
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert model.getParameter(ids.fraction_absorbed("drg")).getConstant()
    assert model.getParameter(ids.fraction_absorbed_fasted("drg")) is None


def test_the_fraction_absorbed_of_a_substance_which_only_the_bile_brings(
    tmp_path: Path,
) -> None:
    """`fabs` takes what `ka` takes: a substance reabsorbed after biliary excretion.

    A metabolite which reaches the lumen only through the bile has no
    oral route; `ka` already names such a substance, and the fraction
    absorbed belongs with it - the rest of its flux goes into the feces
    (simvastatin, whose metabolites circulate enterohepatically).
    """
    d = definition(
        routes=[Route.iv("drg"), Route.oral("drg"), Route.iv("drg_m")],
        chemistry=[
            Transport(
                sid="BILE_M",
                organ=Organ.LIVER,
                substance="drg_m",
                direction=Direction.EFFLUX,
                membrane=Membrane.APICAL,
                kinetics=FirstOrder(k=0.1),
            )
        ],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka={"drg": Value(1.0, U.per_hr), "drg_m": Value(0.5, U.per_hr)},
                    fabs={"drg_m": Value(0.4, U.dimensionless)},
                )
            }
        ),
    )
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert model.getParameter(ids.absorption("drg_m")).getValue() == 0.5
    assert model.getParameter(ids.fraction_absorbed("drg_m")).getValue() == 0.4
    reactions = {r.getId() for r in model.getListOfReactions()}
    assert any("drg_m" in r and "fece" in r.lower() for r in reactions), sorted(
        r for r in reactions if "drg_m" in r and r.startswith("GU__")
    )
    assert any("drg_m" in r and "abs" in r.lower() for r in reactions), (
        "the bile brings it back but the lumen does not absorb it"
    )


def _single(
    sid: str, route: Route, intestine: SingleLumen, tmp_path: Path
) -> CoreRunner:
    """The drug with one oral route on a single lumen."""
    d = _definition(
        sid,
        routes=[route],
        variants=Variants(organs={Organ.SMALL_INTESTINE: intestine}),
    )
    return _build(tmp_path, d)


@pytest.mark.parametrize(
    ("route", "ka"),
    [
        (Route.oral(S, FirstOrderDissolution(k=0.4)), 20.0),
        (Route.oral(S, FirstOrderDissolution(k=2.0, release=0.5)), 1.0),
        (Route.oral(S, WeibullDissolution(t50=60.0, shape=1.5, lag=10.0)), 5.0),
        (Route.oral_solution(S), 1.0),
    ],
    ids=["slow_dissolution", "release", "weibull", "solution"],
)
def test_the_transit_of_the_single_lumen_takes_a_part_of_the_dose(
    route: Route, ka: float, tmp_path: Path
) -> None:
    """The feces get what the transit takes before dissolution and absorption.

    The undissolved tablet moves with the transit of the one lumen as the
    dissolved drug does: `single_lumen_fractions` states the absorbed
    fraction, `kdis/(kdis + 1/T) * ka/(ka + 1/T)` of a first order
    dissolution, which the build warns of. A slow dissolution loses 45 % of
    the dose even when the absorption is fast.
    """
    from pkpdsim.pbpk.variants.intestine import (
        SingleLumenLossWarning,
        single_lumen_fractions,
    )

    intestine = SingleLumen(ka={S: Value(ka, U.per_hr)})
    expected = single_lumen_fractions([route], intestine.ka, "intestine_human")[
        (route.kind, S)
    ]
    if route.formulation == FirstOrderDissolution(k=0.4):
        t = 192.0
        assert expected == pytest.approx(
            (0.4 / 60) / (0.4 / 60 + 1 / t) * (ka / 60) / (ka / 60 + 1 / t), rel=1e-12
        )
        assert expected == pytest.approx(0.5528, abs=1e-4)
    with pytest.warns(SingleLumenLossWarning, match=f"{S}: the single lumen absorbs"):
        r = _single("loss", route, intestine, tmp_path)
    dose = ids.po_dose(S) if route.kind == "oral" else ids.sol_dose(S)
    r[dose] = 10.0
    r.simulate(0, 6 * DAY, 50)
    given = 10.0 / r[ids.mr(S)]
    assert r[ids.feces(S)] / given == pytest.approx(1.0 - expected, rel=2e-4)
    assert total_amount(r, S) + total_amount(r, M) + dose_amount(r, S) == (
        pytest.approx(given, rel=1e-6)
    )


def test_the_single_lumen_does_not_warn_of_an_accepted_or_small_loss(
    tmp_path: Path, recwarn: pytest.WarningsRecorder
) -> None:
    """`transit_loss` accepts the loss with a reason; a fast dose is not warned of."""
    from pkpdsim.pbpk.variants.intestine import SingleLumenLossWarning

    slow = Route.oral(S, FirstOrderDissolution(k=0.4))
    accepted = SingleLumen(transit_loss={S: "the tablet is not absorbed completely"})
    _single("accepted", slow, accepted, tmp_path / "accepted")
    fast = Route.oral(S, FirstOrderDissolution(k=60.0))
    _single("fast", fast, SingleLumen(ka={S: Value(60.0, U.per_hr)}), tmp_path / "fast")
    assert not [w for w in recwarn if issubclass(w.category, SingleLumenLossWarning)]
    with pytest.raises(ValueError, match=r"transit_loss of .* has no reason"):
        SingleLumen(transit_loss={S: " "})
    unknown = SingleLumen(transit_loss={"other": "reason"})
    with pytest.raises(ValueError, match="transit_loss: 'other' is no substance"):
        _single("unknown", slow, unknown, tmp_path / "unknown")


# --- custom reactions of the intestine ----------------------------------------

_LUMINAL = {
    "segmented": (SegmentedIntestine(), ids.lumen(S, "du"), ids.lumen_volume("du")),
    "single": (
        SingleLumen(transit_loss={S: "a test of the chemistry, not of the absorption"}),
        ids.lumen(S),
        ids.lumen_volume(),
    ),
}
"""The intestine with a lumen, a lumen species of the drug and its volume, by variant."""


def _luminal(variant: str, equation: str, tmp_path: Path) -> CoreRunner:
    """The drug with a custom reaction of the intestine, first order in the luminal amount."""
    intestine, lumen, volume = _LUMINAL[variant]
    reaction = CustomReaction(
        "SEC",
        Organ.SMALL_INTESTINE,
        Part.PLASMA,
        equation.format(lumen=lumen),
        f"SEC_k * {lumen} * {volume}",
        parameters=[
            ModelParameter(
                "SEC_k", Value(0.01, U.per_min), U.per_min, domain=NONNEGATIVE
            )
        ],
        name="secretion",
    )
    d = _definition(
        f"luminal_{variant}",
        chemistry=[reaction],
        routes=[Route.oral_solution(S)],
        variants=Variants(organs={Organ.SMALL_INTESTINE: intestine}),
    )
    return _build(tmp_path, d)


@pytest.mark.parametrize("variant", list(_LUMINAL))
def test_a_custom_reaction_of_the_intestine_reads_the_lumen(
    variant: str, tmp_path: Path
) -> None:
    """A secretion into the plasma of the wall is driven by the luminal content.

    The custom reaction of the small intestine is one of the wall, which
    reads the lumen species and its volume as elements of the intestine (the
    luminal glucose which drives the secretion of an incretin): its rate is
    the rate law over the lumen at every time, the secreted substance
    reaches the arm vein, and the drug which it reads only is conserved.
    """
    _, lumen, volume = _LUMINAL[variant]
    r = _luminal(variant, "-> Cpl_drg_m [{lumen}]", tmp_path)
    r[ids.sol_dose(S)] = 100.0
    start = total_amount(r, S) + dose_amount(r, S)
    s = r.simulate(
        times=np.linspace(0.0, 600.0, 121),
        selections=[
            "time",
            _gu("SEC"),
            f"[{_gu(lumen)}]",
            _gu(volume),
            ids.arm(M),
        ],
    )
    assert s[:, 1].max() > 0
    np.testing.assert_allclose(s[:, 1], 0.01 * s[:, 2] * s[:, 3], rtol=1e-9, atol=1e-15)
    assert s[-1, 4] > 0
    assert total_amount(r, M) > 0
    assert total_amount(r, S) + dose_amount(r, S) == pytest.approx(start, rel=1e-7)


@pytest.mark.parametrize("variant", list(_LUMINAL))
def test_a_custom_reaction_of_the_intestine_conserves_the_mass(
    variant: str, tmp_path: Path
) -> None:
    """A custom reaction which takes its substrate from the lumen keeps the mass balance."""
    r = _luminal(variant, "{lumen} -> Cpl_drg_m", tmp_path)
    r[ids.sol_dose(S)] = 100.0
    start = sum(total_amount(r, s) + dose_amount(r, s) for s in (S, M))
    r.simulate(times=np.linspace(0.0, 600.0, 61), selections=["time"])
    assert total_amount(r, M) > 0
    total = sum(total_amount(r, s) + dose_amount(r, s) for s in (S, M))
    assert total == pytest.approx(start, rel=1e-7)


def test_a_custom_reaction_of_the_large_intestine_is_refused() -> None:
    """The intestine with a lumen has the chemistry of the small intestine only."""
    reaction = CustomReaction(
        "SEC",
        Organ.LARGE_INTESTINE,
        Part.PLASMA,
        "-> Cpl_drg_m",
        "0.001 mmole_per_min",
    )
    with pytest.raises(ValueError, match="Process 'SEC' is of the large intestine"):
        compose(_definition("luminal_large", chemistry=[reaction]))
