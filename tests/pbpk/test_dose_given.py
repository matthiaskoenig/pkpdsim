"""Tests of the given dose of a substance and of its recovery.

`Adose_<s>` is a readout of the body (`PBPKDefinition.readouts`): the dose
given until the time by every route of the substance, what is left in its
dose states and what they have applied, what its infusions and devices gave.
`Frec_urine_<s>`, `Frec_feces_<s>` and `Frec_breath_<s>` are the amounts in
the sinks over it. A model without them has none of their elements.
"""

import dataclasses
from pathlib import Path

import libsbml
import numpy as np
import pytest
from core_runner import CoreRunner
from sbmlutils.factory import AssignmentRule, Model, Parameter, Port, PortType

from pkpdsim.pbpk import (
    MODEL_UNITS,
    Excretion,
    Exhalation,
    Observer,
    Organ,
    PBPKDefinition,
    PDComponent,
    Route,
    SingleLumen,
    U,
    Variants,
    build,
    compose,
    ids,
)
from pkpdsim.pbpk.equilibration import accumulating_states

from .conftest import definition, dose_amount, load, simple_drug, total_amount

S, M = "drg", "drg_m"
DOSE = ids.dose_given(S)
MR = 300.0
TIMES = np.linspace(0.0, 1440.0, 49)


def _exhaled() -> PBPKDefinition:
    """The drug, excreted in the urine and exhaled, without metabolism."""
    drug = dataclasses.replace(
        simple_drug(),
        excretion=Excretion(urine=True, exhalation=Exhalation(clearance=0.4)),
    )
    return definition(substances=[drug], chemistry=[])


def _definition(sid: str, routes: list[Route], **overrides: object) -> PBPKDefinition:
    """The exhaled drug with routes and the readouts of its dose."""
    fields: dict[str, object] = {
        "sid": sid,
        "routes": routes,
        "readouts": (DOSE,),
    }
    fields.update(overrides)
    return dataclasses.replace(_exhaled(), **fields)


def _balance(r: CoreRunner) -> float:
    """The drug in the body, its sinks and its dose states (mmole)."""
    return total_amount(r, S) + dose_amount(r, S)


def test_the_ids_of_the_readouts() -> None:
    """`Adose_<s>`, `Aapplied_<s>` and `Frec_<sink>_<s>`."""
    assert DOSE == "Adose_drg"
    assert ids.dose_applied(S) == "Aapplied_drg"
    assert ids.recovered_fraction("urine", S) == "Frec_urine_drg"
    assert ids.recovered_fraction("breath", S) == "Frec_breath_drg"


def test_the_dose_of_an_injection_an_infusion_and_a_second_dose(
    tmp_path: Path,
) -> None:
    """The given dose is the dose from the start, grows with an infusion and adds a later dose.

    The dose state `IVDOSE_<s>` falls as the drug enters the plasma; the
    given dose stays, and equals the drug in the body, its sinks and its
    dose states at every time (the drug has no metabolism).
    """
    r = load(build(_definition("dose_iv", [Route.iv(S)]), tmp_path))
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    assert r[DOSE] == 0.0
    r[ids.iv_dose(S)] = 30.0
    s = r.simulate(times=np.linspace(0.0, 60.0, 13), selections=["time", DOSE])
    np.testing.assert_allclose(s[:, 1], 30.0 / MR, rtol=1e-9)
    assert r[ids.iv_dose(S)] < 1e-6
    # an infusion of 0.5 mg/min over an hour
    r[ids.infusion_rate(S)] = 0.5
    s = r.simulate(60.0, 120.0, 13, selections=["time", DOSE])
    np.testing.assert_allclose(s[:, 1], (30.0 + 0.5 * (s[:, 0] - 60.0)) / MR, rtol=1e-8)
    r[ids.infusion_rate(S)] = 0.0
    # a second injection
    r[ids.iv_dose(S)] = r[ids.iv_dose(S)] + 15.0
    s = r.simulate(120.0, 1440.0, 23, selections=["time", DOSE])
    np.testing.assert_allclose(s[:, 1], 75.0 / MR, rtol=1e-8)
    assert _balance(r) == pytest.approx(75.0 / MR, rel=1e-7)


_ROUTES = {
    "tablet": ([Route.oral(S)], {ids.po_dose(S): 20.0}),
    "solution": ([Route.oral_solution(S)], {ids.sol_dose(S): 20.0}),
    "inhaled": (
        [Route.inhaled(S), Route.oral(S)],
        {ids.depot_dose("inhaled", S): 20.0},
    ),
    "sublingual": (
        [Route.sublingual(S), Route.oral(S)],
        {ids.depot_dose("sublingual", S): 20.0},
    ),
    "depots": (
        [Route.im(S), Route.sc(S), Route.rectal(S)],
        {
            ids.depot_dose("im", S): 5.0,
            ids.depot_dose("sc", S): 7.0,
            ids.depot_dose("rectal", S): 8.0,
        },
    ),
    "all": (
        [Route.iv(S), Route.oral(S), Route.oral_solution(S), Route.im(S)],
        {
            ids.iv_dose(S): 2.0,
            ids.po_dose(S): 4.0,
            ids.sol_dose(S): 6.0,
            ids.depot_dose("im", S): 8.0,
        },
    ),
}
"""The routes of a case and its doses (mg), 20 mg in all."""


@pytest.mark.parametrize("case", list(_ROUTES))
def test_the_dose_of_every_route_is_given_once(case: str, tmp_path: Path) -> None:
    """The given dose is the sum of the doses at every time, whatever was applied.

    A dose which a route passes on (the swallowed part of an inhaled or a
    sublingual dose, into the oral dose state) is counted once. The given
    dose equals the drug in the body, its sinks and its dose states.
    """
    routes, doses = _ROUTES[case]
    r = load(build(_definition(f"dose_{case}", routes), tmp_path))
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    for state, mg in doses.items():
        r[state] = mg
    s = r.simulate(times=TIMES, selections=["time", DOSE, *doses])
    np.testing.assert_allclose(s[:, 1], 20.0 / MR, rtol=1e-7)
    # the dose states are applied
    assert s[-1, 2:].sum() < 0.05 * 20.0
    assert _balance(r) == pytest.approx(20.0 / MR, rel=1e-6)


def test_the_dose_of_a_device_and_of_an_infusion_into_the_lumen(
    tmp_path: Path,
) -> None:
    """A patch gives what it released, a tube into the jejunum what it infused."""
    routes = [Route.transdermal(S), Route.lumen(S, "jej1")]
    r = load(build(_definition("dose_device", routes), tmp_path))
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    release, tube = ids.device_release("transdermal", S), ids.lumen_rate(S, "jej1")
    r[release] = 14.4  # mg/day, 0.01 mg/min
    r[tube] = 0.02
    s = r.simulate(times=TIMES, selections=["time", DOSE])
    np.testing.assert_allclose(s[:, 1], 0.03 * s[:, 0] / MR, rtol=1e-7, atol=1e-12)
    # what the skin does not absorb of the release is a sink of the patch
    lost = r[ids.depot_loss("transdermal", S)]
    assert lost > 0
    assert _balance(r) + lost == pytest.approx(0.03 * 1440.0 / MR, rel=1e-6)


@pytest.mark.parametrize("single", [False, True], ids=["segmented", "single"])
def test_the_recovery_of_the_dose(single: bool, tmp_path: Path) -> None:
    """The fractions in urine, feces and breath are the sinks over the dose and sum to 1.

    Without metabolism the whole dose ends in the three sinks. Before a
    dose the fractions are 0.
    """
    sinks = ("urine", "feces", "breath")
    fractions = [ids.recovered_fraction(sink, S) for sink in sinks]
    intestine = (
        SingleLumen(transit_loss={S: "a test of the recovery"})
        if single
        else "segmented"
    )
    d = _definition(
        f"dose_recovery_{single}",
        [Route.iv(S), Route.oral_solution(S)],
        readouts=(DOSE, *fractions),
        variants=Variants(organs={Organ.SMALL_INTESTINE: intestine}),
    )
    r = load(build(d, tmp_path))
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    assert [r[f] for f in fractions] == [0.0, 0.0, 0.0]
    r[ids.iv_dose(S)] = 10.0
    r[ids.sol_dose(S)] = 20.0
    amounts = [ids.urine(S), ids.feces(S), ids.breath(S)]
    s = r.simulate(
        times=np.linspace(0.0, 14400.0, 101),
        selections=["time", DOSE, *fractions, *amounts],
    )
    np.testing.assert_allclose(s[:, 1], 30.0 / MR, rtol=1e-7)
    np.testing.assert_allclose(s[:, 2:5], s[:, 5:8] / s[:, 1:2], rtol=1e-9, atol=1e-15)
    assert all(s[-1, 2:5] > 0)
    assert s[-1, 2:5].sum() == pytest.approx(1.0, abs=1e-4)


def test_an_observer_and_a_pd_component_read_the_dose(tmp_path: Path) -> None:
    """The recovery of a metabolite relative to the dose of its parent is an observer.

    The cumulative recovery of the dose in the breath of a breath test,
    `cPDR = Abreath_<m> / Adose_<s>`; a PD component reads the dose through
    an input.
    """
    metabolite = dataclasses.replace(
        definition().substances[1],
        excretion=Excretion(urine=True, exhalation=Exhalation(clearance=0.4)),
    )
    model = Model(
        "org",
        units=U,
        model_units=MODEL_UNITS,
        objects=[
            Parameter(
                "dose",
                0.0,
                U.mmole,
                constant=False,
                port=Port("dose_port", portType=PortType.INPUT_PORT),
            ),
            Parameter("E", None, U.mmole, constant=False),
            AssignmentRule("E", "2 dimensionless * dose", U.mmole),
        ],
    )
    reader = PDComponent(model=model, inputs={"dose": DOSE}, outputs={})
    d = definition(
        sid="dose_cpdr",
        substances=[simple_drug(), metabolite],
        routes=[Route.iv(S)],
        readouts=(DOSE,),
        observers=[
            Observer(
                "cPDR",
                f"piecewise({ids.breath(M)} / {DOSE}, {DOSE} > 0 mmole, "
                "0 dimensionless)",
                U.dimensionless,
                "cumulative recovery of the dose in the breath",
            )
        ],
        pd=[reader],
    )
    r = load(build(d, tmp_path))
    r[ids.iv_dose(S)] = 10.0
    s = r.simulate(
        times=TIMES, selections=["time", "cPDR", ids.breath(M), DOSE, "org__E"]
    )
    assert 0 < s[-1, 1] < 1
    np.testing.assert_allclose(s[:, 1], s[:, 2] / s[:, 3], rtol=1e-9, atol=1e-15)
    np.testing.assert_allclose(s[:, 4], 2 * s[:, 3], rtol=1e-12)


def test_the_dose_with_the_standard_intestine(tmp_path: Path) -> None:
    """The given dose needs no intestine with a lumen, the readouts of the intestine do."""
    variants = Variants(organs={Organ.SMALL_INTESTINE: "standard"})
    d = _definition("dose_standard", [Route.iv(S)], variants=variants)
    r = load(build(d, tmp_path))
    r[ids.iv_dose(S)] = 10.0
    assert r[DOSE] == pytest.approx(10.0 / MR)
    d = dataclasses.replace(d, readouts=(DOSE, ids.lumen_amount(S)))
    with pytest.raises(ValueError, match=r"the readouts \['Alumen_drg'\] need"):
        compose(d)


def test_the_applied_dose_is_set_back_by_the_equilibration(tmp_path: Path) -> None:
    """`Aapplied_<s>` and `Aapp_<s>` only accumulate, as the sinks."""
    routes = [Route.iv(S), Route.oral(S)]
    result = build(_definition("dose_states", routes), tmp_path)
    states = accumulating_states(result.flat_path.read_text(encoding="utf-8"))
    assert {ids.dose_applied(S), ids.oral_dose_applied(S)} <= set(states)


def test_a_model_without_the_readouts_has_none_of_their_elements(
    tmp_path: Path,
) -> None:
    """No `Adose`, `Aapplied`, `Aapp` or `Frec` without the readout."""
    d = _definition("dose_none", [Route.iv(S), Route.oral(S)], readouts=())
    doc = libsbml.readSBMLFromFile(str(build(d, tmp_path).flat_path))
    found = {p.getId() for p in doc.getModel().getListOfParameters()}
    assert not {
        sid
        for sid in found
        if sid.startswith(("Adose_", "Aapplied_", "Aapp_", "Frec_"))
    }
    assert not any("Aapp_" in sid for sid in found)


@pytest.mark.parametrize(
    ("overrides", "match"),
    [
        (
            {"readouts": (ids.dose_given("nope"),)},
            "readout 'Adose_nope' is no readout of the library",
        ),
        (
            {"readouts": (DOSE, DOSE)},
            r"duplicate readouts: \['Adose_drg'\]",
        ),
        (
            {
                "readouts": (),
                "observers": [Observer("x", DOSE, U.mmole, "x")],
            },
            r"observer 'x' reads the readouts \['Adose_drg'\], which the "
            "definition does not request",
        ),
    ],
    ids=["unknown substance", "twice", "not requested"],
)
def test_wrong_readouts_of_the_dose_are_refused(
    overrides: dict[str, object], match: str
) -> None:
    """The validation names the readout."""
    with pytest.raises(ValueError, match=match):
        _definition("dose_wrong", [Route.iv(S)], **overrides).validate()


def test_the_dose_of_a_substance_without_a_route_is_refused() -> None:
    """A metabolite is given no dose: its recovery is an observer over the dose of the parent."""
    d = definition(sid="dose_metabolite", readouts=(ids.dose_given(M),))
    with pytest.raises(ValueError, match="the substance 'drg_m' has no route"):
        compose(d)


def test_the_recovery_in_the_breath_needs_an_exhalation() -> None:
    """A substance which is not exhaled has no amount in the breath."""
    d = definition(
        sid="dose_breath",
        routes=[Route.iv(S)],
        readouts=(ids.recovered_fraction("breath", S),),
    )
    with pytest.raises(ValueError, match="has no amount 'Abreath_drg'"):
        compose(d)


def test_the_applied_oral_doses_are_built_in_the_order_of_the_readouts(
    tmp_path: Path,
) -> None:
    """The states `Aapp_<s>` of several substances have one order.

    The order of the elements of the SBML must not depend on the hash seed of
    the interpreter: the tracked model of a package is compared with its
    rebuild. Six substances have 720 orders, so a set does not pass by chance.
    """
    sids = [f"drg{k}" for k in "fbeacd"]
    substances = [dataclasses.replace(simple_drug(), sid=s, name=s) for s in sids]
    d = definition(
        sid="dose_order",
        substances=substances,
        chemistry=[],
        routes=[Route.oral(s) for s in sids],
        readouts=tuple(ids.dose_given(s) for s in sids),
    )
    text = build(d, tmp_path).flat_path.read_text(encoding="utf-8")
    applied = [ids.oral_dose_applied(s) for s in sids]
    assert sorted(applied, key=lambda sid: text.index(f' id="{sid}"')) == applied
