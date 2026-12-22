"""The exhalation of a substance with the breath (`Excretion(exhalation=Exhalation(...))`).

The plasma leaving the lung loses an exhaled substance into the breath with
the clearance `CLexh_<s>`, `J_exh_<s> = CLexh_<s> * Cpl_<s>`, into the exhaled
amount `Abreath_<s>`. The clearance is stated (`clearance`, e.g. of a tracer
of CO2 the CO2 production over the total CO2 of the plasma) or derived from
the blood to air partition coefficient of a volatile substance (`partition`,
`Qalv * BP / Kba_<s>` with the alveolar ventilation of the library).
"""

from pathlib import Path
from typing import TYPE_CHECKING, Any

import libsbml
import pytest
from sbmlsim.credibility import BatteryStatus
from sbmlsim.credibility.battery import run_battery

from pkpdsim.credibility.battery import Fate
from pkpdsim.database.tables import entry
from pkpdsim.model import PKPDModel
from pkpdsim.pbpk import (
    Erythrocytes,
    Excretion,
    Exhalation,
    Formula,
    Kp,
    Mode,
    ModelParameter,
    Organ,
    Part,
    PBPKDefinition,
    Pool,
    Route,
    Sex,
    Species,
    Substance,
    U,
    Value,
    build,
    ids,
    reference_individual,
)
from pkpdsim.pbpk.respiration import exhaled, respiration_objects
from pkpdsim.sbml.domains import NONNEGATIVE

from .conftest import (
    assert_reference_sbml,
    chemistry_reference_definition,
    dose_amount,
    endogenous_reference_definition,
    individual,
    nephron_reference_definition,
    reference_definition,
    total_amount,
    turnover_reference_definition,
)

if TYPE_CHECKING:
    from core_runner import CoreRunner

VOL = "vol"
TRC = "trc"
KBA = 8.0  # blood to air
BP = 1.3
CO2_PL = 25.0  # mM
DAY = 24 * 60.0


def _volatile(**fields: Any) -> Substance:  # noqa: ANN401
    """A volatile drug, exhaled by its blood to air partition coefficient."""
    values: dict[str, Any] = {
        "sid": VOL,
        "name": "volatile drug",
        "mr": 120.0,
        "distribution": Kp(2.0, ftissue=5.0),
        "erythrocytes": Erythrocytes(mode="equilibrium", bp=BP),
        "excretion": Excretion(exhalation=Exhalation(partition=KBA)),
    }
    values.update(fields)
    return Substance(**values)


def _tracer(**fields: Any) -> Substance:  # noqa: ANN401
    """A tracer of CO2, exhaled with the CO2 production of the body."""
    values: dict[str, Any] = {
        "sid": TRC,
        "name": "13C-CO2",
        "mr": 45.0,
        "distribution": Kp(0.6, ftissue=5.0),
        "excretion": Excretion(
            exhalation=Exhalation(
                clearance=Formula(f"{ids.P_CO2} / CO2_pl", U.l_per_min)
            )
        ),
    }
    values.update(fields)
    return Substance(**values)


CO2 = ModelParameter(
    "CO2_pl", CO2_PL, U.mM, name="total CO2 of the plasma", domain=NONNEGATIVE
)


def _definition(*substances: Substance, **fields: Any) -> PBPKDefinition:  # noqa: ANN401
    """The exhaled substances, given intravenously."""
    used = substances or (_volatile(), _tracer())
    values: dict[str, Any] = {
        "sid": "exhalation",
        "substances": list(used),
        "parameters": [CO2] if any(s.sid == TRC for s in used) else [],
        "routes": [Route.iv(s.sid) for s in used],
    }
    values.update(fields)
    return PBPKDefinition(**values)


@pytest.fixture(scope="module")
def model(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The volatile drug and the tracer in the male body, built once."""
    return build(_definition(), tmp_path_factory.mktemp("exhalation")).flat_path


def _load(path: Path, **changes: float) -> CoreRunner:
    """Load a model with changes before its initialization, tight tolerances."""
    r = individual(path, **changes)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-12
    return r


def _sbml(path: Path) -> libsbml.Model:
    """The model of a flat SBML file."""
    doc = libsbml.readSBMLFromFile(str(path))
    return doc.getModel().clone()


def test_the_respiration_scales_with_the_body_surface_area(model: Path) -> None:
    """`Qalv` and `P_CO2` are the values per m2 of the table times the body surface area."""
    ventilation = entry("respiration_human", "male", "alveolar_ventilation")
    production = entry("respiration_human", "co2", "production")
    assert (ventilation.unit, production.unit) == ("l/min/m2", "mmole/hr/m2")
    assert isinstance(ventilation.value, float)
    assert isinstance(production.value, float)
    assert production.value == 300.0
    for changes in ({}, {"BW": 55.0, "HEIGHT": 160.0}, {"BW": 120.0}):
        r = _load(model, **changes)
        bsa = r[ids.BSA]
        assert r[ids.QALV_BSA] == ventilation.value
        assert r[ids.P_CO2_BSA] == production.value
        assert r[ids.QALV] == pytest.approx(ventilation.value * bsa, rel=1e-12)
        assert r[ids.P_CO2] == pytest.approx(production.value * bsa / 60, rel=1e-12)
    # the reference man: 5.76 l/min of ICRP 89 and 9.5 mmole/min, an alveolar
    # CO2 of 1.65 mM (32 mmHg at 37 degC)
    r = _load(model)
    assert reference_individual(Sex.MALE).bw == r[ids.BW]
    assert r[ids.QALV] == pytest.approx(5.76, rel=0.01)
    assert r[ids.P_CO2] == pytest.approx(9.5, rel=0.01)


def test_the_female_build_has_the_female_ventilation(tmp_path: Path) -> None:
    """The alveolar ventilation is that of the sex of the build, 3.84 l/min of ICRP 89."""
    path = build(_definition(_volatile(), sex=Sex.FEMALE), tmp_path).flat_path
    r = _load(path)
    ventilation = entry("respiration_human", "female", "alveolar_ventilation")
    assert r[ids.QALV_BSA] == ventilation.value
    # the Du Bois surface of the reference woman is 1 % below the 1.66 m2 of ICRP 89
    assert r[ids.QALV] == pytest.approx(3.84, rel=0.02)


def test_the_clearance_of_a_volatile_substance(model: Path, tmp_path: Path) -> None:
    """`CLexh = Qalv * BP / Kba`, with `1 - HCT` for a substance outside the erythrocytes."""
    r = _load(model)
    assert r[ids.blood_air(VOL)] == KBA
    assert r[ids.exhalation_clearance(VOL)] == pytest.approx(
        r[ids.QALV] * r[ids.bp(VOL)] / KBA, rel=1e-12
    )
    plasma = build(_definition(_volatile(erythrocytes=None)), tmp_path).flat_path
    r = _load(plasma)
    assert r[ids.exhalation_clearance(VOL)] == pytest.approx(
        r[ids.QALV] * (1 - r[ids.HCT]) / KBA, rel=1e-12
    )
    # the clearance follows the individual: a change before the simulation
    large = _load(plasma, BW=110.0)
    assert large[ids.exhalation_clearance(VOL)] > r[ids.exhalation_clearance(VOL)]


def test_the_clearance_of_a_tracer_is_the_formula_of_the_model(model: Path) -> None:
    """A tracer of CO2 is cleared with the CO2 production over the total CO2 of the plasma."""
    r = _load(model)
    clearance = r[ids.exhalation_clearance(TRC)]
    assert clearance == pytest.approx(r[ids.P_CO2] / CO2_PL, rel=1e-12)
    assert 0.3 < clearance < 0.45  # l/min, the reference man at rest
    # the tracer has no partition coefficient
    assert ids.blood_air(TRC) not in r.model.getGlobalParameterIds()


def test_the_exhalation_is_the_clearance_of_the_plasma_of_the_lung(
    model: Path,
) -> None:
    """`J_exh = CLexh * Cpl` of the lung, and `Rbreath` is that flux."""
    r = _load(model)
    for sid in (VOL, TRC):
        lung = ids.flat(Organ.LUNG, ids.species(Part.PLASMA, sid))
        flux = ids.flat(Organ.LUNG, ids.exhalation_reaction(sid))
        for c in (0.0, 1e-6, 0.3, 40.0):
            r[f"[{lung}]"] = c
            expected = r[ids.exhalation_clearance(sid)] * c
            assert r[flux] == pytest.approx(expected, rel=1e-12, abs=0)
            assert r[ids.breath_rate(sid)] == r[flux]


def test_the_lung_at_its_steady_state_is_the_gas_exchange(model: Path) -> None:
    """The plasma leaving the lung is `Q*C_in/(Q + CLexh)` of the venous plasma.

    The equation of the gas exchange of the inhalation models,
    `C_art = Qc*C_ven/(Qc + Qalv/Kba)` in blood, with the carrier of the flow
    (`BP` for erythrocytes in equilibrium, `1 - HCT` without erythrocytes).
    """
    r = _load(model)
    r[ids.infusion_rate(VOL)] = 1.0
    r[ids.infusion_rate(TRC)] = 1.0
    r.simulate(0, 60 * DAY, 2)
    flow = r[ids.organ_flow(Organ.LUNG)]
    for sid, carrier in ((VOL, r[ids.bp(VOL)]), (TRC, 1 - r[ids.HCT])):
        venous = r[f"[{ids.pool_species(Pool.VENOUS, sid)}]"]
        out = r[ids.organ_outflow(Organ.LUNG, sid)]
        clearance = r[ids.exhalation_clearance(sid)]
        expected = flow * carrier * venous / (flow * carrier + clearance)
        assert out == pytest.approx(expected, rel=1e-6)
        # at the steady state the infusion leaves with the breath
        infusion = r[ids.infusion_rate(sid)] / r[ids.mr(sid)]
        assert r[ids.breath_rate(sid)] == pytest.approx(infusion, rel=1e-6)
    blood = (r[ids.organ_flow(Organ.LUNG)], r[ids.QALV] / KBA)
    arterial = r[ids.blood(Pool.ARTERIAL, VOL)]
    venous = r[ids.blood(Pool.VENOUS, VOL)]
    assert arterial == pytest.approx(venous * blood[0] / sum(blood), rel=1e-5)


def test_an_exhaled_substance_is_recovered_in_the_breath(model: Path) -> None:
    """The whole dose of an IV bolus is exhaled, and the amount is conserved on the way."""
    r = _load(model)
    doses = {VOL: 200.0, TRC: 50.0}
    for sid, dose in doses.items():
        r[ids.iv_dose(sid)] = dose
    for start, end in ((0.0, 30.0), (30.0, 600.0), (600.0, 30 * DAY)):
        r.simulate(start, end, 2)
        for sid, dose in doses.items():
            amount = total_amount(r, sid) + dose_amount(r, sid)
            assert amount == pytest.approx(dose / r[ids.mr(sid)], rel=1e-9)
            assert r[ids.breath(sid)] > 0.0
    for sid, dose in doses.items():
        assert r[ids.breath(sid)] == pytest.approx(dose / r[ids.mr(sid)], rel=1e-6)
        assert r[ids.urine(sid)] == 0.0
        assert r[ids.feces(sid)] == 0.0


def test_the_exhaled_amount_is_the_integral_of_the_rate(model: Path) -> None:
    """`Abreath` is the time integral of `Rbreath`, the cumulative recovery of a breath test."""
    import numpy as np

    r = _load(model)
    r[ids.iv_dose(TRC)] = 50.0
    s = r.simulate(
        0, 240, 4801, selections=["time", ids.breath(TRC), ids.breath_rate(TRC)]
    )
    time, amount, rate = (np.asarray(s[:, i]) for i in range(3))
    integral = float(np.sum((rate[1:] + rate[:-1]) / 2 * np.diff(time)))
    assert amount[-1] == pytest.approx(integral, rel=1e-4)
    assert rate.max() > 0.0
    assert rate[0] == 0.0


@pytest.mark.parametrize(
    "substance",
    [
        _tracer(distribution=None),
        _tracer(distribution=Kp(0.6, mode=Mode.PERFUSION)),
        _tracer(erythrocytes=Erythrocytes(mode="kinetic", kbc=1.5, k_exchange=0.5)),
        _volatile(distribution=Kp(2.0, mode=Mode.PERFUSION)),
    ],
    ids=["vascular", "flow_limited", "kinetic_erythrocytes", "volatile_flow_limited"],
)
def test_every_form_of_the_lung_exhales_and_conserves(
    substance: Substance, tmp_path: Path
) -> None:
    """The lung without tissue, the flow-limited lung and kinetic blood cells exhale the dose."""
    path = build(_definition(substance), tmp_path).flat_path
    r = _load(path)
    sid = substance.sid
    r[ids.iv_dose(sid)] = 100.0
    dose = 100.0 / r[ids.mr(sid)]
    r.simulate(0, 120, 2)
    assert total_amount(r, sid) + dose_amount(r, sid) == pytest.approx(dose, rel=1e-9)
    assert 0.0 < r[ids.breath(sid)] < dose
    r.simulate(120, 60 * DAY, 2)
    assert r[ids.breath(sid)] == pytest.approx(dose, rel=1e-6)


def test_the_elements_of_the_breath(model: Path) -> None:
    """The breath is a compartment of amounts, the exhalation a reaction of the lung."""
    m = _sbml(model)
    assert m.getCompartment(ids.VBREATH).getSize() == 1.0
    for sid in (VOL, TRC):
        species = m.getSpecies(ids.breath(sid))
        assert species.getCompartment() == ids.VBREATH
        assert species.getHasOnlySubstanceUnits()
        assert species.getInitialAmount() == 0.0
        reaction = m.getReaction(ids.flat(Organ.LUNG, ids.exhalation_reaction(sid)))
        assert reaction.getReactant(0).getSpecies() == ids.flat(
            Organ.LUNG, ids.species(Part.PLASMA, sid)
        )
        assert reaction.getProduct(0).getSpecies() == ids.breath(sid)
        assert "PBPKO:00226" in reaction.getAnnotationString()  # exhalation
        assert m.getParameter(ids.breath_rate(sid)).getUnits() == "mmole_per_min"
        assert m.getParameter(ids.exhalation_clearance(sid)).getUnits() == "l_per_min"
    assert "C78741" in m.getCompartment(ids.VBREATH).getAnnotationString()
    assert m.getParameter(ids.QALV_BSA).getUnits() == "l_per_min_m2"
    assert m.getParameter(ids.P_CO2_BSA).getUnits() == "mmole_per_hr_m2"
    units = {u.getId() for u in m.getListOfUnitDefinitions()}
    assert {"l_per_min_m2", "mmole_per_hr_m2"} <= units
    notes = m.getParameter(ids.QALV_BSA).getNotesString()
    assert "ICRP Publication 89" in notes
    assert "Amarri" in m.getParameter(ids.P_CO2_BSA).getNotesString()


def test_a_fitted_clearance_and_partition(tmp_path: Path) -> None:
    """A `Value` of the clearance or of the partition coefficient keeps its provenance."""
    clearance = Value(0.4, U.l_per_min, source="fit", notes="The fitted clearance.")
    partition = Value(12.0, U.dimensionless, notes="The measured coefficient.")
    path = build(
        _definition(
            _tracer(excretion=Excretion(exhalation=Exhalation(clearance=clearance))),
            _volatile(excretion=Excretion(exhalation=Exhalation(partition=partition))),
        ),
        tmp_path,
    ).flat_path
    m = _sbml(path)
    p = m.getParameter(ids.exhalation_clearance(TRC))
    assert p.getValue() == 0.4
    assert "The fitted clearance." in p.getNotesString()
    k = m.getParameter(ids.blood_air(VOL))
    assert k.getValue() == 12.0
    assert "The measured coefficient." in k.getNotesString()


def test_only_an_exhaled_substance_has_a_breath(tmp_path: Path) -> None:
    """A substance without an exhalation has no breath in a model with one."""
    other = Substance("oth", "other drug", mr=300.0, excretion=Excretion(urine=True))
    path = build(
        _definition(_volatile(), other, routes=[Route.iv(VOL), Route.iv("oth")]),
        tmp_path,
    ).flat_path
    m = _sbml(path)
    assert m.getSpecies(ids.breath(VOL)) is not None
    assert m.getSpecies(ids.breath("oth")) is None
    assert m.getParameter(ids.breath_rate("oth")) is None
    assert m.getParameter(ids.exhalation_clearance("oth")) is None
    assert m.getSpecies(ids.urine("oth")) is not None


def test_a_definition_without_an_exhalation_has_no_respiration() -> None:
    """The default is no exhalation: no respiration, no breath."""
    assert Excretion().exhalation is None
    definition = reference_definition()
    assert exhaled(definition) == []
    assert respiration_objects(definition) == []
    assert [s.sid for s in exhaled(_definition())] == [VOL, TRC]
    assert len(respiration_objects(_definition())) == 6


@pytest.mark.parametrize(
    "reference",
    [
        reference_definition,
        chemistry_reference_definition,
        nephron_reference_definition,
        endogenous_reference_definition,
        turnover_reference_definition,
    ],
)
def test_without_an_exhalation_the_sbml_is_unchanged(
    reference: Any,  # noqa: ANN401
    tmp_path: Path,
) -> None:
    """A model without an exhaled substance is its stored reference, line by line."""
    result = build(reference(), tmp_path)
    assert_reference_sbml(result)
    text = result.flat_path.read_text(encoding="utf-8")
    for token in ("Vbreath", "Abreath_", "Rbreath_", "Qalv", "P_CO2", "CLexh_"):
        assert token not in text, token


@pytest.mark.parametrize(
    ("substance", "species", "message"),
    [
        (
            _volatile(excretion=Excretion(exhalation=Exhalation())),
            Species.HUMAN,
            r"vol \(exhalation\): exactly one of partition",
        ),
        (
            _volatile(
                excretion=Excretion(exhalation=Exhalation(partition=KBA, clearance=0.3))
            ),
            Species.HUMAN,
            r"exactly one of partition",
        ),
        (
            _volatile(excretion=Excretion(exhalation=Exhalation(partition=0.0))),
            Species.HUMAN,
            r"partition must be positive",
        ),
        (
            _volatile(excretion=Excretion(exhalation=Exhalation(clearance=-1.0))),
            Species.HUMAN,
            r"clearance must be positive",
        ),
        (
            _volatile(
                excretion=Excretion(
                    exhalation=Exhalation(clearance=Value(0.3, U.per_min))
                )
            ),
            Species.HUMAN,
            r"clearance must be in l/min",
        ),
        (
            _volatile(
                erythrocytes=Erythrocytes(mode="kinetic", kbc=1.5, k_exchange=0.5)
            ),
            Species.HUMAN,
            r"kinetic erythrocytes do not have",
        ),
        (
            _volatile(),
            Species.RAT,
            r"alveolar ventilation of the library, which the rat does not have",
        ),
    ],
)
def test_an_invalid_exhalation_is_refused(
    substance: Substance, species: Species, message: str
) -> None:
    """One of partition and clearance, positive, in its unit; a partition in the human only."""
    definition = _definition(substance, species=species)
    with pytest.raises(ValueError, match=message):
        definition.validate()


def test_an_animal_exhales_with_a_stated_clearance(tmp_path: Path) -> None:
    """A laboratory animal has no respiration of the library and exhales with a clearance."""
    substance = _tracer(excretion=Excretion(exhalation=Exhalation(clearance=0.01)))
    definition = _definition(substance, species=Species.RAT)
    assert respiration_objects(definition) == []
    path = build(definition, tmp_path).flat_path
    r = _load(path)
    assert ids.QALV not in r.model.getGlobalParameterIds()
    r[ids.iv_dose(TRC)] = 1.0
    r.simulate(0, 30 * DAY, 2)
    assert r[ids.breath(TRC)] == pytest.approx(1.0 / r[ids.mr(TRC)], rel=1e-6)


def test_the_fate_of_a_dose_has_the_breath(model: Path) -> None:
    """The mass balance of the credibility checks finds an exhaled dose in the breath."""
    pkpd_model = PKPDModel(
        name="exhalation",
        package="exhalation",
        title="exhalation",
        path=model.parent,
        model_path=model,
        factory="exhalation:create",
    )
    battery = run_battery(pkpd_model, rebuild=False)
    assert battery.result("mass_balance").status is BatteryStatus.PASSED
    fates = [Fate.from_dict(f) for f in battery.sections["fates"]]
    assert {f.substance for f in fates} == {VOL, TRC}
    for fate in fates:
        assert fate.parts["breath"] > 0.0
        assert sum(fate.parts.values()) == pytest.approx(fate.amount, rel=1e-6)
    # the volatile drug is exhaled within the two days of the battery
    exhaled_fraction = {f.substance: f.parts["breath"] / f.amount for f in fates}
    assert exhaled_fraction[VOL] == pytest.approx(1.0, abs=0.02)
