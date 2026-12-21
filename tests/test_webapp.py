"""The default web app of a model: pages of its doses, its diseases and its scans."""

from dataclasses import replace
from functools import cached_property
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any, ClassVar, cast

import pytest
from sbmlsim.licenses import License
from sbmlsim.panel import KNOB_ICONS, Knob
from sbmlsim.project import Project
from sbmlutils.factory import (
    Compartment,
    Model,
    ModelUnits,
    Parameter,
    RateRule,
    Species,
    UnitDefinition,
    Units,
    create_model,
)
from sbmlutils.native import inspect_sbml

from pkpdsim import webapp
from pkpdsim.metadata import Health
from pkpdsim.sex import Sex

if TYPE_CHECKING:
    from pkpdsim.model import PKPDModel
from pkpdsim.webapp import (
    DISEASES,
    INTERVALS,
    PROTOCOL_DAYS,
    READOUTS,
    _disease_knob,
    _Population,
    _scan_knob,
    _Studied,
    default_app,
)


class U(Units):
    """The units of the dosed toy model."""

    mmole = UnitDefinition("mmole")
    min = UnitDefinition("min")
    m2 = UnitDefinition("m2", "meter^2")
    mg = UnitDefinition("mg")
    kg = UnitDefinition("kg")
    mM = UnitDefinition("mM", "mmole/liter")
    per_min = UnitDefinition("per_min", "1/min")
    mg_per_min = UnitDefinition("mg_per_min", "mg/min")
    mmole_per_min = UnitDefinition("mmole_per_min", "mmole/min")


def _dosed_model() -> Model:
    """A model of the doses of the library: an oral and an intravenous dose of `x`."""
    return Model(
        sid="dosed",
        name="dosed toy model",
        units=U,
        model_units=ModelUnits(
            time=U.min,
            extent=U.mmole,
            substance=U.mmole,
            length=U.meter,
            area=U.m2,
            volume=U.liter,
        ),
        compartments=[
            Compartment("Vve", 1.0, name="venous blood", unit=U.liter),
            Compartment("Vurine", 1.0, name="urine", unit=U.liter),
        ],
        species=[
            Species(
                "Cve_x",
                initialConcentration=0.0,
                compartment="Vve",
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=False,
                name="xanthol (venous blood)",
            ),
            Species(
                "Aurine_x",
                initialAmount=0.0,
                compartment="Vurine",
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=True,
                name="xanthol (urine)",
            ),
        ],
        parameters=[
            Parameter(
                "PODOSE_x", 0.0, unit=U.mg, constant=False, name="oral dose x [mg]"
            ),
            Parameter(
                "IVDOSE_x",
                0.0,
                unit=U.mg,
                constant=False,
                name="intravenous dose x [mg]",
            ),
            Parameter("ka", 0.05, unit=U.per_min),
            Parameter("kr", 0.01, unit=U.per_min),
            Parameter("f_renal_function", 1.0, unit=U.dimensionless),
            Parameter("BW", 75.0, unit=U.kg, name="body weight"),
            Parameter("Mr", 100.0, unit=U.dimensionless),
            Parameter(
                "PD__Tg_ratio",
                1.0,
                unit=U.dimensionless,
                constant=False,
                name="thyroglobulin ratio",
            ),
        ],
        rate_rules=[
            RateRule("PODOSE_x", "-ka * PODOSE_x", unit=U.mg_per_min),
            RateRule("IVDOSE_x", "-ka * 10 * IVDOSE_x", unit=U.mg_per_min),
            RateRule(
                "Cve_x",
                "(ka * PODOSE_x + ka * 10 * IVDOSE_x) / Mr / Vve - f_renal_function * kr * Cve_x",
                unit=U.mmole_per_min,
            ),
            RateRule(
                "Aurine_x", "f_renal_function * kr * Cve_x * Vve", unit=U.mmole_per_min
            ),
            RateRule("PD__Tg_ratio", "-kr * PD__Tg_ratio", unit=U.per_min),
        ],
    )


@pytest.fixture(scope="module")
def sbml(tmp_path_factory: pytest.TempPathFactory) -> Path:
    directory = tmp_path_factory.mktemp("dosed")
    return create_model(
        model=_dosed_model(),
        filepath=directory / "dosed.xml",
        sbml_level=3,
        sbml_version=2,
    ).sbml_path


LOBES = ("lll", "rl")
"""The lobes of the lobed toy model, two of the five lobes of a rat."""


def _lobed_model() -> Model:
    """The dosed toy with the patency and the presence of two liver lobes."""
    model = _dosed_model()
    model.sid = "lobed"
    model.parameters = [
        *model.parameters,
        *(
            Parameter(
                f"g_po_{lobe}",
                1.0,
                unit=U.dimensionless,
                constant=False,
                name=f"patency of the portal vein branch of lobe {lobe}",
            )
            for lobe in LOBES
        ),
        *(
            Parameter(
                f"g_ha_{lobe}",
                1.0,
                unit=U.dimensionless,
                constant=False,
                name=f"patency of the hepatic artery branch of lobe {lobe}",
            )
            for lobe in LOBES
        ),
        *(
            Parameter(
                f"f_present_{lobe}",
                1.0,
                unit=U.dimensionless,
                constant=False,
                name=f"presence of lobe {lobe}",
            )
            for lobe in LOBES
        ),
    ]
    return model


@pytest.fixture(scope="module")
def lobed_sbml(tmp_path_factory: pytest.TempPathFactory) -> Path:
    directory = tmp_path_factory.mktemp("lobed")
    return create_model(
        model=_lobed_model(),
        filepath=directory / "lobed.xml",
        sbml_level=3,
        sbml_version=2,
    ).sbml_path


class _Base:
    """The base of the experiments of the dosed model: its classes of the renal function."""

    renal_map: ClassVar[dict[str, float]] = {
        "Normal renal function": 1.0,
        "Mild renal impairment": 0.69,
        "Severe renal impairment": 0.19,
    }
    cirrhosis_map: ClassVar[dict[str, float]] = {"Control": 0.0, "Mild cirrhosis": 0.4}


def _model(
    sbml: Path, variants: dict[str, Path], licenses: tuple[str, ...] = ()
) -> PKPDModel:
    """A model of the dosed toy, with what `default_app` reads of a `PKPDModel`."""
    return cast(
        "PKPDModel",
        SimpleNamespace(
            name="dosed",
            title="Dosed toy model",
            variants=variants,
            release=None,
            variant_path=lambda variant=None: sbml,
            default_panels=lambda path: {},
            default_app_licenses=lambda: licenses,
        ),
    )


@pytest.fixture
def studied(monkeypatch: pytest.MonkeyPatch) -> _Studied:
    studied = _Studied(
        readouts=("[Cve_x]", "Aurine_x", "[Cve_y]"),
        doses={"PODOSE_x": (25.0, 50.0, 12.5), "IVDOSE_x": (10.0,)},
        ends=(24.0, 48.0, 24.0),
        health=frozenset({"healthy", "renal impairment"}),
        scans=(
            {
                "parameter": "BW",
                "default": 75.0,
                "range": [50, 75, 100],
                "units": "kg",
                "label": "body weight [kg]",
            },
            {
                "parameter": "f_renal_function",
                "default": 1.0,
                "range": [0.1, 1.0],
                "units": "dimensionless",
                "label": "renal",
            },
        ),
        base=_Base,
    )
    monkeypatch.setattr(webapp, "_studied", lambda model, ids: studied)
    return studied


def test_the_pages_of_the_doses_the_diseases_and_the_scans(
    sbml: Path, studied: _Studied
) -> None:
    panels, app = default_app(_model(sbml, {"male": sbml, "female": sbml}), sbml)
    assert app is not None
    assert [page.id for page in app.pages] == ["dose", "protocol", "renal", "scan_BW"]
    assert [page.title for page in app.pages] == [
        "Dose",
        "Dosing protocol",
        "Renal impairment",
        "body weight",
    ]
    assert all(page.size == "small" for page in app.pages)
    # a panel per readout the model has, `[Cve_y]` it has not
    assert [panels[i].curves[0].id for i in app.pages[0].panels] == [
        "[Cve_x]",
        "Aurine_x",
    ]
    plasma = panels["dose_0"]
    assert plasma.title == "xanthol (venous blood)"
    assert plasma.curves[0].unit == "uM"
    assert panels["dose_1"].curves[0].unit == "umol"
    # the studied routes, the most studied dosed by default, its studied doses as stops
    oral, iv = plasma.knobs
    assert (oral.target, oral.label, oral.unit) == (
        "PODOSE_x",
        "oral dose xanthol",
        "mg",
    )
    assert (oral.min, oral.max, oral.default) == (0.0, 50.0, 25.0)
    assert [c.value for c in oral.choices] == [12.5, 25.0, 50.0]
    assert (iv.target, iv.default) == ("IVDOSE_x", 0.0)
    # a single dose to the median end of the studies, 24 h in minutes
    assert plasma.simulation.end == 24 * 60.0
    assert plasma.simulation.x_unit == "hr"
    # the variants of the model, which a reader switches between
    assert [v.id for v in app.variants] == ["male", "female"]


def test_every_knob_of_the_default_app_names_the_icon_of_what_it_changes(
    sbml: Path, studied: _Studied
) -> None:
    """A dose a pill, the dosing a clock, a disease its organ, a scan its parameter."""
    panels, _ = default_app(_model(sbml, {"model": sbml}), sbml)
    icons = {knob.id: knob.icon for panel in panels.values() for knob in panel.knobs}
    assert icons == {
        "PODOSE_x": "pill",
        "IVDOSE_x": "pill",
        "interval": "clock",
        "days": "clock",
        "renal": "kidney",
        "BW": "body-weight",
    }


class _Diseased:
    """A base of the experiments with the classes of every disease."""

    renal_map: ClassVar[dict[str, float]] = {"Normal": 1.0, "Severe": 0.19}
    cirrhosis_map: ClassVar[dict[str, float]] = {"Control": 0.0, "Severe": 0.95}
    cardiac_map: ClassVar[dict[str, float]] = {"Control": 1.0, "NYHA IV": 0.4}


def test_the_knob_of_a_disease_names_the_organ_it_impairs() -> None:
    icons = {}
    for disease in DISEASES:
        knob = _disease_knob(disease, disease.targets[0], _Diseased, None)
        assert knob is not None
        icons[disease.key] = knob.icon
    assert icons == {"renal": "kidney", "hepatic": "liver", "cardiac": "heart"}


@pytest.mark.parametrize(
    ("target", "icon"),
    [
        ("BW", "body-weight"),
        ("BW0", "body-weight"),
        ("FED", "food"),
        ("GU__fed", "food"),
        ("GU__FED_f_absorption", "food"),
        ("f_renal_function", "kidney"),
        ("KI__f_renal_function", "kidney"),
        ("CP_severity", "liver"),
        ("f_cirrhosis", "liver"),
        ("HF_severity", "heart"),
        ("f_cardiac_function", "heart"),
        ("LI__cyp2d6_ac", "gene"),
        # the activity of one enzyme stands for a genotype, an inhibition or an
        # induction alike, an infusion rate and a release for no icon
        ("LI__f_cyp3a4", None),
        ("GU__f_abcb1", None),
        ("Ri_ged", None),
        ("f_dis_release_tor", None),
        ("BWx", None),
    ],
)
def test_the_knob_of_a_scan_names_the_icon_of_its_parameter(
    target: str, icon: str | None
) -> None:
    spec = {"parameter": target, "default": 1.0, "range": [0.5, 1.0, 2.0]}
    knob = _scan_knob(spec, {target}, set())
    assert knob is not None
    assert knob.icon == icon
    assert icon is None or icon in KNOB_ICONS


def test_the_app_names_the_licenses_of_the_release(
    sbml: Path, studied: _Studied
) -> None:
    """The licenses of the app are those of the release, the data license among them."""
    from pkpdsim_toy import MODEL

    assert MODEL.release is not None
    model = MODEL.replace(
        release=replace(MODEL.release, data_license=License.CC_BY_4_0)
    )
    licenses = model.default_app_licenses()
    assert "Data: CC BY 4.0" in licenses
    _, app = default_app(_model(sbml, {"model": sbml}, licenses), sbml)
    assert app is not None
    assert app.licenses == licenses
    # a model without a data license names the models and the source code alone
    _, app = default_app(
        _model(sbml, {"model": sbml}, MODEL.default_app_licenses()), sbml
    )
    assert app is not None
    assert not any(entry.startswith("Data") for entry in app.licenses)


def test_the_dosing_protocol_repeats_every_dose(sbml: Path, studied: _Studied) -> None:
    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None and app.variants == ()
    protocol = panels["protocol_0"]
    interval, days = protocol.knobs[-2:]
    assert [(c.label, c.value) for c in interval.choices] == list(INTERVALS)
    assert interval.default == 24.0 and interval.target is None
    assert (days.min, days.max, days.default) == (1.0, PROTOCOL_DAYS, PROTOCOL_DAYS)
    assert protocol.simulation.end == PROTOCOL_DAYS * 24 * 60.0
    assert [
        (d.target, d.dose, d.interval, d.duration) for d in protocol.simulation.dosing
    ] == [
        ("PODOSE_x", "PODOSE_x", "interval", "days"),
        ("IVDOSE_x", "IVDOSE_x", "interval", "days"),
    ]


def test_a_disease_page_has_the_classes_of_the_model(
    sbml: Path, studied: _Studied
) -> None:
    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    renal = panels["renal_0"].knobs[0]
    assert renal.kind == "choice" and renal.target == "f_renal_function"
    assert [(c.label, c.value) for c in renal.choices] == list(_Base.renal_map.items())
    # the scan of the renal function is the page of the disease, no page of a scan
    assert "scan_f_renal_function" not in {page.id for page in app.pages}
    body = panels["scan_BW_0"].knobs[0]
    assert (body.target, body.min, body.max, body.unit, body.label) == (
        "BW",
        50.0,
        100.0,
        "kg",
        "body weight",
    )


def test_the_service_serves_the_default_app(sbml: Path, studied: _Studied) -> None:
    from sbmlsim.webapp.page import build_app

    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    project = Project(
        name="dosed", root=sbml.parent, variants={"model": sbml}, panels=panels, app=app
    )
    bundle = build_app(project)
    # panelbundle/6 keys the answers by the variant the empty query resolves to
    answers = bundle.content["answers"][bundle.content["variant"]]
    assert [page["id"] for page in answers["app"]["pages"]] == [
        "dose",
        "protocol",
        "renal",
        "scan_BW",
    ]
    assert (
        answers["panels"]["protocol_0"]["run"]["dosing"][0]["interval_factor"] == 60.0
    )


def test_a_model_without_a_dose_shows_its_readouts(
    sbml: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    studied = _Studied(("[Cve_x]",), {}, (), frozenset(), (), None)
    monkeypatch.setattr(webapp, "_studied", lambda model, ids: studied)
    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    assert [page.id for page in app.pages] == ["model"]
    assert panels["model_0"].knobs == ()


def test_a_scan_map_which_is_a_property_is_no_scan_of_the_class() -> None:
    class Experiment:
        @cached_property
        def scan_map(self) -> dict[str, Any]:
            return {"bw": {"parameter": "BW"}}

    class Model:
        name = "m"

        def experiment_classes(self) -> list[type]:
            return [Experiment]

    # the experiments cannot be read (no project), so only the scans are collected
    studied = webapp._studied(Model(), set())  # ty: ignore[invalid-argument-type]
    assert studied.scans == ()


def test_the_default_app_of_a_model_of_two_builds() -> None:
    """The toy per sex: its experiments compare A with data and dose nothing."""
    from pkpdsim_sexes import MODEL

    panels, app = MODEL.default_app(MODEL.variant_path(None))
    assert app is not None
    assert [page.id for page in app.pages] == ["model"]
    assert [v.id for v in app.variants] == list(MODEL.variants)
    readouts = [panels[i].curves[0].id for i in app.pages[0].panels]
    assert readouts and all(r in ("A", "[A]") for r in readouts)


class _SexMap(dict[str, float]):
    """A map of the classes of the male build which has the ones of the female."""

    def of_sex(self, sex: Sex) -> dict[str, float]:
        if sex == Sex.MALE:
            return self
        return {label: round(value * 1.2, 6) for label, value in self.items()}


class _SexBase:
    renal_map: ClassVar[dict[str, float]] = _SexMap(_Base.renal_map)
    cirrhosis_map: ClassVar[dict[str, float]] = _Base.cirrhosis_map


def test_the_female_build_has_the_classes_at_its_healthy_gfr(
    sbml: Path, studied: _Studied, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        webapp, "_studied", lambda model, ids: replace(studied, base=_SexBase)
    )
    monkeypatch.setattr(webapp, "_base", lambda classes: _SexBase)
    monkeypatch.setattr(webapp, "_classes", lambda model: [])
    model = _model(sbml, {"male": sbml, "female": sbml})
    panels, app = default_app(model, sbml)
    assert app is not None
    male = panels["renal_0"].knobs[0]
    assert [c.value for c in male.choices] == list(_Base.renal_map.values())
    shown = webapp.default_variant_panels(model, panels, model.variants)
    assert list(shown) == ["female"]
    renal = [i for i in panels if i.startswith("renal_")]
    # every panel of the renal page, and no other panel
    assert sorted(shown["female"]) == sorted(renal)
    female = shown["female"]["renal_0"].knobs[0]
    assert [c.value for c in female.choices] == [
        round(v * 1.2, 6) for v in _Base.renal_map.values()
    ]
    assert female.default == female.choices[0].value
    # the dose knob of the page is the one of the male build
    assert shown["female"]["renal_0"].knobs[1:] == panels["renal_0"].knobs[1:]


def test_a_model_of_one_build_has_no_panels_of_a_variant(
    sbml: Path, studied: _Studied
) -> None:
    model = _model(sbml, {"male": sbml})
    panels, _ = default_app(model, sbml)
    assert webapp.default_variant_panels(model, panels, model.variants) == {}


def test_a_model_of_lobes_gets_a_page_of_its_lobes(
    lobed_sbml: Path, studied: _Studied
) -> None:
    """The lobes of the liver are a page of the app, one choice per lobe."""
    panels, app = default_app(_model(lobed_sbml, {"model": lobed_sbml}), lobed_sbml)
    assert app is not None
    page = next((p for p in app.pages if p.id == "lobes"), None)
    assert page is not None
    assert page.title == "Liver lobes"
    knobs = panels[page.panels[0]].knobs
    targets = [str(knob.target) for knob in knobs]
    for lobe in LOBES:
        assert f"g_po_{lobe}" in targets
        assert f"f_present_{lobe}" in targets
    # the dose knob of the first page is on every page of a disease or a lobe
    assert "PODOSE_x" in targets


def test_the_choices_of_a_lobe_are_the_intervention_and_none(
    lobed_sbml: Path, studied: _Studied
) -> None:
    """Intact is the default, so an app which nobody touches is the healthy liver."""
    panels, app = default_app(_model(lobed_sbml, {"model": lobed_sbml}), lobed_sbml)
    assert app is not None
    page = next(p for p in app.pages if p.id == "lobes")
    knobs = {str(k.target): k for k in panels[page.panels[0]].knobs}
    portal = knobs[f"g_po_{LOBES[0]}"]
    assert portal.kind == "choice"
    assert portal.default == 1.0
    assert [c.value for c in portal.choices] == [1.0, 0.0]
    assert [c.label for c in portal.choices] == ["open", "ligated"]
    present = knobs[f"f_present_{LOBES[0]}"]
    assert [c.label for c in present.choices] == ["in place", "resected"]
    # a ligation stops the flow through a vessel, a resection is surgery
    assert portal.icon == "blood-flow"
    assert knobs[f"g_ha_{LOBES[0]}"].icon == "blood-flow"
    assert present.icon == "scalpel"


def test_a_model_without_lobes_gets_no_lobe_page(sbml: Path, studied: _Studied) -> None:
    _, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    assert not [p for p in app.pages if p.id == "lobes"]


@pytest.mark.parametrize(
    ("unit", "shown"),
    [
        ("mmole/liter", "uM"),
        ("mmole/l", "uM"),
        ("mmole", "umol"),
        ("mmole/min", "umol/hr"),
        ("mg/liter", None),
        ("liter", None),
        ("dimensionless", None),
        ("", None),
        (None, None),
        ("not a unit", None),
    ],
)
def test_a_readout_is_drawn_in_the_house_unit_of_its_dimension(
    unit: str | None, shown: str | None
) -> None:
    assert webapp.house_unit(unit) == shown
    readout = {"id": "x", "label": "x", "kind": "k", **({"unit": unit} if unit else {})}
    assert webapp.readout_unit(readout) == shown


def test_a_label_names_the_substance_and_not_its_id() -> None:
    """A word of a label which is the id of a substance is its name.

    The library names its observers by the id of their substance; the label of
    a readout reads the name, an id inside another id or a number stays.
    """
    names = {"crtn": "creatinine", "cr": "creatine"}
    assert (
        webapp._named("arm vein plasma concentration crtn", names)
        == "arm vein plasma concentration creatinine"
    )
    assert (
        webapp._named(
            "change of arm vein plasma concentration cr over its start", names
        )
        == "change of arm vein plasma concentration creatine over its start"
    )
    assert webapp._named("Carm_crtn and cr.5", names) == "Carm_crtn and cr.5"


@pytest.mark.parametrize(
    ("dose", "label"),
    [
        (2197.96, "2200"),
        (13187.7, "13200"),
        (12.5, "12.5"),
        (100.0, "100"),
        (0.125, "0.125"),
    ],
)
def test_a_dose_stop_is_labelled_to_3_significant_digits(
    dose: float, label: str
) -> None:
    """A studied dose of many digits, a dose per body weight, is labelled short."""
    assert webapp._dose_label(dose) == label


#: the thyroid cancer patients of the toy: their thyroglobulin is no general readout
DTC = _Population(
    health=Health.DTC.value,
    readouts=("PD__Tg_ratio", "[Cve_x]", "[Cve_y]"),
    end=671.5 * 24.0,
)


def test_a_population_of_a_readout_of_its_own_gets_a_page(
    sbml: Path, studied: _Studied, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The readouts of one population, which the general readouts leave out."""
    monkeypatch.setattr(
        webapp, "_studied", lambda model, ids: replace(studied, populations=(DTC,))
    )
    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    # after the pages of the diseases, before the pages of the scans
    assert [page.id for page in app.pages] == [
        "dose",
        "protocol",
        "renal",
        "health_differentiated_thyroid_cancer",
        "scan_BW",
    ]
    page = app.pages[3]
    assert page.title == "Differentiated thyroid cancer"
    assert page.size == "small"
    # the readouts the population compares which the model has, the most compared
    # first, and no general readout it does not compare
    curves = [panels[i].curves[0] for i in page.panels]
    assert [c.id for c in curves] == ["PD__Tg_ratio", "[Cve_x]"]
    # a ratio is drawn as the model gives it, dimensionless, under its name
    assert (curves[0].label, curves[0].unit) == ("thyroglobulin ratio", None)
    assert panels[page.panels[0]].title == "thyroglobulin ratio"
    assert curves[1].unit == "uM"
    # the general readouts stay on every other page
    assert [panels[i].curves[0].id for i in app.pages[0].panels] == [
        "[Cve_x]",
        "Aurine_x",
    ]
    # the doses once daily over the days of its longest simulation, rounded up
    first = panels[page.panels[0]]
    oral, iv, interval, days = first.knobs
    assert (oral.target, iv.target) == ("PODOSE_x", "IVDOSE_x")
    assert interval.default == 24.0
    assert [(c.label, c.value) for c in interval.choices] == list(INTERVALS)
    assert (days.min, days.max, days.default) == (1.0, 672.0, 672.0)
    assert days.steps == webapp.MAX_GRID
    simulation = first.simulation
    assert simulation.end == 672 * 24 * 60.0
    assert simulation.x_unit == "day"
    assert simulation.points == webapp.MAX_POINTS
    assert [(d.target, d.duration) for d in simulation.dosing] == [
        ("PODOSE_x", "days"),
        ("IVDOSE_x", "days"),
    ]

    # the service answers the page of the population
    from sbmlsim.webapp.page import build_app

    project = Project(
        name="dosed", root=sbml.parent, variants={"model": sbml}, panels=panels, app=app
    )
    content = build_app(project).content
    answers = content["answers"][content["variant"]]
    assert "health_differentiated_thyroid_cancer" in [
        p["id"] for p in answers["app"]["pages"]
    ]
    assert answers["panels"][page.panels[0]]["run"]["end"] == simulation.end


def test_a_population_of_a_model_without_a_dose_shows_its_time_course(
    sbml: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """No dose, no dosing knobs: the readouts of the population over its day."""
    studied = _Studied(
        ("[Cve_x]",), {}, (), frozenset(), (), None, (replace(DTC, end=20.0),)
    )
    monkeypatch.setattr(webapp, "_studied", lambda model, ids: studied)
    panels, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    assert [page.id for page in app.pages] == ["health_differentiated_thyroid_cancer"]
    first = panels[app.pages[0].panels[0]]
    assert first.knobs == ()
    assert first.simulation.dosing == ()
    assert (first.simulation.end, first.simulation.x_unit) == (24 * 60.0, "day")


def test_a_population_of_the_general_readouts_gets_no_page(
    sbml: Path, studied: _Studied, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A page of the readouts of every page would show nothing new."""
    general = _Population(
        health=Health.HYPERTENSION.value,
        readouts=("Aurine_x", "[Cve_x]", "[Cve_y]"),
        end=24.0,
    )
    monkeypatch.setattr(
        webapp, "_studied", lambda model, ids: replace(studied, populations=(general,))
    )
    _, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    assert [page.id for page in app.pages] == ["dose", "protocol", "renal", "scan_BW"]


def test_a_population_of_more_readouts_shows_the_most_compared(
    sbml: Path, studied: _Studied, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A readout of its own beyond the `READOUTS` most compared shows no page."""
    beyond = _Population(
        health=Health.HYPERTENSION.value,
        readouts=("[Cve_x]",) * READOUTS + ("PD__Tg_ratio",),
        end=24.0,
    )
    monkeypatch.setattr(
        webapp, "_studied", lambda model, ids: replace(studied, populations=(beyond,))
    )
    _, app = default_app(_model(sbml, {"model": sbml}), sbml)
    assert app is not None
    assert "health_hypertension" not in {page.id for page in app.pages}


def _mapping(selection: str, health: Health) -> SimpleNamespace:
    """A fit mapping of a selection in subjects of a health."""
    return SimpleNamespace(
        observable=SimpleNamespace(
            task_id="task", y=SimpleNamespace(selection=selection)
        ),
        metadata=SimpleNamespace(health=health),
    )


def _experiment(
    mappings: dict[str, SimpleNamespace], ends_in_days: tuple[float, ...]
) -> SimpleNamespace:
    """An experiment of fit mappings with simulations of an oral dose."""
    return SimpleNamespace(
        _fit_mappings=mappings,
        _simulations={
            f"sim{k}": SimpleNamespace(
                end=end * 24 * 60, time_unit="min", preinit_changes={"PODOSE_x": 24.0}
            )
            for k, end in enumerate(ends_in_days)
        },
    )


def test_the_page_of_a_population_ends_with_its_longest_simulation(
    sbml: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The ends of the experiments of the population, not of the others.

    The healthy subjects and the ones of no reported health are no population
    of their own, whatever they compare and however long they are simulated.
    """
    from sbmlsim.fit.helpers import FitMappings

    experiments = {
        "pk": _experiment(
            {
                "plasma": _mapping("[Cve_x]", Health.HEALTHY),
                "urine": _mapping("Aurine_x", Health.HEALTHY),
            },
            (1.0, 900.0),
        ),
        "select": _experiment(
            {"tg": _mapping("PD__Tg_ratio", Health.DTC)}, (223.2, 99.0)
        ),
        "plasma": _experiment({"plasma": _mapping("[Cve_x]", Health.DTC)}, (13.0,)),
        "nr": _experiment({"urine": _mapping("Aurine_x", Health.NR)}, (1000.0,)),
    }
    monkeypatch.setattr(webapp, "_classes", lambda model: [])
    monkeypatch.setattr(
        FitMappings,
        "for_project",
        classmethod(
            lambda cls, project, classes: SimpleNamespace(experiments=experiments)
        ),
    )
    model = _model(sbml, {"model": sbml})
    studied = webapp._studied(model, webapp._entities(inspect_sbml(sbml)))
    assert [(p.health, p.readouts) for p in studied.populations] == [
        (Health.DTC.value, ("PD__Tg_ratio", "[Cve_x]"))
    ]
    assert studied.populations[0].end == 223.2 * 24
    # two general readouts, the plasma and the urine, which the thyroglobulin is not
    monkeypatch.setattr(webapp, "READOUTS", 2)
    panels, app = default_app(model, sbml)
    assert app is not None
    assert [page.id for page in app.pages] == [
        "dose",
        "protocol",
        "health_differentiated_thyroid_cancer",
    ]
    assert [panels[i].curves[0].id for i in app.pages[0].panels] == [
        "[Cve_x]",
        "Aurine_x",
    ]
    page = app.pages[2]
    assert [panels[i].curves[0].id for i in page.panels] == [
        "PD__Tg_ratio",
        "[Cve_x]",
    ]
    # 223.2 days are 224 whole days
    first = panels[page.panels[0]]
    assert first.simulation.end == 224 * 24 * 60.0
    assert first.knobs[-1].max == 224.0


def test_a_protocol_of_one_day_doses_to_its_end() -> None:
    """A range of the days needs two days, a page of one day doses through it."""
    oral = Knob(
        id="PODOSE_x",
        label="oral dose",
        target="PODOSE_x",
        default=1.0,
        min=0.0,
        max=2.0,
    )
    key, title, knobs, simulation = webapp._protocol_page(
        [oral], {}, "min", key="health_pain", title="Pain", days=1
    )
    assert (key, title) == ("health_pain", "Pain")
    assert [knob.id for knob in knobs] == ["PODOSE_x", "interval"]
    assert simulation.end == 24 * 60.0
    assert [(d.target, d.duration) for d in simulation.dosing] == [("PODOSE_x", None)]
