"""The technical drawing of the circuit, a control panel of the app of a perfusion model."""

import xml.etree.ElementTree as ET
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from sbmlsim.panel import (
    KNOB_ICONS,
    App,
    AppFigure,
    AppPage,
    Choice,
    Knob,
    MapReadout,
    Panel,
    PanelCurve,
    PanelSimulation,
)
from sbmlsim.panel_drawing import check_drawing_knobs, drawing_bindings
from sbmlsim.project import Project
from sbmlsim.serve.runner import ModelRegistry, PanelRunner
from sbmlsim.units import UnitsInformation
from sbmlutils.native import build_document, decode_document, inspect_sbml

from pkpdsim.perfusion import PerfusionDefinition, ids
from pkpdsim.perfusion.builder import build
from pkpdsim.perfusion.drawing import (
    _OXYGEN_RAMP,
    _TEMPERATURE_RAMP,
    FLOW_PER_G,
    PHONE_WIDTH,
    TEMPERATURE_UNIT,
    SetupBindings,
    _ramp_colour,
    setup_derived,
    setup_drawing,
    setup_figure,
    setup_knobs,
    setup_regions,
)
from pkpdsim.perfusion.setup import CARRIER_SPAN
from pkpdsim.zonation import lobule_map_panel

from .conftest import generic_definition, kidney_definition, liver_definition

SVG = "{http://www.w3.org/2000/svg}"
LIVER_REGIONS = (
    "reservoir",
    "pump",
    "oxygenator",
    "heat_exchanger",
    "inflow",
    "liver",
    "outflow",
    "bile",
)
"""The parts of the circuit of a liver, in the order of the flow."""
INK = {"#000", "#000000", "black", "#fff", "#ffffff", "white"}
"""The colours a drawing for both schemes never writes."""


def _elements(svg: str) -> dict[str, ET.Element]:
    """Get the groups of the drawing by their element ids."""
    root = ET.fromstring(svg)
    return {
        str(group.get("data-element")): group
        for group in root.iter(f"{SVG}g")
        if group.get("data-element") is not None
    }


@pytest.fixture(scope="module")
def liver(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The flat model of a liver of three zones in its circuit."""
    return build(liver_definition(3), tmp_path_factory.mktemp("liver"))


def test_the_setup_drawing_has_a_region_per_part_of_the_circuit() -> None:
    definition = liver_definition(3)
    figure = setup_drawing(definition, title="Perfusion circuit", credit="drawn")
    assert isinstance(figure, AppFigure)
    assert (figure.title, figure.credit) == ("Perfusion circuit", "drawn")
    assert setup_regions(definition) == LIVER_REGIONS
    elements = _elements(figure.svg)
    for region in LIVER_REGIONS:
        # a part is one element, its symbol and its label, which a click opens
        part = elements[region]
        labels = ["".join(text.itertext()) for text in part.iter(f"{SVG}text")]
        assert labels, region
    # the organ and its excretion follow the organ of the definition
    assert setup_regions(kidney_definition(1)) == (
        *LIVER_REGIONS[:5],
        "kidney",
        "outflow",
        "urine",
    )
    assert setup_regions(generic_definition()) == (
        *LIVER_REGIONS[:5],
        "organ",
        "outflow",
    )
    for definition in (kidney_definition(1), generic_definition()):
        drawn = _elements(setup_drawing(definition).svg)
        assert set(setup_regions(definition)) <= set(drawn)
        assert "bile" not in drawn


def test_every_text_reads_on_a_phone() -> None:
    """The labels read on a phone: drawn as wide as the app of a model on a phone.

    The app of a model draws the drawing `PHONE_WIDTH` (343) pixels wide on a
    phone of 390 pixels, measured in the app of the machine perfusion model of
    pkdb_models; there every text is at least 11 pixels high, the readability
    floor of sbmlsim-web.
    """
    assert PHONE_WIDTH == 343.0
    for definition in (liver_definition(1), kidney_definition(1), generic_definition()):
        root = ET.fromstring(setup_drawing(definition).svg)
        _, _, width, _ = (float(v) for v in str(root.get("viewBox")).split())
        texts = [*root.iter(f"{SVG}text"), *root.iter(f"{SVG}tspan")]
        assert len(texts) >= len(setup_regions(definition))
        for text in texts:
            size = text.get("font-size")
            if text.tag == f"{SVG}tspan" and size is None:
                continue  # the size of its text
            assert size is not None, "".join(text.itertext())
            assert float(size) * PHONE_WIDTH / width >= 11.0, "".join(text.itertext())


def test_the_drawing_reads_in_both_schemes() -> None:
    svg = setup_drawing(liver_definition(1)).svg
    root = ET.fromstring(svg)
    # no paper behind the drawing: the page is its surface
    assert not [
        g for g in root.iter(f"{SVG}g") if g.get("class") == "charton-background"
    ]
    # cropped to the drawing, one pixel a unit
    assert root.get("viewBox") == "0 0 446 214"
    assert (root.get("width"), root.get("height")) == ("446", "214")
    texts = list(root.iter(f"{SVG}text"))
    assert texts
    # every label in the colour of the text of the page
    assert {text.get("fill") for text in texts} == {"currentColor"}
    strokes = {
        e.get("stroke") for e in root.iter() if e.get("stroke") not in (None, "none")
    }
    fills = {e.get("fill") for e in root.iter() if e.get("fill") not in (None, "none")}
    assert "currentColor" in strokes
    assert not (strokes | fills) & INK


def test_every_setup_knob_sets_a_parameter_of_the_model(liver: Path) -> None:
    definition = liver_definition(3)
    knobs = setup_knobs(definition, liver)
    assert list(knobs) == ["pump", "heat_exchanger", "reservoir", "oxygenator", "liver"]
    model = inspect_sbml(liver)
    units = UnitsInformation.from_sbml(liver)
    flat = [knob for region in knobs.values() for knob in region]
    assert len({knob.id for knob in flat}) == len(flat)

    elements = {
        e["id"]: e for group in ("parameters", "compartments") for e in model[group]
    }

    def value(sid: str) -> float:
        element = elements[sid]
        # a constant the pre-initialization sets, which nothing computes
        assert element["constant"], sid
        assert all(a["symbol"] != sid for a in model["assignments"]), sid
        assert all(r["variable"] != sid for r in model["rules"]), sid
        return float(element["value"] if "value" in element else element["size"])

    for knob in flat:
        # a knob is named in lower case, a symbol as it is written
        assert knob.label[0].islower(), knob.id
        assert knob.unit is not None
        if knob.target is None:
            continue
        if knob.unit == TEMPERATURE_UNIT:
            # a reading on the Celsius scale, which the model holds as a step of
            # a kelvin: the default is the number of the model
            assert knob.default == pytest.approx(value(knob.target), rel=1e-12)
            continue
        # the unit of the knob converts into the one of its target by a factor,
        # as the service converts a value of a knob, and its default is the value
        # of the model
        unit = units[knob.target]
        factor = units.quantity(1.0, knob.unit).to(unit).magnitude
        assert units.quantity(0.0, knob.unit).to(unit).magnitude == 0.0, knob.id
        assert knob.default * factor == pytest.approx(value(knob.target), rel=1e-12)
    (pump,) = knobs["pump"]
    assert (pump.id, pump.label, pump.target, pump.unit) == (
        FLOW_PER_G,
        "flow per g",
        None,
        "ml/min/g",
    )
    # the flow per g of the model: the pump flow over the mass of the liver
    flow = value(ids.Q_PUMP) * 1000.0 / (value(ids.mass("li")) * 1000.0)
    assert pump.default == pytest.approx(flow, rel=1e-12)
    assert [knob.target for knob in knobs["heat_exchanger"]] == [ids.TEMPERATURE]
    assert [knob.unit for knob in knobs["heat_exchanger"]] == [TEMPERATURE_UNIT]
    assert [knob.target for knob in knobs["reservoir"]] == [ids.volume(ids.RESERVOIR)]
    assert [knob.target for knob in knobs["oxygenator"]] == [ids.O2_TARGET]
    assert [knob.target for knob in knobs["liver"]] == [ids.mass("li")]
    # the pump flow is computed from the flow per g and the weight of the liver
    assert setup_derived(definition, liver) == {
        ids.Q_PUMP: "flow_per_g * liver_weight * 0.001"
    }


def test_the_derived_pump_flow_is_the_flow_per_g_times_the_weight(
    liver: Path,
) -> None:
    """A panel of the knobs runs at the pump flow of the flow per g and the weight."""
    setup = setup_figure(liver_definition(3), liver)
    panel = Panel(
        id="pump",
        title="Pump",
        knobs=setup.knobs,
        curves=(PanelCurve(id=ids.Q_PUMP, label="pump flow", unit="ml/min"),),
        simulation=PanelSimulation(end=10.0, points=2, derived=setup.derived),
    )
    project = Project(
        name="liver",
        root=liver.parent,
        variants={"liver": liver},
        panels={"pump": panel},
    )
    registry = ModelRegistry.of_projects({"liver": project})
    runner = PanelRunner(registry)
    for flow, weight in ((2.0, 10.0), (3.0, 7.229), (0.5, 14.0)):
        result = runner.run(
            "liver", panel, {FLOW_PER_G: flow, "liver_weight": weight}, {}
        )
        assert result.units[ids.Q_PUMP] == "ml/min"
        assert result.curves[ids.Q_PUMP][0] == pytest.approx(
            [flow * weight] * 3, rel=1e-12
        )
    # at the defaults the pump flow is the one of the model
    default = runner.run("liver", panel, {}, {})
    assert default.curves[ids.Q_PUMP][0] == pytest.approx([3.0] * 3, rel=1e-9)


def test_the_temperature_knob_in_celsius_sets_the_reading_of_the_model(
    liver: Path,
) -> None:
    """37 °C of the knob of the heat exchanger simulates the model at T = 37."""
    (knob,) = setup_knobs(liver_definition(3), liver)["heat_exchanger"]
    assert (knob.id, knob.target, knob.unit) == ("temperature", ids.TEMPERATURE, "°C")
    panel = Panel(
        id="temperature",
        title="Temperature",
        knobs=(knob,),
        curves=(
            PanelCurve(id=ids.TEMPERATURE, label="temperature"),
            PanelCurve(id="f_T", label="Arrhenius factor"),
        ),
        simulation=PanelSimulation(end=10.0, points=2),
    )
    project = Project(
        name="liver",
        root=liver.parent,
        variants={"liver": liver},
        panels={"temperature": panel},
    )
    runner = PanelRunner(ModelRegistry.of_projects({"liver": project}))
    for celsius in (37.0, 20.0, 4.0):
        result = runner.run("liver", panel, {knob.id: celsius}, {})
        assert result.failed == ()
        # the number of degrees Celsius, not the kelvin of an absolute temperature
        assert result.curves[ids.TEMPERATURE][0] == pytest.approx(
            [celsius] * 3, rel=1e-12
        )
    # at 37 °C the cells run at their rates of the reference temperature, and
    # at 4 °C at about a quarter of them
    warm = runner.run("liver", panel, {knob.id: 37.0}, {})
    cold = runner.run("liver", panel, {knob.id: 4.0}, {})
    assert warm.curves["f_T"][0] == pytest.approx([1.0] * 3, rel=1e-12)
    assert all(0.1 < value < 0.5 for value in cold.curves["f_T"][0])


@pytest.mark.parametrize(
    ("definition", "organ", "icon"),
    [
        (liver_definition, "liver", "liver"),
        (kidney_definition, "kidney", "kidney"),
        (generic_definition, "organ", None),
    ],
)
def test_every_setup_knob_names_the_icon_of_what_it_changes(
    definition: Callable[[], PerfusionDefinition],
    organ: str,
    icon: str | None,
    tmp_path: Path,
) -> None:
    """The pump, the heat exchanger, the oxygenator and the organ name an icon.

    The perfusate volume has none, nor the weight of a generic organ: no icon of
    `KNOB_ICONS` names them.
    """
    path = build(definition(), tmp_path)
    icons = {
        knob.id: knob.icon
        for group in setup_knobs(definition(), path).values()
        for knob in group
    }
    assert icons == {
        FLOW_PER_G: "pump",
        "temperature": "temperature",
        "perfusate_volume": None,
        "inflow_po2": "oxygen",
        f"{organ}_weight": icon,
    }
    assert {icon for icon in icons.values() if icon is not None} <= set(KNOB_ICONS)


def test_the_reservoir_knob_of_a_kidney_sets_the_volume_at_the_start(
    tmp_path: Path,
) -> None:
    """The reservoir of a kidney loses the urine: the knob sets its first volume.

    `V_res` of a kidney is a state whose rate rule takes the water of the urine
    from it, so the knob sets its initial value, from which the urine drains as
    it does from the volume of the model; the perfusate keeps its concentrations.
    """
    path = build(kidney_definition(), tmp_path)
    model = inspect_sbml(path)
    reservoir = ids.volume(ids.RESERVOIR)
    rule = next(r for r in model["rules"] if r["variable"] == reservoir)
    assert rule["kind"] == "rate"
    size = next(c["size"] for c in model["compartments"] if c["id"] == reservoir)
    (knob,) = setup_knobs(kidney_definition(), path)["reservoir"]
    assert (knob.target, knob.unit) == (ids.volume(ids.RESERVOIR), "ml")
    assert knob.default == pytest.approx(size * 1000.0, rel=1e-12)
    glc = f"[{ids.species('glc', ids.RESERVOIR)}]"
    panel = Panel(
        id="reservoir",
        title="Reservoir",
        knobs=(knob,),
        curves=(
            PanelCurve(id=ids.volume(ids.RESERVOIR), label="reservoir", unit="ml"),
            PanelCurve(id=glc, label="glucose"),
        ),
        simulation=PanelSimulation(end=120.0, points=2),
    )
    project = Project(
        name="kidney",
        root=path.parent,
        variants={"kidney": path},
        panels={"reservoir": panel},
    )
    runner = PanelRunner(ModelRegistry.of_projects({"kidney": project}))
    model_run = runner.run("kidney", panel, {}, {})
    volume = np.asarray(model_run.curves[ids.volume(ids.RESERVOIR)][0])
    assert volume[0] == pytest.approx(knob.default, rel=1e-12)
    assert volume[-1] < volume[0]
    assert knob.min is not None
    for start in (knob.min, 2.0 * knob.default):
        result = runner.run("kidney", panel, {knob.id: start}, {})
        assert result.failed == ()
        curve = np.asarray(result.curves[ids.volume(ids.RESERVOIR)][0])
        # the urine of the model drains from the volume of the knob
        assert curve[0] == pytest.approx(start, rel=1e-12)
        assert curve - curve[0] == pytest.approx(volume - volume[0], abs=1e-9)
        assert result.curves[glc][0][0] == pytest.approx(
            model_run.curves[glc][0][0], rel=1e-12
        )


def test_a_setup_knob_refuses_a_target_an_initial_assignment_computes(
    tmp_path: Path,
) -> None:
    """A volume of an initial assignment has no initial value a knob could set."""
    path = build(kidney_definition(), tmp_path)
    model = decode_document(path)
    model.setdefault("assignments", []).append(
        {"symbol": ids.volume(ids.RESERVOIR), "math": "1"}
    )
    path.write_text(build_document(model, validate=False), encoding="utf-8")
    with pytest.raises(ValueError, match=r"V_res.* is computed"):
        setup_knobs(kidney_definition(), path)


def test_a_setup_knob_refuses_a_model_without_its_target(tmp_path: Path) -> None:
    path = build(generic_definition(), tmp_path)
    with pytest.raises(ValueError, match="M_li"):
        setup_knobs(liver_definition(1), path)


def test_the_setup_figure_passes_the_check_of_the_app(liver: Path) -> None:
    definition = liver_definition(3)
    setup = setup_figure(definition, liver, title="Perfusion circuit")
    figure, knobs = setup.figure, setup.knobs
    regions = setup_knobs(definition, liver)
    assert knobs == tuple(knob for region in regions.values() for knob in region)
    assert {
        key: tuple(k.id for k in region) for key, region in regions.items()
    } == dict(figure.knobs)
    assert dict(figure.values) == {
        "pump": FLOW_PER_G,
        "heat_exchanger": "temperature",
        "reservoir": "perfusate_volume",
        "oxygenator": "inflow_po2",
    }
    assert set(figure.knobs) | set(figure.values) <= set(_elements(figure.svg))
    # the knobs of the regions are the knobs of a map of the page which shows
    # the figure, which the service checks when it registers the model
    n = 3
    readouts = tuple(
        MapReadout(
            id=quantity,
            label=label,
            targets=tuple(f"[{t}]" for t in ids.zone_targets(quantity, n)),
        )
        for quantity, label in (("o2", "oxygen"), ("glc", "glucose"))
    )
    panel = lobule_map_panel(
        "lobule",
        "Oxygen and glucose along the lobule",
        readouts=readouts,
        simulation=PanelSimulation(end=30.0, points=6, derived=setup.derived),
        n=n,
        knobs=knobs,
    )
    app = App(
        title="Perfused liver",
        pages=(AppPage(id="setup", title="Setup", panels=("lobule",), figure=True),),
        figure=figure,
    )
    app.check_figure_knobs({"setup": {knob.id for knob in knobs}})
    with pytest.raises(ValueError, match=FLOW_PER_G):
        app.check_figure_knobs({"setup": {knob.id for knob in knobs[1:]}})
    project = Project(
        name="liver",
        root=liver.parent,
        variants={"liver": liver},
        maps={"lobule": panel},
        app=app,
    )
    registry = ModelRegistry.of_projects({"liver": project})
    runner = PanelRunner(registry)
    run = registry.map("liver", "lobule").run_panel()
    default = runner.run("liver", run, {}, {})
    # every knob sets its target, the flow per g through the derived pump flow:
    # a change of each moves the oxygen or the glucose of the last zone
    last = [readout.targets[-1] for readout in readouts]
    for knob in knobs:
        assert knob.max is not None
        moved = runner.run("liver", run, {knob.id: knob.max}, {})
        assert moved.failed == (), knob.id
        assert any(
            not np.allclose(
                moved.curves[t][0], default.curves[t][0], rtol=1e-9, atol=0.0
            )
            for t in last
        ), knob.id


#: the bindings of the drawing to the knobs of its regions: element, knob, effect
DRAWN_BINDINGS = {
    ("tubing-2", "inflow_po2", "data-bind-stroke"),
    ("tubing-3", "inflow_po2", "data-bind-stroke"),
    ("tubing-4", "inflow_po2", "data-bind-stroke"),
    ("heat_exchanger-housing", "temperature", "data-bind-fill"),
    ("pump-rotor", FLOW_PER_G, "data-bind-speed"),
    ("reservoir-contents", "perfusate_volume", "data-bind-level"),
}
#: an oxygen carrier of a model, at the oxygenator
CARRIER = Knob(
    id="carrier", label="carrier", target="Hb_T", unit="mM", min=0, max=10, default=0
)
#: a protocol of medium changes of a model, at the reservoir
MEDIUM = Knob(
    id="medium_changes",
    label="medium changes",
    kind="choice",
    choices=tuple(
        Choice(label=label, value=v)
        for v, label in ((0, "none"), (1, "one"), (2, "two"))
    ),
    default=0,
)


def _by_id(svg: str) -> dict[str, ET.Element]:
    """Get the elements of a drawing by their ids."""
    return {str(e.get("id")): e for e in ET.fromstring(svg).iter() if e.get("id")}


@pytest.mark.parametrize(
    "definition", [liver_definition(3), kidney_definition(1), generic_definition()]
)
def test_the_elements_follow_the_knobs_of_the_drawing(
    definition: PerfusionDefinition, tmp_path: Path
) -> None:
    """Every binding parses and follows a knob of the regions of the drawing."""
    svg = setup_drawing(definition).svg
    bindings = drawing_bindings(svg)
    assert {(b.element, b.knob, b.effect) for b in bindings} == DRAWN_BINDINGS
    knobs = {
        knob.id: knob
        for region in setup_knobs(definition, build(definition, tmp_path)).values()
        for knob in region
    }
    check_drawing_knobs(bindings, knobs, "the page of the setup")
    # the colours have a variant for a dark scheme, which reads on a dark page
    assert all(b.dark for b in bindings if b.effect.startswith("data-bind-fill"))
    assert all(b.dark for b in bindings if b.effect == "data-bind-stroke")
    # no script: the page applies the bindings by the style of the elements
    assert "<script" not in svg
    # the level of the perfusate is its volume, full at the end of its knob
    (level,) = (b for b in bindings if b.effect == "data-bind-level")
    assert level.span == (0.0, knobs["perfusate_volume"].max)
    # the rotor turns around the centre of the pump, the centre of its box
    (rotor,) = (b for b in bindings if b.effect == "data-bind-speed")
    assert (rotor.period, rotor.origin) == ((1.0, 4.0), None)


def test_the_drawing_is_drawn_at_the_defaults_of_its_knobs(tmp_path: Path) -> None:
    """The file shows the values of the definition, which the knobs start at."""
    definition = liver_definition(3)
    svg = setup_drawing(definition).svg
    elements = _by_id(svg)
    knobs = {
        knob.id: knob
        for region in setup_knobs(definition, build(definition, tmp_path)).values()
        for knob in region
    }
    po2 = knobs["inflow_po2"].default
    for tube in ("tubing-2", "tubing-3", "tubing-4"):
        assert elements[tube].get("stroke") == _ramp_colour(_OXYGEN_RAMP, po2)
    temperature = knobs["temperature"].default
    housing = elements["heat_exchanger-housing"]
    assert housing.get("fill") == _ramp_colour(_TEMPERATURE_RAMP, temperature)
    volume = knobs["perfusate_volume"]
    assert volume.max is not None
    top = round((1.0 - volume.default / volume.max) * 100.0, 2)
    assert elements["reservoir-contents"].get("style") == (
        f"clip-path: inset({top:g}% 0 0 0)"
    )
    # the tint and the mark of a model: transparent and hidden without its knobs
    assert elements["reservoir-carrier"].get("opacity") == "0"
    assert elements["reservoir-medium"].get("display") == "none"
    # the tint and the perfusate fill the vessel, so the level is the volume
    contents = elements["reservoir-contents"]
    assert [g.get("data-element") for g in contents] == [
        "reservoir-perfusate",
        "reservoir-carrier",
    ]


def test_a_ramp_mixes_its_colours_in_oklab() -> None:
    """The colour of a value as sbmlsim-web mixes it, `color-mix(in oklab, ...)`."""
    stops = ((0.0, "#000000"), (1.0, "#ffffff"))
    assert _ramp_colour(stops, -1.0) == "#000000"
    assert _ramp_colour(stops, 0.0) == "#000000"
    assert _ramp_colour(stops, 2.0) == "#ffffff"
    # the grey of the lightness 0.5 of OKLab
    assert _ramp_colour(stops, 0.5) == "#636363"
    # three stops: the colour between the two around the value
    three = ((0.0, "#ff0000"), (1.0, "#00ff00"), (2.0, "#0000ff"))
    assert _ramp_colour(three, 1.0) == "#00ff00"
    assert _ramp_colour(three, 1.5) == _ramp_colour(three[1:], 1.5)
    assert _ramp_colour(_OXYGEN_RAMP, 80.0) == _OXYGEN_RAMP[-1][1]


def test_the_drawing_binds_the_knobs_of_a_model(liver: Path) -> None:
    definition = liver_definition(3)
    model = {"oxygenator": (CARRIER,), "reservoir": (MEDIUM,)}
    setup = setup_figure(
        definition,
        liver,
        knobs=model,
        bindings=SetupBindings(
            carrier="carrier", medium="medium_changes", changes=(1, 2)
        ),
    )
    bindings = {b.element: b for b in drawing_bindings(setup.figure.svg)}
    carrier, medium = bindings["reservoir-carrier"], bindings["reservoir-medium"]
    assert (carrier.knob, carrier.effect, carrier.span) == (
        "carrier",
        "data-bind-opacity",
        CARRIER_SPAN,
    )
    assert (medium.knob, medium.effect, medium.shown) == (
        "medium_changes",
        "data-bind-show",
        (1.0, 2.0),
    )
    check_drawing_knobs(
        tuple(bindings.values()),
        {knob.id: knob for knob in setup.knobs},
        "the page of the setup",
    )
    # drawn at the defaults of the knobs of the model
    elements = _by_id(setup.figure.svg)
    assert elements["reservoir-carrier"].get("opacity") == "0"
    assert elements["reservoir-medium"].get("display") == "none"
    at = {
        "oxygenator": (CARRIER.model_copy(update={"default": 4.0}),),
        "reservoir": (MEDIUM.model_copy(update={"default": 2.0}),),
    }
    elements = _by_id(
        setup_figure(
            definition,
            liver,
            knobs=at,
            bindings=SetupBindings(
                carrier="carrier", medium="medium_changes", changes=(1, 2)
            ),
        ).figure.svg
    )
    assert elements["reservoir-carrier"].get("opacity") == "0.4"
    assert elements["reservoir-medium"].get("display") == "inline"


def test_the_bindings_of_a_model_refuse_knobs_of_another_kind(liver: Path) -> None:
    definition = liver_definition(3)
    model = {"oxygenator": (CARRIER,), "reservoir": (MEDIUM,)}

    def setup(bindings: SetupBindings) -> object:
        return setup_figure(definition, liver, knobs=model, bindings=bindings)

    with pytest.raises(ValueError, match=r"'hb'.* no knob of its regions"):
        setup(SetupBindings(carrier="hb"))
    with pytest.raises(ValueError, match="not a range knob of the heme in mM"):
        setup(SetupBindings(carrier="inflow_po2"))
    with pytest.raises(ValueError, match="no choice knob of the changes"):
        setup(SetupBindings(medium="medium_changes", changes=(3,)))
    with pytest.raises(ValueError, match="no choice knob of the changes"):
        setup(SetupBindings(medium="carrier", changes=(1,)))
    with pytest.raises(ValueError, match="needs the values of its choices"):
        SetupBindings(medium="medium_changes")
    with pytest.raises(ValueError, match="need the knob of the medium changes"):
        SetupBindings(changes=(1,))
