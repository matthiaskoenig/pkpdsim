"""The technical drawing of the circuit, a control panel of the app of a perfusion model."""

import xml.etree.ElementTree as ET
from pathlib import Path

import libsbml
import numpy as np
import pytest
from sbmlsim.panel import App, AppFigure, AppPage, MapReadout, PanelSimulation
from sbmlsim.project import Project
from sbmlsim.serve.runner import ModelRegistry, PanelRunner
from sbmlsim.units import UnitsInformation

from pkpdsim.perfusion import ids
from pkpdsim.perfusion.builder import build
from pkpdsim.perfusion.drawing import (
    setup_drawing,
    setup_figure,
    setup_knobs,
    setup_regions,
)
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


def test_the_drawing_reads_in_both_schemes() -> None:
    svg = setup_drawing(liver_definition(1)).svg
    root = ET.fromstring(svg)
    # no paper behind the drawing: the page is its surface
    assert not [
        g for g in root.iter(f"{SVG}g") if g.get("class") == "charton-background"
    ]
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


def test_every_setup_knob_targets_a_parameter_of_the_model(liver: Path) -> None:
    definition = liver_definition(3)
    knobs = setup_knobs(definition, liver)
    assert list(knobs) == ["pump", "heat_exchanger", "reservoir", "oxygenator", "liver"]
    model = libsbml.readSBMLFromFile(str(liver)).getModel()
    units = UnitsInformation.from_sbml(liver)
    flat = [knob for region in knobs.values() for knob in region]
    assert len({knob.id for knob in flat}) == len(flat)
    for knob in flat:
        assert knob.target is not None
        element = model.getElementBySId(knob.target)
        # a constant the pre-initialization sets, which nothing computes
        assert isinstance(element, libsbml.Parameter | libsbml.Compartment), knob.id
        assert element.getConstant(), knob.id
        assert model.getInitialAssignmentBySymbol(knob.target) is None, knob.id
        assert model.getRuleByVariable(knob.target) is None, knob.id
        # the unit of the knob converts into the one of its target by a factor,
        # as the service converts a value of a knob, and its default is the value
        # of the model
        assert knob.unit is not None
        unit = units[knob.target]
        factor = units.quantity(1.0, knob.unit).to(unit).magnitude
        assert units.quantity(0.0, knob.unit).to(unit).magnitude == 0.0, knob.id
        value = (
            element.getValue()
            if isinstance(element, libsbml.Parameter)
            else element.getSize()
        )
        assert knob.default * factor == pytest.approx(value, rel=1e-12), knob.id
        # a knob is named in lower case, a symbol as it is written
        assert knob.label[0].islower(), knob.id
    assert [knob.target for knob in knobs["pump"]] == [ids.Q_PUMP]
    assert [knob.target for knob in knobs["heat_exchanger"]] == [ids.TEMPERATURE]
    assert [knob.target for knob in knobs["reservoir"]] == [ids.volume(ids.RESERVOIR)]
    assert [knob.target for knob in knobs["oxygenator"]] == [ids.O2_TARGET]
    assert [knob.target for knob in knobs["liver"]] == [ids.mass("li")]


def test_a_setup_knob_refuses_a_model_without_its_target(tmp_path: Path) -> None:
    path = build(generic_definition(), tmp_path)
    with pytest.raises(ValueError, match="M_li"):
        setup_knobs(liver_definition(1), path)


def test_the_setup_figure_passes_the_check_of_the_app(liver: Path) -> None:
    definition = liver_definition(3)
    figure, knobs = setup_figure(definition, liver, title="Perfusion circuit")
    regions = setup_knobs(definition, liver)
    assert knobs == tuple(knob for region in regions.values() for knob in region)
    assert {
        key: tuple(k.id for k in region) for key, region in regions.items()
    } == dict(figure.knobs)
    assert dict(figure.values) == {
        "pump": "flow",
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
        simulation=PanelSimulation(end=30.0, points=6),
        n=n,
        knobs=knobs,
    )
    app = App(
        title="Perfused liver",
        pages=(AppPage(id="setup", title="Setup", panels=("lobule",), figure=True),),
        figure=figure,
    )
    app.check_figure_knobs({"setup": {knob.id for knob in knobs}})
    with pytest.raises(ValueError, match="flow"):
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
    # every knob sets its target: a change of each moves the oxygen or the
    # glucose of the last zone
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
