"""The lobule as data: the geometry a page draws its maps of the zones on."""

import json
from pathlib import Path

import numpy as np
import pytest
from perfusion.conftest import liver_definition
from pydantic import ValidationError
from sbmlsim.panel import (
    ColorScaleSpec,
    Knob,
    MapGeometry,
    MapReadout,
    PanelCurve,
    PanelSimulation,
    map_from_payload,
    map_payload,
)
from sbmlsim.project import Project
from sbmlsim.serve.runner import ModelRegistry, PanelRunner

from pkpdsim.perfusion import ids as perfusion_ids
from pkpdsim.perfusion.builder import build
from pkpdsim.zonation import (
    LobuleGeometry,
    ids,
    lobule_element_id,
    lobule_geometry,
    lobule_map_panel,
    map_geometry,
    zone_targets,
)
from pkpdsim.zonation.geometry import Layer
from pkpdsim.zonation.profiles import zone_areas
from pkpdsim.zonation.render import lobule_bands

from .test_chain import TRACER, _Diffusing, _settings

HEXAGON_AREA = 3.0 * np.sqrt(3.0) / 2.0
"""The area of the hexagon of the circumradius 1."""


def _shoelace(ring: np.ndarray) -> float:
    """The area enclosed by a ring, by the shoelace formula."""
    x, y = ring[:, 0], ring[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _even_odd_area(rings: tuple[tuple[tuple[float, float], ...], ...]) -> float:
    """The area a polygon of rings fills by the even-odd rule, its rings disjoint.

    The rings of a band are its twelve wedges, which only touch, so the area
    the even-odd rule fills is the sum of their areas.
    """
    return sum(_shoelace(np.asarray(ring)) for ring in rings)


def test_the_geometry_has_one_polygon_per_zone_with_its_area_share() -> None:
    for n in (3, 8, 20):
        geometry = lobule_geometry(n, points=256)
        assert isinstance(geometry, LobuleGeometry)
        assert geometry.ids == tuple(ids.zone(k) for k in range(1, n + 1))
        assert len(geometry.rings) == n
        # the polygons are the bands of the static lobule, point for point
        for rings, wedges in zip(
            geometry.rings, lobule_bands(n, points=256), strict=True
        ):
            assert len(rings) == len(wedges) == 12
            for ring, wedge in zip(rings, wedges, strict=True):
                assert np.array_equal(np.asarray(ring), wedge)
        # the area of a polygon is the area share of its zone, to the chord
        # error of the isolines (3e-6 at 256 directions, `lobule_bands`), and
        # the rings of a polygon never overlap: the even-odd area is their sum
        areas = np.array([_even_odd_area(rings) for rings in geometry.rings])
        assert areas / HEXAGON_AREA == pytest.approx(list(zone_areas(n)), rel=1e-5)
        assert areas.sum() / HEXAGON_AREA == pytest.approx(1.0, rel=1e-6)


def test_the_geometry_carries_the_outline_and_the_triads_of_the_hexagon() -> None:
    geometry = lobule_geometry(4)
    angles = np.deg2rad(60.0 * np.arange(6))
    corners = np.column_stack([np.cos(angles), np.sin(angles)])
    assert np.asarray(geometry.outline) == pytest.approx(corners, abs=1e-15)
    assert np.asarray(geometry.triads) == pytest.approx(corners, abs=1e-15)
    # the outline holds every band: no point of a ring lies outside the hexagon
    points = np.vstack([np.asarray(ring) for rings in geometry.rings for ring in rings])
    assert np.hypot(points[:, 0], points[:, 1]).max() == pytest.approx(1.0)


def test_the_geometry_is_json_for_a_page() -> None:
    geometry = lobule_geometry(3, points=2)
    data = json.loads(json.dumps(geometry.to_dict()))
    assert set(data) == {"rings", "ids", "outline", "triads"}
    assert data["ids"] == ["z1", "z2", "z3"]
    assert data["rings"][0][0][0] == pytest.approx([1.0, 0.0])
    assert len(data["rings"]) == 3
    assert all(len(rings) == 12 for rings in data["rings"])
    assert len(data["outline"]) == len(data["triads"]) == 6
    # the default sampling is the one of the drawing
    assert len(lobule_geometry(3).rings[0][0]) == len(lobule_bands(3)[0][0])


def test_the_geometry_refuses_what_the_bands_refuse() -> None:
    with pytest.raises(ValueError, match="at least one zone"):
        lobule_geometry(0)
    with pytest.raises(ValueError, match="two points"):
        lobule_geometry(3, points=1)


def test_zone_targets_are_entities_of_the_model() -> None:
    """The targets of a readout per zone are the ids the engine emits, over a real chain."""
    n = 4
    model = _Diffusing(_settings(n, 0.01), [TRACER], None).build()
    sids = {
        str(e.sid)
        for group in (model.compartments, model.species, model.parameters)
        for e in group or []
    }
    for layer in (Layer.PLASMA, Layer.DISSE, "cell"):
        targets = zone_targets("tr", n, layer=layer)
        assert len(targets) == n
        assert set(targets) <= sids
        assert targets == tuple(
            ids.species("tr", layer, ids.zone(k)) for k in range(1, n + 1)
        )
    assert zone_targets("tr", 2, layer="cell") == ("tr_cell_z1", "tr_cell_z2")


def test_zone_targets_refuse_no_zone() -> None:
    with pytest.raises(ValueError, match="at least one zone"):
        zone_targets("tr", 0, layer="cell")


def _readouts(n: int) -> tuple[MapReadout, ...]:
    """The readouts of the glucose of the plasma and the ATP of the cells of `n` zones."""
    return (
        MapReadout(
            id="glc",
            label="glucose",
            unit="mM",
            targets=tuple(f"[{t}]" for t in zone_targets("glc", n, layer="plasma")),
        ),
        MapReadout(
            id="atp",
            label="ATP",
            unit="mM",
            targets=tuple(f"[{t}]" for t in zone_targets("atp", n, layer="cell")),
            scale=ColorScaleSpec(name="magma", low=0.0, high=5.0),
        ),
    )


def test_map_geometry_has_the_polygons_of_the_lobule() -> None:
    n = 5
    lobule = lobule_geometry(n)
    geometry = map_geometry(lobule)
    assert isinstance(geometry, MapGeometry)
    assert geometry.ids == ("z1", "z2", "z3", "z4", "z5")
    # every polygon is the twelve wedges of the band of its zone
    assert [len(rings) for rings in geometry.rings] == [12] * n
    assert geometry.rings == lobule.rings
    assert geometry.outline == (lobule.outline,)
    # a portal triad at every corner and the central vein at the centre
    marks = [(mark.x, mark.y, mark.label) for mark in geometry.marks]
    assert marks == [(x, y, "PT") for x, y in lobule.triads] + [(0.0, 0.0, "CV")]


def test_a_lobule_map_panel_round_trips_through_its_payload() -> None:
    n = 4
    readouts = _readouts(n)
    panel = lobule_map_panel(
        "lobule",
        "Glucose and ATP along the lobule",
        subtitle="Where does the ATP fall first?",
        readouts=readouts,
        simulation=PanelSimulation(end=120.0, points=60),
        knobs=(Knob(id="q", label="flow", target="Q", min=1.0, max=3.0, default=2.0),),
        n=n,
        time=60.0,
        points=8,
    )
    assert panel.geometry == map_geometry(lobule_geometry(n, points=8))
    assert panel.readouts == readouts
    assert panel.time == 60.0
    assert map_from_payload(json.loads(json.dumps(map_payload(panel)))) == panel
    # a click on a zone shows the curve of every readout in that zone, labelled
    # by its readout
    assert panel.curves_of_zone == (PanelCurve(id="{target}", label="{readout}"),)
    assert panel.zone_curves("z2") == (
        PanelCurve(id="[glc_plasma_z2]", label="glucose", unit="mM"),
        PanelCurve(id="[atp_cell_z2]", label="ATP", unit="mM"),
    )
    # the curves of a zone are the caller's to choose
    own = (PanelCurve(id="{target}", label="{readout}, {zone}"),)
    chosen = lobule_map_panel(
        "lobule",
        "Lobule",
        readouts=readouts,
        simulation=PanelSimulation(end=10.0),
        n=n,
        curves_of_zone=own,
    )
    assert chosen.curves_of_zone == own
    assert chosen.zone_curves("z1")[0].label == "glucose, z1"
    assert chosen.geometry == map_geometry(lobule_geometry(n))


def test_a_map_readout_has_one_target_per_zone() -> None:
    short = MapReadout(
        id="glc",
        label="glucose",
        targets=tuple(f"[{t}]" for t in zone_targets("glc", 3, layer="plasma")),
    )
    with pytest.raises(ValidationError, match="3 targets for the 4 polygons"):
        lobule_map_panel(
            "lobule",
            "Lobule",
            readouts=(short,),
            simulation=PanelSimulation(end=10.0),
            n=4,
        )


def test_the_lobule_element_is_named_once() -> None:
    assert lobule_element_id("p3") == "p3-lobule"


def test_the_service_answers_a_lobule_map(tmp_path: Path) -> None:
    """The service runs a map of a perfused liver of three zones, in process."""
    n = 3
    path = build(liver_definition(n), tmp_path)
    readouts = (
        MapReadout(
            id="o2",
            label="oxygen",
            unit="mM",
            targets=tuple(f"[{t}]" for t in perfusion_ids.zone_targets("o2", n)),
        ),
        MapReadout(
            id="atp",
            label="ATP",
            unit="mM",
            targets=tuple(
                f"[{t}]" for t in perfusion_ids.zone_targets("atp", n, cell=True)
            ),
        ),
    )
    panel = lobule_map_panel(
        "lobule",
        "Oxygen and ATP along the lobule",
        readouts=readouts,
        simulation=PanelSimulation(end=60.0, points=12),
        n=n,
    )
    project = Project(
        name="liver", root=tmp_path, variants={"liver": path}, maps={"lobule": panel}
    )
    registry = ModelRegistry.of_projects({"liver": project})
    result = PanelRunner(registry).run(
        "liver", registry.map("liver", "lobule").run_panel(), {}, {}
    )
    assert len(result.x) == 13
    assert result.failed == ()
    for readout in readouts:
        # one value per zone and time, a row of one point of the knobs
        values = np.array([result.curves[target][0] for target in readout.targets])
        assert values.shape == (n, 13)
        assert np.isfinite(values).all()
        # the unit as the readout declares it (sbmlsim 0.64)
        assert result.units[readout.targets[0]] == "mM"
    # the cells take up oxygen along the sinusoid: zone 3 sees less than zone 1
    oxygen = [result.curves[target][0][-1] for target in readouts[0].targets]
    assert oxygen[0] > oxygen[1] > oxygen[2]
