"""The lobule as data: the geometry a page draws its maps of the zones on."""

import json

import numpy as np
import pytest

from pkpdsim.zonation import LobuleGeometry, ids, lobule_geometry, zone_targets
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
