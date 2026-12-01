"""The idealized hexagonal lobule as data, for a page which draws maps of the zones.

`lobule_geometry` is the geometry `pkpdsim.zonation.figures.draw_lobule`
draws, as plain tuples a page takes as JSON (`LobuleGeometry.to_dict`): the
rings of the polygon of every zone with the zone id as its id, the outline of
the hexagon and the corners which hold the portal triads. A map of a
readout colours polygon `k` by the value of zone `k`, so the same picture is
drawn by the renderer of sbmlsim-core in a static figure and in the browser;
`zone_targets` names the SBML ids of a quantity per zone, in the order of the
polygons (the perfusion models name theirs with
`pkpdsim.perfusion.ids.zone_targets`).

The map panel of sbmlsim (`sbmlsim.panel.MapPanel`) is built on this
geometry: `map_geometry` gives the geometry of the panel contract, the bands,
the outline of the hexagon and the vessels as marks, and `lobule_map_panel`
the panel of readouts a caller built with the targets of its id scheme, so
the static lobule (`draw_lobule`, the element `lobule_element_id`) and the map
of a page are one drawing.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Final

from sbmlsim.panel import (
    Knob,
    MapGeometry,
    MapMark,
    MapPanel,
    MapReadout,
    PanelCurve,
    PanelSimulation,
)

from pkpdsim.zonation import ids
from pkpdsim.zonation.render import lobule_bands

__all__ = [
    "CENTRAL_VEIN",
    "PORTAL_TRIAD",
    "ZONE_CURVES",
    "LobuleGeometry",
    "lobule_element_id",
    "lobule_geometry",
    "lobule_map_panel",
    "map_geometry",
    "zone_targets",
]

PORTAL_TRIAD: Final = "PT"
"""The label of the mark of a portal triad, the name the static lobule writes."""
CENTRAL_VEIN: Final = "CV"
"""The label of the mark of the central vein, the name the static lobule writes."""
ZONE_CURVES: Final = (PanelCurve(id="{target}", label="{readout}"),)
"""The curves of a clicked zone by default: the target of every readout in
the zone, labelled by its readout (`MapPanel.zone_curves` fills them in)."""

Point = tuple[float, float]
"""A point `(x, y)` of the hexagon of the circumradius 1, the central vein at the origin."""


@dataclass(frozen=True)
class LobuleGeometry:
    """The polygons of the zones of the idealized hexagonal lobule.

    Attributes:
        rings: the rings of the polygon of every zone, periportal first: the
            twelve wedges of its band (`pkpdsim.zonation.render.lobule_bands`),
            which only touch, so the even-odd rule fills each of them and the
            area of a polygon is the area share of its zone (`zone_areas`).
        ids: the id of the polygon of every zone, the zone id (`ids.zone`).
        outline: the corners of the hexagon, a ring counterclockwise from the
            angle 0.
        triads: the points of the portal triads, the corners on the angles 0,
            60, ... degrees, which `draw_lobule` draws three dots around.
    """

    rings: tuple[tuple[tuple[Point, ...], ...], ...]
    ids: tuple[str, ...]
    outline: tuple[Point, ...]
    triads: tuple[Point, ...]

    def to_dict(self) -> dict[str, Any]:
        """Get the geometry as lists of numbers, what `json.dumps` writes.

        Returns:
            The fields by their names, a point a list `[x, y]`.
        """
        return {
            "rings": [
                [[list(point) for point in ring] for ring in rings]
                for rings in self.rings
            ],
            "ids": list(self.ids),
            "outline": [list(point) for point in self.outline],
            "triads": [list(point) for point in self.triads],
        }


def lobule_geometry(n: int, *, points: int | None = None) -> LobuleGeometry:
    """Get the polygons of the zones of the idealized hexagonal lobule.

    Args:
        n: the number of zones.
        points: the directions sampled over one wedge of an isoline, as for
            `lobule_bands`; `None` is the sampling of a drawing.

    Returns:
        The geometry of `n` zones, the polygon of zone `k` with the id
        `ids.zone(k)`.

    Raises:
        ValueError: for less than one zone or less than two points.
    """
    bands = lobule_bands(n, points=points)
    corners = tuple(
        (math.cos(math.radians(60.0 * k)), math.sin(math.radians(60.0 * k)))
        for k in range(6)
    )
    return LobuleGeometry(
        rings=tuple(
            tuple(
                tuple((float(x), float(y)) for x, y in wedge.tolist())
                for wedge in wedges
            )
            for wedges in bands
        ),
        ids=tuple(ids.zone(k) for k in range(1, n + 1)),
        outline=corners,
        triads=corners,
    )


def zone_targets(quantity: str, n: int, *, layer: str) -> tuple[str, ...]:
    """Get the ids of a quantity in a layer of every zone, the targets of a map.

    Args:
        quantity: the id of the quantity (`glc`).
        n: the number of zones.
        layer: the layer (`Layer.CELL`, `"plasma"`).

    Returns:
        The ids `<quantity>_<layer>_<zone>` (`ids.species`), periportal first,
        the order of the polygons of `lobule_geometry(n)`.

    Raises:
        ValueError: for less than one zone.
    """
    if n < 1:
        raise ValueError(f"A lobule has at least one zone, not {n}.")
    return tuple(ids.species(quantity, layer, ids.zone(k)) for k in range(1, n + 1))


def lobule_element_id(plot_id: str) -> str:
    """Get the id of the element of the bands of a lobule drawn into a plot.

    The one name of the element `draw_lobule` draws the bands as, the
    polygons of the zones which a page recolours and picks.

    Args:
        plot_id: the id of the plot (`ChartPlot.id`).

    Returns:
        The id `<plot id>-lobule`.
    """
    return f"{plot_id}-lobule"


def map_geometry(geometry: LobuleGeometry) -> MapGeometry:
    """Get the geometry of a map panel of the lobule.

    Args:
        geometry: the lobule, `lobule_geometry(n)`.

    Returns:
        The polygons of the zones with the zone ids, the hexagon as the
        outline, and the portal triads (`PORTAL_TRIAD` at every corner) and the
        central vein (`CENTRAL_VEIN` at the centre) as marks, the vessels the
        static lobule names.
    """
    return MapGeometry(
        rings=geometry.rings,
        ids=geometry.ids,
        outline=(geometry.outline,),
        marks=(
            *(MapMark(x=x, y=y, label=PORTAL_TRIAD) for x, y in geometry.triads),
            MapMark(x=0.0, y=0.0, label=CENTRAL_VEIN),
        ),
    )


def lobule_map_panel(
    id: str,
    title: str,
    *,
    readouts: Sequence[MapReadout],
    simulation: PanelSimulation,
    knobs: Sequence[Knob] = (),
    n: int,
    subtitle: str = "",
    time: float | None = None,
    curves_of_zone: Sequence[PanelCurve] | None = None,
    points: int | None = None,
) -> MapPanel:
    """Get a map panel of readouts over the zones of the lobule.

    The readouts are the caller's, their targets the selections of a quantity
    per zone of its id scheme, e.g. `[glc_plasma_z<k>]` of
    `zone_targets("glc", n, layer="plasma")` or `[atp_z<k>_cell]` of
    `pkpdsim.perfusion.ids.zone_targets("atp", n, cell=True)`, so the panel
    knows no scheme.

    Args:
        id: the id of the panel.
        title: the title of the panel.
        readouts: the readouts, one map each, every one with a target per
            zone, periportal first.
        simulation: the simulation the panel runs.
        knobs: the knobs of the panel.
        n: the number of zones.
        subtitle: the question the panel answers.
        time: the time the maps show first, `None` for the end.
        curves_of_zone: the templates of the curves of a clicked zone,
            `None` for `ZONE_CURVES`, the target of every readout.
        points: the sampling of the bands, see `lobule_geometry`.

    Returns:
        The map panel on `map_geometry(lobule_geometry(n, points=points))`.

    Raises:
        pydantic.ValidationError: for a readout without a target per zone
            and the other declarations `MapPanel` refuses.
        ValueError: for less than one zone or less than two points.
    """
    return MapPanel(
        id=id,
        title=title,
        subtitle=subtitle,
        geometry=map_geometry(lobule_geometry(n, points=points)),
        readouts=tuple(readouts),
        knobs=tuple(knobs),
        simulation=simulation,
        time=time,
        curves_of_zone=ZONE_CURVES if curves_of_zone is None else tuple(curves_of_zone),
    )
