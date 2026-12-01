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
"""

import math
from dataclasses import dataclass
from typing import Any

from pkpdsim.zonation import ids
from pkpdsim.zonation.render import lobule_bands

__all__ = ["LobuleGeometry", "lobule_geometry", "zone_targets"]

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
