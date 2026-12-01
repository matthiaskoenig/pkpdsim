"""The lobule as the renderer draws it: its polygons element and the paths of the SVG.

`draw_lobule` colours no band in python: the spec carries the values and the
scale of one `polygons` element, and sbmlsim-core fills every polygon with the
colour of its value. A test of a colour therefore reads the SVG, where every
polygon is one path `<path fill-rule="evenodd" data-polygon="<id>">` in the
group `data-element="<element id>"` of its element.
"""

import re
from dataclasses import dataclass
from typing import Any

import numpy as np
from sbmlsim.plot.chart import Chart

_TOKENS = re.compile(
    r'<svg class="sbmlsim-plot" data-plot="[^"]+" x="(?P<px>[^"]+)" y="(?P<py>[^"]+)"'
    r'|<g class="sbmlsim-element sbmlsim-polygons" data-element="(?P<element>[^"]+)">'
    r'(?:<g transform="translate\((?P<tx>[^ ]+) (?P<ty>[^)]+)\)">)?'
    r'|<path d="(?P<d>[^"]*)" fill="(?P<fill>[^"]*)" fill-rule="evenodd"'
    r'[^>]*data-polygon="(?P<polygon>[^"]+)"'
)
"""The tokens of the SVG which place and fill a polygon: the plot, the element, the path."""


@dataclass(frozen=True)
class Drawn:
    """A polygon of the SVG: its fill and its rings in pixels of the figure."""

    fill: str
    rings: list[np.ndarray]


def polygons_element(plot: dict[str, Any]) -> dict[str, Any]:
    """The one `polygons` element of the spec of a plot, the bands of its lobule."""
    (element,) = [e for e in plot["elements"] if e["kind"] == "polygons"]
    return element


def element_rings(element: dict[str, Any]) -> list[list[np.ndarray]]:
    """The rings of every polygon of an element, in data coordinates."""
    return [
        [np.asarray(ring, dtype=float) for ring in rings] for rings in element["rings"]
    ]


def _rings(d: str, offset: np.ndarray) -> list[np.ndarray]:
    """The rings of the path data `M x y L x y ... Z`, moved by an offset."""
    rings = []
    for part in d.split("M")[1:]:
        numbers = [float(v) for v in re.split(r"[LZ ]+", part.strip()) if v]
        rings.append(np.asarray(numbers).reshape(-1, 2) + offset)
    return rings


def drawn(chart: Chart) -> dict[str, dict[str, Drawn]]:
    """The polygons the renderer draws, by the id of their element and their own id."""
    found: dict[str, dict[str, Drawn]] = {}
    plot = element = np.zeros(2)
    current: dict[str, Drawn] = {}
    for token in _TOKENS.finditer(chart.svg()):
        if token["px"] is not None:
            plot = np.array([float(token["px"]), float(token["py"])])
        elif token["element"] is not None:
            shift = (float(token["tx"]), float(token["ty"])) if token["tx"] else (0, 0)
            element = plot + np.asarray(shift, dtype=float)
            current = found.setdefault(token["element"], {})
        else:
            current[token["polygon"]] = Drawn(
                token["fill"], _rings(token["d"], element)
            )
    return found


def fills(chart: Chart, element: str) -> dict[str, str]:
    """The fill of every polygon of an element, by the id of the polygon."""
    return {pid: polygon.fill for pid, polygon in drawn(chart)[element].items()}


def in_ring(ring: np.ndarray, point: tuple[float, float]) -> bool:
    """Whether a point lies inside a ring, by the crossings of a ray to the right."""
    x, y = point
    xs, ys = ring[:, 0], ring[:, 1]
    xn, yn = np.roll(xs, -1), np.roll(ys, -1)
    crossing = (ys > y) != (yn > y)
    at = xs + (y - ys) * (xn - xs) / np.where(yn == ys, 1.0, yn - ys)
    return bool(np.count_nonzero(crossing & (x < at)) % 2)


def polygon_at(element: dict[str, Any], point: tuple[float, float]) -> str:
    """The id of the one polygon of an element which holds a point (data coordinates).

    The rings of a band of the lobule are its wedges, which only touch, so a
    point on the edge two wedges share lies in the band.
    """
    held = [
        pid
        for pid, rings in zip(
            element["polygon_ids"], element_rings(element), strict=True
        )
        if any(in_ring(ring, point) for ring in rings)
    ]
    assert len(held) == 1, f"{point} lies in {len(held)} polygons"
    return held[0]
