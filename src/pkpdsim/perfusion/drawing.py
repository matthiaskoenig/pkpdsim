"""The technical drawing of the circuit of a machine perfusion, a control panel of an app.

`setup_drawing` draws the circuit of a `PerfusionDefinition` as a schematic in
the manner of a piping diagram, laid out from left to right in the order of
the flow: the reservoir, the pump, the membrane oxygenator with its gas
inflow, the heat exchanger, the inflow sampling port, the organ chamber with
the organ, and back from the chamber by the outflow sampling port into the
reservoir, with the bile of a liver or the urine of a kidney collected beside
the chamber. The circuit of a definition has no bubble trap
(`pkpdsim.perfusion.definition.Circuit`), so none is drawn. The drawing is a
chart of the spec `figure/1` of sbmlsim-core rendered to SVG by its renderer
as a drawing (`Chart(..., drawing=True)`, no paper, no title, the size of the
drawing), thin strokes and arrows on the tubing in the direction of the flow.

Every part is one element of the SVG whose `data-element` is its region id
(`setup_regions`: `reservoir`, `pump`, `oxygenator`, `heat_exchanger`,
`inflow`, the organ `liver`, `kidney` or `organ`, `outflow` and `bile` or
`urine`), the group of its symbol and its label (`plot.group`), which an app clicks
(`sbmlsim.panel.AppFigure`): `setup_knobs` gives the knobs of the regions,
parameters of the flat model, and `setup_figure` the figure of an app whose
regions open them and print the value of one beside the part. The outlines
and the labels are drawn in `currentColor`, the colour of the text of the
page, and the drawing has no paper of its own, so it reads in a light and a
dark scheme; only the organ, the perfusate and the bile or urine carry
colours of their own, which both schemes keep legible. `write_setup` writes
the drawing and its knobs next to the model, the files from which
`pkpdsim.perfusion.setup.read_setup_figure` reads the figure of `setup_figure`
cheaply, at the import of a model package.

The elements of the drawing follow the knobs of its regions
(`sbmlsim.panel_drawing`, which sbmlsim-web applies by the style of the
element whenever a knob of the page changes, no script in the drawing):

- the housing of the heat exchanger, `heat_exchanger-housing`, is filled on a
  ramp over the temperature, blue at 1 °C to red at 37 °C;
- the inflow tubing from the oxygenator to the organ, `tubing-2` to
  `tubing-4`, is stroked on a ramp over the pO2 of the inflow, the dark red of
  venous blood at 0 kPa to the bright red of arterial blood at 80 kPa;
- the rotor of the roller pump, `pump-rotor`, turns with the flow per g, one
  turn in four seconds at 1 ml/min/g, faster with more flow and stopped at 0;
- the perfusate in the reservoir, `reservoir-contents`, is filled up to the
  perfusate volume, from empty at 0 to full at the upper end of its knob.

The knobs of a model which elements follow are named by
`pkpdsim.perfusion.setup.SetupBindings`: the tint of the perfusate by an
oxygen carrier, `reservoir-carrier`, and the mark of a medium change above the
reservoir, `reservoir-medium`, which the drawing draws transparent and hidden.
A ramp of a colour has a variant for a dark scheme of the page. The drawing
is drawn at the values of the definition, the defaults of its knobs, which is
what it shows as a file (the documentation, the archive) and before a page
applies the state of its knobs.
"""

import contextlib
import itertools
import json
import math
import re
from collections.abc import Callable, Mapping, Sequence
from contextlib import AbstractContextManager
from dataclasses import dataclass
from pathlib import Path
from typing import Final, Literal

import numpy as np
from sbmlsim.panel import AppFigure, Knob
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.units import Quantity, UnitsInformation
from sbmlsim_core.chart import CURRENT_COLOR
from sbmlutils.native import inspect_sbml

from pkpdsim.perfusion import ids
from pkpdsim.perfusion.definition import KidneyOrgan, LiverOrgan, PerfusionDefinition
from pkpdsim.perfusion.setup import (
    CARRIER_ELEMENT,
    FLOW_PER_G,
    MEDIUM_ELEMENT,
    SETUP_VALUES,
    TEMPERATURE_UNIT,
    SetupBindings,
    SetupFigure,
    append_knobs,
    assemble_setup,
    bind_element,
    setup_files,
    setup_payload,
)

__all__ = [
    "FLOW_PER_G",
    "PHONE_WIDTH",
    "SETUP_VALUES",
    "TEMPERATURE_UNIT",
    "SetupBindings",
    "SetupFigure",
    "setup_derived",
    "setup_drawing",
    "setup_figure",
    "setup_knobs",
    "setup_regions",
    "write_setup",
]

Point = tuple[float, float]
"""A point of the drawing in pixels, `y` downwards as in the SVG."""

_INK: Final = CURRENT_COLOR
"""The colour of the outlines and the labels, `currentColor`, which the renderer
writes as is into the SVG: the drawing takes the colour of the text of its page."""
_WIDTH: Final = 446.0
"""The width of the drawing in pixels. Its texts (`_LABEL`) are at least 11
pixels high, the readability floor of sbmlsim-web, at `PHONE_WIDTH`, the width
the app of a model gives the drawing on a phone of 390 pixels. The labels of
neighbouring parts, and the values an app prints above the parts at every value
its knobs print (e.g. `2.85 ml/min/g` of the pump, `37.5 °C` of the heat
exchanger, `1000 ml` of the reservoir), keep at least eight pixels from the
labels and lines of the other parts: the pump between the reservoir and the
oxygenator, whose housing is as narrow as its label is wide, the labels of the
oxygenator and the heat exchanger below the tubing, and the label of the inflow
at the height of the note of the gas, above the value of the heat exchanger."""
_HEIGHT: Final = 214.0
"""The height of the drawing in pixels."""
_LABEL: Final = 14.5
"""The font size of every text of the drawing, also of the values an app prints
beside the parts (sbmlsim-web writes a value in the size of the first label of
its part): drawn `PHONE_WIDTH` pixels wide every text is at least 11 pixels
high."""
PHONE_WIDTH: Final = 343.0
"""The width of the drawing in the app of a model on a phone of 390 pixels, in
pixels, measured in the app of the machine perfusion model of pkdb_models
(sbmlsim-web 0.11, a browser with a scroll bar; 358 pixels without one)."""
_LINE: Final = 1.2
"""The width of an outline."""
_TUBE: Final = 1.4
"""The width of the tubing."""
_HEAD: Final = (7.0, 3.2)
"""The length and the half width of an arrow on the tubing."""
_TINT: Final = 0.06
"""The opacity of the fill of a housing in the colour of the text."""
_PERFUSATE: Final = "#4a90d9"
"""The colour of the perfusate in the reservoir."""
_ORGAN: Final = "#a8553a"
"""The colour of the organ."""
_EXCRETION: Final = {"bile": "#3f9142", "urine": "#c99a16"}
"""The colour of the bile and of the urine."""
_CARRIER: Final = "#a3171f"
"""The colour of the tint of the perfusate by an oxygen carrier, the red of
blood, opaque at the heme of whole blood (`setup.CARRIER_SPAN`)."""

Stops = tuple[tuple[float, str], ...]
"""The stops of a colour ramp: the values of a knob, ascending, and their colours."""

_TEMPERATURE_RAMP: Final[Stops] = ((1.0, "#3a78c9"), (37.0, "#d1462f"))
"""The fill of the heat exchanger over the temperature (°C): blue at 1 °C to red
at 37 °C."""
_TEMPERATURE_RAMP_DARK: Final[Stops] = ((1.0, "#6fa8f0"), (37.0, "#ff7b63"))
"""The fill of the heat exchanger on a dark scheme."""
_HEAT_TINT: Final = 0.35
"""The opacity of the fill of the heat exchanger, which shows its colour."""
_OXYGEN_RAMP: Final[Stops] = ((0.0, "#6b1d2a"), (80.0, "#e0242e"))
"""The stroke of the inflow tubing over the pO2 of the inflow (kPa): the dark red of
venous blood at 0 kPa to the bright red of arterial blood at 80 kPa."""
_OXYGEN_RAMP_DARK: Final[Stops] = ((0.0, "#b0505e"), (80.0, "#ff5a5a"))
"""The stroke of the inflow tubing on a dark scheme, lighter, so the venous end
reads on a dark page."""
_INFLOW_TUBE: Final = 2.0
"""The width of the inflow tubing, wider than the tubing of the ink, so its colour
reads."""
_ROTATION: Final = (1.0, 4.0)
"""The flow per g (ml/min/g) and the seconds of a turn of the rotor of the pump at
it: the period is inversely proportional to the flow."""
_INFLOW_TUBING: Final = ("tubing-2", "tubing-3", "tubing-4")
"""The tubing from the oxygenator to the organ, at the pO2 of the inflow."""
_CONTENTS: Final = "reservoir-contents"
"""The id of the group of the perfusate and its tint, filled up to the perfusate
volume."""

_F: Final = 104.0
"""The height of the forward tubing, from the reservoir to the organ."""
_R: Final = 170.0
"""The height of the return tubing, from the organ chamber to the reservoir."""
_LABELS: Final = 135.0
"""The height of the labels of the parts on the forward tubing."""
_RESERVOIR: Final = (20.0, 50.0, 44.0, 70.0)
"""The vessel of the reservoir: left, top, width and height."""
_PUMP: Final = (118.5, 15.0)
"""The centre x and the radius of the pump."""
_OXYGENATOR: Final = (173.0, 36.0, 36.0)
"""The housing of the oxygenator: left, width and height, centred on the tubing."""
_GAS: Final = 50.0
"""The top of the gas inflow of the oxygenator, below the note of the gas."""
_HEAT: Final = (254.0, 40.0, 36.0)
"""The housing of the heat exchanger: left, width and height."""
_INFLOW: Final = 324.0
"""The x of the inflow sampling port."""
_CHAMBER: Final = (352.0, 58.0, 80.0, 92.0)
"""The organ chamber: left, top, width and height."""
_ORGAN_SIZE: Final = (60.0, 40.0)
"""The width and the height of the organ."""
_DRAIN: Final = 372.0
"""The x of the drain of the organ chamber into the return tubing."""
_OUTFLOW: Final = 324.0
"""The x of the outflow sampling port."""
_LEFT: Final = 4.0
"""The x of the return tubing left of the reservoir."""
_PORT: Final = (12.0, 4.0)
"""The length of the stub of a sampling port and the radius of its cap."""
_COLLECTOR: Final = (414.0, 158.0, 14.0, 28.0)
"""The collector of the bile or the urine: centre x, top, width and height."""


@dataclass(frozen=True)
class _Organ:
    """The organ of a definition as it is drawn."""

    region: str
    """The region id and the label of the organ."""
    excretion: Literal["bile", "urine"] | None
    """What the organ secretes into a collector, none for a generic organ."""


def _organ(definition: PerfusionDefinition) -> _Organ:
    """Get the region of the organ of a definition and its excretion."""
    organ = definition.organ
    if isinstance(organ, LiverOrgan):
        return _Organ("liver", "bile")
    if isinstance(organ, KidneyOrgan):
        return _Organ("kidney", "urine")
    return _Organ("organ", None)


@dataclass(frozen=True)
class _State:
    """The values of the knobs at which the drawing is drawn, their defaults."""

    temperature: float
    """The temperature (°C)."""
    po2: float
    """The pO2 of the inflow (kPa)."""
    volume: float
    """The perfusate volume (ml)."""
    volume_max: float
    """The upper end of the knob of the perfusate volume (ml), a full reservoir."""


def _state(definition: PerfusionDefinition) -> _State:
    """Get the values of the knobs of the drawing in the definition, their defaults.

    The model of a definition holds the values of the definition, which the
    knobs read from it (`setup_knobs`).
    """
    reservoir = definition.circuit.reservoir.value
    (volume,) = (spec for spec in _specs(definition) if spec.region == "reservoir")
    return _State(
        temperature=definition.temperature.value,
        po2=definition.perfusate.o2_target_kpa.value,
        volume=reservoir,
        volume_max=max(volume.bounds[1], reservoir),
    )


def _linear(channel: float) -> float:
    """Get the linear value of a channel of sRGB."""
    if channel <= 0.04045:
        return channel / 12.92
    return ((channel + 0.055) / 1.055) ** 2.4


def _encoded(channel: float) -> float:
    """Get the channel of sRGB of a linear value, clamped to the gamut."""
    channel = min(1.0, max(0.0, channel))
    if channel <= 0.0031308:
        return 12.92 * channel
    return 1.055 * channel ** (1.0 / 2.4) - 0.055


def _oklab(colour: str) -> tuple[float, float, float]:
    """Get the OKLab of a colour `#rrggbb` (Ottosson 2020)."""
    r, g, b = (_linear(int(colour[i : i + 2], 16) / 255.0) for i in (1, 3, 5))
    lms = (
        0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b,
        0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b,
        0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b,
    )
    l_, m_, s_ = (math.copysign(abs(c) ** (1.0 / 3.0), c) for c in lms)
    return (
        0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
        1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
        0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_,
    )


def _srgb(lab: tuple[float, float, float]) -> str:
    """Get the colour `#rrggbb` of an OKLab."""
    lightness, a, b = lab
    l_ = lightness + 0.3963377774 * a + 0.2158037573 * b
    m_ = lightness - 0.1055613458 * a - 0.0638541728 * b
    s_ = lightness - 0.0894841775 * a - 1.2914855480 * b
    l3, m3, s3 = l_**3, m_**3, s_**3
    rgb = (
        4.0767416621 * l3 - 3.3077115913 * m3 + 0.2309699292 * s3,
        -1.2684380046 * l3 + 2.6097574011 * m3 - 0.3413193965 * s3,
        -0.0041960863 * l3 - 0.7034186147 * m3 + 1.7076147010 * s3,
    )
    return "#" + "".join(f"{round(_encoded(c) * 255.0):02x}" for c in rgb)


def _ramp_colour(stops: Stops, value: float) -> str:
    """Get the colour of a value on a ramp, as sbmlsim-web draws it.

    The colour between the two stops around the value mixed in OKLab, and the
    colour of the first or the last stop outside of them
    (`sbmlsim.panel_drawing`), so the drawing is drawn at the default of a
    knob as a page draws it.
    """
    (first, low_colour), (last, high_colour) = stops[0], stops[-1]
    if value <= first:
        return low_colour
    if value >= last:
        return high_colour
    index = next(i for i, (at, _) in enumerate(stops) if at >= value)
    (low, low_colour), (high, high_colour) = stops[index - 1], stops[index]
    share = (value - low) / (high - low)
    (l1, a1, b1), (l2, a2, b2) = _oklab(low_colour), _oklab(high_colour)
    return _srgb(
        (l1 + share * (l2 - l1), a1 + share * (a2 - a1), b1 + share * (b2 - b1))
    )


def _stops(stops: Stops) -> str:
    """Write the stops of a ramp as the value of a binding, `value:colour;...`."""
    return ";".join(f"{value:g}:{colour}" for value, colour in stops)


def setup_regions(definition: PerfusionDefinition) -> tuple[str, ...]:
    """Get the region ids of the parts of the drawing of a circuit.

    Args:
        definition: the perfusion.

    Returns:
        The region ids in the order of the flow: `reservoir`, `pump`,
        `oxygenator`, `heat_exchanger`, `inflow`, the organ (`liver`,
        `kidney` or `organ` for a generic organ), `outflow`, and the
        collector of the bile of a liver (`bile`) or of the urine of a
        kidney (`urine`).
    """
    organ = _organ(definition)
    parts = ("reservoir", "pump", "oxygenator", "heat_exchanger", "inflow")
    excretion = () if organ.excretion is None else (organ.excretion,)
    return (*parts, organ.region, "outflow", *excretion)


class _Sketch:
    """The plot of the drawing, in pixels with `y` downwards."""

    def __init__(self, plot: ChartPlot, regions: Sequence[str]) -> None:
        self.plot = plot
        self.regions = tuple(regions)

    def _group(self, id: str) -> AbstractContextManager[object]:
        """Get the group of the region of an element, `<region>-...`, if any.

        The elements of a part are drawn in one group of the SVG whose
        `data-element` is the region id, so a region holds its symbol and its
        label, which a reader of the app clicks.
        """
        for region in self.regions:
            if id.startswith(f"{region}-"):
                return self.plot.group(region)
        return contextlib.nullcontext()

    def _points(self, points: Sequence[Point]) -> list[tuple[float, float]]:
        """Get the points in the coordinates of the plot, `y` upwards."""
        return [(float(x), _HEIGHT - float(y)) for x, y in points]

    def shape(
        self,
        id: str,
        rings: Sequence[Sequence[Point]],
        *,
        fill: str = _INK,
        opacity: float = _TINT,
        line: bool = True,
        width: float = _LINE,
    ) -> None:
        """Draw closed rings, outlined in the ink and filled with a tint."""
        with self._group(id):
            self.plot.polygon(
                [self._points(ring) for ring in rings],
                id=id,
                color=_INK,
                fill=fill,
                fill_opacity=opacity,
                line="solid" if line else "none",
                width=width,
            )

    def line(
        self,
        id: str,
        points: Sequence[Point],
        *,
        color: str = _INK,
        width: float = _TUBE,
    ) -> None:
        """Draw an open line."""
        xs, ys = zip(*self._points(points), strict=True)
        with self._group(id):
            self.plot.curve(xs, ys, id=id, color=color, width=width)

    def text(
        self,
        id: str,
        point: Point,
        text: str,
        *,
        size: float = _LABEL,
        anchor: Literal["start", "middle", "end"] = "middle",
    ) -> None:
        """Write a text centred on its height at a point."""
        ((x, y),) = self._points([point])
        with self._group(id):
            self.plot.text(x, y, text, id=id, anchor=anchor, size=size, color=_INK)


def _arc(center: Point, radius: float, start: float, end: float, n: int) -> list[Point]:
    """Get the points of an arc, the angles in degrees clockwise on the screen."""
    angles = np.deg2rad(np.linspace(start, end, n))
    return [
        (center[0] + radius * math.cos(a), center[1] + radius * math.sin(a))
        for a in angles
    ]


def _rounded(
    left: float, top: float, width: float, height: float, r: float
) -> list[Point]:
    """Get the ring of a rectangle with rounded corners."""
    right, bottom = left + width, top + height
    return [
        *_arc((right - r, top + r), r, 270.0, 360.0, 7),
        *_arc((right - r, bottom - r), r, 0.0, 90.0, 7),
        *_arc((left + r, bottom - r), r, 90.0, 180.0, 7),
        *_arc((left + r, top + r), r, 180.0, 270.0, 7),
    ]


def _circle(center: Point, radius: float) -> list[Point]:
    """Get the ring of a circle."""
    return _arc(center, radius, 0.0, 360.0, 61)[:-1]


def _head(tip: Point, direction: Point) -> list[Point]:
    """Get the triangle of an arrow head at its tip, pointing in a direction."""
    dx, dy = direction
    norm = math.hypot(dx, dy)
    ux, uy = dx / norm, dy / norm
    length, half = _HEAD
    bx, by = tip[0] - length * ux, tip[1] - length * uy
    return [tip, (bx - half * uy, by + half * ux), (bx + half * uy, by - half * ux)]


def _middle(start: Point, end: Point) -> list[Point]:
    """Get the head of an arrow in the middle of a straight run of tubing."""
    direction = (end[0] - start[0], end[1] - start[1])
    norm = math.hypot(*direction)
    shift = _HEAD[0] / 2.0 / norm
    tip = (
        (start[0] + end[0]) / 2.0 + shift * direction[0],
        (start[1] + end[1]) / 2.0 + shift * direction[1],
    )
    return _head(tip, direction)


def _smooth(points: Sequence[Point], n: int = 8) -> list[Point]:
    """Get a closed Catmull-Rom spline through points, `n` points per span."""
    out: list[Point] = []
    k = len(points)
    for i in range(k):
        p0, p1, p2, p3 = (np.asarray(points[(i + j - 1) % k]) for j in range(4))
        for t in np.linspace(0.0, 1.0, n, endpoint=False):
            point = 0.5 * (
                2.0 * p1
                + (p2 - p0) * t
                + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t**2
                + (3.0 * p1 - p0 - 3.0 * p2 + p3) * t**3
            )
            out.append((float(point[0]), float(point[1])))
    return out


_LIVER: Final = (
    (-0.50, -0.20),
    (-0.30, -0.46),
    (0.02, -0.50),
    (0.32, -0.40),
    (0.50, -0.20),
    (0.38, -0.04),
    (0.14, 0.10),
    (-0.10, 0.34),
    (-0.34, 0.50),
    (-0.48, 0.24),
)
"""The outline of a liver in units of its width and height around its centre:
the right lobe on the left of the drawing, tapering into the left lobe."""
_KIDNEY: Final = (
    (0.0, -0.50),
    (0.36, -0.42),
    (0.50, -0.10),
    (0.46, 0.22),
    (0.22, 0.46),
    (-0.12, 0.48),
    (-0.44, 0.32),
    (-0.30, 0.08),
    (-0.30, -0.08),
    (-0.44, -0.32),
    (-0.14, -0.48),
)
"""The outline of a kidney, a bean whose hilum faces the inflow."""


def _organ_ring(region: str, center: Point) -> list[Point]:
    """Get the outline of the organ, a liver, a kidney or an ellipse."""
    width, height = _ORGAN_SIZE
    if region == "organ":
        return [
            (
                center[0] + width / 2.0 * math.cos(a),
                center[1] + height / 2.0 * math.sin(a),
            )
            for a in np.linspace(0.0, 2.0 * math.pi, 64, endpoint=False)
        ]
    outline = _LIVER if region == "liver" else _KIDNEY
    return _smooth(
        [(center[0] + x * width, center[1] + y * height) for x, y in outline]
    )


def _entry(ring: Sequence[Point], y: float) -> float:
    """Get the leftmost x at which a ring crosses a height."""
    crossings = [
        a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
        for a, b in zip(ring, [*ring[1:], ring[0]], strict=True)
        if (a[1] - y) * (b[1] - y) <= 0.0 and a[1] != b[1]
    ]
    return min(crossings)


def _rotor(center: Point, angle: float) -> list[Point]:
    """Get the rotor of a roller pump: two rollers on a bar through the centre.

    One open line around the first roller, through the centre to the second
    and around it, symmetric about the centre, so the centre of its box is
    the centre of the pump, around which it turns (`data-bind-speed`).
    """
    distance, radius = 8.5, 3.0
    ux, uy = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    first = (center[0] + distance * ux, center[1] + distance * uy)
    second = (center[0] - distance * ux, center[1] - distance * uy)
    return [
        *_arc(first, radius, angle + 180.0, angle + 540.0, 41),
        *_arc(second, radius, angle, angle + 360.0, 41),
    ]


def _draw(sketch: _Sketch, organ: _Organ, state: _State) -> None:
    """Draw the circuit at the defaults of its knobs: the tubing first, then the parts."""
    left, top, width, height = _RESERVOIR
    right = left + width
    pump_x, pump_r = _PUMP
    oxy_left, oxy_width, oxy_height = _OXYGENATOR
    heat_left, heat_width, heat_height = _HEAT
    c_left, c_top, c_width, c_height = _CHAMBER
    c_bottom = c_top + c_height
    organ_center = (c_left + c_width / 2.0, _F)
    organ_ring = _organ_ring(organ.region, organ_center)
    # the tubing ends inside the outline of the organ, which covers its end
    organ_left = _entry(organ_ring, _F) + 1.5
    entry = top + 0.52 * height

    # the tubing between the parts, with an arrow in the direction of the flow
    runs: list[tuple[Point, Point]] = [
        ((right, _F), (pump_x - pump_r, _F)),
        ((pump_x + pump_r, _F), (oxy_left, _F)),
        ((oxy_left + oxy_width, _F), (heat_left, _F)),
        ((heat_left + heat_width, _F), (_INFLOW, _F)),
    ]
    heads = [_middle(a, b) for a, b in runs]
    runs.append(((_INFLOW, _F), (organ_left, _F)))
    returns = [
        (_DRAIN, c_bottom),
        (_DRAIN, _R),
        (_LEFT, _R),
        (_LEFT, entry),
        (left, entry),
    ]
    heads += [
        _middle(returns[0], returns[1]),
        _middle((_OUTFLOW, _R), returns[2]),
        # below the labels of the parts, which reach down to the reservoir
        _middle(returns[2], (_LEFT, _LABELS + 12.0)),
    ]
    oxygen = _ramp_colour(_OXYGEN_RAMP, state.po2)
    for k, (a, b) in enumerate(runs):
        if f"tubing-{k}" in _INFLOW_TUBING:
            # the perfusate at the pO2 of the inflow, from the oxygenator on
            sketch.line(f"tubing-{k}", [a, b], color=oxygen, width=_INFLOW_TUBE)
        else:
            sketch.line(f"tubing-{k}", [a, b])
    sketch.line("tubing-return", returns)
    sketch.shape("tubing-arrows", heads, opacity=1.0, width=0.6)

    # the reservoir: a vessel with the perfusate, which fills the vessel up to
    # the perfusate volume (the group `_CONTENTS` of `_bound`), and its tint by
    # an oxygen carrier, transparent without one
    vessel = _rounded(left, top, width, height, 7.0)
    sketch.shape(
        "reservoir-perfusate", [vessel], fill=_PERFUSATE, opacity=0.22, line=False
    )
    sketch.shape(CARRIER_ELEMENT, [vessel], fill=_CARRIER, opacity=0.0, line=False)
    sketch.shape("reservoir-vessel", [vessel], opacity=0.0)
    # the mark of a medium change, fresh perfusate poured into the reservoir,
    # hidden without a protocol of changes; inside the vessel, below the value
    # an app prints above the reservoir, in the ink, which reads on the
    # perfusate and on its tint
    x = left + width / 2.0
    sketch.shape(
        MEDIUM_ELEMENT,
        [
            [
                (x - 2.0, top + 5.0),
                (x + 2.0, top + 5.0),
                (x + 2.0, top + 14.0),
                (x + 5.5, top + 14.0),
                (x, top + 22.0),
                (x - 5.5, top + 14.0),
                (x - 2.0, top + 14.0),
            ]
        ],
        opacity=1.0,
        line=False,
    )
    # a pixel right of the middle of the vessel, away from the return tubing
    sketch.text("reservoir-label", (left + width / 2.0 + 1.0, _LABELS), "reservoir")

    # the roller pump: a casing with its rotor, which turns with the flow
    center = (pump_x, _F)
    sketch.shape("pump-casing", [_circle(center, pump_r)])
    sketch.line("pump-rotor", _rotor(center, -45.0), width=_LINE)
    sketch.text("pump-label", (pump_x, _LABELS), "pump")

    # the oxygenator: a housing with its membrane and the gas flowing in
    oxy_top = _F - oxy_height / 2.0
    oxy_x = oxy_left + oxy_width / 2.0
    sketch.line(
        "oxygenator-gas",
        [(oxy_x, _GAS), (oxy_x, oxy_top - _HEAD[0] + 1.0)],
        width=_LINE,
    )
    sketch.shape(
        "oxygenator-housing",
        [
            [
                (oxy_left, oxy_top),
                (oxy_left + oxy_width, oxy_top),
                (oxy_left + oxy_width, oxy_top + oxy_height),
                (oxy_left, oxy_top + oxy_height),
            ],
            _head((oxy_x, oxy_top), (0.0, 1.0)),
        ],
    )
    sketch.line(
        "oxygenator-membrane",
        [(oxy_left, oxy_top + oxy_height), (oxy_left + oxy_width, oxy_top)],
        width=0.9,
    )
    sketch.text("oxygenator-label", (oxy_x, _LABELS), "oxygenator")
    # the note of the gas above its inflow, a part of the oxygenator, so an app
    # prints the value of the oxygenator above it
    sketch.text("oxygenator-gas-label", (oxy_x, _GAS - 10.0), "O\u2082 + CO\u2082")

    # the heat exchanger: a housing with the coil of its water
    heat_top = _F - heat_height / 2.0
    heat_x = heat_left + heat_width / 2.0
    sketch.shape(
        "heat_exchanger-housing",
        [_rounded(heat_left, heat_top, heat_width, heat_height, 4.0)],
        fill=_ramp_colour(_TEMPERATURE_RAMP, state.temperature),
        opacity=_HEAT_TINT,
    )
    turns = 4
    coil = [
        (
            heat_left + 6.0 + i * (heat_width - 12.0) / (2 * turns),
            heat_top + (8.0 if i % 2 else heat_height - 8.0),
        )
        for i in range(2 * turns + 1)
    ]
    sketch.line("heat_exchanger-coil", coil, width=0.9)
    sketch.text("heat_exchanger-label", (heat_x, _LABELS), "heat")
    sketch.text("heat_exchanger-label2", (heat_x, _LABELS + 16.0), "exchanger")

    # the sampling ports: a stub with a cap, the inflow above the tubing, its
    # label at the height of the note of the gas, above the value an app prints
    # over the heat exchanger, and the outflow below it
    stub, cap = _PORT
    port = _GAS
    sketch.line("inflow-stub", [(_INFLOW, _F), (_INFLOW, port + 2 * cap)], width=_LINE)
    sketch.shape("inflow-port", [_circle((_INFLOW, port + cap), cap)])
    sketch.text("inflow-label", (_INFLOW, port - 10.0), "inflow")

    # the bile of a liver or the urine of a kidney into its collector
    if organ.excretion is not None:
        color = _EXCRETION[organ.excretion]
        x, c_top_, c_w, c_h = _COLLECTOR
        sketch.line(
            f"{organ.excretion}-line",
            [(x, organ_center[1]), (x, c_top_)],
            color=color,
            width=_LINE,
        )
        sketch.shape(
            f"{organ.excretion}-collector",
            [_rounded(x - c_w / 2.0, c_top_, c_w, c_h, 4.0)],
            opacity=0.0,
        )
        sketch.shape(
            f"{organ.excretion}-content",
            [
                _rounded(
                    x - c_w / 2.0 + 2.0,
                    c_top_ + c_h * 0.45,
                    c_w - 4.0,
                    c_h * 0.55 - 2.0,
                    2.5,
                )
            ],
            fill=color,
            opacity=0.7,
            line=False,
        )
        sketch.text(
            f"{organ.excretion}-label",
            (x, _R + stub + 2 * cap + 10.0),
            organ.excretion,
        )

    # the organ in its chamber
    sketch.shape(
        f"{organ.region}-chamber",
        [_rounded(c_left, c_top, c_width, c_height, 9.0)],
        opacity=0.0,
    )
    sketch.shape(
        f"{organ.region}-shape",
        [organ_ring],
        fill=_ORGAN,
        opacity=0.9,
        width=0.9,
    )
    sketch.text(
        f"{organ.region}-label", (organ_center[0] - 8.0, c_bottom - 16.5), organ.region
    )

    sketch.line("outflow-stub", [(_OUTFLOW, _R), (_OUTFLOW, _R + stub)], width=_LINE)
    sketch.shape("outflow-port", [_circle((_OUTFLOW, _R + stub + cap), cap)])
    sketch.text("outflow-label", (_OUTFLOW, _R + stub + 2 * cap + 10.0), "outflow")


def _hidden(length: float) -> ChartAxis:
    """Get an axis from 0 to a length in pixels which draws nothing."""
    return ChartAxis(
        min=0.0,
        max=length,
        label_visible=False,
        ticks_visible=False,
        tick_marks_visible=False,
        line_visible=False,
    )


def _chart(organ: _Organ, regions: Sequence[str], state: _State) -> Chart:
    """Get the chart of the drawing at one pixel a unit, a group per part.

    A chart of `drawing=True` has no paper and no title and is cropped to its
    plot, which is exactly the size of the drawing, since its axes draw
    nothing.
    """
    chart = Chart(_WIDTH, _HEIGHT, thinning=None, drawing=True)
    plot = chart.plot(x=_hidden(_WIDTH), y=_hidden(_HEIGHT), legend=False)
    _draw(_Sketch(plot, regions), organ, state)
    return chart


def _element(svg: str, element: str) -> tuple[int, int]:
    """Get the span of the group of an element of the chart in its SVG.

    The renderer writes an element as `<g class="sbmlsim-element ..."
    data-element="<element>">` around one group of its marks, its paths or
    its text.
    """
    found = list(
        re.finditer(
            rf'<g class="sbmlsim-element[^"]*" data-element="{re.escape(element)}">'
            r"<g [^>]*>.*?</g></g>",
            svg,
        )
    )
    if len(found) != 1:
        raise ValueError(f"The drawing has {len(found)} elements '{element}', not one.")
    return found[0].span()


def _identify(svg: str, element: str) -> str:
    """Give the first path of an element of the chart its id, the element id.

    The first path of a polygon is its fill, of a line the line itself.
    """
    start, end = _element(svg, element)
    path = svg.index("<path ", start, end)
    return f'{svg[: path + 5]} id="{element}"{svg[path + 5 :]}'


def _wrap(svg: str, elements: Sequence[str], id: str) -> str:
    """Wrap consecutive elements of the chart into a group of an id."""
    spans = [_element(svg, element) for element in elements]
    for (_, end), (start, _) in itertools.pairwise(spans):
        if end != start:
            raise ValueError(f"The elements {list(elements)} are not consecutive.")
    start, end = spans[0][0], spans[-1][1]
    return f'{svg[:start]}<g id="{id}">{svg[start:end]}</g>{svg[end:]}'


def _bound(svg: str, state: _State) -> str:
    """Bind the elements of the drawing to the knobs of its regions, see the module.

    The perfusate and its tint are one group, filled up to the perfusate
    volume, which the drawing shows at its default as a clip of the group, as
    sbmlsim-web clips it (`clip-path: inset(...)`); the tint and the mark of a
    medium change get their ids, which `pkpdsim.perfusion.setup.SetupBindings`
    binds.
    """
    bound = (
        *_INFLOW_TUBING,
        "heat_exchanger-housing",
        "pump-rotor",
        CARRIER_ELEMENT,
        MEDIUM_ELEMENT,
    )
    for element in bound:
        svg = _identify(svg, element)
    svg = _wrap(svg, ("reservoir-perfusate", CARRIER_ELEMENT), _CONTENTS)
    for element in _INFLOW_TUBING:
        svg = bind_element(
            svg,
            element,
            {
                "data-bind": "inflow_po2",
                "data-bind-stroke": _stops(_OXYGEN_RAMP),
                "data-bind-stroke-dark": _stops(_OXYGEN_RAMP_DARK),
            },
        )
    svg = bind_element(
        svg,
        "heat_exchanger-housing",
        {
            "data-bind": "temperature",
            "data-bind-fill": _stops(_TEMPERATURE_RAMP),
            "data-bind-fill-dark": _stops(_TEMPERATURE_RAMP_DARK),
        },
    )
    value, seconds = _ROTATION
    svg = bind_element(
        svg,
        "pump-rotor",
        {"data-bind": FLOW_PER_G, "data-bind-speed": f"{value:g}:{seconds:g}"},
    )
    share = min(1.0, max(0.0, state.volume / state.volume_max))
    top = round((1.0 - share) * 100.0, 2)
    svg = bind_element(
        svg,
        _CONTENTS,
        {
            "style": f"clip-path: inset({top:g}% 0 0 0)",
            "data-bind": "perfusate_volume",
            "data-bind-level": f"0:{state.volume_max:g}",
        },
    )
    return bind_element(svg, MEDIUM_ELEMENT, {"display": "none"})


def setup_drawing(
    definition: PerfusionDefinition, *, title: str = "Setup", credit: str = ""
) -> AppFigure:
    """Get the technical drawing of the circuit of a perfusion, the figure of an app.

    Args:
        definition: the perfusion, whose organ the chamber holds.
        title: the title of the figure.
        credit: the source of the drawing, none without.

    Returns:
        The figure of the drawing (`AppFigure.svg`), whose parts are the
        groups of the region ids of `setup_regions`, and no panels or knobs
        of its regions, see `setup_figure`. Its elements follow the knobs
        of `setup_knobs` (see the module), which every page that shows the
        drawing owns, and it is drawn at their values in the definition.
    """
    organ = _organ(definition)
    state = _state(definition)
    svg = _bound(_chart(organ, setup_regions(definition), state).svg(), state)
    return AppFigure(svg=svg, title=title, credit=credit, panels={})


@dataclass(frozen=True)
class _KnobSpec:
    """A knob of a region: its id, label, target, unit, bounds, default and icon.

    `default` reads the value of the knob from the quantities of the model,
    which `quantity(sid)` gives in the units of the model, and the units of
    the model. `icon` is the icon the web app draws left of the label of the
    knob (`sbmlsim.panel.KNOB_ICONS`), none where no icon names what the knob
    changes.
    """

    region: str
    id: str
    label: str
    target: str | None
    unit: str
    bounds: tuple[float, float]
    default: Callable[[Callable[[str], Quantity], UnitsInformation], Quantity]
    icon: str | None


#: the icon of the knob of the weight of an organ, by the region of the organ;
#: a generic organ has none
_ORGAN_ICONS: Final = {"liver": "liver", "kidney": "kidney"}


def _nice(value: float, *, up: bool) -> float:
    """Round a positive value to one significant digit, up or down."""
    if value <= 0.0:
        return 0.0
    scale = 10.0 ** math.floor(math.log10(value))
    digits = value / scale
    rounded = math.ceil(digits - 1e-9) if up else math.floor(digits + 1e-9)
    return float(rounded * scale)


def _weight(definition: PerfusionDefinition) -> str:
    """Get the id of the knob of the mass of the organ."""
    return f"{_organ(definition).region}_weight"


def _specs(definition: PerfusionDefinition) -> tuple[_KnobSpec, ...]:
    """Get the knobs of the regions of a perfusion, see `setup_knobs`."""
    organ = _organ(definition)
    mass_id = ids.mass(definition.organ.key)
    mass = definition.organ.mass.value
    reservoir = definition.circuit.reservoir.value

    def own(
        target: str,
    ) -> Callable[[Callable[[str], Quantity], UnitsInformation], Quantity]:
        """Read a knob from the value of its target."""
        return lambda quantity, _: quantity(target)

    def temperature(
        quantity: Callable[[str], Quantity], units: UnitsInformation
    ) -> Quantity:
        """Read the temperature: the model holds the number of its degrees Celsius."""
        return units.quantity(quantity(ids.TEMPERATURE).magnitude, TEMPERATURE_UNIT)

    return (
        _KnobSpec(
            "pump",
            FLOW_PER_G,
            "flow per g",
            None,
            "ml/min/g",
            (0.0, 5.0),
            lambda quantity, _: quantity(ids.Q_PUMP) / quantity(mass_id),
            "pump",
        ),
        _KnobSpec(
            "heat_exchanger",
            "temperature",
            "temperature",
            ids.TEMPERATURE,
            TEMPERATURE_UNIT,
            (4.0, 40.0),
            temperature,
            "temperature",
        ),
        _KnobSpec(
            "reservoir",
            "perfusate_volume",
            "perfusate volume",
            ids.volume(ids.RESERVOIR),
            "ml",
            (_nice(0.1 * reservoir, up=False), _nice(2.0 * reservoir, up=True)),
            own(ids.volume(ids.RESERVOIR)),
            None,
        ),
        _KnobSpec(
            "oxygenator",
            "inflow_po2",
            "inflow pO₂",
            ids.O2_TARGET,
            "kPa",
            (0.0, 95.0),
            own(ids.O2_TARGET),
            "oxygen",
        ),
        _KnobSpec(
            organ.region,
            _weight(definition),
            f"{organ.region} weight",
            mass_id,
            "g",
            (_nice(0.5 * mass, up=False), _nice(2.0 * mass, up=True)),
            own(mass_id),
            _ORGAN_ICONS.get(organ.region),
        ),
    )


def _constants(
    model_sbml: Path, targets: Sequence[str]
) -> tuple[dict[str, float], UnitsInformation]:
    """Get the values and the units of the quantities of a model which a knob sets.

    A knob sets the initial value of its target: a constant, or a state whose
    rate a rate rule gives (the reservoir of a kidney, which loses the water
    of the urine), which then changes from the value of the knob. A target
    which an assignment rule or an initial assignment computes has no initial
    value of its own, so no knob sets it.

    The units are those sbmlsim reads of the model
    (`UnitsInformation.from_sbml`, which derives the unit of a kinetic law
    only when it is read, 0.05 s on the flat model of the machine perfusion
    of pkdb_models of 2014 reactions).

    Args:
        model_sbml: the flat model.
        targets: the parameters and compartments.

    Returns:
        The value of every target in the unit of the model, and the units of
        the targets with the unit ids of the model.

    Raises:
        ValueError: for a target which is no parameter or compartment of the
            model, which an assignment rule or an initial assignment computes,
            or which declares no unit.
    """
    try:
        model = inspect_sbml(model_sbml)
    except ValueError as exc:
        raise ValueError(f"'{model_sbml}' is no SBML model.") from exc
    parameters = {p["id"]: p for p in model["parameters"]}
    compartments = {c["id"]: c for c in model["compartments"]}
    computed = {a["symbol"] for a in model["assignments"]}
    computed.update(r["variable"] for r in model["rules"] if r["kind"] == "assignment")
    values: dict[str, float] = {}
    for target in targets:
        if target in parameters:
            element = parameters[target]
            value = element["value"]
        elif target in compartments:
            element = compartments[target]
            value = element["size"]
        else:
            raise ValueError(
                f"The model '{model_sbml.name}' has no parameter or compartment "
                f"'{target}', a target of a knob of the drawing of its circuit."
            )
        if target in computed:
            raise ValueError(
                f"'{target}' of the model '{model_sbml.name}' is computed, so a "
                f"knob cannot set it."
            )
        if not element.get("units"):
            raise ValueError(
                f"'{target}' of the model '{model_sbml.name}' declares no unit, "
                f"so a knob in the unit of an experimenter cannot set it."
            )
        values[target] = value
    return values, UnitsInformation.from_sbml(model_sbml)


def _settable(definition: PerfusionDefinition) -> tuple[str, ...]:
    """Get the quantities of the model which the knobs set, directly or derived."""
    return (
        ids.Q_PUMP,
        ids.TEMPERATURE,
        ids.volume(ids.RESERVOIR),
        ids.O2_TARGET,
        ids.mass(definition.organ.key),
    )


def setup_knobs(
    definition: PerfusionDefinition, model_sbml: Path
) -> dict[str, tuple[Knob, ...]]:
    """Get the knobs of the regions of the drawing of a circuit.

    Every knob sets the initial value of a quantity of the flat model of the
    definition which neither an assignment rule nor an initial assignment
    computes (a constant, or the state of a rate rule) and starts at its value
    in the model, in the unit of an
    experimenter which the service of sbmlsim converts into the unit of the
    model, by a factor, and the temperature as a reading on the Celsius scale:

    - `pump`: `flow_per_g` (`FLOW_PER_G`), the flow per g of the organ in
      ml/min/g, from 0 (the pump stopped) to 5 ml/min/g, above the flows of a
      normothermic perfusion of a rat liver (1 to 3 ml/min/g). It has no
      target: a panel computes the pump flow `Q_pump` from it and the mass of
      the organ by the formula of `setup_derived`, so the flow per g holds
      when a reader changes the weight of the organ;
    - `heat_exchanger`: `temperature`, the temperature `T` in °C
      (`TEMPERATURE_UNIT`), from 4 °C (a hypothermic perfusion) to 40 °C. The
      model holds the number of its degrees Celsius as a step of a kelvin
      (`OrganUnits.delta_degC`, as SBML has no unit of an offset), and the service of
      sbmlsim reads a knob in °C on such a target as a reading on the Celsius
      scale (`sbmlsim.serve.runner.knob_conversion`): 37 °C sets `T` to 37,
      not to the 310.15 kelvin of an absolute temperature, see
      `pkpdsim.perfusion.experiment.temperature_quantities`;
    - `reservoir`: `perfusate_volume`, the volume of the reservoir `V_res` in
      ml, from a tenth to twice the reservoir of the definition; the volume at
      the start for a kidney, whose rate rule takes the water of the urine
      from the reservoir;
    - `oxygenator`: `inflow_po2`, the pO2 the oxygenator sets in the inflow,
      `pO2_target`, in kPa, from 0 (no oxygenation) to 95 kPa (carbogen of
      95 % oxygen at the pressure of the air); the oxygen carrier of the
      perfusion library is `none` only, so no knob of a carrier is a
      default;
    - the organ (`liver`, `kidney`, `organ`): `<organ>_weight`, the mass of
      the organ `M_<organ>` in g, from half to twice the mass of the
      definition.

    The bounds are rounded to one significant digit and widened to hold the
    value of the model. A knob names the icon of what it changes
    (`sbmlsim.panel.KNOB_ICONS`): `pump` the flow per g, `temperature` the
    temperature, `oxygen` the inflow pO2 and `liver` or `kidney` the weight of
    the organ; the perfusate volume and the weight of a generic organ have
    none, as no icon names them.

    Args:
        definition: the perfusion.
        model_sbml: the flat model of the definition.

    Returns:
        The knobs by the region, in the order above.

    Raises:
        ValueError: for a quantity the knobs set which is no parameter or
            compartment of the model, or which an assignment rule or an
            initial assignment computes.
    """
    return _knobs(definition, *_constants(model_sbml, _settable(definition)))


def _knobs(
    definition: PerfusionDefinition,
    values: Mapping[str, float],
    units: UnitsInformation,
) -> dict[str, tuple[Knob, ...]]:
    """Get the knobs of the regions from the constants of the model, see `setup_knobs`."""

    def quantity(sid: str) -> Quantity:
        return units.quantity(values[sid], units[sid])

    knobs: dict[str, tuple[Knob, ...]] = {}
    for spec in _specs(definition):
        default = spec.default(quantity, units).to(spec.unit)
        value = float(f"{default.magnitude:.12g}")
        low, high = spec.bounds
        knob = Knob(
            id=spec.id,
            label=spec.label,
            target=spec.target,
            unit=spec.unit,
            min=min(low, value),
            max=max(high, value),
            default=value,
            icon=spec.icon,
        )
        knobs[spec.region] = (*knobs.get(spec.region, ()), knob)
    return knobs


def setup_derived(definition: PerfusionDefinition, model_sbml: Path) -> dict[str, str]:
    """Get the targets a panel with the knobs of the drawing computes from them.

    Args:
        definition: the perfusion.
        model_sbml: the flat model of the definition.

    Returns:
        The formula of the pump flow `Q_pump` in the unit of the model, the
        flow per g (`FLOW_PER_G`, ml/min/g) times the weight of the organ
        (`<organ>_weight`, g) times the factor into the unit of `Q_pump`
        (l/min: 0.001), the `derived` of the `PanelSimulation` of a panel
        which declares the knobs of `setup_knobs`.
    """
    return _derived(definition, _constants(model_sbml, (ids.Q_PUMP,))[1])


def _derived(
    definition: PerfusionDefinition, units: UnitsInformation
) -> dict[str, str]:
    """Get the derived targets from the units of the model, see `setup_derived`."""
    per_g = units.quantity(1.0, "ml/min/g") * units.quantity(1.0, "g")
    factor = float(f"{per_g.to(units[ids.Q_PUMP]).magnitude:.12g}")
    return {ids.Q_PUMP: f"{FLOW_PER_G} * {_weight(definition)} * {factor:.12g}"}


def setup_figure(
    definition: PerfusionDefinition,
    model_sbml: Path,
    *,
    title: str = "Setup",
    credit: str = "",
    knobs: Mapping[str, Sequence[Knob]] | None = None,
    bindings: SetupBindings | None = None,
) -> SetupFigure:
    """Get the drawing of a circuit as a control panel, the figure of an app.

    A panel of a page which shows the figure declares `knobs` and computes
    `derived` (`PanelSimulation(..., derived=setup.derived)`). It reads the
    constants of the model the knobs set and draws the circuit; a model
    package which builds its app at import reads the same figure from the
    files of its factory instead (`write_setup`,
    `pkpdsim.perfusion.setup.read_setup_figure`).

    Args:
        definition: the perfusion.
        model_sbml: the flat model of the definition.
        title: the title of the figure.
        credit: the source of the drawing, none without.
        knobs: the knobs of the model by the region, appended to the knobs
            of the drawing of the region (`setup_knobs`,
            `pkpdsim.perfusion.setup.append_knobs`, as `read_setup_figure`
            appends them), e.g. a carrier of oxygen of an extension of its
            model at the `oxygenator` or the donor of the organ at the organ.
        bindings: the knobs of the model which elements of the drawing
            follow, the oxygen carrier and the medium changes
            (`pkpdsim.perfusion.setup.SetupBindings`), none without.

    Returns:
        The figure, the knobs of all regions and the derived targets.

    Raises:
        ValueError: for a knob of a region the drawing does not have, for a
            knob of the model whose id a knob of the drawing has, for a
            quantity the knobs set which is no parameter or compartment of the
            model or which is computed, and for bindings of knobs which are no
            knobs of the regions or of other kinds.
    """
    values, units = _constants(model_sbml, _settable(definition))
    return assemble_setup(
        setup_drawing(definition).svg,
        setup_regions(definition),
        append_knobs(_knobs(definition, values, units), knobs),
        _derived(definition, units),
        _weight(definition),
        SETUP_VALUES,
        title=title,
        credit=credit,
        bindings=bindings,
    )


def write_setup(
    definition: PerfusionDefinition, model_sbml: Path, output_dir: Path | None = None
) -> tuple[Path, Path]:
    """Write the setup drawing of a circuit and its sidecar next to its model.

    The files from which `pkpdsim.perfusion.setup.read_setup_figure` reads
    the figure of `setup_figure` without the definition and the model, at the
    import of a model package (`create_archive(..., setup=True)` writes them):

    - `<sid>_setup.svg`, the drawing (`setup_drawing`);
    - `<sid>_setup.json`, its sidecar (`pkpdsim.perfusion.setup.SETUP_FORMAT`):
      the regions of the drawing, the knobs of `setup_knobs` by the region
      (target, unit, range, default), the targets computed from them
      (`setup_derived`), the id of the knob of the weight of the organ and the
      knob whose value a region prints (`SETUP_VALUES`).

    Args:
        definition: the perfusion.
        model_sbml: the flat model of the definition.
        output_dir: the directory of the files, the directory of the model
            without.

    Returns:
        The drawing and its sidecar.

    Raises:
        ValueError: for a constant the knobs set which is no constant
            parameter or compartment of the model (`setup_knobs`).
    """
    values, units = _constants(model_sbml, _settable(definition))
    directory = model_sbml.parent if output_dir is None else output_dir
    directory.mkdir(parents=True, exist_ok=True)
    svg_path, json_path = setup_files(directory, definition.sid)
    svg_path.write_text(setup_drawing(definition).svg, encoding="utf-8")
    payload = setup_payload(
        svg_path.name,
        setup_regions(definition),
        _knobs(definition, values, units),
        _derived(definition, units),
        _weight(definition),
    )
    json_path.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return svg_path, json_path
