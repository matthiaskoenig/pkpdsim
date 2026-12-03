"""The setup drawing of a perfusion circuit, read from the files of the factory.

The factory of a machine perfusion model writes the technical drawing of its
circuit and what its regions open next to the model
(`pkpdsim.perfusion.create_archive(..., setup=True)`, or
`pkpdsim.perfusion.drawing.write_setup` alone):

- `<sid>_setup.svg`, the drawing (`pkpdsim.perfusion.drawing.setup_drawing`);
- `<sid>_setup.json`, the sidecar of the drawing (`SETUP_FORMAT`): the regions
  of the drawing, the knobs of every region with their targets, units, ranges
  and defaults (`pkpdsim.perfusion.drawing.setup_knobs`), the targets a panel
  computes from the knobs (`derived`, `pkpdsim.perfusion.drawing.setup_derived`)
  and the knob whose value a region prints beside its part (`values`,
  `SETUP_VALUES`).

The elements of the drawing follow the knobs of the drawing
(`sbmlsim.panel_drawing`, see `pkpdsim.perfusion.drawing`), and the knobs of a
model which a drawing does not have follow it by `SetupBindings`: the oxygen
carrier tints the perfusate of the reservoir and a protocol of medium changes
shows the mark of a change at the reservoir (`bind_model_knobs`).

`read_setup_figure` builds the `SetupFigure` of an app from these two files,
which `pkpdsim.perfusion.drawing.setup_figure` builds from the definition and
the flat model: the same figure, knobs and derived targets. A model package
builds its app at import, so the reader is cheap: it parses a JSON file and
imports nothing but `sbmlsim.panel`, no libsbml model is read and no units of
the model are derived, and it needs no definition of the model, whose module
may import the model package itself (its adopted fits).
"""

import html
import json
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Final

from sbmlsim.panel import AppFigure, Knob

__all__ = [
    "FLOW_PER_G",
    "SETUP_FORMAT",
    "SETUP_VALUES",
    "TEMPERATURE_UNIT",
    "SetupBindings",
    "SetupFigure",
    "append_knobs",
    "bind_element",
    "bind_model_knobs",
    "read_setup_figure",
    "setup_files",
]

FLOW_PER_G: Final = "flow_per_g"
"""The id of the knob of the pump: the flow per g of the organ, from which
`setup_derived` computes the pump flow `Q_pump` with the mass of the organ."""
TEMPERATURE_UNIT: Final = "°C"
"""The unit of the knob of the temperature, see `setup_knobs`: degrees Celsius,
which the service of sbmlsim reads into `T`, a reading on the Celsius scale
held as a step of a kelvin, so 37 °C sets `T` to 37."""
SETUP_VALUES: Final[Mapping[str, str]] = {
    "pump": FLOW_PER_G,
    "heat_exchanger": "temperature",
    "reservoir": "perfusate_volume",
    "oxygenator": "inflow_po2",
}
"""The knob whose value a region prints beside its part, by the region."""
CARRIER_ELEMENT: Final = "reservoir-carrier"
"""The id of the tint of the perfusate of the reservoir by an oxygen carrier,
which the drawing draws transparent and `SetupBindings.carrier` binds."""
MEDIUM_ELEMENT: Final = "reservoir-medium"
"""The id of the mark of a medium change at the reservoir, which the drawing
draws hidden and `SetupBindings.medium` binds."""
CARRIER_SPAN: Final = (0.0, 10.0)
"""The heme of an oxygen carrier (mM) over which the tint of the perfusate goes
from transparent to opaque: whole blood holds about 9 mM of heme, so a
perfusate of erythrocytes at the hematocrit of blood is nearly opaque, and one
of a few mM (a hematocrit of 7 to 18 %) is tinted."""

SETUP_FORMAT: Final = "pkpdsim-setup/1"
"""The format of the sidecar `<sid>_setup.json` of a setup drawing, its key
`format`; the reader refuses any other."""


@dataclass(frozen=True)
class SetupFigure:
    """The drawing of a circuit as a control panel and what its panels need.

    Attributes:
        figure: the figure of the app, whose regions open their knobs and
            print the value of the knob of `SETUP_VALUES` beside their part.
        knobs: the knobs of all regions, which the panels of every page that
            shows the figure declare.
        derived: the targets these panels compute from the knobs, the
            `derived` of their `PanelSimulation` (`setup_derived`); empty for
            knobs without the flow per g.
    """

    figure: AppFigure
    knobs: tuple[Knob, ...]
    derived: Mapping[str, str]


@dataclass(frozen=True)
class SetupBindings:
    """The knobs of a model which elements of the setup drawing follow.

    The drawing binds its own knobs (`pkpdsim.perfusion.drawing`); a model
    which adds knobs to its regions (`knobs` of `setup_figure` and
    `read_setup_figure`) names the knobs of these meanings, which the drawing
    cannot know by their ids:

    Attributes:
        carrier: the id of the knob of the heme of an oxygen carrier of the
            perfusate in mM, which tints the perfusate of the reservoir from
            transparent at 0 to opaque at 10 mM (`CARRIER_SPAN`); none
            without.
        medium: the id of the choice knob of a protocol of medium changes,
            whose choices `changes` show the mark of a medium change at the
            reservoir; none without.
        changes: the values of the choices of `medium` which are protocols
            with changes, at least one with `medium`.
    """

    carrier: str | None = None
    medium: str | None = None
    changes: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        """Keep the changes as a tuple of floats and check them.

        Raises:
            ValueError: for changes without a medium knob and for a medium
                knob without changes.
        """
        object.__setattr__(
            self, "changes", tuple(float(value) for value in self.changes)
        )
        if self.medium is None and self.changes:
            raise ValueError(
                f"The changes {list(self.changes)} of the setup drawing need the "
                f"knob of the medium changes."
            )
        if self.medium is not None and not self.changes:
            raise ValueError(
                f"The knob of the medium changes '{self.medium}' of the setup "
                f"drawing needs the values of its choices with changes."
            )


def bind_element(svg: str, element: str, attributes: Mapping[str, str]) -> str:
    """Set attributes of the element of an id of a drawing.

    An attribute the element has is replaced, any other appended to its tag.

    Args:
        svg: the drawing.
        element: the id of the element.
        attributes: the attributes by their names.

    Returns:
        The drawing.

    Raises:
        ValueError: for a drawing without one element of the id.
    """
    pattern = re.compile(rf'<[A-Za-z]+\b[^>]*\sid="{re.escape(element)}"[^>]*>')
    found = pattern.findall(svg)
    if len(found) != 1:
        raise ValueError(
            f"The drawing has {len(found)} elements of the id '{element}', not one."
        )
    (tag,) = found
    closing = "/>" if tag.endswith("/>") else ">"
    head = tag[: -len(closing)].rstrip()
    for name, value in attributes.items():
        head = re.sub(rf'\s{re.escape(name)}="[^"]*"', "", head)
        head += f' {name}="{html.escape(value, quote=True)}"'
    return svg.replace(tag, head + closing, 1)


def _number(value: float) -> str:
    """Write a number of a binding, without a trailing `.0`."""
    return f"{value:g}"


def bind_model_knobs(
    svg: str, knobs: Sequence[Knob], bindings: SetupBindings | None
) -> str:
    """Bind the elements of the drawing which follow knobs of a model.

    The tint of the perfusate (`CARRIER_ELEMENT`) follows the oxygen carrier
    by its opacity and the mark of a medium change (`MEDIUM_ELEMENT`) is shown
    at the protocols with changes (`sbmlsim.panel_drawing`); both are drawn at
    the defaults of their knobs, which a drawing shows as a file.

    Args:
        svg: the setup drawing.
        knobs: the knobs of all regions.
        bindings: the knobs of the model the elements follow, none without.

    Returns:
        The drawing.

    Raises:
        ValueError: for a knob of the bindings which is no knob of a region, a
            carrier which is no range knob in mM, a medium knob which is no
            choice knob and a value of its changes which is no value of its
            choices.
    """
    if bindings is None:
        return svg
    by_id = {knob.id: knob for knob in knobs}

    def knob(id: str, meaning: str) -> Knob:
        if id not in by_id:
            raise ValueError(
                f"The knob '{id}' of the {meaning} of the setup drawing is no knob "
                f"of its regions {sorted(by_id)}."
            )
        return by_id[id]

    if bindings.carrier is not None:
        carrier = knob(bindings.carrier, "oxygen carrier")
        if carrier.kind != "range" or carrier.unit != "mM":
            raise ValueError(
                f"The knob of the oxygen carrier '{carrier.id}' of the setup drawing "
                f"is a {carrier.kind} knob in '{carrier.unit}', not a range knob of "
                f"the heme in mM."
            )
        low, high = CARRIER_SPAN
        share = min(1.0, max(0.0, (carrier.default - low) / (high - low)))
        svg = bind_element(
            svg,
            CARRIER_ELEMENT,
            {
                "opacity": _number(round(share, 3)),
                "data-bind": carrier.id,
                "data-bind-opacity": f"{_number(low)}:{_number(high)}",
            },
        )
    if bindings.medium is not None:
        medium = knob(bindings.medium, "medium changes")
        choices = {choice.value for choice in medium.choices}
        unknown = sorted(set(bindings.changes) - choices)
        if medium.kind != "choice" or unknown:
            raise ValueError(
                f"The knob of the medium changes '{medium.id}' of the setup drawing "
                f"is no choice knob of the changes {list(bindings.changes)}; its "
                f"choices are {sorted(choices)}."
            )
        svg = bind_element(
            svg,
            MEDIUM_ELEMENT,
            {
                "display": "inline" if medium.default in bindings.changes else "none",
                "data-bind": medium.id,
                "data-bind-show": " ".join(_number(v) for v in bindings.changes),
            },
        )
    return svg


def setup_files(output_dir: Path, sid: str) -> tuple[Path, Path]:
    """Get the files of the setup drawing of a model.

    Args:
        output_dir: the directory of the model.
        sid: the id of the perfusion definition.

    Returns:
        The drawing `<sid>_setup.svg` and its sidecar `<sid>_setup.json`.
    """
    return output_dir / f"{sid}_setup.svg", output_dir / f"{sid}_setup.json"


def assemble_setup(
    svg: str,
    regions: Sequence[str],
    knobs: Mapping[str, Sequence[Knob]],
    derived: Mapping[str, str],
    weight: str,
    printed: Mapping[str, str],
    *,
    title: str,
    credit: str,
    bindings: SetupBindings | None = None,
) -> SetupFigure:
    """Assemble the setup figure from the drawing, its knobs and the derived targets.

    The one assembly of `setup_figure` and `read_setup_figure`, so both give
    the same figure.

    Args:
        svg: the drawing.
        regions: the regions of the drawing, which the knobs are of.
        knobs: the knobs by the region.
        derived: the derived targets of the knobs of `setup_knobs`, which
            hold when the knobs have the flow per g.
        weight: the id of the knob of the weight of the organ.
        printed: the knob whose value a region prints beside its part, by the
            region, `SETUP_VALUES`; a region prints it when it opens it.
        title: the title of the figure.
        credit: the source of the drawing.
        bindings: the knobs of the model which elements of the drawing
            follow (`bind_model_knobs`), none without.

    Returns:
        The setup figure.

    Raises:
        ValueError: for a knob of a region the drawing does not have, for
            knobs with the flow per g but without the weight of the organ,
            from which the pump flow is computed, and for bindings of knobs
            which are not knobs of the regions or of other kinds
            (`bind_model_knobs`).
    """
    unknown = sorted(set(knobs) - set(regions))
    if unknown:
        raise ValueError(
            f"The knobs of the drawing are of the regions {unknown}, which the "
            f"drawing does not have; its regions are {list(regions)}."
        )
    opened = {region: tuple(k.id for k in group) for region, group in knobs.items()}
    flat = tuple(knob for group in knobs.values() for knob in group)
    present = {knob.id for knob in flat}
    if FLOW_PER_G in present and weight not in present:
        raise ValueError(
            f"The knobs of the drawing have the flow per g '{FLOW_PER_G}' "
            f"without the weight '{weight}' of the organ, from which the pump "
            f"flow is computed."
        )
    values = {
        region: knob
        for region, knob in printed.items()
        if knob in opened.get(region, ())
    }
    figure = AppFigure(
        svg=bind_model_knobs(svg, flat, bindings),
        title=title,
        credit=credit,
        panels={},
        knobs=opened,
        values=values,
    )
    return SetupFigure(
        figure=figure,
        knobs=flat,
        derived=dict(derived) if FLOW_PER_G in present else {},
    )


def setup_payload(
    svg_name: str,
    regions: Sequence[str],
    knobs: Mapping[str, Sequence[Knob]],
    derived: Mapping[str, str],
    weight: str,
) -> dict[str, Any]:
    """Get the content of the sidecar of a setup drawing, see `read_setup_figure`.

    Args:
        svg_name: the file name of the drawing, next to the sidecar.
        regions: the regions of the drawing.
        knobs: the knobs of `setup_knobs` by the region.
        derived: the targets computed from the knobs (`setup_derived`).
        weight: the id of the knob of the weight of the organ.

    Returns:
        The content, which `json.dumps` writes.
    """
    opened = {region: tuple(k.id for k in group) for region, group in knobs.items()}
    return {
        "format": SETUP_FORMAT,
        "svg": svg_name,
        "regions": list(regions),
        "weight": weight,
        "knobs": {
            region: [
                knob.model_dump(mode="json", exclude_defaults=True) for knob in group
            ]
            for region, group in knobs.items()
        },
        "derived": dict(derived),
        "values": {
            region: knob
            for region, knob in SETUP_VALUES.items()
            if knob in opened.get(region, ())
        },
    }


def append_knobs(
    drawn: Mapping[str, Sequence[Knob]], knobs: Mapping[str, Sequence[Knob]] | None
) -> dict[str, tuple[Knob, ...]]:
    """Append the knobs of a model to the knobs of the drawing, by the region.

    The one meaning of `knobs` of `pkpdsim.perfusion.drawing.setup_figure` and
    `read_setup_figure`: the knobs of a model follow the knobs of the drawing
    of their region, and a region whose drawing has no knobs follows the
    regions with knobs, in the order of `knobs`.

    Args:
        drawn: the knobs of the drawing by the region (`setup_knobs`).
        knobs: the knobs of the model by the region, none without.

    Returns:
        The knobs of every region.

    Raises:
        ValueError: for a knob of the model whose id a knob of the drawing has.
    """
    regions = {region: tuple(group) for region, group in drawn.items()}
    own = {knob.id for group in regions.values() for knob in group}
    for region, group in (knobs or {}).items():
        twice = sorted(own & {knob.id for knob in group})
        if twice:
            raise ValueError(
                f"The further knobs {twice} of the region '{region}' have the "
                f"ids of knobs of the drawing."
            )
        regions[region] = (*regions.get(region, ()), *group)
    return regions


def read_setup_figure(
    path: Path,
    *,
    title: str = "Setup",
    credit: str = "",
    knobs: Mapping[str, Sequence[Knob]] | None = None,
    bindings: SetupBindings | None = None,
) -> SetupFigure:
    """Read the setup drawing of a model as the figure of an app.

    Reads the sidecar `<sid>_setup.json` and the drawing it names next to it,
    which the factory writes (`create_archive(..., setup=True)`), and gives
    what `pkpdsim.perfusion.drawing.setup_figure` gives for the definition and
    its flat model: the figure, the knobs of all regions and the derived
    targets. A panel of a page which shows the figure declares `knobs` and
    computes `derived` (`PanelSimulation(..., derived=setup.derived)`).

    Args:
        path: the sidecar `<sid>_setup.json`.
        title: the title of the figure.
        credit: the source of the drawing, none without.
        knobs: the knobs of the model by the region, appended to the knobs
            of the drawing of the region (`append_knobs`, as
            `pkpdsim.perfusion.drawing.setup_figure` appends them), e.g. a
            carrier of oxygen of an extension of the model at the `oxygenator`
            or the donor of the organ at the organ.
        bindings: the knobs of the model which elements of the drawing
            follow (`SetupBindings`), none without.

    Returns:
        The figure, the knobs of all regions and the derived targets.

    Raises:
        ValueError: for a sidecar of another format, for a knob of a region
            the drawing does not have, for a further knob whose id a knob of
            the drawing has, and for bindings of knobs which are not knobs of
            the regions or of other kinds (`bind_model_knobs`).
    """
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("format") != SETUP_FORMAT:
        raise ValueError(
            f"'{path}' is no sidecar of a setup drawing of the format "
            f"'{SETUP_FORMAT}' (format '{payload.get('format')}'); the factory "
            f"of the model writes it again."
        )
    svg = (path.parent / payload["svg"]).read_text(encoding="utf-8")
    regions: dict[str, tuple[Knob, ...]] = {
        region: tuple(Knob.model_validate(knob) for knob in group)
        for region, group in payload["knobs"].items()
    }
    return assemble_setup(
        svg,
        payload["regions"],
        append_knobs(regions, knobs),
        payload["derived"],
        payload["weight"],
        payload["values"],
        title=title,
        credit=credit,
        bindings=bindings,
    )
