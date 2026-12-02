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

`read_setup_figure` builds the `SetupFigure` of an app from these two files,
which `pkpdsim.perfusion.drawing.setup_figure` builds from the definition and
the flat model: the same figure, knobs and derived targets. A model package
builds its app at import, so the reader is cheap: it parses a JSON file and
imports nothing but `sbmlsim.panel`, no libsbml model is read and no units of
the model are derived, and it needs no definition of the model, whose module
may import the model package itself (its adopted fits).
"""

import json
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
    "SetupFigure",
    "append_knobs",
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

    Returns:
        The setup figure.

    Raises:
        ValueError: for a knob of a region the drawing does not have and for
            knobs with the flow per g but without the weight of the organ,
            from which the pump flow is computed.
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
        svg=svg,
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

    Returns:
        The figure, the knobs of all regions and the derived targets.

    Raises:
        ValueError: for a sidecar of another format, for a knob of a region
            the drawing does not have, and for a further knob whose id a knob
            of the drawing has.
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
    )
