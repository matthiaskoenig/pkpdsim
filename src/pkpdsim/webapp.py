"""The default web app of a model: pages of its doses, diseases, populations and scans.

The factory of a model writes its web app with its models (`sbmlsim.webapp`,
`sbmlsim.project.Project.create_models`). A model which declares its own
panels and app shows them; every other model of pkpdsim shows the app of
`default_app`, which is built from what the model and its simulation
experiments state, so it needs nothing written by hand:

- the readouts: one small panel per output which the experiments with data
  compare with their studies, the observables of their fit mappings
  (`READOUTS` at most, the most compared first), in the house units
  (`house_unit`: a concentration in uM, an amount in umol, a rate in umol/hr),
  labelled by the names of their entities with the names of the substances in
  place of their ids (`_named`);
- the page `dose`: a knob of the dose of every route and substance the
  experiments with data dose (`PODOSE_<s>`, `IVDOSE_<s>`, ... of
  `DOSE_TARGETS`, `DOSE_KNOBS` at most, the most studied first), a range from
  0 to the largest studied dose with the studied doses as its stops (labelled
  to 3 significant digits), the most studied dose of the first route as its
  default;
- the page `protocol`: the doses repeated by a dosing protocol
  (`sbmlsim.panel.PanelDosing`), a choice of the interval (a single dose,
  once, twice or three times daily, `INTERVALS`) and the days of the dosing,
  over `PROTOCOL_DAYS` days;
- a page per disease the model is studied in, the subjects of its studies
  (`pkpdsim.metadata.Health` of the metadata of the fit mappings) or a scan
  of its parameter: the classes of the renal function, of liver cirrhosis and
  of heart failure as a choice knob, the classes its experiments simulate (the
  maps `renal_map`, `cirrhosis_map` and `cardiac_map` of the base of its
  experiments, e.g. the renal functions of the classes of the GFR at the
  healthy GFR of the model) on the parameter of the model
  (`f_renal_function` or `KI__f_renal_function`, `CP_severity` or
  `f_cirrhosis`, `HF_severity` or `f_cardiac_function`);
- a page per population the model is studied in whose studies compare a
  readout of their own (`health_<health>`, e.g.
  `health_differentiated_thyroid_cancer`): the subjects of a health of the
  metadata of the fit mappings other than healthy and not reported
  (`GENERAL_HEALTH`), whose most compared readouts (`READOUTS` at most) include
  one which is none of the readouts of every page, e.g. the thyroglobulin and
  the tumour size of patients with a thyroid cancer, which a few studies
  compare while the PK of many fills the readouts of every page. The page
  shows these readouts, the readouts of every page only where the population
  compares them, under the doses of the page `protocol` once daily over the
  longest simulation of the experiments of the population, in whole days
  rounded up (at most `MAX_END`);
- a page per other scan of the scan experiments of the model (their
  `scan_map`, e.g. the body weight) as a range knob over the scanned range.

Every knob names the icon of what it changes (`sbmlsim.panel.KNOB_ICONS`),
which the web app draws left of its label: `pill` a dose, `clock` the
interval and the days of the dosing, `kidney`, `liver` and `heart` the classes
of the diseases, `blood-flow` the ligation of a vessel of a lobe and `scalpel`
its resection, and the knob of a scan the icon of its parameter
(`SCAN_ICONS`, e.g. `body-weight` the body weight and `food` a meal); a scan
of another parameter has none.

Every page shows the readouts as small panels (`AppPage.size`) under the
knobs it shares, the dose knobs on every page, and the app names the variants
of the model (the builds of the sexes), which a reader switches between. The
pages come in the order of this list, the page of the lobes of the liver of a
model with lobes before the scans, and the pages of the populations the most
compared first. A readout of no house unit, e.g. a ratio to the baseline, is
drawn in the unit of the model, and a dimensionless one under its name alone.
"""

from __future__ import annotations

import contextlib
import json
import logging
import math
import re
import statistics
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Final

import libsbml
from pint.errors import PintError
from sbmlsim.panel import (
    MAX_CURVES,
    MAX_END,
    MAX_GRID,
    MAX_POINTS,
    App,
    AppPage,
    AppVariant,
    Choice,
    Knob,
    Panel,
    PanelCurve,
    PanelDosing,
    PanelSimulation,
)
from sbmlsim.panel_figure import AppFigure, panels_from_figure, restrict_to_model
from sbmlsim.units import Quantity, ureg

from pkpdsim.metadata import Health
from pkpdsim.sex import Sex

if TYPE_CHECKING:
    from sbmlsim.experiment import SimulationExperiment

    from pkpdsim.model import PKPDModel

logger = logging.getLogger(__name__)

__all__ = [
    "DOSE_KNOBS",
    "DOSE_TARGETS",
    "GENERAL_HEALTH",
    "HOUSE_UNITS",
    "INTERVALS",
    "PROTOCOL_DAYS",
    "READOUTS",
    "body_figure",
    "default_app",
    "house_unit",
    "readout_unit",
]

#: the targets of a dose of the PBPK library: the route and the substance
DOSE_TARGETS: Final = re.compile(r"^(PO|IV|SOL|IM|SC|REC|INH)DOSE_(\w+)$")
"""The parameters of a dose of a substance of a model."""

LOBE_TARGETS: Final = (
    ("g_po_", "open", "ligated", "blood-flow"),
    ("g_ha_", "open", "ligated", "blood-flow"),
    ("f_present_", "in place", "resected", "scalpel"),
)
"""The interventions on a lobe of the liver: the prefix of the parameter, the
labels of its two states, in place first, and the icon of its knob.

A lobe is portally ligated, arterially ligated or resected, which is a value
of one parameter each (`pkpdsim.pbpk.interventions`), so each is a choice of
the lobe page of an app of a model with lobes."""
SCAN_ICONS: Final = (
    (re.compile(r"^BW0?$"), "body-weight"),
    (re.compile(r"^(\w+__)?(fed|FED)(_\w+)?$"), "food"),
    (re.compile(r"^(\w+__)?f_renal_function$"), "kidney"),
    (re.compile(r"^(CP_severity|f_cirrhosis)$"), "liver"),
    (re.compile(r"^(HF_severity|f_cardiac_function)$"), "heart"),
    (re.compile(r"^(\w+__)?cyp2d6_ac$"), "gene"),
)
"""The icon of the knob of a scan, by a pattern of its parameter, the first match.

The body weight (`BW`, `BW0`), a meal (`FED`, `GU__fed`,
`GU__FED_f_absorption`), the parameters of the diseases, which a scan sets
when the model has no class map of the disease, and the CYP2D6 activity
score of a genotype (`LI__cyp2d6_ac`). The activity of a single enzyme or
transporter (`LI__f_cyp3a4`) names no icon: it stands for a genotype, an
inhibition or an induction alike.
"""
#: the routes of the dose targets as they are shown
ROUTE_LABELS: Final = {
    "PO": "oral",
    "IV": "intravenous",
    "SOL": "oral solution",
    "IM": "intramuscular",
    "SC": "subcutaneous",
    "REC": "rectal",
    "INH": "inhaled",
}
#: the most readouts of a page
READOUTS: Final = 8
#: the most dose knobs of a page
DOSE_KNOBS: Final = 3
#: the intervals of the dosing protocols, in hours, 0 a single dose
INTERVALS: Final = (
    ("single dose", 0.0),
    ("once daily", 24.0),
    ("twice daily", 12.0),
    ("three times daily", 8.0),
)
#: the days of the page `protocol`
PROTOCOL_DAYS: Final = 6
#: the output points of a page of single doses and of the page `protocol`
POINTS: Final = 300
PROTOCOL_POINTS: Final = 600
#: the output points per day of a dosing protocol longer than `PROTOCOL_DAYS`,
#: those of the page `protocol`, at most `MAX_POINTS`
POINTS_PER_DAY: Final = PROTOCOL_POINTS // PROTOCOL_DAYS
#: the health of the subjects of a study which is no population of its own
GENERAL_HEALTH: Final = frozenset({Health.HEALTHY.value, Health.NR.value})


@dataclass(frozen=True)
class _Disease:
    """A disease with the map of its classes and the parameter they set.

    Attributes:
        key: the id of its page.
        title: the title of its page.
        label: the label of its knob.
        map: the attribute of the base of the experiments of a model which
            maps a class to the value of its parameter (`renal_map`,
            `cirrhosis_map`, `cardiac_map`), the classes the experiments of
            the model use.
        targets: the parameters a map sets, the first a model has: the one of
            the PBPK library and the one of the older models.
        words: the words of the health of the subjects of a study which have it.
        icon: the icon of its knob, the organ it impairs.
    """

    key: str
    title: str
    label: str
    map: str
    targets: tuple[str, ...]
    words: tuple[str, ...]
    icon: str


#: the diseases of the models, in the order of their pages
DISEASES: Final = (
    _Disease(
        "renal",
        "Renal impairment",
        "renal function",
        "renal_map",
        ("f_renal_function", "KI__f_renal_function"),
        ("renal",),
        "kidney",
    ),
    _Disease(
        "hepatic",
        "Liver cirrhosis",
        "liver cirrhosis",
        "cirrhosis_map",
        ("CP_severity", "f_cirrhosis"),
        ("cirrhosis", "hepatic", "hepato"),
        "liver",
    ),
    _Disease(
        "cardiac",
        "Heart failure",
        "cardiac function",
        "cardiac_map",
        ("HF_severity", "f_cardiac_function"),
        ("heart failure", "cardiac"),
        "heart",
    ),
)


@dataclass(frozen=True)
class _Population:
    """The subjects of the studies of one health and what their studies state.

    Attributes:
        health: the health of the subjects (`pkpdsim.metadata.Health`), the
            value of the metadata of the fit mappings.
        readouts: the selections the fit mappings of that health compare with
            data, the most compared first.
        end: the longest end of the simulations of the experiments with a fit
            mapping of that health, in hours.
    """

    health: str
    readouts: tuple[str, ...]
    end: float


@dataclass(frozen=True)
class _Studied:
    """What the simulation experiments with data of a model state.

    Attributes:
        readouts: the selections the fit mappings compare with data, the most
            compared first.
        doses: the doses in mg of every dose target, by the target, the most
            studied target first.
        ends: the ends of the simulations which dose, in hours.
        health: the health of the subjects of the studies.
        scans: the scans of the scan experiments, the `scan_map` entries.
        base: the base class of the experiments of the model, whose maps give
            the classes of the diseases, `None` for none.
        populations: the subjects of every health other than the healthy and
            the not reported (`GENERAL_HEALTH`), the most compared first.
    """

    readouts: tuple[str, ...]
    doses: Mapping[str, tuple[float, ...]]
    ends: tuple[float, ...]
    health: frozenset[str]
    scans: tuple[Mapping[str, Any], ...]
    base: type | None
    populations: tuple[_Population, ...] = ()


def default_app(model: PKPDModel, sbml: Path) -> tuple[dict[str, Panel], App | None]:
    """Get the default panels and app of a model, see the module.

    Args:
        model: the model.
        sbml: the SBML of its default variant, which the factory just wrote.

    Returns:
        The panels by their id and the app; the panels of `Project.default_panels`
        and no app for a model whose experiments state no readout.
    """
    ids = _entities(sbml)
    studied = _studied(model, ids)
    readouts = [r for r in studied.readouts if r in ids][:READOUTS]
    if not readouts:
        logger.info(
            "The model '%s' compares no output of it with data, its app shows its species.",
            model.name,
        )
        return model.default_panels(sbml), None
    populations = _populations(studied.populations, readouts, ids)
    shown = list(dict.fromkeys([*readouts, *(r for _, rs in populations for r in rs)]))
    units = _units(sbml, shown)
    substances = _substance_names(sbml)
    labels = {r: _named(_label(sbml, r), substances) for r in shown}
    time_unit = _time_unit(sbml)
    dose_knobs = _dose_knobs(
        studied.doses,
        ids,
        {t: _label(sbml, t) for t in studied.doses},
        substances,
    )
    zero = {
        target: 0.0
        for target in sorted(ids)
        if DOSE_TARGETS.fullmatch(target)
        and target not in {k.target for k in dose_knobs}
    }
    sex = _sex(next(iter(model.variants), ""))
    end = _end(studied.ends, time_unit)
    single = PanelSimulation(end=end, points=POINTS, x_unit="hr", preinit=zero)

    pages: list[tuple[str, str, tuple[Knob, ...], PanelSimulation]] = []
    page_readouts: dict[str, Sequence[str]] = {}
    if dose_knobs:
        pages.append(("dose", "Dose", tuple(dose_knobs), single))
        pages.append(_protocol_page(dose_knobs, zero, time_unit))
    first = tuple(dose_knobs[:1])
    covered: set[str] = {str(k.target) for k in dose_knobs}
    for disease in DISEASES:
        target = next((t for t in disease.targets if t in ids), None)
        if target is None or not _studies(studied, disease, target):
            continue
        knob = _disease_knob(disease, target, studied.base, sex)
        if knob is not None:
            covered.add(target)
            pages.append((disease.key, disease.title, (knob, *first), single))
    for population, of_population in populations:
        page = _population_page(population, dose_knobs, zero, time_unit)
        page_readouts[page[0]] = of_population
        pages.append(page)
    lobe_knobs = _lobe_knobs(sbml, ids)
    if lobe_knobs:
        covered |= {str(knob.target) for knob in lobe_knobs}
        pages.append(("lobes", "Liver lobes", (*lobe_knobs, *first), single))
    for spec in studied.scans:
        knob = _scan_knob(spec, ids, covered)
        if knob is not None:
            covered.add(str(knob.target))
            title = re.sub(r"\s*\[[^\]]*\]$", "", str(spec.get("label") or knob.label))
            pages.append((f"scan_{knob.id}", title or knob.id, (knob, *first), single))

    if not pages:
        # neither a dose nor a disease nor a scan: the readouts as the model is
        pages.append(("model", "Model", (), single))
    panels: dict[str, Panel] = {}
    app_pages = []
    for page, title, knobs, simulation in pages:
        ids_of_page = []
        for k, readout in enumerate(page_readouts.get(page, readouts)):
            panel_id = f"{page}_{k}"
            panels[panel_id] = Panel(
                id=panel_id,
                title=labels[readout],
                knobs=knobs,
                curves=(
                    PanelCurve(id=readout, label=labels[readout], unit=units[readout]),
                ),
                simulation=simulation,
            )
            ids_of_page.append(panel_id)
        app_pages.append(
            AppPage(id=page, title=title, panels=tuple(ids_of_page), size="small")
        )
    variants = tuple(
        AppVariant(id=name, label=name.replace("_", " ").capitalize())
        for name in model.variants
    )
    app = App(
        title=model.title or model.name,
        subtitle="the readouts of the model under its doses, diseases and scans",
        pages=tuple(app_pages),
        variants=variants if len(variants) > 1 else (),
        citation=_citation(model),
        doi=(model.release.doi or "") if model.release is not None else "",
        licenses=model.default_app_licenses(),
    )
    return panels, app


def default_variant_panels(
    model: PKPDModel, panels: Mapping[str, Panel], variants: Mapping[str, Path]
) -> dict[str, dict[str, Panel]]:
    """Get the default panels of the builds of the other sexes, see the module.

    The panels of `default_app` are the ones of the default build. The classes
    of a renal impairment are the renal functions at the healthy GFR of a
    build (`ScaledRenalMap`), so the build of another sex gets the panels of
    the page of the disease with the classes at its own healthy GFR; every
    other panel is the same in every build.

    Args:
        model: the model.
        panels: the panels of `default_app` by their id.
        variants: the SBML file of every variant, the default first.

    Returns:
        The panels of a variant by its name and the id of the panel, only the
        panels which differ from the ones of the default build.
    """
    names = list(variants)
    if len(names) < 2:
        return {}
    base = _base(_classes(model))
    default = _sex(names[0])
    keys = {disease.key: disease for disease in DISEASES}
    shown: dict[str, dict[str, Panel]] = {}
    for name in names[1:]:
        sex = _sex(name)
        if sex is None or sex == default:
            continue
        changed: dict[str, Panel] = {}
        for panel_id, panel in panels.items():
            knobs = list(panel.knobs)
            for k, knob in enumerate(knobs):
                disease = keys.get(knob.id)
                if disease is None or knob.kind != "choice" or knob.target is None:
                    continue
                other = _disease_knob(disease, knob.target, base, sex)
                if other is not None and other != knob:
                    knobs[k] = other
            if knobs != list(panel.knobs):
                changed[panel_id] = panel.model_copy(update={"knobs": tuple(knobs)})
        if changed:
            shown[name] = changed
    return shown


def body_figure(
    svg: Path,
    sbml: Path,
    *,
    simulation: PanelSimulation,
    title: str,
    credit: str = "",
    substances: Mapping[str, str] | None = None,
    knobs: Sequence[Knob] = (),
    readouts: Path | None = None,
) -> tuple[dict[str, Panel], AppFigure, tuple[str, ...]]:
    """The panels of the body figure of a model, one per place of its drawing.

    `write_readouts` declares what the model reports at every clickable place
    of the interactive body figure (`<svg stem>.readouts.json`, the contract
    `figurereadouts/1`) and `sbmlsim.panel_figure.panels_from_figure` turns
    that pair into one panel per place. Those ids are a proposal and not a
    declaration: they are the ids of the id scheme, the drawing shows every
    organ of the library while a model has the organs of its substances, and
    the readouts of the library are the ids a model has to request
    (`PBPKDefinition.readouts`). So the panels are restricted to the entities
    of the build, which is why this lives in pkpdsim: it is the package which
    writes the figure and the model, so it can read the ids back instead of
    asking a consumer to keep a list of what its model lacks. The sidecar of
    `create_archive` holds only the readouts of its builds already
    (`write_readouts(..., builds=...)`), so for it nothing is dropped; the
    restriction is for a sidecar written without the builds.

    The curves are labelled as the panels of an app label theirs, the
    compartment alone where the panel names one substance and the substance
    beside it where it draws several (`_labelled`), and drawn in the house
    units of the app (`readout_unit`), a concentration in uM and not in the
    mmole/liter of the model.

    Args:
        svg: the drawing of the interactive figure, as `write_readouts` wrote
            it.
        sbml: the flat build of the model whose entities the ids are checked
            against.
        simulation: the simulation of every panel, the one of the app.
        title: the title of the figure.
        credit: the credit line under the figure.
        substances: the short name of a substance by the name the readouts
            give it (`{"hydroxy-glimepiride (M1)": "M1"}`), for the curves of
            a panel which draws several.
        knobs: the controls of the app, which every panel it shows carries; a
            simulation whose derived targets read a knob can only be
            evaluated on a panel which has it.
        readouts: the sidecar, `<svg stem>.readouts.json` beside the drawing
            by default.

    Returns:
        The panels by their key, the figure, and the ids of the sidecar
        which the build has not (`restrict_to_model`), in the order they
        appear; empty for the sidecar of `create_archive`, which holds only
        the readouts of its builds.

    Raises:
        FileNotFoundError: a path which does not exist.
    """
    sidecar = readouts if readouts is not None else svg.with_suffix(".readouts.json")
    for path, what in ((svg, "drawing"), (sidecar, "readouts"), (sbml, "build")):
        if not path.exists():
            msg = f"the {what} of the figure is not at {path}"
            raise FileNotFoundError(msg)
    selectable = _selections(sbml)
    crowded = _crowded(sidecar)

    def group(key: str, readout: Mapping[str, str]) -> tuple[str, str]:
        """The group of a readout within its key and the label of its curve.

        A key which fits a panel is one group, the panel of every substance it
        states; a key which does not is split by substance, see `_crowded`.
        """
        label = readout["label"]
        return ("" if key not in crowded else label.partition(", ")[0], label)

    panels, figure, dropped = restrict_to_model(
        *panels_from_figure(
            svg,
            sidecar,
            simulation=simulation,
            title=title,
            credit=credit,
            knobs=tuple(knobs),
            group=group,
            unit=readout_unit,
        ),
        lambda selection: selection in selectable,
    )
    short = substances or {}
    return (
        {key: _labelled(panel, short) for key, panel in panels.items()},
        figure,
        dropped,
    )


def _crowded(readouts: Path) -> frozenset[str]:
    """The keys of a sidecar whose readouts of one unit do not fit a panel.

    `write_readouts` reports the drug of every segment of the intestine under
    the key of the lumen, so a model of several substances states more
    readouts of one unit there than a panel draws (`MAX_CURVES`): such a key
    is split by substance, one panel per substance, which is the panel the key
    of the place and the substance (`lumen/sub:gli`) gives as well. Every key
    which fits keeps the panel of all its substances, which is what the curves
    of one compartment are read against each other in.

    Args:
        readouts: the sidecar of the drawing.

    Returns:
        The keys whose readouts of one unit are more than a panel draws.
    """
    keys = json.loads(readouts.read_text(encoding="utf-8")).get("keys", {})
    crowded = set()
    for key, declaration in keys.items():
        entries = (
            declaration.get("readouts", []) if isinstance(declaration, dict) else []
        )
        counts = Counter(
            entry.get("unit") or ""
            for entry in entries
            if isinstance(entry, dict) and isinstance(entry.get("label"), str)
        )
        if any(count > MAX_CURVES for count in counts.values()):
            crowded.add(key)
    return frozenset(crowded)


def _part(label: str, place: str) -> str:
    """The compartment a readout label names, without its substance and place.

    A readout of pkpdsim reads `<substance>, <place> <compartment>`, which is
    a legend of its own and says three times in a panel what its title says
    once. The compartment alone is what the panels of an app label their
    curves with (`plasma`), and an unbound compartment reads `free <x>`, which
    is both shorter and the way it is said.
    """
    _, _, rest = label.partition(", ")
    part = rest.removeprefix(f"{place} ").strip() if rest else label
    return (
        f"free {part.removesuffix(' unbound')}" if part.endswith(" unbound") else part
    )


def _labelled(panel: Panel, substances: Mapping[str, str]) -> Panel:
    """The panel whose curves are labelled as the panels of an app are.

    A panel of one substance labels its curves with the compartment alone, as
    its title names the substance; a panel of several names the substance of
    every curve, in the short name the app uses for it (`M1`), since that is
    what its curves differ in.
    """
    place = panel.title.split(", ")[-1]
    named = {curve.label.partition(", ")[0] for curve in panel.curves}
    curves = tuple(
        curve.model_copy(
            update={
                "label": (
                    _part(curve.label, place)
                    if len(named) < 2
                    else f"{substances.get(substance, substance)} "
                    f"{_part(curve.label, place)}"
                )
            }
        )
        for curve in panel.curves
        for substance in (curve.label.partition(", ")[0],)
    )
    return panel.model_copy(update={"curves": curves})


def _entities(sbml: Path) -> set[str]:
    """Get the ids a panel sets or selects in a model: its entities and `[S]`."""
    doc: libsbml.SBMLDocument = libsbml.readSBMLFromFile(str(sbml))
    model: libsbml.Model = doc.getModel()
    return _entity_ids(model)


def _entity_ids(model: libsbml.Model) -> set[str]:
    """Get the ids of the entities of a model and the `[S]` of its species.

    Args:
        model: the model of the build.

    Returns:
        The ids of its parameters, compartments and species, with the
        concentration of every species beside its amount.
    """
    from pkpdsim.pbpk.visual.interactive import entity_ids

    return set(entity_ids(model))


def _selections(sbml: Path) -> set[str]:
    """Get the ids a curve of a panel selects: the entities and the reactions.

    A readout of the sidecar may name a reaction, e.g. the metabolism of the
    liver, whose selection is its rate, while a knob of an app sets an entity
    and never a reaction, which is why the entities are a set of their own.

    Args:
        sbml: the flat build of the model.

    Returns:
        The ids of its entities and of its reactions.
    """
    from pkpdsim.pbpk.visual.interactive import selections

    return set(selections(sbml))


def _classes(model: PKPDModel) -> list[type[SimulationExperiment]]:
    """Get the classes of the experiments of a model, none for a model without."""
    try:
        return list(model.experiment_classes())
    except ValueError:
        # a model without simulation experiments
        return []


def _base(classes: Iterable[type]) -> type | None:
    """Get the base of the experiments of a model, whose maps give the classes."""
    from pkpdsim.experiment import PKPDSimulationExperiment

    return next((c for c in classes if issubclass(c, PKPDSimulationExperiment)), None)


def _sex(variant: str) -> Sex | None:
    """Get the sex of the build of a variant, `None` for a variant of no sex."""
    try:
        return Sex(variant)
    except ValueError:
        return None


def _studied(model: PKPDModel, ids: set[str]) -> _Studied:
    """Collect what the experiments with data of a model state, see `_Studied`."""
    from sbmlsim.fit.helpers import FitMappings

    classes = _classes(model)
    base = _base(classes)
    scans = tuple(
        spec
        for c in classes
        # a map of a class, not a property of its instances
        if isinstance(scan_map := getattr(c, "scan_map", None), Mapping)
        for spec in scan_map.values()
        if isinstance(spec, Mapping) and "parameter" in spec
    )
    try:
        mappings = FitMappings.for_project(model, classes)
    except Exception:  # an experiment which cannot be read loses its readouts only
        logger.warning(
            "The experiments of the model '%s' cannot be read, its app has no "
            "readouts of them.",
            model.name,
            exc_info=True,
        )
        return _Studied((), {}, (), frozenset(), scans, base)
    readouts: Counter[str] = Counter()
    health: set[str] = set()
    doses: dict[str, Counter[float]] = {}
    ends: list[float] = []
    population_readouts: dict[str, Counter[str]] = {}
    population_ends: dict[str, float] = {}
    for experiment in mappings.experiments.values():
        fit_mappings = getattr(experiment, "_fit_mappings", {}) or {}
        if not fit_mappings:
            continue
        populations: set[str] = set()
        for mapping in fit_mappings.values():
            # the selection as given, `[S]` the concentration and `S` the amount
            selection = getattr(
                getattr(mapping.observable, "y", None), "selection", None
            )
            if mapping.observable.task_id is None or not isinstance(selection, str):
                selection = None
            if selection is not None:
                readouts[selection] += 1
            value = getattr(getattr(mapping, "metadata", None), "health", None)
            if value is None:
                continue
            name = str(getattr(value, "value", value))
            health.add(name)
            if name not in GENERAL_HEALTH:
                populations.add(name)
                counter = population_readouts.setdefault(name, Counter())
                if selection is not None:
                    counter[selection] += 1
        longest = 0.0
        for simulation in _simulations(experiment):
            longest = max(longest, _hours(simulation.end, simulation.time_unit))
            dosed = False
            for target, value in (simulation.preinit_changes or {}).items():
                if not DOSE_TARGETS.fullmatch(target) or target not in ids:
                    continue
                mg = _milligram(value)
                if mg is not None and mg > 0.0:
                    doses.setdefault(target, Counter())[round(mg, 6)] += 1
                    dosed = True
            if dosed:
                ends.append(_hours(simulation.end, simulation.time_unit))
        for name in populations:
            population_ends[name] = max(population_ends.get(name, 0.0), longest)
    ordered = sorted(doses, key=lambda t: -sum(doses[t].values()))
    return _Studied(
        readouts=tuple(r for r, _ in readouts.most_common()),
        doses={t: tuple(d for d, _ in doses[t].most_common()) for t in ordered},
        ends=tuple(ends),
        health=frozenset(health),
        scans=scans,
        base=base,
        populations=tuple(
            _Population(
                health=name,
                readouts=tuple(r for r, _ in counter.most_common()),
                end=population_ends.get(name, 0.0),
            )
            for name, counter in sorted(
                population_readouts.items(),
                key=lambda item: (-item[1].total(), item[0]),
            )
        ),
    )


def _simulations(experiment: SimulationExperiment) -> Iterable[Any]:
    """The simulations of an experiment, the one of a scan for a scan."""
    for simulation in (getattr(experiment, "_simulations", None) or {}).values():
        yield getattr(simulation, "simulation", simulation)


def _milligram(value: object) -> float | None:
    """A dose in mg, a number of the model taken as mg; `None` for no number."""
    if isinstance(value, Quantity):
        try:
            return float(value.to("mg").magnitude)
        except PintError:
            return None
    if isinstance(value, (int, float)):
        return float(value)
    return None


def _hours(end: float, unit: object) -> float:
    """An end of a simulation in hours."""
    try:
        return float(
            ureg.Quantity(end, str(unit) if unit else "min").to("hr").magnitude
        )
    except PintError, ValueError, TypeError:
        return float(end) / 60.0


def _time_unit(sbml: Path) -> str:
    """The time unit of a model, from the SBML the factory wrote."""
    from sbmlsim.units import UnitsInformation

    uinfo = UnitsInformation.from_sbml(sbml)
    return str(uinfo.get("time") or "min")


def _end(ends: Sequence[float], time_unit: str) -> float:
    """The end of a page of single doses: the median end of the studies, 24 h without."""
    hours = statistics.median(ends) if ends else 24.0
    hours = max(hours, 1.0)
    end = float(ureg.Quantity(hours, "hr").to(time_unit).magnitude)
    return min(end, MAX_END)


def _units(sbml: Path, readouts: Sequence[str]) -> dict[str, str | None]:
    """The units the readouts are drawn in, the house units of `house_unit`."""
    from sbmlsim.units import UnitsInformation

    uinfo = UnitsInformation.from_sbml(sbml)
    return {readout: house_unit(uinfo.get(readout)) for readout in readouts}


#: the house units the readouts of a model are drawn in, by the dimension of
#: the unit of the model: a concentration in uM, an amount in umol and a rate of
#: an amount in umol/hr, per the hours of the time axis of an app
HOUSE_UNITS: Final = (
    ("[substance]/[length]**3", "uM"),
    ("[substance]", "umol"),
    ("[substance]/[time]", "umol/hr"),
)


def house_unit(unit: str | None) -> str | None:
    """The unit a readout of a model is drawn in, by the unit of the model.

    The PK models count amounts in mmole, so the plots of an app would read
    a plasma concentration of 0.002 mmole/liter; they are drawn in the units
    of the plots of the studies instead (`HOUSE_UNITS`): a concentration in
    uM, an amount in umol and a rate in umol/hr.

    Args:
        unit: the unit of the model, e.g. `mmole/liter`.

    Returns:
        The house unit of its dimension, `None` for no unit, a unit of another
        dimension and a text which is no unit, which are drawn as the model
        gives them.
    """
    if not unit:
        return None
    try:
        quantity = ureg.Quantity(1.0, unit)
        for dimension, shown in HOUSE_UNITS:
            if quantity.check(dimension):
                return shown
    except PintError, ValueError, TypeError:
        return None
    return None


def readout_unit(readout: Mapping[str, str]) -> str | None:
    """The unit the curve of a readout of a body figure is drawn in.

    The `unit` of `sbmlsim.panel_figure.panels_from_figure`: the house unit
    (`house_unit`) of the unit of the readouts sidecar, which is the unit of
    the model, so the plots of a figure read as the other plots of the app.

    Args:
        readout: a readout of the sidecar, its `id`, `label`, `unit`, `kind`.

    Returns:
        The house unit, `None` for the unit of the sidecar.
    """
    return house_unit(readout.get("unit"))


def _label(sbml: Path, selection: str) -> str:
    """The name of the entity of a selection, its id without one."""
    doc: libsbml.SBMLDocument = libsbml.readSBMLFromFile(str(sbml))
    sid = selection.strip("[]")
    element = doc.getModel().getElementBySId(sid)
    name = element.getName() if element is not None else ""
    # the unit a name of the library carries, `... [mM]`, is the one of the axis
    return re.sub(r"\s*\[[^\]]*\]$", "", name) or sid


def _named(label: str, substances: Mapping[str, str]) -> str:
    """A label with the names of the substances in place of their ids.

    The library names an observer by the id of its substance, `arm vein
    plasma concentration crtn`, which a reader of the app does not know, so
    every id of a substance in a label, as a word of its own, is its name.
    """
    for sid, name in substances.items():
        label = re.sub(rf"(?<![\w.]){re.escape(sid)}(?![\w.])", name, label)
    return label


def _substance_names(sbml: Path) -> dict[str, str]:
    """The names of the substances of a model by their id, from its species.

    A species `<site>_<substance>` of the PBPK library is named `<substance
    name> (<site>)`, e.g. `Aurine_edo` `edoxaban (urine)`, so the name of a
    substance is the name of such a species before its site.
    """
    doc: libsbml.SBMLDocument = libsbml.readSBMLFromFile(str(sbml))
    names: dict[str, str] = {}
    for species in doc.getModel().getListOfSpecies():
        sid, name = species.getId(), species.getName()
        if "_" not in sid or " (" not in name:
            continue
        substance = sid.split("_", 1)[1]
        names.setdefault(substance, name.split(" (", 1)[0])
    return names


def _dose_knobs(
    doses: Mapping[str, Sequence[float]],
    ids: set[str],
    names: Mapping[str, str],
    substances: Mapping[str, str],
) -> list[Knob]:
    """The dose knobs of the most studied routes, the first one dosed by default.

    A knob is labelled by the name of its target in the model, e.g. `oral dose
    caffeine`, without its unit, which the knob states, else by its route and
    the name of its substance (`_substance_names`).
    """
    knobs = []
    for k, (target, values) in enumerate(doses.items()):
        if target not in ids or len(knobs) == DOSE_KNOBS:
            continue
        match = DOSE_TARGETS.fullmatch(target)
        assert match is not None
        route, substance = match.groups()
        largest = max(values)
        stops = tuple(
            Choice(label=f"{_dose_label(v)} mg", value=v) for v in sorted(set(values))
        )
        substance_name = substances.get(substance, substance)
        label = names.get(target) or ""
        if not label or label == target:
            label = f"{ROUTE_LABELS.get(route, route)} dose {substance_name}"
        # a name of the id of its substance, `oral dose edo`, names the substance
        label = re.sub(rf"\b{re.escape(substance)}\b", substance_name, label)
        knobs.append(
            Knob(
                id=target,
                label=re.sub(r"\s*\[mg\]$", "", label),
                target=target,
                unit="mg",
                kind="range",
                min=0.0,
                max=largest,
                steps=5,
                choices=stops,
                default=values[0] if k == 0 else 0.0,
                icon="pill",
            )
        )
    return knobs


def _dose_label(value: float) -> str:
    """A studied dose as its stop is labelled, to 3 significant digits.

    A dose per body weight of a study is a dose of many digits at the body
    weight of the model, `2197.96 mg`, which a stop shows as `2200 mg`; the
    value of the stop is the dose itself.
    """
    return _number(float(f"{value:.3g}"))


def _number(value: float) -> str:
    """A dose as it is shown, without a trailing zero."""
    return f"{value:g}"


def _protocol_page(
    dose_knobs: Sequence[Knob],
    zero: Mapping[str, float],
    time_unit: str,
    *,
    key: str = "protocol",
    title: str = "Dosing protocol",
    days: int = PROTOCOL_DAYS,
) -> tuple[str, str, tuple[Knob, ...], PanelSimulation]:
    """A page of a dosing protocol: the dose knobs repeated at an interval.

    The interval is a choice of `INTERVALS`, once daily by default, and the
    days of the dosing a range from one day to the days of the page, all of
    them by default; the output points are `POINTS_PER_DAY` per day, at least
    `PROTOCOL_POINTS` and at most `MAX_POINTS`.

    Args:
        dose_knobs: the dose knobs, each dose repeated by the protocol; none
            for a page of the time course of the model without doses.
        zero: the dose targets without a knob, which are not dosed.
        time_unit: the time unit of the model.
        key: the id of the page.
        title: the title of the page.
        days: the days of the page, at most the days of `MAX_END`.

    Returns:
        The id, the title, the knobs and the simulation of the page.
    """
    end = min(float(ureg.Quantity(days, "day").to(time_unit).magnitude), MAX_END)
    # whole days, robust against the rounding of the conversion (6 days are 8640
    # min, which convert back to 6.000000000000001 or 5.999999999999999 days)
    days_max = max(
        math.floor(float(ureg.Quantity(end, time_unit).to("day").magnitude) + 1e-9),
        1,
    )
    points = min(MAX_POINTS, max(PROTOCOL_POINTS, POINTS_PER_DAY * days_max))
    if not dose_knobs:
        simulation = PanelSimulation(
            end=end, points=points, x_unit="day", preinit=dict(zero)
        )
        return (key, title, (), simulation)
    interval = Knob(
        id="interval",
        label="dosing",
        unit="hr",
        kind="choice",
        choices=tuple(Choice(label=label, value=value) for label, value in INTERVALS),
        default=24.0,
        icon="clock",
    )
    # a page of one day doses to its end, a range knob has two values at least
    duration = (
        Knob(
            id="days",
            label="days of dosing",
            unit="day",
            kind="range",
            min=1.0,
            max=float(days_max),
            steps=min(days_max, MAX_GRID),
            default=float(days_max),
            icon="clock",
        )
        if days_max > 1
        else None
    )
    simulation = PanelSimulation(
        end=end,
        points=points,
        x_unit="day",
        preinit=dict(zero),
        dosing=tuple(
            PanelDosing(
                target=str(knob.target),
                dose=knob.id,
                interval="interval",
                duration=None if duration is None else duration.id,
            )
            for knob in dose_knobs
        ),
    )
    knobs = (
        (*dose_knobs, interval)
        if duration is None
        else (*dose_knobs, interval, duration)
    )
    return (key, title, knobs, simulation)


def _populations(
    populations: Sequence[_Population], readouts: Sequence[str], ids: set[str]
) -> list[tuple[_Population, list[str]]]:
    """The populations of a page of their own and the readouts of their pages.

    The readouts of a population are the ones its fit mappings compare which
    the model has, the most compared first, `READOUTS` at most; a population
    whose readouts are all among the readouts of every page (`readouts`) gets
    no page, its page would repeat them.

    Args:
        populations: the populations of the studies, the most compared first.
        readouts: the readouts of every page.
        ids: the ids of the entities of the model.

    Returns:
        Every population of a page with the readouts of its page.
    """
    general = set(readouts)
    shown = []
    for population in populations:
        of_population = [r for r in population.readouts if r in ids][:READOUTS]
        if any(r not in general for r in of_population):
            shown.append((population, of_population))
    return shown


def _population_page(
    population: _Population,
    dose_knobs: Sequence[Knob],
    zero: Mapping[str, float],
    time_unit: str,
) -> tuple[str, str, tuple[Knob, ...], PanelSimulation]:
    """The page of a population: its doses once daily over its longest simulation.

    The id of the page is `health_<the health in lower case words joined by
    underscores>`, its title the health, and its days the longest end of the
    simulations of its experiments, in whole days rounded up.
    """
    words = re.sub(r"\W+", "_", population.health.lower()).strip("_")
    return _protocol_page(
        dose_knobs,
        zero,
        time_unit,
        key=f"health_{words}",
        title=population.health[:1].upper() + population.health[1:],
        days=max(math.ceil(population.end / 24.0 - 1e-9), 1),
    )


def _studies(studied: _Studied, disease: _Disease, target: str) -> bool:
    """Whether the model is studied in a disease: subjects with it or a scan of it."""
    if any(spec.get("parameter") == target for spec in studied.scans):
        return True
    return any(
        word in health.lower() for health in studied.health for word in disease.words
    )


def _disease_knob(
    disease: _Disease, target: str, base: type | None, sex: Sex | None
) -> Knob | None:
    """The choice knob of the classes of a disease, the first class its default.

    The classes are the map of the base of the experiments of the model
    (`PKPDSimulationExperiment.renal_map` and its siblings), the classes its
    experiments simulate, e.g. the renal functions of the classes of the GFR at
    the healthy GFR of the model; two classes of one value are one choice. A
    map of the classes of a sex (`ScaledRenalMap.of_sex`) gives the classes of
    the build of `sex`, at its own healthy GFR.
    """
    classes = getattr(base, disease.map, None) if base is not None else None
    of_sex = getattr(classes, "of_sex", None)
    if sex is not None and callable(of_sex):
        # a map of one build raises, its classes are the ones of every sex
        with contextlib.suppress(TypeError):
            classes = of_sex(sex)
    if not classes:
        return None
    choices: list[Choice] = []
    for label, value in classes.items():
        number = float(getattr(value, "magnitude", value))
        if any(math.isclose(number, other.value) for other in choices):
            continue
        choices.append(Choice(label=str(label), value=number))
    if len(choices) < 2:
        return None
    return Knob(
        id=disease.key,
        label=disease.label,
        target=target,
        unit="dimensionless",
        kind="choice",
        choices=tuple(choices),
        default=choices[0].value,
        icon=disease.icon,
    )


def _lobe_knobs(sbml: Path, ids: set[str]) -> tuple[Knob, ...]:
    """The choice knobs of the lobes of the liver of a model, none without lobes.

    One knob per intervention per lobe (`LOBE_TARGETS`): the portal vein and
    the hepatic artery branch of the lobe open or ligated, and the lobe in
    place or resected. The intact state is the default of every one of them,
    so the app of a model with lobes opens on the healthy liver and a reader
    ligates or resects from there.

    Args:
        sbml: the SBML, read for the names of the parameters.
        ids: the ids of the entities of the model.

    Returns:
        The knobs, ordered by lobe and within a lobe as `LOBE_TARGETS`.
    """
    lobes = sorted(sid.removeprefix("g_po_") for sid in ids if sid.startswith("g_po_"))
    knobs: list[Knob] = []
    for lobe in lobes:
        for prefix, intact, changed, icon in LOBE_TARGETS:
            target = f"{prefix}{lobe}"
            if target not in ids:
                continue
            knobs.append(
                Knob(
                    id=re.sub(r"\W", "_", target),
                    label=_label(sbml, target),
                    target=target,
                    unit="dimensionless",
                    kind="choice",
                    choices=(
                        Choice(label=intact, value=1.0),
                        Choice(label=changed, value=0.0),
                    ),
                    default=1.0,
                    icon=icon,
                )
            )
    return tuple(knobs)


def _scan_knob(
    spec: Mapping[str, Any], ids: set[str], covered: set[str]
) -> Knob | None:
    """The range knob of a scan which no other page covers, `None` for one it does."""
    target = str(spec.get("parameter", ""))
    if target not in ids or target in covered or DOSE_TARGETS.fullmatch(target):
        return None
    values = [float(v) for v in spec.get("range", ())]
    if len(values) < 2:
        return None
    low, high = min(values), max(values)
    default = float(spec.get("default", low))
    if not low <= default <= high or low == high:
        return None
    unit = str(spec.get("units") or "dimensionless")
    try:
        ureg.Quantity(1.0, unit)
    except PintError, ValueError, TypeError:
        unit = "dimensionless"
    key = re.sub(r"\W", "_", target)
    return Knob(
        id=key,
        label=re.sub(r"\s*\[[^\]]*\]$", "", str(spec.get("label") or target)) or target,
        target=target,
        unit=unit,
        kind="range",
        min=low,
        max=high,
        steps=min(len(set(values)), 9),
        default=default,
        icon=next(
            (icon for pattern, icon in SCAN_ICONS if pattern.match(target)), None
        ),
    )


def _citation(model: PKPDModel) -> str:
    """The citation of the release of the model, empty without a release."""
    if model.release is None:
        return ""
    return model.release.citation(markdown=False)
