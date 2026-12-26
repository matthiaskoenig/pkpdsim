"""Model-level evidence shared by the publication and the library index."""

import csv
import json
import math
import re
import xml.etree.ElementTree as ET
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass, field
from hashlib import sha256
from importlib.metadata import PackageNotFoundError, distribution, version
from pathlib import Path
from platform import python_version
from typing import Any

from sbmlsim.report.document import Block, Section, Table, Text, p
from sbmlsim_core import sbml

from pkpdsim.model import PKPDModel


def environment() -> dict[str, str]:
    """Identify the reporting environment independently of archived experiments."""
    from pkpdsim import __version__

    packages = {"Python": python_version(), "pkpdsim": __version__}
    # A source checkout may shadow a wheel of the same version.
    source = Path(__file__).resolve().parents[1]
    try:
        installed = distribution("pkpdsim").locate_file("pkpdsim")
    except PackageNotFoundError:
        installed = None
    if installed is None or Path(str(installed)).resolve() != source:
        digest = sha256()
        for item in sorted(source.rglob("*")):
            if item.suffix in {".py", ".toml", ".js", ".css", ".svg", ".typ"}:
                digest.update(item.relative_to(source).as_posix().encode())
                digest.update(item.read_bytes())
        packages["pkpdsim"] += "+local." + digest.hexdigest()[:12]
    for package in (
        "sbmlsim",
        "sbmlsim-core",
        "sbmlutils",
        "pkpdutils",
        "pymetadata",
        "pkdb-models",
        "numpy",
        "scipy",
        "pandas",
        "typst",
    ):
        try:
            packages[package] = version(package)
        except PackageNotFoundError:
            continue
    return packages


@dataclass(frozen=True)
class Score:
    """One explicitly named split of a fit, with fractions between zero and one."""

    fit: str
    split: str
    n: int
    gmfe: float | None = None
    within_two: float | None = None

    def __post_init__(self) -> None:
        """Reject percentages passed in place of fractions and invalid scores."""
        if self.n < 0 or (
            self.gmfe is not None and (not math.isfinite(self.gmfe) or self.gmfe <= 0)
        ):
            raise ValueError("Invalid sample count or GMFE")
        if self.within_two is not None and not 0 <= self.within_two <= 1:
            raise ValueError("Twofold coverage must be a fraction")


@dataclass(frozen=True)
class Task:
    """One open item, with source and optional priority."""

    text: str
    source: str
    priority: str = ""


def tasks(path: Path) -> list[Task]:
    """Collect unchecked Markdown tasks, including continuation lines outside fences."""
    if not path.is_file():
        return []
    found = []
    priority = ""
    questions = False
    item = None
    fence = ""
    for i, line in enumerate([*path.read_text(encoding="utf-8").splitlines(), ""], 1):
        if line.lstrip().startswith(("\x60\x60\x60", "~~~")):
            marker = line.lstrip()[:3]
            fence = "" if fence == marker else marker
            continue
        if fence:
            continue
        if (
            item
            and line.startswith(("  ", "\t"))
            and line.strip()
            and not re.match(r"\s*[-*+]\s", line)
        ):
            item[0] += " " + line.strip()
            continue
        if item:
            found.append(Task(*item))
            item = None
        if line.startswith("#"):
            questions = line.lstrip("# ").casefold().startswith("open questions")
            match = re.search(r"\bP\d+\b", line)
            if match or line.startswith(("# ", "## ")):
                priority = match[0] if match else ""
        if (match := re.match(r"\s*(?:[-*+]|\d+\.)\s+\[ \]\s+(.+)", line)) or (
            questions and (match := re.match(r"^[-*+] (?!\[)(.+)", line))
        ):
            item = [match[1].strip(), f"{path.name} L{i}", priority]
    return found


def text(x: object) -> str:
    """Format missing numbers explicitly and keep textual IDs intact."""
    if x is None or x == "":
        return "n/a"
    if isinstance(x, float):
        return f"{x:.5g}" if math.isfinite(x) else "n/a"
    return str(x)


def number(x: str | float | None) -> float | None:
    """Read an optional metric."""
    if x is None or x == "":
        return None
    value = float(x)
    return value if math.isfinite(value) else None


def read_rows(path: Path) -> list[dict[str, str]]:
    """Read an optional tab-separated result."""
    if not path.is_file():
        return []
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def table(
    title: str,
    headers: Sequence[str],
    rows: Iterable[Sequence[Any]],
    key: str,
    align: str = "",
) -> Table:
    """Construct a numbered sbmlsim report table."""
    return Table(
        (Text(title),),
        tuple(headers),
        tuple(tuple(text(x) for x in row) for row in rows),
        key,
        align or "l" * len(headers),
    )


@dataclass
class Evidence:
    """The evidence for one model, extensible with domain-specific report blocks."""

    name: str
    title: str
    family: str
    sections: list[Section] = field(default_factory=list)
    scores: list[Score] = field(default_factory=list)
    todos: list[Task] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    coverage: dict[str, int] = field(default_factory=dict)
    ddi: int = 0
    files: dict[str, Path] = field(default_factory=dict)
    figures: list[tuple[str, Path]] = field(default_factory=list)
    fit_figures: list[tuple[str, Path]] = field(default_factory=list)
    sources: dict[str, str] = field(default_factory=dict)
    overviews: list[tuple[str, Path]] = field(default_factory=list)
    software: dict[str, str] = field(default_factory=environment)
    quality: dict = field(default_factory=dict)
    sensitivity: dict = field(default_factory=dict)

    def section(self, title: str, *blocks: Block) -> None:
        """Add a section to both editions."""
        if blocks:
            self.sections.append(
                Section(title, tuple(blocks), label=f"section-{len(self.sections) + 1}")
            )

    def summary(self) -> dict:
        """Return the versioned overview record without paths to the source computer."""
        return {
            "schema": 1,
            "name": self.name,
            "title": self.title,
            "family": self.family,
            "scores": [asdict(s) for s in self.scores],
            "todos": [asdict(t) for t in self.todos],
            "warnings": self.warnings,
            "coverage": self.coverage,
            "ddi": self.ddi,
            "sources": self.sources,
            "files": list(self.files),
            "figures": len(self.figures) + len(self.fit_figures),
            "simulation_figures": len(self.figures),
            "overviews": [title for title, _ in self.overviews],
            "software": self.software,
            "quality": self.quality,
        }

    def model(self, path: Path, *, include_notes: bool = True) -> None:
        """Read an SBML model and preserve its hash, equations and inputs."""
        source = path.read_bytes()
        model = sbml.inspect(source.decode("utf-8-sig"))
        digest = sha256(source).hexdigest()
        self.files[path.name] = path
        self.sources[path.name] = digest
        if path.stem.endswith("_flat"):
            base = path.stem.removesuffix("_flat")
            for suffix, caption in (
                ("_body", "Anatomy, organ processes and routes of administration"),
                ("", "Circulation, tissue distribution and elimination"),
            ):
                figure = path.with_name(base + suffix + ".svg")
                if figure.is_file():
                    self.overviews.append((caption, figure))
        notes = model.get("notes") if include_notes else None
        paragraphs = (
            []
            if not notes
            else [
                " ".join("".join(el.itertext()).split())
                for el in ET.fromstring(notes).iter()
                if el.tag.endswith("}p")
            ]
        )
        blocks: list[Block] = []
        for paragraph in paragraphs:
            if paragraph.startswith(
                ("The content of this model", "Terms of use", "Copyright ")
            ):
                break
            if paragraph:
                blocks.append(p(paragraph))
        blocks.append(
            p(
                f"SBML L{model['level']}V{model['version']} / {model['id']} · "
                f"{len(model['compartments'])} compartments · {len(model['species'])} species · "
                f"{len(model['reactions'])} reactions · {len(model['rules'])} rules."
            )
        )
        self.section("Model structure and assumptions", *blocks)
        inputs = []
        computed = {a["symbol"] for a in model["assignments"]}
        computed.update(r.get("variable") for r in model["rules"])
        for param in model["parameters"]:
            key = param["id"]
            if param.get("value") is not None and key not in computed:
                inputs.append(
                    (key, param.get("name") or key, param["value"], param.get("units"))
                )
        if inputs:
            self.section(
                "Model inputs",
                table(
                    "Initial parameter values in the distributed SBML, excluding computed quantities.",
                    ("Parameter", "Description", "Value", "SBML unit"),
                    inputs,
                    f"inputs-{len(self.sections)}",
                    "llrl",
                ),
            )
        reactions = []
        for r in model["reactions"]:
            if r.get("math") and not re.search(
                r"(?:^|__)J_(?:in|out|ti|shunt|is|ic)_", r["id"]
            ):
                reactions.append((r["id"], r.get("name"), r["math"]))
        if reactions:
            self.section(
                "Kinetic equations",
                table(
                    "Reaction laws in SBML notation. The SBML file also contains the circulation and tissue exchange equations.",
                    ("Reaction", "Process", "Rate"),
                    reactions,
                    f"rates-{len(self.sections)}",
                ),
            )
        self.section("Model provenance", p(f"{path.name} · SHA-256 {digest}"))

    def simulations(self, folder: Path) -> None:
        """Import native experiment figures with their interactive sbmlsim specs."""
        records = []
        protocols = []
        for exp in sorted(folder.glob("*/*.json")):
            if exp.stem != exp.parent.name or exp.parent.name.startswith("_"):
                continue
            record = json.loads(exp.read_text(encoding="utf-8"))
            if "experiment_id" not in record:
                continue
            name = record["experiment_id"]
            self.files[f"protocols/{exp.name}"] = exp
            for sid, sim in record.get("simulations", {}).items():
                initial = sim.get("preinit_changes") or {}
                values = ", ".join(
                    f"{key} = {v['value']} {v.get('unit') or ''}"
                    if isinstance(v, dict) and "value" in v
                    else f"{key} = {v}"
                    for key, v in initial.items()
                )
                protocols.append(
                    (
                        name,
                        sid,
                        sim.get("end"),
                        sim.get("time_unit"),
                        values,
                        len(sim.get("changes") or []),
                    )
                )
            figures = sorted(exp.parent.glob("*.svg"))
            records.append(
                (
                    name,
                    len(record.get("simulations", {})),
                    len(list((exp.parent / "datasets").glob("*.tsv"))),
                    len(figures),
                )
            )
            for figure in figures:
                companion = figure.with_suffix(".json")
                title = (
                    json.loads(companion.read_text(encoding="utf-8")).get("title")
                    if companion.is_file()
                    else ""
                )
                self.figures.append((f"{name} · {title or figure.stem}", figure))
        if not records:
            raise ValueError(f"No native experiment records in {folder}")
        self.section(
            "Simulation experiments",
            table(
                "Simulations and measured datasets by experiment.",
                ("Experiment", "Simulations", "Datasets", "Generated figures"),
                records,
                "experiments",
                "lrrr",
            ),
        )
        if protocols:
            self.section(
                "Simulation protocols",
                table(
                    "Initial interventions and covariates. The attached protocols record the full time grids and scheduled changes.",
                    (
                        "Experiment",
                        "Simulation",
                        "End",
                        "Unit",
                        "Initial settings",
                        "Changes",
                    ),
                    protocols,
                    "protocols",
                ),
            )

    def fit(self, folder: Path) -> None:
        """Add an adopted or supplied sbmlsim fit record, including uncertainty."""
        fid = folder.name
        prefix = f"fit-{len(self.sections)}"
        raw = json.loads(
            (folder / "optimization_result.json").read_text(encoding="utf-8")
        )
        sets = json.loads((folder / "parameters.json").read_text(encoding="utf-8"))[
            "sets"
        ]
        best = sets[0]
        settings = raw.get("settings", {})
        args = (raw.get("provenance") or {}).get("arguments") or {}
        trials = raw.get("fits", [])
        lines: list[Block] = [
            p(
                f"Parameter set {best['sid']}. {len(trials)} optimizer runs, {sum(bool(r.get('success')) for r in trials)} reported success."
            )
        ]
        details = [
            (k, str(value))
            for k, value in {**args, **settings}.items()
            if k
            in {
                "algorithm",
                "seed",
                "strategy",
                "optimizer",
                "fixed_fits",
                "residual",
                "parameter_scale",
                "loss_function",
                "weighting_curves",
                "weighting_points",
                "relative_tolerance",
                "absolute_tolerance",
            }
            and value is not None
        ]
        if details:
            lines.append(
                table(
                    "Parameter identification settings",
                    ("Setting", "Recorded value"),
                    details,
                    prefix + "-settings",
                )
            )
        rows = []
        for v in raw["parameters"]:
            key = v["pid"]
            rows.append(
                (
                    key,
                    v.get("start_value"),
                    v.get("lower_bound"),
                    best["values"].get(key),
                    v.get("upper_bound"),
                    v.get("unit"),
                )
            )
        if rows:
            lines.append(
                table(
                    "Parameter estimates and limits",
                    ("Parameter", "Start", "Lower", "Estimate", "Upper", "Unit"),
                    rows,
                    prefix + "-parameters",
                    "lrrrrl",
                )
            )
        ci = read_rows(folder / "identifiability.tsv")
        fisher = folder / "fisher.json"
        if fisher.is_file():
            record = json.loads(fisher.read_text(encoding="utf-8"))
            spectrum = record.get("spectrum")
            if spectrum:
                tol = record["rank_tolerance"]
                rank = (
                    sum(x > tol * max(spectrum) for x in spectrum)
                    if max(spectrum) > 0
                    else 0
                )
                lines.append(
                    p(
                        f"Fisher information rank {rank} of {len(spectrum)} at relative tolerance {tol:g}."
                    )
                )
                if rank < len(spectrum):
                    self.warnings.append(
                        f"{fid} has Fisher rank {rank} of {len(spectrum)}. The observations do not constrain every parameter direction locally."
                    )
        if ci:
            lines.append(
                table(
                    "Profile likelihood intervals",
                    ("Parameter", "Lower", "Upper", "Assessment"),
                    (
                        (
                            r["parameter"],
                            number(r.get("ci_lower")),
                            number(r.get("ci_upper")),
                            r.get("identifiability"),
                        )
                        for r in ci
                    ),
                    prefix + "-ci",
                    "lrrl",
                )
            )
        for r in read_rows(folder / "metrics.tsv"):
            if r.get("parameter_set") != best["sid"]:
                continue
            fraction = number(r.get("within_2fold"))
            self.scores.append(
                Score(
                    fid,
                    r["kind"],
                    int(r["n"]),
                    number(r.get("GMFE")),
                    None if fraction is None else fraction / 100,
                )
            )
        mappings = [
            r
            for r in read_rows(folder / "metrics_mappings.tsv")
            if r.get("parameter_set") == best["sid"]
        ]
        if mappings:
            lines.append(
                table(
                    "Observed data and goodness of fit by mapping",
                    ("Experiment", "Mapping", "Set", "n", "GMFE", "Within 2× (%)"),
                    (
                        (
                            r["experiment"],
                            r["mapping"],
                            r["kind"],
                            r["n"],
                            number(r.get("GMFE")),
                            number(r.get("within_2fold")),
                        )
                        for r in mappings
                    ),
                    prefix + "-mappings",
                    "lllrrr",
                )
            )
        for file in (
            "report.pdf",
            "parameters.json",
            "metrics.tsv",
            "metrics_mappings.tsv",
            "identifiability.tsv",
            "fisher.tsv",
            "fisher.json",
            "optimization_result.json",
        ):
            if (folder / file).is_file():
                self.files[f"{fid}/{file}"] = folder / file
        for path in sorted((folder / "plots").glob("*.svg")):
            self.fit_figures.append((f"{fid} · {path.stem.replace('_', ' ')}", path))
        self.section(f"Parameter identification · {fid}", *lines)


def collect(
    model: PKPDModel,
    simulation_dir: Path | None = None,
    fits: Sequence[Path] | None = None,
    *,
    include_notes: bool = True,
    diagnostic_dir: Path | None = None,
    fit_archive: Path | None = None,
) -> Evidence:
    """Collect model evidence. Supply a working directory for interactive fit replays and optionally a directory of original run exports."""
    e = Evidence(model.name, model.title or model.name, "Library")
    if model.description:
        e.section("Purpose", p(model.description))
    e.model(model.model_path, include_notes=include_notes)
    root = model.root
    records = []
    for path in sorted((root / "data").glob("**/.*_study.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        records.append(
            (
                rec["study"],
                rec.get("pkdb_id"),
                rec.get("collected"),
                rec.get("updated"),
                len(rec.get("tables", {})),
            )
        )
        e.files[str(path.relative_to(root))] = path
    if records:
        e.section(
            "Study sources",
            table(
                "Local PK-DB snapshots, including source tables outside the fit.",
                ("Study", "PK-DB", "Collected", "Updated", "Tables"),
                records,
                "studies",
            ),
        )
    todo = root / "TODO.md"
    e.todos = tasks(todo)
    if todo.is_file():
        e.files["TODO.md"] = todo
    for folder in (
        [model.adopted_record(fid) for fid in model.adopted_ids]
        if fits is None
        else fits
    ):
        e.fit(folder)
    if diagnostic_dir is not None:
        from pkpdsim.report.diagnostics import diagnostic_plots

        e.fit_figures = diagnostic_plots(
            model, e.fit_figures, diagnostic_dir, fit_archive
        )
    if (
        simulation_dir is None
        and (model.simulation_dir / "all" / "index.html").is_file()
    ):
        simulation_dir = model.simulation_dir / "all"
    if simulation_dir:
        e.simulations(simulation_dir)
    elif model.experiments:
        classes = model.load_experiments()
        e.section(
            "Registered experiments",
            table(
                "Registered groups. Run simulations to populate the figures.",
                ("Group", "Experiments"),
                [
                    (k, ", ".join(v.__name__ for v in group))
                    for k, group in classes.items()
                ],
                "registry",
            ),
        )
    return e
