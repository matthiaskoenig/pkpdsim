"""Write a model and a library of model reports for offline use."""

import csv
import gzip
import html
import json
import re
import shutil
from collections.abc import Sequence
from pathlib import Path
from urllib.parse import quote

from sbmlsim.report.document import Block, Document, Figure, Section, Table, Text, p
from sbmlsim.report.figures import write_figure_script
from sbmlsim.report.render import HTMLRenderer, TypstRenderer, compile_pdf

from pkpdsim.report.comparison import bar, cell, metric, pairs, quality_cells
from pkpdsim.report.evidence import Evidence, table

ASSETS = Path(__file__).parent
esc = html.escape


def percent(value: float | None) -> str:
    """Format a coverage fraction without treating missing as zero."""
    return "n/a" if value is None else f"{value:.1%}"


def _plain(task: str) -> str:
    """Keep Markdown source in the exports and show plain text in print."""
    return re.sub(r"(\*\*|`)(.+?)\1", r"\2", task)


def _methods(software: dict[str, str]) -> Section:
    """Distinguish software used for reporting from historical build records."""
    blocks: list[Block] = []
    blocks.extend(
        [
            p(
                "The model equations describe how administered material moves between compartments and how it is transformed or eliminated. Concentration is amount divided by the corresponding volume. The SBML files contain the rate laws, units and initial conditions used to define these processes."
            ),
            p(
                "A simulation pairs the model with a protocol including dose, route, timing and subject characteristics. Check the analyte, sample matrix, time origin and units before comparing measurements with the predicted curve."
            ),
            p(
                "A fit estimates parameters using selected observations. Performance on those observations describes calibration. Related arms may share participants or controls. External evaluation requires independent data. AUC measures exposure over a stated interval. Cmax is peak concentration and Tmax is the time of that peak. Sampling can miss the simulated maximum."
            ),
        ]
    )
    blocks.append(
        p(
            "The versions below identify the software available when this report was built. Archived fits and simulations may have used earlier versions. Their original records take precedence."
        )
    )
    blocks.append(
        table(
            "Report environment", ("Component", "Version"), software.items(), "software"
        )
    )
    return Section(
        "Methods and software",
        tuple(blocks),
        label="methods",
    )


def _brand(folder: Path) -> None:
    for name in ("logo.svg", "logo-dark.svg", "favicon.svg"):
        shutil.copyfile(ASSETS / name, folder / name)


def _document(e: Evidence, folder: Path) -> Document:
    summary: list[Block] = [
        p(
            f"{e.family} · {len(e.figures)} simulation plots · {len(e.fit_figures)} fit diagnostics · {len(e.todos)} open review item{'s' if len(e.todos) != 1 else ''}"
        )
    ]
    if e.scores:
        summary.append(
            table(
                "Performance by recorded split",
                ("Fit or analysis", "Set", "n", "GMFE", "Within 2×"),
                [
                    (s.fit, s.split, s.n, s.gmfe, percent(s.within_two))
                    for s in e.scores
                ],
                "scores",
                "llrrr",
            )
        )
        summary.append(
            p(
                "Geometric mean fold error (GMFE) is the exponential of the mean absolute log prediction-to-observation ratio. One indicates agreement. Twofold coverage is the share between half and twice the observed value. Training and related observations are not independent validation."
            )
        )
    else:
        summary.append(
            p(
                "No recorded fit metrics. Review the available simulation and study evidence before assessing performance."
            )
        )
    for message in e.warnings:
        summary.append(p(message))
    sections = []
    if e.overviews:
        folder.joinpath("figures").mkdir()
        diagrams = []
        for i, (caption, file) in enumerate(e.overviews, 1):
            if file.suffix.lower() not in {".svg", ".png", ".jpg", ".jpeg"}:
                raise ValueError(f"Unsupported overview format {file}")
            relative = f"figures/overview-{i}{file.suffix.lower()}"
            shutil.copyfile(file, folder / relative)
            diagrams.append(Figure(relative, (Text(caption),), f"diagram-{i}"))
        sections.append(Section("Model overview", tuple(diagrams), label="overview"))
    for group, label, title in (
        (e.figures, "plots", "Simulation profiles"),
        (e.fit_figures, "fit-plots", "Fit diagnostics"),
    ):
        if not group:
            continue
        plots = []
        directory = folder / "figures"
        directory.mkdir(exist_ok=True)
        for i, (caption, path) in enumerate(group, 1):
            stem = "chart" if label == "plots" else "fit"
            target = directory / f"{stem}-{i:04d}{path.suffix.lower()}"
            if target.suffix not in {".svg", ".png", ".jpg", ".jpeg"}:
                raise ValueError(f"Unsupported figure format {path}")
            shutil.copyfile(path, target)
            spec = path.with_suffix(".json")
            if (
                target.suffix == ".svg"
                and spec.is_file()
                and json.loads(spec.read_text(encoding="utf-8")).get("contract")
                == "figure/1"
            ):
                shutil.copyfile(spec, target.with_suffix(".json"))
            plots.append(
                Figure(
                    target.relative_to(folder).as_posix(),
                    (Text(caption),),
                    f"{label}-panel-{i}",
                )
            )
        sections.append(Section(title, tuple(plots), label=label))
    sections.extend(
        [
            Section("Assessment", tuple(summary), label="assessment"),
            *e.sections,
        ]
    )
    if e.todos:
        sections.append(
            Section(
                "Open review items",
                (
                    table(
                        "Unresolved tasks and source locations",
                        ("Source", "Priority", "Task"),
                        [(t.source, t.priority, _plain(t.text)) for t in e.todos],
                        "tasks",
                    ),
                ),
                label="review",
            )
        )
    sections.append(_methods(e.software))
    return Document(e.title, tuple(sections))


def _report_script() -> str:
    """Embed the same offline table behavior in the library and individual reports."""
    return "\n".join(
        (ASSETS / file).read_text(encoding="utf-8")
        for file in ("tables.js", "report.js")
    )


def _head(title: str) -> str:
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="favicon.svg" type="image/svg+xml">
<title>{esc(title)}</title><style>{(ASSETS / "style.css").read_text(encoding="utf-8")}</style></head>"""


def _save(folder: Path, name: str, data: dict) -> None:
    (folder / name).write_text(
        json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
        encoding="utf-8",
    )


def _tsv(folder: Path, doc: Document, *, refresh: bool = False) -> None:
    directory = folder / "tables"
    directory.mkdir(exist_ok=refresh)
    labels = set()
    for section in doc.blocks:
        if isinstance(section, Section):
            for block in section.blocks:
                if isinstance(block, Table):
                    if (
                        not re.fullmatch(r"[a-zA-Z0-9_-]+", block.label)
                        or block.label in labels
                    ):
                        raise ValueError("Invalid table identifier")
                    labels.add(block.label)
                    with (directory / f"{block.label}.tsv").open(
                        "w" if refresh else "x", encoding="utf-8", newline=""
                    ) as stream:
                        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                        writer.writerow(block.header)
                        writer.writerows(block.rows)


def _print(doc: Document, typ: Path, pdf: bool, *, atlas: bool = False) -> None:
    _brand(typ.parent)
    source = TypstRenderer().render(doc)
    if atlas and (typ.parent / "atlas-print.svg").exists():
        source = source.replace(
            "#align(center, text(size: 16pt",
            '#page(flipped: true)[#align(center + horizon, image("atlas-print.svg",width: 100%))]\n#align(center, text(size: 16pt',
            1,
        )
    source = source.replace(
        "#set text(size: 10pt)", (ASSETS / "paper.typ").read_text(encoding="utf-8"), 1
    )
    # Keep portrait schematics on a single page without stretching landscape views.
    source = re.sub(
        r'image\("(figures/overview-\d+\.\w+)", width: 100%\)',
        r'context { let drawing = image("\1", width: 100%); if measure(drawing).height > 190mm { image("\1", height: 190mm) } else { drawing } }',
        source,
    )
    typ.write_text(source, encoding="utf-8")
    if pdf:
        compile_pdf(typ)


def write_report(
    evidence: Evidence,
    folder: Path,
    *,
    pdf: bool = True,
    library: bool = False,
    related: dict[str, Path] | None = None,
) -> Path:
    """Build both editions in an empty directory from a single document.

    Supply trusted model packages and local figure files. All exported references
    are relative and no server or external assets are needed.
    """
    folder.mkdir(exist_ok=True, parents=True)
    if any(folder.iterdir()):
        raise ValueError(f"Expected empty report directory {folder}")
    doc = _document(evidence, folder)
    _tsv(folder, doc)
    links = []
    for name, file in evidence.files.items():
        key = Path(name)
        if key.is_absolute() or ".." in key.parts or "\\" in name:
            raise ValueError("Invalid attachment name")
        target = folder / "records" / key
        target.parent.mkdir(exist_ok=True, parents=True)
        if name.startswith("protocols/") and file.stat().st_size > 1_000_000:
            name += ".gz"
            with (
                file.open("rb") as src,
                gzip.open(str(target) + ".gz", "wb", compresslevel=3) as dest,
            ):
                shutil.copyfileobj(src, dest)
        else:
            shutil.copyfile(file, target)
        links.append(f'<a href="records/{quote(name)}">{esc(name)}</a>')
    _print(doc, folder / "report.typ", pdf)
    nav = "".join(
        ('<a href="#files">Downloads</a>' if s.label == "methods" else "")
        + f'<a href="#{esc(s.label)}">{esc(s.title)}</a>'
        for s in doc.blocks
        if isinstance(s, Section)
    )
    back = '<a class="back" href="../index.html">Model overview</a>' if library else ""
    download = '<a class="button" href="report.pdf">PDF</a>' if pdf else ""
    app = (
        '<a class="button" href="#app">App</a>' if "app.html" in evidence.files else ""
    )
    body = HTMLRenderer(folder).fragment(doc)
    if app:
        target = next(
            s.label
            for s in doc.blocks
            if isinstance(s, Section) and s.label != "overview"
        )
        anchor = f'<a href="#{esc(target)}">'
        nav = nav.replace(anchor, '<a href="#app">Interactive app</a>' + anchor, 1)
        section = f'<section id="{esc(target)}">'
        embedded = f"""<section id="app">
<div class="app-heading"><h2>Interactive app</h2><a href="records/app.html" target="_blank" rel="noopener">Open in new tab</a></div>
<iframe src="records/app.html" title="{esc(doc.title)} simulator" loading="lazy"></iframe>
</section>"""
        body = body.replace(section, embedded + section, 1)
    downloads = f'<section id="files"><h2>Downloads</h2><div class="downloads"><a href="summary.json">Report summary</a>{"".join(links)}</div></section>'
    methods = '<section id="methods">'
    body = body.replace(methods, downloads + methods, 1)
    # Older calibration archives keep the rendered vector layers without a figure specification.
    archived = {
        path.name: path.read_text(encoding="utf-8")
        for path in (folder / "figures").glob("fit-*.svg")
        if not path.with_suffix(".json").exists()
    }
    if archived:
        vectors = json.dumps(archived).replace("<", "\\u003c")
        body += f'<script id="fit-vectors" type="application/json">{vectors}</script>'
    if related:
        references = []
        for label, path in related.items():
            if path.is_absolute() or path.suffix != ".html":
                raise ValueError("Related reports need relative HTML paths")
            references.append(f'<a href="{quote(path.as_posix())}">{esc(label)}</a>')
        body = f'<div class="downloads">{"".join(references)}</div>' + body
    if evidence.sensitivity:
        data = json.dumps(evidence.sensitivity, allow_nan=False).replace("<", "\\u003c")
        body += f'<script id="effect-data" type="application/json">{data}</script>'
    script = write_figure_script(folder)
    page = (
        _head(doc.title)
        + f"""<body class="report"><header><img src="logo-dark.svg" alt="pkpdsim" class="brand"><span>Model report</span>{back}{app}
<a href="report.typ">Typst</a>{download}</header>
<div class="layout"><aside><nav>{nav}</nav></aside>
<main><h1>{esc(doc.title)}</h1>{body}</main></div>
<script>{_report_script()}</script><script src="{script.name}"></script></body></html>"""
    )
    (folder / "index.html").write_text(page, encoding="utf-8")
    _save(
        folder,
        "summary.json",
        {
            **evidence.summary(),
            "files": sorted(
                f.relative_to(folder / "records").as_posix()
                for f in (folder / "records").rglob("*")
                if f.is_file()
            ),
        },
    )
    _save(
        folder,
        "run.json",
        {
            "kind": "model-report",
            "schema": 1,
            "model": evidence.name,
            "pdf": pdf,
            "software": evidence.software,
        },
    )
    return folder


def _check_counts(record: dict, *keys: str) -> None:
    """Validate counts read from a report before using them in the index."""
    for key in keys:
        value = record.get(key)
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            label = "DDI" if key == "ddi" else key
            raise ValueError(f"Expected a non-negative integer {label} count")


def write_index(
    root: Path,
    reports: Sequence[Path],
    *,
    pdf: bool = True,
    appendix: Sequence[Section] = (),
    downloads: dict[str, Path] | None = None,
    atlas: Path | None = None,
) -> Path:
    """Compare sibling reports, optionally embedding a trusted SVG as the landing page."""
    if atlas and (
        atlas.parent.resolve() != root.resolve()
        or atlas.suffix != ".svg"
        or not atlas.is_file()
    ):
        raise ValueError("Supply a local trusted SVG in the library directory")
    records = []
    tasks = []
    rows = []
    overview = []
    diagnostics = []
    drug_effects = []
    above = 0
    if not reports:
        raise ValueError("Expected at least one model report")
    for folder in sorted(reports):
        if folder.parent.resolve() != root.resolve():
            raise ValueError("Reports must be immediate children of the index")
        item = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
        if item["schema"] != 1:
            raise ValueError("Unsupported report schema")
        _check_counts(item, "ddi")
        ddi = item["ddi"]
        url = quote(folder.name)
        item.pop("software", None)
        pk, pd = pairs(item)
        score = pk.validation
        quality = item.get("quality", {})
        sensitivity = quality.get("sensitivity")
        if sensitivity:
            _check_counts(sensitivity, "reliable", "outputs")
        rank_deficient = any(
            d.get("rank") is not None and d["rank"] < d["parameters"]
            for d in quality.get("details", [])
        )
        name = esc(item["name"])
        gmfe = score.gmfe if score else None
        status = "Unscored" if gmfe is None else "Above 2" if gmfe > 2 else "Up to 2"
        coverage = item["coverage"]
        audit = (
            f"{coverage['evaluated']} / {coverage['total']}"
            if coverage.get("total")
            else "n/a"
        )
        report_pdf = (
            f'<a href="{url}/report.pdf">PDF</a>'
            if (folder / "report.pdf").exists()
            else ""
        )
        records.append(
            dict(item, folder=folder.name, selected=score.fit if score else None)
        )
        detail = "".join(
            f"""<li data-priority="{esc(t["priority"])}"><b>{esc(t["source"])} {esc(t["priority"])}</b> {esc(_plain(t["text"]))}</li>"""
            for t in item["todos"]
        )
        warnings = "".join(f"<li>{esc(t)}</li>" for t in item["warnings"])
        for task in item["todos"]:
            tasks.append((item["name"], task["source"], task["priority"], task["text"]))
        selection = f"{score.fit} / {score.split}" if score else "No PK test GMFE"
        above += int(gmfe is not None and gmfe > 2)
        overview.append(
            (
                item["name"],
                item["family"],
                metric(pk.training),
                metric(score),
                percent(score.within_two if score else None),
                audit,
                ddi,
                len(item["todos"]),
            )
        )
        summary = (
            f"{sensitivity['reliable']} / {sensitivity['outputs']}"
            if sensitivity
            else "n/a"
        )
        checks = quality.get("credibility")
        outcome = "n/a"
        badge = "n/a"
        if checks:
            _check_counts(
                checks, "passed", "applicable", "failed", "supported", "contexts"
            )
            tests = f"{checks['passed']}/{checks['applicable']} checks"
            verdicts = (
                f"{checks['supported']}/{checks['contexts']} contexts supported"
                if checks["contexts"]
                else "Verification only"
            )
            outcome = tests + " · " + verdicts
            style = "deficit" if checks["failed"] else "full"
            badge = f'<a href="{url}/index.html#credibility"><span class="badge {style}">{tests}</span></a><small>{verdicts}</small>'
        app_link = (
            f' <a href="{url}/records/app.html">App</a>'
            if (folder / "records/app.html").is_file()
            else ""
        )
        diagnostics.append(
            (
                item["name"],
                quality.get("parameters"),
                quality.get("identifiability"),
                quality.get("profiles"),
                summary,
                outcome,
            )
        )
        drug_effects.append(
            (
                item["name"],
                quality.get("pd"),
                quality.get("pd_status"),
                metric(pd.training),
                metric(pd.validation),
            )
        )
        info, endpoint = quality_cells(item, url)
        fraction = score.within_two if score else None
        if coverage.get("total"):
            audit = bar(audit, coverage["evaluated"] / coverage["total"])
        pd_status = esc(quality.get("pd_status", ""))
        rows.append(f"""<tr data-status="{status}" data-family="{esc(item["family"])}" data-tasks="{len(item["todos"])}" data-ddi="{ddi}" data-failures="{checks["failed"] if checks else 0}" data-gap="{coverage.get("total", 0) - coverage.get("evaluated", 0)}" data-pd="{pd_status}" data-rank="{int(rank_deficient)}" data-pce="{int(bool(sensitivity))}">
<td><a href="{url}/index.html">{name}</a><small>{esc(item["family"])} {report_pdf}{app_link}</small></td>
{cell(pk.training)}{cell(score)}<td>{bar(percent(fraction), fraction)}</td>{info}{endpoint}{cell(pd.training)}{cell(pd.validation)}
<td>{audit}</td><td>{ddi}</td><td>{badge}</td>
<td><button type="button" aria-expanded="false">{len(item["todos"])} tasks · {len(item["warnings"])} flags</button></td></tr>
<tr class="details" hidden><td colspan="15"><div class="review-body"><strong>{name}</strong> · {esc(selection)}<ul>{warnings}{detail}</ul>{" " if warnings or detail else "No recorded tasks or warnings."}</div></td></tr>""")
    _save(root, "library.json", {"schema": 1, "models": records})
    with (root / "todos.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["model", "source", "priority", "task"])
        writer.writerows(tasks)
    families = "".join(
        f"<option>{esc(v)}</option>"
        for v in sorted({str(i["family"]) for i in records})
    )
    title = "Model comparison"
    priorities = "".join(
        f"<option>{esc(v)}</option>" for v in sorted({t[2] for t in tasks if t[2]})
    )
    count = sum(i["selected"] is not None for i in records)
    totals = f"{len(records)} models · {count} with PK test GMFE · {above} above 2 · {len(records) - count} unscored · {len(tasks)} open review items"
    explanation = "Each training and validation cell shows geometric mean fold error (GMFE) and the observation count. One indicates agreement. If several fits exist, each domain shows the largest evaluable validation, test, held-out or evaluation GMFE with its matching training fit. Without a test score the first training fit is shown. Candidate fits and related arms are excluded. Compare populations and endpoints before interpreting differences."
    definitions = "Within 2× refers to the displayed PK test set. Parameters count distinct fitted quantities across fits. Local rank compares estimable directions with parameters in each fit. A rank deficit signals weakly constrained directions. Full rank alone cannot establish identifiability. Identifiable counts bounded parameter profiles among those evaluated. Study calibrations use an approximate weighted cost threshold. Joint and candidate results are labeled separately. Credibility lists applicable verification checks passed and contexts supported. Open a check count to inspect failures and limitations. PCE counts outputs passing the polynomial chaos quality screen out of all attempted outputs. Select a count to see the response to each parameter. Study profiles show evaluated and available counts. DDI counts include either participant."
    pd_note = "Pharmacodynamic (PD) endpoints describe modeled responses. A dedicated fit may cover only some endpoints. Missing scores indicate no eligible fit or split."
    section = Section(
        "Model quality",
        (
            p(totals),
            p(explanation),
            p(definitions),
            table(
                "PK performance, evidence and review items",
                (
                    "Model",
                    "Family",
                    "Training",
                    "Test",
                    "Within 2×",
                    "Studies",
                    "DDI",
                    "Tasks",
                ),
                overview,
                "quality",
                "llrrrrrr",
            ),
            table(
                "Identifiability and sensitivity",
                ("Model", "Parameters", "Local rank", "Profiles", "PCE", "Credibility"),
                diagnostics,
                "identifiability",
            ),
            p(pd_note),
            table(
                "Pharmacodynamic endpoints and fit results",
                ("Model", "PD endpoints", "Status", "Training", "Test"),
                drug_effects,
                "pharmacodynamics",
            ),
        ),
        label="models",
    )
    publication = Document(title, (section, *appendix))
    _print(publication, root / "library.typ", pdf, atlas=bool(atlas))
    _tsv(root, publication, refresh=True)
    doc = Document(title, tuple(appendix))
    more = HTMLRenderer(root).fragment(doc)
    links = [f'<a href="#{esc(s.label)}">{esc(s.title)}</a>' for s in appendix]
    for label, file in (downloads or {}).items():
        if file.parent.resolve() != root.resolve() or not file.is_file():
            raise ValueError("Downloads must be files in the library directory")
        links.append(f'<a href="{quote(file.name)}">{esc(label)}</a>')
    pdf_link = '<a class="button" href="library.pdf">PDF</a>' if pdf else ""
    back = '<a href="index.html">Model overview</a>' if atlas else ""
    exports = '<a href="library.json">JSON</a><a href="todos.tsv">Open tasks</a><a href="library.typ">Typst</a>'
    comparison = f"""<main class="overview"><h1 id="models">{title}</h1>
<p class="totals">{totals}</p>
<details class="guide"><summary>How to read the table</summary><p>{explanation}</p><p>{definitions}</p><p>{pd_note}</p><div class="downloads"><a href="tables/quality.tsv">PK results</a><a href="tables/identifiability.tsv">Identifiability and sensitivity</a><a href="tables/pharmacodynamics.tsv">PD results</a></div></details>
<div class="tools"><input name="search" type="search" aria-label="Search models and tasks" placeholder="Search models, endpoints and tasks"><select name="family" aria-label="Model family"><option value="">All families</option>{families}</select>
<select name="evidence" aria-label="Filter"><option value="">All evidence</option><option>Above 2</option><option>Up to 2</option><option>Unscored</option><option>Open tasks</option><option>Study gaps</option><option>DDI</option><option>PD modeled</option><option>PD fitted</option><option>Rank deficient</option><option>Failed checks</option><option>Polynomial chaos</option></select>
<select name="priority" aria-label="Task priority"><option value="">All priorities</option>{priorities}</select>
<output aria-live="polite"></output></div><div class="scroll"><table id="model-table"><thead><tr>
<th>Model</th><th>PK training</th><th>PK validation</th><th>Within 2×</th><th>Parameters</th><th>Local rank</th><th>Identifiable</th><th>PCE</th><th>PD endpoints</th><th>PD training</th><th>PD validation</th><th>Study profiles</th><th>DDI</th><th>Credibility</th><th>Review</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>
<div class="downloads">{"".join(links)}</div>{more}</main>
<script>{(ASSETS / "index.js").read_text(encoding="utf-8")}</script><script>{_report_script()}</script></body></html>"""
    page = (
        _head(title)
        + f"""<body><header><img src="logo-dark.svg" alt="pkpdsim" class="brand"><span>Model library</span>{back}{exports}{pdf_link}</header>"""
        + comparison
    )
    if atlas:
        (root / "comparison.html").write_text(page, encoding="utf-8")
        page = (
            _head("Model overview")
            + f"""<body class="atlas"><header><img src="logo-dark.svg" class="brand" alt="pkpdsim"><span>Model overview</span><button id="zoom" type="button" aria-pressed="false">Fit</button><a href="{quote(atlas.name)}">SVG</a>{pdf_link}<a class="button" href="#models">Compare models</a></header>
<div class="atlas-map" role="region" aria-label="Interactive model overview">{atlas.read_text(encoding="utf-8")}</div>
<script>{(ASSETS / "atlas.js").read_text(encoding="utf-8")}</script>"""
            + comparison.replace(
                "</h1>",
                f'</h1><div class="downloads"><a href="comparison.html">Table only</a>{exports}</div>',
                1,
            )
        )
    (root / "index.html").write_text(page, encoding="utf-8")
    return root / "index.html"
