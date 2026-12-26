"""Write a model and a library of model reports for offline use."""

import csv
import gzip
import html
import json
import re
import shutil
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from urllib.parse import quote

from sbmlsim.report.document import Block, Document, Figure, Section, Table, Text, p
from sbmlsim.report.figures import write_figure_script
from sbmlsim.report.render import HTMLRenderer, TypstRenderer, compile_pdf

from pkpdsim.report.evidence import Evidence, Score, table, text

ASSETS = Path(__file__).parent
esc = html.escape


def percent(value: float | None) -> str:
    """Format a coverage fraction without treating missing as zero."""
    return "n/a" if value is None else f"{value:.1%}"


def _plain(task: str) -> str:
    """Keep Markdown source in the exports and show plain text in print."""
    return re.sub(r"(\*\*|`)(.+?)\1", r"\2", task)


def _document(e: Evidence, folder: Path) -> Document:
    summary: list[Block] = [
        p(f"{e.family} · {len(e.figures)} figures · {len(e.todos)} open review items")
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
    sections = [Section("Assessment", tuple(summary), label="assessment"), *e.sections]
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
    if e.figures:
        plots = []
        directory = folder / "figures"
        directory.mkdir()
        for i, (caption, path) in enumerate(e.figures, 1):
            target = directory / f"chart-{i:04d}{path.suffix.lower()}"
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
                    f"panel-{i}",
                )
            )
        sections.append(
            Section("Fits and simulation profiles", tuple(plots), label="plots")
        )
    return Document(e.title, tuple(sections))


def _wrap(s: str) -> str:
    # Let Typst break SBML identifiers and URLs even in a narrow table column.
    return re.sub(r"([^\s]{13})(?=\S)", r"\1" + "\u200b", s)


def _paper(block: Block) -> Block:
    if isinstance(block, Section):
        return replace(block, blocks=tuple(_paper(b) for b in block.blocks))
    if isinstance(block, Table):
        return replace(
            block,
            rows=tuple(
                tuple(_wrap(x) if isinstance(x, str) else x for x in row)
                for row in block.rows
            ),
        )
    return block


def _head(title: str) -> str:
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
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


def _print(doc: Document, typ: Path, pdf: bool) -> None:
    source = TypstRenderer().render(
        replace(doc, blocks=tuple(_paper(s) for s in doc.blocks))
    )
    source = source.replace(
        "#set text(size: 10pt)", (ASSETS / "paper.typ").read_text(encoding="utf-8"), 1
    )
    typ.write_text(source, encoding="utf-8")
    if pdf:
        compile_pdf(typ)


def write_report(
    evidence: Evidence, folder: Path, *, pdf: bool = True, library: bool = False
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
        f'<a href="#{esc(s.label)}">{esc(s.title)}</a>'
        for s in doc.blocks
        if isinstance(s, Section)
    )
    back = '<a class="back" href="../index.html">All models</a>' if library else ""
    download = '<a class="button" href="report.pdf">PDF</a>' if pdf else ""
    body = HTMLRenderer(folder).fragment(doc)
    script = write_figure_script(folder)
    page = (
        _head(doc.title)
        + f"""<body class="report"><header>{back}<span>MODEL REPORT</span>
<a href="report.typ">Typst</a>{download}</header>
<div class="layout"><aside><nav>{nav}<a href="#files">Downloads</a></nav></aside>
<main><h1>{esc(doc.title)}</h1>{body}
<section id="files"><h2>Downloads</h2><div class="downloads"><a href="summary.json">Report summary</a>{"".join(links)}</div></section></main></div>
<script>{(ASSETS / "report.js").read_text(encoding="utf-8")}</script><script src="{script.name}"></script></body></html>"""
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
        {"kind": "model-report", "schema": 1, "model": evidence.name, "pdf": pdf},
    )
    return folder


def _worst(scores: Sequence[Score]) -> Score | None:
    eligible = [
        s
        for s in scores
        if s.split.lower() in {"validation", "held_out", "test", "evaluation"}
        and s.n
        and s.gmfe is not None
    ]
    return max(eligible, key=lambda s: s.gmfe or 0, default=None)


def write_index(
    root: Path,
    reports: Sequence[Path],
    *,
    pdf: bool = True,
    appendix: Sequence[Section] = (),
    downloads: dict[str, Path] | None = None,
) -> Path:
    """Index sibling reports using the worst evaluable test split per model."""
    records = []
    tasks = []
    rows = []
    overview = []
    above = 0
    if not reports:
        raise ValueError("Expected at least one model report")
    for folder in sorted(reports):
        if folder.parent.resolve() != root.resolve():
            raise ValueError("Reports must be immediate children of the index")
        item = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
        if item["schema"] != 1:
            raise ValueError("Unsupported report schema")
        ddi = item["ddi"]
        if isinstance(ddi, bool) or not isinstance(ddi, int) or ddi < 0:
            raise ValueError("Expected a non-negative integer DDI count")
        url = quote(folder.name)
        score = _worst([Score(**r) for r in item["scores"]])
        name = esc(item["name"])
        gmfe = score.gmfe if score else None
        status = "Unscored" if gmfe is None else "Above 2" if gmfe > 2 else "Up to 2"
        tag = "missing" if gmfe is None else "alert" if gmfe > 2 else "ok"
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
        selection = f"{score.fit} / {score.split}" if score else "No test GMFE"
        above += int(gmfe is not None and gmfe > 2)
        overview.append(
            (
                item["name"],
                item["family"],
                gmfe,
                score.n if score else None,
                percent(score.within_two if score else None),
                audit,
                ddi,
                len(item["todos"]),
            )
        )
        rows.append(f"""<tr data-status="{status}" data-family="{esc(item["family"])}" data-tasks="{len(item["todos"])}" data-ddi="{ddi}" data-gap="{coverage.get("total", 0) - coverage.get("evaluated", 0)}">
<td><a href="{url}/index.html">{name}</a><small>{esc(item["family"])}</small></td>
<td title="{esc(selection)}"><span class="{tag}">{text(round(gmfe, 2) if gmfe is not None else None)}</span><small>{esc(score.split if score else "unscored")}</small></td>
<td>{score.n if score else "n/a"}</td><td>{percent(score.within_two if score else None)}</td><td>{audit}</td><td>{ddi}</td>
<td><button type="button" aria-expanded="false">{len(item["todos"])} tasks · {len(item["warnings"])} flags</button></td><td>{report_pdf}</td></tr>
<tr class="details" hidden><td colspan="8"><strong>{name}</strong> · {esc(selection)}<ul>{warnings}{detail}</ul>{"" if warnings or detail else "No recorded tasks or warnings."}</td></tr>""")
    _save(root, "library.json", {"schema": 1, "models": records})
    with (root / "todos.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["model", "source", "priority", "task"])
        writer.writerows(tasks)
    families = "".join(
        f"<option>{esc(v)}</option>"
        for v in sorted({str(i["family"]) for i in records})
    )
    title = "Model library"
    priorities = "".join(
        f"<option>{esc(v)}</option>" for v in sorted({t[2] for t in tasks if t[2]})
    )
    count = sum(i["selected"] is not None for i in records)
    totals = f"{len(records)} models · {count} with test GMFE · {above} above 2 · {len(records) - count} unscored · {len(tasks)} open review items"
    explanation = "The table shows the largest recorded test GMFE per model. The sample size and twofold coverage refer to that split. One is perfect agreement. Different studies, populations and endpoints limit comparisons. OSP counts show evaluated profiles over project profiles. DDI counts show evaluated comparisons for either participant."
    section = Section(
        "Model quality",
        (
            p(totals),
            p(explanation),
            table(
                "Quality and open review items by model",
                ("Model", "Family", "GMFE", "n", "Within 2×", "OSP", "DDI", "Tasks"),
                overview,
                "quality",
                "llrrrrrr",
            ),
        ),
        label="models",
    )
    _print(Document(title, (section, *appendix)), root / "library.typ", pdf)
    more = ""
    links = []
    if appendix:
        doc = Document(title, tuple(appendix))
        _tsv(root, doc, refresh=True)
        more = HTMLRenderer(root).fragment(doc)
        links.extend(f'<a href="#{esc(s.label)}">{esc(s.title)}</a>' for s in appendix)
    for label, file in (downloads or {}).items():
        if file.parent.resolve() != root.resolve() or not file.is_file():
            raise ValueError("Downloads must be files in the library directory")
        links.append(f'<a href="{quote(file.name)}">{esc(label)}</a>')
    pdf_link = '<a class="button" href="library.pdf">PDF</a>' if pdf else ""
    page = (
        _head(title)
        + f"""<body><header><span>PBPK / MODEL REVIEW</span><a href="library.json">JSON</a><a href="todos.tsv">Open tasks</a><a href="library.typ">Typst</a>{pdf_link}</header>
<main class="overview"><h1>{title}</h1>
<p class="totals">{totals}</p>
<p>{explanation}</p><div class="downloads">{"".join(links)}</div>
<div class="tools"><input name="search" type="search" aria-label="Search models and tasks" placeholder="Search models and tasks"><select name="family" aria-label="Model family"><option value="">All families</option>{families}</select>
<select name="evidence" aria-label="Filter"><option value="">All evidence</option><option>Above 2</option><option>Up to 2</option><option>Unscored</option><option>Open tasks</option><option>OSP gaps</option><option>DDI</option></select>
<select name="priority" aria-label="Task priority"><option value="">All priorities</option>{priorities}</select>
<output aria-live="polite"></output></div><div class="scroll"><table><thead><tr>
<th>Model</th><th>GMFE</th><th>n</th><th>Within 2×</th><th>OSP</th><th>DDI</th><th>Review</th><th>Report</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>{more}</main>
<script>{(ASSETS / "index.js").read_text(encoding="utf-8")}</script><script>{(ASSETS / "report.js").read_text(encoding="utf-8")}</script></body></html>"""
    )
    (root / "index.html").write_text(page, encoding="utf-8")
    return root / "index.html"
