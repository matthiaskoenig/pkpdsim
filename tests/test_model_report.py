"""Cross-model evidence, provenance, downloads and review filters."""

import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from sbmlsim.report.document import Section

from pkpdsim.report import Evidence, Score, Task, table, write_index, write_report
from pkpdsim.report.evidence import tasks


def test_base_install(tmp_path: Path) -> None:
    """Import both APIs and report a model without optional build or PDF tools."""
    model = Path(__file__).parent / "pkpdsim_toy" / "models" / "toy.xml"
    code = """
import sys
from pathlib import Path
sys.modules['libsbml'] = sys.modules['typst'] = None
from pkpdsim.ddi import Protocol, couple, evaluate
from pkpdsim.report import Evidence, write_report
e = Evidence('toy', 'Test', 'Library')
e.model(Path(sys.argv[1]))
write_report(e, Path(sys.argv[2]), pdf=False)
"""
    subprocess.run([sys.executable, "-c", code, str(model), str(tmp_path)], check=True)
    page = (tmp_path / "index.html").read_text(encoding="utf-8")
    assert "k * A * Vc" in page and "rate of the decay" in page
    assert (tmp_path / "report.typ").is_file()


def test_open_items(tmp_path: Path) -> None:
    path = tmp_path / "TODO.md"
    path.write_text(
        "## P1\n- [x] old\n- [ ] open\n  continued\n~~~\n- [ ] sample\n~~~\n## Open questions\n- why?\n"
    )
    assert tasks(path) == [
        Task("open continued", "TODO.md L3", "P1"),
        Task("why?", "TODO.md L9"),
    ]


def test_index(tmp_path: Path) -> None:
    e = Evidence("A&B", "Review <script>alert(1)</script>", "Exploratory")
    e.scores = [
        Score("training", "training", 140, 9),
        Score("best", "validation", 20, 1),
        Score("worst", "test", 9, 2.2, 0),
        Score("empty", "test", 0, 6),
    ]
    e.todos = [Task("<a>\tdata", "check", "P1")]
    a = write_report(e, tmp_path / "a", library=True, pdf=False)
    assert "<script>alert(1)" not in (a / "index.html").read_text(encoding="utf-8")
    b = write_report(
        Evidence("B", "Second", "Library"), tmp_path / "b", library=True, pdf=False
    )
    section = Section(
        "Comparison",
        (table("Results", ("Pair", "n"), [("A and B", 1)], "pairs"),),
        label="compare",
    )
    path = write_index(tmp_path, [b, a], appendix=[section])
    assert (tmp_path / "library.pdf").read_bytes().startswith(b"%PDF")
    assert "1 above 2 · 1 unscored" in path.read_text(encoding="utf-8")
    assert "0.0%" in path.read_text(encoding="utf-8")
    assert "A&amp;B" in path.read_text(encoding="utf-8")
    assert "<a>\tdata" not in path.read_text(encoding="utf-8")
    assert [
        i["selected"]
        for i in json.loads((tmp_path / "library.json").read_text(encoding="utf-8"))[
            "models"
        ]
    ] == ["worst", None]
    with (tmp_path / "todos.tsv").open() as file:
        assert list(csv.reader(file, delimiter="\t"))[1] == [
            "A&B",
            "check",
            "P1",
            "<a>\tdata",
        ]
    write_index(tmp_path, [a, b], pdf=False, appendix=[section])
    assert (
        (tmp_path / "tables/pairs.tsv")
        .read_text(encoding="utf-8")
        .endswith("A and B\t1\n")
    )
    assert 'href="library.pdf"' not in path.read_text(encoding="utf-8")


@pytest.mark.parametrize("ddi", ['"><b>untrusted</b>', True, -1, 0.5])
def test_index_rejects_invalid_ddi_count(tmp_path: Path, ddi: object) -> None:
    report = tmp_path / "model"
    report.mkdir()
    summary = Evidence("A", "Review", "Library").summary()
    summary["ddi"] = ddi
    (report / "summary.json").write_text(json.dumps(summary), encoding="utf-8")

    with pytest.raises(ValueError, match="DDI count"):
        write_index(tmp_path, [report], pdf=False)
    assert not (tmp_path / "index.html").exists()


@pytest.mark.parametrize(
    ("section", "key"), [("credibility", "passed"), ("sensitivity", "reliable")]
)
def test_index_rejects_invalid_quality_counts(
    tmp_path: Path, section: str, key: str
) -> None:
    report = tmp_path / "model"
    report.mkdir()
    summary = Evidence("A", "Review", "Library").summary()
    summary["quality"] = {section: {key: "<b>invalid</b>"}}
    (report / "summary.json").write_text(json.dumps(summary), encoding="utf-8")

    with pytest.raises(ValueError, match=f"{key} count"):
        write_index(tmp_path, [report], pdf=False)
    assert not (tmp_path / "index.html").exists()


def test_refuse_invalid_data(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="fraction"):
        Score("a", "validation", 4, 1.3, 25.0)
    with pytest.raises(ValueError, match="GMFE"):
        Score("a", "validation", 3, float("nan"))
    e = Evidence("test", "test", "test", files={"../bad": Path(__file__)})
    with pytest.raises(ValueError, match="attachment"):
        write_report(e, tmp_path / "a", pdf=False)
    assert not (tmp_path / "bad").exists()


def test_overview_and_environment(tmp_path: Path) -> None:
    """A flat model with archive diagrams starts with the same pair in both editions."""
    toy = Path(__file__).parent / "pkpdsim_toy" / "models" / "toy.xml"
    xml = tmp_path / "example_flat.xml"
    xml.write_bytes(toy.read_bytes())
    for name in ("example_body", "example"):
        (tmp_path / f"{name}.svg").write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="60" height="90">'
            f'<text x="0" y="12">{name}</text></svg>',
            encoding="utf-8",
        )
    evidence = Evidence("example", "Sample", "Library")
    evidence.model(xml, include_notes=False)
    evidence.figures.append(("Study", tmp_path / "example.svg"))
    evidence.fit_figures.append(("Calibration", tmp_path / "example_body.svg"))
    folder = write_report(evidence, tmp_path / "example", library=True)
    for name in ("index.html", "report.typ"):
        page = (folder / name).read_text(encoding="utf-8")
        assert (
            page.index("overview-1.svg")
            < page.index("overview-2.svg")
            < page.index("chart-0001.svg")
            < page.index("fit-0001.svg")
            < page.index("<h2>Assessment" if name.endswith(".html") else "= Assessment")
            < page.index(
                "<h2>Methods and software"
                if name.endswith(".html")
                else "= Methods and software"
            )
        )
        if name.endswith(".html"):
            assert page.index('<section id="files">') < page.index(
                '<section id="methods">'
            )
        assert "Methods and software" in page and "sbmlsim-core" in page
        assert "rate of the decay" in page
    assert "example_body" in (folder / "figures/overview-1.svg").read_text(
        encoding="utf-8"
    )
    assert (folder / "report.pdf").read_bytes().startswith(b"%PDF")
    data = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    assert len(data["overviews"]) == 2 and data["software"]["pkpdsim"]
    assert (
        data["software"]
        == json.loads((folder / "run.json").read_text(encoding="utf-8"))["software"]
    )
    for file in ("logo.svg", "logo-dark.svg", "favicon.svg"):
        assert (folder / file).read_bytes() == (
            Path(__file__).parents[1] / "docs/images/brand" / file
        ).read_bytes()
    index = write_index(tmp_path, [folder], pdf=False)
    assert "Identifiable" in index.read_text(encoding="utf-8")
    for directory, stem in [(tmp_path, "library"), (folder, "report")]:
        for filename in ["index.html", f"{stem}.typ"]:
            text = (directory / filename).read_text(encoding="utf-8")
            assert not re.search(r"\bOSP\b|Open-Systems-Pharmacology", text, re.I)
    assert (folder / "tables/software.tsv").is_file()
    assert not (tmp_path / "tables/software.tsv").exists()
    assert "Report environment" not in index.read_text(encoding="utf-8")
    assert "\u200b" not in (folder / "report.typ").read_text(encoding="utf-8")


def test_atlas_and_domain_scores(tmp_path: Path) -> None:
    e = Evidence("parent", "Parent", "Human")
    e.scores = [
        Score("pk", "training", 22, 1.24),
        Score("other", "training", 33, 1.56),
        Score("other", "held_out", 8, 2.71, 0.375),
        Score("pd", "training", 44, 1.78),
        Score("pd", "validation", 18, 3.19),
        Score("candidate", "candidate validation", 120, 6),
    ]
    e.quality = {"pd_fits": ["pd"], "pd": "Blood pressure", "pd_status": "Fitted"}
    folder = write_report(e, tmp_path / "parent", pdf=False)
    svg = tmp_path / "atlas.svg"
    svg.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg"><a href="parent/index.html"><text>parent</text></a></svg>'
    )
    landing = write_index(tmp_path, [folder], atlas=svg, pdf=False)
    assert svg.read_text(encoding="utf-8") in landing.read_text(encoding="utf-8")
    html = landing.read_text(encoding="utf-8")
    assert html.index("<svg") < html.index('id="model-table"')
    assert 'href="#models"' in html
    assert "width:37.50%" in html and "37.5%" in html
    assert 'class="badge fitted"' in html
    page = (tmp_path / "comparison.html").read_text(encoding="utf-8")
    assert "Report environment" not in page
    assert "Blood pressure" in page
    assert "1.56" in page and "training · 33" in page and "training · 22" not in page
    assert "held out · 8" in page and "validation · 18" in page
    assert "candidate validation" not in page
    record = json.loads((tmp_path / "library.json").read_text(encoding="utf-8"))
    assert record["models"][0]["selected"] == "other"
    assert "software" not in record and "software" not in record["models"][0]
    with pytest.raises(ValueError, match="trusted SVG"):
        write_index(tmp_path, [folder], atlas=tmp_path / "missing.svg", pdf=False)


def test_verification_limits_and_offline_app(tmp_path: Path) -> None:
    from pkpdsim.report import credibility

    e = Evidence("toy", "Toy", "Library")
    check = {
        "check": "balance",
        "status": "failed",
        "cases": 2,
        "label": "Mass balance",
        "statement": "Conservation",
        "problems": ["Missing mass"],
    }
    skip = dict(check, check="oral", status="not_applicable", label="Oral")
    verification = {"battery": {"results": [check, skip]}}
    with pytest.raises(ValueError, match="different model"):
        credibility(e, verification, {"provenance": {"model": "other"}, "contexts": []})
    with pytest.raises(ValueError, match="repeated"):
        credibility(e, {"battery": {"results": [check, check]}})
    credibility(e, verification)
    assert e.quality["credibility"] == {
        "passed": 0,
        "failed": 1,
        "applicable": 1,
        "contexts": 0,
        "supported": 0,
    }
    app = tmp_path / "offline.html"
    app.write_text("<html>Test application</html>")
    e.files["app.html"] = app
    diagram = tmp_path / "diagram.svg"
    diagram.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="50" height="50"/>'
    )
    e.overviews.append(("Anatomy", diagram))
    e.figures.append(("Observation", diagram))
    folder = write_report(e, tmp_path / "toy", library=True, pdf=False)
    page = (folder / "index.html").read_text(encoding="utf-8")
    assert "Missing mass" in page and "No context-specific verdict" in page
    assert 'href="records/app.html"' in page
    assert (
        page.index('<section id="overview">')
        < page.index('<section id="app">')
        < page.index('<section id="plots">')
    )
    assert '<iframe src="records/app.html"' in page
    assert 'href="#app">Interactive app' in page
    assert "label.textContent='Interactive'" not in page
    assert "decorateTable(table,rows)" in page
    index = write_index(tmp_path, [folder], pdf=False)
    assert "toy/index.html#credibility" in index.read_text(encoding="utf-8")


@pytest.mark.skipif(
    not shutil.which("node"),
    reason="Node.js is needed to exercise the offline table logic",
)
def test_table_cues_preserve_outcome_meaning() -> None:
    from pkpdsim.report.publish import ASSETS

    checks = """
const assert = require('node:assert/strict');
assert.equal(tableCue('criteria','Met','No'), 'fail');
assert.equal(tableCue('numerical-checks','Decision changed','No'), 'stable');
assert.equal(tableCue('verification','Status','passed'), 'pass');
assert.equal(tableCue('verification','Status','not applicable'), 'na');
assert.equal(tableCue('contexts','Verdict','not verified'), 'review');
assert.equal(tableCue('contexts','Verdict','not supported'), 'fail');
assert.equal(tableCue('contexts','Verdict','supported'), 'pass');
assert.equal(tableCue('study-profiles','Conclusion','Inconclusive'), 'review');
assert.equal(tableCue('ddi-ratios','Status','compared · unequal dose'), 'review');
assert.equal(tableCue('fit-2-ci','Assessment','non_identifiable_upper'), 'limit');
assert.equal(tableCue('protocols','Simulation','failed'), null);
assert.equal(tableCue('scores','Set','held_out'), 'validation');
assert.equal(metricCue(0.5)[0], 'inside');
assert.equal(metricCue(2)[0], 'inside');
assert.equal(metricCue(2.01)[0], 'outside');
"""
    script = (ASSETS / "tables.js").read_text(encoding="utf-8")
    subprocess.run(["node", "-e", script + checks], check=True)
