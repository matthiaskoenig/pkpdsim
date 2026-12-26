"""Cross-model evidence, provenance, downloads and review filters."""

import csv
import json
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


def test_refuse_invalid_data(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="fraction"):
        Score("a", "validation", 4, 1.3, 25.0)
    with pytest.raises(ValueError, match="GMFE"):
        Score("a", "validation", 3, float("nan"))
    e = Evidence("test", "test", "test", files={"../bad": Path(__file__)})
    with pytest.raises(ValueError, match="attachment"):
        write_report(e, tmp_path / "a", pdf=False)
    assert not (tmp_path / "bad").exists()
