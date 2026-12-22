"""The breath in the figures of a model with an exhaled substance.

The schematic has the badge `EXH`, the process line and the sink `breath` of
the lung row; the anatomical figures draw the breath out of the mouth (of an
animal out of the snout) with its label and its key entry, and the interactive
figure reads the exhaled amount and the exhalation rate. A model without an
exhaled substance shows none of it.
"""

import json
import re
from pathlib import Path
from xml.etree import ElementTree

from pkpdsim.pbpk import Excretion, Exhalation, Species, ids
from pkpdsim.pbpk.figure import model_figure
from pkpdsim.pbpk.visual import palette
from pkpdsim.pbpk.visual.anatomy import anatomy_figure
from pkpdsim.pbpk.visual.content import ModelContent
from pkpdsim.pbpk.visual.interactive import (
    interactive_figure,
    readouts,
    substance_key,
)

from .test_exhalation import TRC, VOL, _definition, _tracer, _volatile

SVG = "{http://www.w3.org/2000/svg}"


def _texts(path: Path) -> list[str]:
    """The texts of an SVG figure."""
    root = ElementTree.parse(path).getroot()
    return ["".join(t.itertext()) for t in root.iter(f"{SVG}text")]


def test_the_schematic_shows_the_breath(tmp_path: Path) -> None:
    """The lung row has the badge, the process line and the sink of the breath."""
    texts = _texts(model_figure(_definition(), tmp_path / "schematic.svg"))
    assert {"EXH", "breath"} <= set(texts)
    line = " ".join(texts)
    assert f"exhaled with the breath: {VOL} (partition), {TRC} (clearance)" in line


def test_the_anatomical_figure_shows_the_breath(tmp_path: Path) -> None:
    """The breath leaves the mouth, with its label, its line and its key entry."""
    path = anatomy_figure(_definition(), tmp_path / "anatomy.svg")
    svg = path.read_text(encoding="utf-8")
    assert _texts(path).count("breath") == 2  # the label and the key
    assert "EXH" in _texts(path)
    assert svg.count(palette.BREATH) >= 2  # the airways and the arrow out


def test_the_figure_of_an_animal_shows_the_breath(tmp_path: Path) -> None:
    """The breath of a laboratory animal leaves the snout."""
    substance = _tracer(excretion=Excretion(exhalation=Exhalation(clearance=0.01)))
    definition = _definition(substance, species=Species.RAT)
    path = anatomy_figure(definition, tmp_path / "rat.svg")
    assert _texts(path).count("breath") == 2
    assert palette.BREATH in path.read_text(encoding="utf-8")


def test_the_content_of_a_model_names_the_exhaled_substances() -> None:
    """The exhaled substances of a definition, in its order."""
    assert ModelContent.of(_definition()).breath == (VOL, TRC)
    partial = _definition(_volatile(excretion=Excretion(urine=True)), _tracer())
    assert ModelContent.of(partial).breath == (TRC,)


def test_the_interactive_figure_reads_the_breath(tmp_path: Path) -> None:
    """The page has the card of the breath and the readouts of its substances."""
    html = interactive_figure(_definition(), tmp_path / "a.html").read_text(
        encoding="utf-8"
    )
    match = re.search(r"const CARDS = (\{.*?\});\n", html, re.S)
    assert match is not None
    assert json.loads(match.group(1))["breath"][1] == f"exhaled: {VOL}, {TRC}"
    groups = readouts(ModelContent.of(_definition()))
    assert {r.id for r in groups["breath"].readouts} == {
        ids.breath(VOL),
        ids.breath_rate(VOL),
        ids.breath(TRC),
        ids.breath_rate(TRC),
    }
    one = groups[f"breath/{substance_key(TRC)}"].readouts
    assert [(r.id, r.kind) for r in one] == [
        (ids.breath(TRC), "amount"),
        (ids.breath_rate(TRC), "rate"),
    ]


def test_a_figure_without_an_exhalation_has_no_breath(tmp_path: Path) -> None:
    """A model without an exhaled substance shows no breath, in no figure."""
    definition = _definition(
        _volatile(excretion=Excretion(urine=True)), sid="urine_only"
    )
    assert ModelContent.of(definition).breath == ()
    assert not any(
        k.startswith("breath") for k in readouts(ModelContent.of(definition))
    )
    for path in (
        model_figure(definition, tmp_path / "schematic.svg"),
        anatomy_figure(definition, tmp_path / "anatomy.svg"),
        interactive_figure(definition, tmp_path / "a.html"),
    ):
        text = path.read_text(encoding="utf-8")
        assert "breath" not in text
        assert palette.BREATH not in text
        assert "EXH" not in text
