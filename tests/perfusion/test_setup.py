"""The setup drawing read from the files of the factory, the figure of an app at import."""

import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest
from sbmlsim.panel import Choice, Knob
from sbmlsim.panel_drawing import drawing_bindings

from pkpdsim.perfusion.archive import create_archive
from pkpdsim.perfusion.builder import build
from pkpdsim.perfusion.drawing import (
    setup_figure,
    setup_knobs,
    setup_regions,
    write_setup,
)
from pkpdsim.perfusion.setup import (
    FLOW_PER_G,
    SETUP_FORMAT,
    SetupBindings,
    SetupFigure,
    read_setup_figure,
    setup_files,
)

from .conftest import liver_definition

#: a knob of a model of its own, e.g. a carrier of oxygen of an extension
CARRIER = Knob(
    id="hb", label="hemoglobin", target="Hb_T", unit="mM", min=0, max=10, default=0
)
#: a choice knob of a model of its own, a protocol of medium changes
MEDIUM = Knob(
    id="medium",
    label="medium changes",
    kind="choice",
    choices=tuple(
        Choice(label=label, value=v)
        for v, label in ((0, "none"), (1, "one"), (2, "two"))
    ),
    default=0,
)


@pytest.fixture(scope="module")
def liver(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The flat model of a liver of three zones in its circuit."""
    return build(liver_definition(3), tmp_path_factory.mktemp("liver"))


@pytest.fixture(scope="module")
def sidecar(liver: Path) -> Path:
    """The sidecar of the setup drawing of the liver, next to its model."""
    svg, sidecar = write_setup(liver_definition(3), liver)
    assert (svg, sidecar) == setup_files(liver.parent, liver_definition(3).sid)
    return sidecar


def test_the_reader_gives_the_setup_figure_of_the_definition(
    liver: Path, sidecar: Path
) -> None:
    """The figure, the knobs and the derived targets of `setup_figure`, exactly."""
    definition = liver_definition(3)
    for title, credit in (("Setup", ""), ("Perfusion circuit", "after the lab")):
        expected = setup_figure(definition, liver, title=title, credit=credit)
        read = read_setup_figure(sidecar, title=title, credit=credit)
        assert read == expected
        assert read.figure.svg == expected.figure.svg
        assert read.knobs == expected.knobs
        assert dict(read.derived) == dict(expected.derived)
    assert read.derived == {"Q_pump": f"{FLOW_PER_G} * liver_weight * 0.001"}
    # the drawing is the SVG next to the sidecar
    svg, _ = setup_files(liver.parent, definition.sid)
    assert read.figure.svg == svg.read_text(encoding="utf-8")


def test_both_append_the_knobs_of_the_model_to_the_knobs_of_the_drawing(
    liver: Path, sidecar: Path
) -> None:
    """`knobs` of `setup_figure` and of `read_setup_figure` mean the same."""
    definition = liver_definition(3)
    drawn = setup_knobs(definition, liver)
    bile = Knob(id="bile_factor", label="bile", unit="-", min=0, max=2, default=1)
    model = {"oxygenator": (CARRIER,), "bile": (bile,)}
    built = setup_figure(definition, liver, knobs=model)
    read = read_setup_figure(sidecar, knobs=model)
    assert read == built
    # every knob of the drawing is kept, the knobs of the model follow the
    # knobs of their region, and a region without knobs of the drawing follows
    # the regions with knobs
    assert built.figure.knobs["oxygenator"] == ("inflow_po2", "hb")
    assert built.figure.knobs["bile"] == ("bile_factor",)
    assert list(built.figure.knobs) == [*drawn, "bile"]
    assert built.knobs == tuple(
        knob
        for region in (*drawn, "bile")
        for knob in (*drawn.get(region, ()), *model.get(region, ()))
    )
    # without knobs of the model, the knobs of the drawing alone
    assert setup_figure(definition, liver).knobs == tuple(
        knob for region in drawn.values() for knob in region
    )
    assert setup_figure(definition, liver, knobs={}) == setup_figure(definition, liver)


def test_both_refuse_a_wrong_region_and_a_repeated_knob(
    liver: Path, sidecar: Path
) -> None:
    definition = liver_definition(3)
    twice = CARRIER.model_copy(update={"id": "temperature"})
    for setup in (
        lambda knobs: read_setup_figure(sidecar, knobs=knobs),
        lambda knobs: setup_figure(definition, liver, knobs=knobs),
    ):
        with pytest.raises(ValueError, match=r"regions \['urine'\]"):
            setup({"urine": (CARRIER,)})
        with pytest.raises(ValueError, match=r"\['temperature'\]"):
            setup({"oxygenator": (twice,)})


def test_the_reader_refuses_another_format(sidecar: Path, tmp_path: Path) -> None:
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    other = tmp_path / sidecar.name
    other.write_text(json.dumps({**payload, "format": "x/0"}), encoding="utf-8")
    with pytest.raises(ValueError, match=SETUP_FORMAT):
        read_setup_figure(other)


def test_the_flow_per_g_needs_the_weight_of_the_organ(
    sidecar: Path, tmp_path: Path
) -> None:
    """A sidecar whose knobs have the flow per g but not the weight is refused."""
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    svg = sidecar.parent / payload["svg"]
    (tmp_path / svg.name).write_text(svg.read_text(encoding="utf-8"), "utf-8")

    def read(drop: str) -> SetupFigure:
        knobs = {k: v for k, v in payload["knobs"].items() if k != drop}
        path = tmp_path / sidecar.name
        path.write_text(json.dumps({**payload, "knobs": knobs}), encoding="utf-8")
        return read_setup_figure(path)

    with pytest.raises(ValueError, match="liver_weight"):
        read("liver")
    # knobs without the flow per g compute nothing
    assert read("pump").derived == {}


def test_the_sidecar_holds_the_knobs_the_derived_targets_and_the_values(
    sidecar: Path,
) -> None:
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    assert payload["format"] == SETUP_FORMAT
    assert payload["svg"] == f"{liver_definition(3).sid}_setup.svg"
    assert payload["regions"] == list(setup_regions(liver_definition(3)))
    assert list(payload["knobs"]) == [
        "pump",
        "heat_exchanger",
        "reservoir",
        "oxygenator",
        "liver",
    ]
    assert payload["knobs"]["liver"] == [
        {
            "id": "liver_weight",
            "label": "liver weight",
            "target": "M_li",
            "unit": "g",
            "min": payload["knobs"]["liver"][0]["min"],
            "max": payload["knobs"]["liver"][0]["max"],
            "default": payload["knobs"]["liver"][0]["default"],
            "icon": "liver",
        }
    ]
    assert payload["weight"] == "liver_weight"
    assert payload["values"] == {
        "pump": FLOW_PER_G,
        "heat_exchanger": "temperature",
        "reservoir": "perfusate_volume",
        "oxygenator": "inflow_po2",
    }


def test_the_archive_writes_the_setup_files_when_asked(tmp_path: Path) -> None:
    """`setup=True` writes the drawing and its sidecar next to the flat model.

    Both are entries of the archive, so a reader of the archive has the
    drawing and its knobs without pkpdsim.
    """
    definition = liver_definition(2, sid="liver_circuit")
    for setup in (False, True):
        out = tmp_path / str(setup) / "models"
        results = create_archive(
            definition,
            out,
            model="liver_circuit",
            copyright="2026 Matthias König",
            setup=setup,
        )
        files = setup_files(out, definition.sid)
        assert all(path.exists() == setup for path in files)
        keys = {"liver_circuit_setup_svg", "liver_circuit_setup_json"}
        assert (keys <= set(results)) == setup
        assert not any("_setup" in key for key in set(results) - keys)
    assert [results[key]["path"] for key in sorted(keys, reverse=True)] == list(files)
    with zipfile.ZipFile(out.parent / "liver_circuit_model.omex") as z:
        for key in keys:
            entry = results[key]["entry"]
            assert entry.location == f"./models/{results[key]['path'].name}"
            assert z.read(entry.location.removeprefix("./")) == (
                results[key]["path"].read_bytes()
            )
    flat = results["liver_circuit_flat"]["path"]
    assert files[0].parent == flat.parent
    read = read_setup_figure(files[1])
    assert read == setup_figure(definition, flat)
    assert set(read.figure.knobs) == {
        "pump",
        "heat_exchanger",
        "reservoir",
        "oxygenator",
        "liver",
    }


def test_both_bind_the_knobs_of_the_model_alike(liver: Path, sidecar: Path) -> None:
    """`bindings` of `setup_figure` and of `read_setup_figure` mean the same."""
    definition = liver_definition(3)
    model = {"oxygenator": (CARRIER,), "reservoir": (MEDIUM,)}
    bindings = SetupBindings(carrier="hb", medium="medium", changes=(1, 2))
    built = setup_figure(definition, liver, knobs=model, bindings=bindings)
    read = read_setup_figure(sidecar, knobs=model, bindings=bindings)
    assert read == built
    assert read.figure.svg == built.figure.svg
    knobs = {
        binding.element: binding.knob for binding in drawing_bindings(read.figure.svg)
    }
    assert (knobs["reservoir-carrier"], knobs["reservoir-medium"]) == ("hb", "medium")
    # the drawing of the file binds no knob of a model
    plain = read_setup_figure(sidecar, knobs=model).figure.svg
    assert "reservoir-carrier" not in {b.element for b in drawing_bindings(plain)}


READER = """
import json, sys
from pathlib import Path

import sbmlsim.panel

before = set(sys.modules)
from pkpdsim.perfusion import read_setup_figure

setup = read_setup_figure(Path(sys.argv[1]), knobs={})
assert setup.knobs, "no knobs"
print(json.dumps(sorted(set(sys.modules) - before)))
"""


def test_the_reader_imports_nothing_beyond_the_panels_of_sbmlsim(
    sidecar: Path,
) -> None:
    """The reader adds only modules of pkpdsim and of the standard library.

    No libsbml model, no units, no renderer, no definition and no builder:
    what a model package which imports `sbmlsim.panel` for its panels already
    has, so its app is built at import.
    """
    result = subprocess.run(
        [sys.executable, "-c", READER, str(sidecar)],
        capture_output=True,
        text=True,
        check=False,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    added = json.loads(result.stdout.strip().splitlines()[-1])
    foreign = sorted(
        name
        for name in added
        if name.split(".")[0] not in {"pkpdsim", *sys.stdlib_module_names}
    )
    assert foreign == []
    assert sorted(n for n in added if n.startswith("pkpdsim")) == [
        "pkpdsim",
        "pkpdsim.perfusion",
        "pkpdsim.perfusion.setup",
    ]
