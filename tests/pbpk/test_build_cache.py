"""Reuse only intact, validated PBPK builds."""

import os
from dataclasses import replace
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import pytest
from sbmlutils.factory import Creator, ExternalModelDefinition, Model, Submodel
from sbmlutils.factory import model as factory_model
from sbmlutils.native import RustDocument

from pkpdsim.pbpk import builder
from pkpdsim.pbpk.builder import BuildResult
from pkpdsim.pbpk.definition import PBPKDefinition
from pkpdsim.sbml import cache

from .conftest import definition


@pytest.fixture(autouse=True)
def local_cache(
    monkeypatch: pytest.MonkeyPatch, tmp_path_factory: pytest.TempPathFactory
) -> Path:
    """Use the production default, in a cache folder of this test alone.

    The default is the cache folder of the user (`cache.cache_root`), so the
    tests point `XDG_CACHE_HOME` at a directory of their own instead of the
    one of whoever runs them, and not into the output of a build, which they
    check is left without a cache.
    """
    monkeypatch.delenv("PKPDSIM_BUILD_CACHE", raising=False)
    home = tmp_path_factory.mktemp("cache_home")
    monkeypatch.setenv("XDG_CACHE_HOME", str(home))
    return home / "pkpdsim" / "build"


def _outputs(result: BuildResult) -> tuple[Path, Path]:
    return result.comp_path, result.flat_path


def test_unchanged_generated_history_preserves_both_outputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    d = definition(
        creators=[
            Creator(
                familyName="Tester",
                givenName="Model",
                email="model@example.org",
                organization="Model Lab",
            )
        ]
    )
    monkeypatch.setattr(factory_model, "_timestamp_now", lambda: "2025-01-01T00:00:00Z")
    result = builder.build(d, tmp_path)
    contents = [path.read_bytes() for path in _outputs(result)]
    assert b"2025-01-01" in contents[0]
    for path in _outputs(result):
        os.utime(path, ns=(1_000_000_000, 1_000_000_000))

    monkeypatch.setattr(factory_model, "_timestamp_now", lambda: "2025-01-02T00:00:00Z")
    with monkeypatch.context() as patch:
        patch.setattr(builder, "_validate", lambda *args: pytest.fail("revalidated"))
        patch.setattr(builder, "_flatten", lambda *args: pytest.fail("reflattened"))
        assert builder.build(d, tmp_path) == result
        assert [path.read_bytes() for path in _outputs(result)] == contents
        assert [path.stat().st_mtime_ns for path in _outputs(result)] == [
            1_000_000_000
        ] * 2

    monkeypatch.setenv("PKPDSIM_BUILD_CACHE", "off")
    assert builder.build(d, tmp_path) == result
    assert [path.read_bytes() for path in _outputs(result)] == contents
    assert [path.stat().st_mtime_ns for path in _outputs(result)] == [1_000_000_000] * 2


def test_shared_cache_restores_the_validated_pair(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    shared = tmp_path / "shared"
    monkeypatch.setenv("PKPDSIM_BUILD_CACHE", str(shared))
    first = builder.build(definition(), tmp_path / "first")
    monkeypatch.setattr(builder, "flat_model", lambda *args: pytest.fail("cache miss"))
    second = builder.build(definition(), tmp_path / "second")
    assert len(list(shared.glob("*.zip"))) == 1
    assert [path.read_bytes() for path in _outputs(first)] == [
        path.read_bytes() for path in _outputs(second)
    ]
    second.flat_path.write_bytes(b"broken output")
    builder.build(definition(), tmp_path / "second")
    assert second.flat_path.read_bytes() == first.flat_path.read_bytes()


@pytest.fixture
def validations(monkeypatch: pytest.MonkeyPatch) -> list[bool]:
    recorded: list[bool] = []
    validate = builder._validate

    def record(
        doc: RustDocument, path: Path, options: builder.ValidationOptions
    ) -> None:
        recorded.append(options.units_consistency)
        validate(doc, path, options)

    monkeypatch.setattr(builder, "_validate", record)
    return recorded


@pytest.mark.parametrize("change", ["definition", "version", "settings", "off"])
def test_build_revalidates_after_a_cache_key_change(
    change: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    validations: list[bool],
) -> None:
    d = definition()
    result = builder.build(d, tmp_path)
    validations.clear()

    match change:
        case "definition":
            d = replace(d, name="Renamed model")
        case "version":
            monkeypatch.setattr(cache, "__version__", "future")
        case "settings":
            fast = builder.ValidationOptions.fast
            monkeypatch.setattr(
                builder.ValidationOptions,
                "fast",
                lambda: replace(fast(), log_errors=False),
            )
        case "off":
            monkeypatch.setenv("PKPDSIM_BUILD_CACHE", "off")

    assert builder.build(d, tmp_path) == result
    assert validations == [False, True]


def test_corrupt_cache_member_is_rebuilt(
    tmp_path: Path, validations: list[bool], local_cache: Path
) -> None:
    d = definition()
    result = builder.build(d, tmp_path)
    (entry,) = local_cache.glob("*.zip")
    with ZipFile(entry) as archive:
        manifest = archive.read("manifest.json")
        comp = archive.read("comp.xml")
    with ZipFile(entry, "w") as archive:
        archive.writestr("manifest.json", manifest)
        archive.writestr("comp.xml", comp)
        archive.writestr("flat.xml", b"corrupt")
    original_flat = result.flat_path.read_bytes()
    validations.clear()

    assert builder.build(d, tmp_path) == result
    assert validations == [False, True]
    assert result.flat_path.read_bytes() == original_flat


def test_compressed_cache_is_rebuilt_without_inflating(
    tmp_path: Path,
    validations: list[bool],
    local_cache: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    d = definition()
    result = builder.build(d, tmp_path)
    (entry,) = local_cache.glob("*.zip")
    with ZipFile(entry) as archive:
        members = {name: archive.read(name) for name in archive.namelist()}
    with ZipFile(entry, "w", compression=ZIP_DEFLATED) as archive:
        for name, content in members.items():
            archive.writestr(name, content)
    validations.clear()
    monkeypatch.setattr(
        ZipFile, "read", lambda *args: pytest.fail("read compressed member")
    )
    assert builder.build(d, tmp_path) == result
    assert validations == [False, True]


def test_failed_validation_is_never_published(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    validate = builder._validate

    def fail_strict(
        doc: RustDocument, path: Path, options: builder.ValidationOptions
    ) -> None:
        if options.units_consistency:
            raise ValueError("flat validation failed")
        validate(doc, path, options)

    d = definition()
    monkeypatch.setattr(builder, "_validate", fail_strict)
    with pytest.raises(ValueError, match="flat validation failed"):
        builder.build(d, tmp_path)
    assert not list(tmp_path.rglob("*.zip"))
    assert not list(tmp_path.glob("*.xml"))


def test_external_sources_are_resolved_relative_to_the_output_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, validations: list[bool]
) -> None:
    source = tmp_path / "component.xml"
    source.write_text(
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" '
        'level="3" version="2"><model id="component"/></sbml>',
        encoding="utf-8",
    )
    compose = builder.compose

    def external_model(d: PBPKDefinition) -> Model:
        model = compose(d)
        model.external_model_definitions.append(
            ExternalModelDefinition(
                "component", source=source.name, modelRef="component"
            )
        )
        model.submodels.append(Submodel("external", modelRef="component"))
        return model

    monkeypatch.setattr(builder, "compose", external_model)
    d = definition()
    builder.build(d, tmp_path)
    builder.build(d, tmp_path)
    assert validations == [False, True, False, True]
    assert not list(tmp_path.rglob("*.zip"))


def test_a_build_writes_no_cache_into_its_output(
    tmp_path: Path, local_cache: Path
) -> None:
    """The cache of a build is the one of the user and no output of the model.

    A model package tracks the directory of its models and compares it against
    a rebuild (`Project.changed_outputs` of sbmlsim), so a cache beside the
    models made every such comparison fail: its archive is not reproducible.
    """
    builder.build(definition(), tmp_path)

    assert not (tmp_path / ".pkpdsim-cache").exists()
    assert not list(tmp_path.rglob("*.zip"))
    assert len(list(local_cache.glob("*.zip"))) == 1
