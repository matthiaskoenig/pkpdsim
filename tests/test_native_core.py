"""Check the installed extension against the archive and the public build API."""

import gzip
from pathlib import Path
from xml.etree import ElementTree

import pytest
from pkpdsim_core import ModelTemplate, build_model
from sbmlutils.io import read_sbml, write_sbml

DATA = Path(__file__).parent / "pbpk" / "data"
COMPOSITIONS = sorted(p for p in DATA.glob("*.xml.gz") if "_flat." not in p.name)


@pytest.mark.parametrize("path", COMPOSITIONS, ids=lambda p: p.name)
def test_archived_build(path: Path) -> None:
    xml = gzip.decompress(path.read_bytes()).decode()
    reference = path.with_name(path.name.replace(".xml", "_flat.xml"))
    expected = gzip.decompress(reference.read_bytes()).decode()
    assert write_sbml(read_sbml(build_model(xml))) == expected


def test_independent_variants() -> None:
    xml = gzip.decompress((DATA / "baseline_reference.xml.gz").read_bytes()).decode()
    template = ModelTemplate(xml)
    assert "BW" in template.parameters
    flat = template.render({})
    for weight in (80.0, 62.5):
        root = ElementTree.fromstring(template.render({"BW": weight}))
        bw = root.find(".//{*}parameter[@id='BW']")
        assert bw is not None
        assert float(bw.attrib["value"]) == weight
    with pytest.raises(ValueError, match="unknown"):
        template.render({"unknown": 1.0})
    with pytest.raises(ValueError, match="finite"):
        template.render({"BW": float("inf")})
    assert template.render({}) == flat


def test_untrusted_models() -> None:
    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
        xmlns:c="http://www.sbml.org/sbml/level3/version1/comp/version1">
        <model id="m"/><c:listOfExternalModelDefinitions>
        <c:externalModelDefinition c:id="external" c:source="missing.xml"/>
        </c:listOfExternalModelDefinitions></sbml>"""
    with pytest.raises(ValueError, match="external"):
        build_model(xml)
    with pytest.raises(ValueError, match="XML"):
        build_model("<!DOCTYPE sbml [<!ENTITY x 'test'>]>" + xml)


def test_native_definition_dataclass_protocol() -> None:
    import dataclasses
    import inspect
    import pickle

    from pkpdsim_core import PBPKDefinition as Native

    from pkpdsim.pbpk import PBPKDefinition, Sex, Substance
    from pkpdsim.species import Species

    drug = Substance("drug", "Example", 300.0)
    starts = {"Cven_drug": 1.0}
    definition = PBPKDefinition("parent", [drug], starts=starts)
    assert isinstance(definition, Native)
    assert PBPKDefinition.validate is Native.validate
    starts.clear()
    assert dict(definition.starts) == {"Cven_drug": 1.0}
    variant = dataclasses.replace(definition, sex=Sex.FEMALE, species=Species.RAT)
    assert definition.sex is Sex.MALE
    assert variant.substances[0] is drug
    restored = pickle.loads(pickle.dumps(variant))
    assert restored == variant
    assert restored.sex is Sex.FEMALE
    assert restored.species is Species.RAT
    assert [f.name for f in dataclasses.fields(variant)] == list(
        inspect.signature(Native).parameters
    )
    with pytest.raises(dataclasses.FrozenInstanceError):
        setattr(variant, "sid", "new")  # noqa: B010


def test_native_values_are_reexported() -> None:
    import pkpdsim_core

    from pkpdsim.sbml import values

    for symbol in (
        "number",
        "unit_text",
        "check_unit",
        "check_positive",
        "check_domain",
        "equal_by_value",
    ):
        assert getattr(values, symbol) is getattr(pkpdsim_core, symbol)


def test_native_definition_exposes_cycles_to_gc() -> None:
    import gc
    import weakref

    from pkpdsim.pbpk import PBPKDefinition, Substance

    class Components(list[Substance]):
        owner: PBPKDefinition

    items = Components([Substance("drug", "Example", 300.0)])
    items.owner = PBPKDefinition("model", items)
    reference = weakref.ref(items.owner)
    del items
    gc.collect()
    assert reference() is None


def test_coupling_preserves_fitted_bile_transit() -> None:
    from dataclasses import replace

    from pkpdsim.pbpk import PBPKDefinition, Substance

    a = PBPKDefinition("a", [Substance("a", "A", 300.0)])
    b = PBPKDefinition("b", [Substance("b", "B", 310.0)], bile_transit=0.025)
    assert PBPKDefinition.combine(a, b, sid="joint").bile_transit == 0.025
    with pytest.raises(ValueError, match="bile_transit"):
        PBPKDefinition.combine(replace(a, bile_transit=0.1), b, sid="joint")


def test_coupling_retains_distinct_lumen_segments() -> None:
    from pkpdsim.pbpk import PBPKDefinition, Route, Substance

    drug = Substance("drug", "Drug", 300.0)
    a = PBPKDefinition("a", [drug], routes=[Route.lumen("drug", "du")])
    b = PBPKDefinition("b", [drug], routes=[Route.lumen("drug", "jej1")])
    joint = PBPKDefinition.combine(a, b, a, sid="joint")
    assert [r.segment for r in joint.routes] == ["du", "jej1"]
