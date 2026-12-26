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
