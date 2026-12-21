"""Flatten composed models and merge duplicated units in their Core XML."""

from pathlib import Path
from xml.dom import minidom

from sbmlutils import native
from sbmlutils.factory import flatten_sbml_doc
from sbmlutils.io import read_sbml, validate_sbml, write_sbml
from sbmlutils.validation import ValidationOptions

_UNIT_ATTRIBUTES = {
    "units",
    "substanceUnits",
    "timeUnits",
    "volumeUnits",
    "areaUnits",
    "lengthUnits",
    "extentUnits",
}


def validate_model(
    doc: native.RustDocument, path: Path, options: ValidationOptions
) -> None:
    """Run the sbmlutils checks, resolving external models relative to the build."""
    result = validate_sbml(doc, validation_options=options, filepath=path)
    if result.error_count:
        raise ValueError(f"The model '{path}' has {result.error_count} SBML errors.")


def flatten_model(path: Path) -> str:
    """Flatten through the factory to preserve RDF history and comp replacements.

    Native flattening currently leaves submodel RDF references pointing to
    their old metaids. Use the same writer as the original composed model
    to preserve the serialization of archived model builds.
    """
    try:
        flat = flatten_sbml_doc(read_sbml(path), leave_ports=False, validate=False)
    except ValueError as exc:
        raise ValueError(f"The comp model '{path}' cannot be flattened: {exc}") from exc
    xml = write_sbml(flat)
    assert xml is not None
    merged = merge_unit_definitions(xml)
    if merged == xml:
        return xml
    # Use the factory writer for stable formatting after the XML edit.
    result = write_sbml(read_sbml(merged))
    assert result is not None
    return result


def merge_unit_definitions(xml: str) -> str:
    """Merge equivalent unit copies and give a unit of a submodel its name back.

    The flattening prefixes every element of a submodel with the id of that
    submodel, units included, so the millimetres of mercury of a PD component
    become `<component>__mmHg`. A unit is a name, not a quantity: two models
    which define the same unit mean the same thing, and a reader of the flat
    model - a simulator, a unit registry, a plot of a scan which reads the
    unit of its variable - should see the unit it knows. Equivalent copies
    are merged into the unprefixed one, and a prefixed definition which has
    no such twin is renamed to its own name where no other unit of the flat
    model carries that name. A collision stays prefixed, which is what the
    prefix is for.

    The native editor does not support deleting unit definitions. Preserve
    namespace prefixes in annotations, package attributes and MathML while
    rewriting all unit references in one pass.
    """
    with minidom.parseString(xml) as document:
        assert document.documentElement is not None
        core = document.documentElement.namespaceURI
        groups: dict[tuple[object, ...], list[minidom.Element]] = {}
        for definition in document.getElementsByTagNameNS(core, "unitDefinition"):
            units = tuple(
                sorted(
                    (
                        unit.getAttribute("kind"),
                        float(unit.getAttribute("exponent") or 1),
                        int(unit.getAttribute("scale") or 0),
                        float(unit.getAttribute("multiplier") or 1),
                    )
                    for unit in definition.getElementsByTagNameNS(core, "unit")
                )
            )
            groups.setdefault((definition.getAttribute("name"), units), []).append(
                definition
            )
        renames: dict[str, str] = {}
        for definitions in groups.values():
            if len(definitions) < 2:
                continue
            keep = next(
                (d for d in definitions if "__" not in d.getAttribute("id")),
                definitions[0],
            )
            for definition in definitions:
                if definition is not keep:
                    renames[definition.getAttribute("id")] = keep.getAttribute("id")
                    assert definition.parentNode is not None
                    definition.parentNode.removeChild(definition)
        taken = {
            definition.getAttribute("id")
            for definitions in groups.values()
            for definition in definitions
            if definition.getAttribute("id") not in renames
        }
        for definitions in groups.values():
            for definition in definitions:
                uid = definition.getAttribute("id")
                if uid in renames or "__" not in uid:
                    continue
                name = uid.rsplit("__", 1)[1]
                if not name or name in taken:
                    continue
                definition.setAttribute("id", name)
                renames[uid] = name
                taken.add(name)
        if not renames:
            return xml
        # The merge renames a duplicate to the definition it keeps, and the
        # un-prefixing may rename that one again, so a reference of the first
        # follows two steps.
        for uid in list(renames):
            seen = {uid}
            target = renames[uid]
            while target in renames and target not in seen:
                seen.add(target)
                target = renames[target]
            renames[uid] = target
        # Only SBML and MathML references name units of the model. The same
        # attribute names in third-party annotations belong to their authors.
        distrib = "http://www.sbml.org/sbml/level3/version1/distrib/version1"
        mathml = "http://www.w3.org/1998/Math/MathML"
        for element in document.getElementsByTagName("*"):
            if element.namespaceURI not in (core, distrib, mathml):
                continue
            for attr in element.attributes.values():
                if (
                    attr.namespaceURI in (None, core, distrib)
                    and attr.localName in _UNIT_ATTRIBUTES
                    and attr.value in renames
                ):
                    attr.value = renames[attr.value]
        return document.toxml(encoding="UTF-8").decode()
