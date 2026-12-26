"""Flatten composed models and merge duplicated units in their Core XML."""

from pathlib import Path

from sbmlutils import native
from sbmlutils.factory import flatten_sbml_doc
from sbmlutils.io import read_sbml, validate_sbml, write_sbml
from sbmlutils.validation import ValidationOptions

from pkpdsim.sbml.cache import has_external_models
from pkpdsim_core import build_model, merge_unit_definitions


def validate_model(
    doc: native.RustDocument, path: Path, options: ValidationOptions
) -> None:
    """Run the sbmlutils checks, resolving external models relative to the build."""
    result = validate_sbml(doc, validation_options=options, filepath=path)
    if result.error_count:
        raise ValueError(f"The model '{path}' has {result.error_count} SBML errors.")


def flatten_model(path: Path) -> str:
    """Build flat SBML in memory and retain the archive writer's formatting."""
    comp = path.read_bytes()
    try:
        if has_external_models(comp):
            # External models need the source path for relative resolution.
            flat = flatten_sbml_doc(read_sbml(path), leave_ports=False, validate=False)
            xml = write_sbml(flat)
            assert xml is not None
            merged = merge_unit_definitions(xml)
            if merged == xml:
                return xml
        else:
            merged = build_model(comp.decode("utf-8"))
    except ValueError as exc:
        raise ValueError(f"The comp model '{path}' cannot be flattened: {exc}") from exc
    result = write_sbml(read_sbml(merged))
    assert result is not None
    return result
