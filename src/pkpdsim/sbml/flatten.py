"""Flatten composed models and merge duplicated units in their Core XML."""

from pathlib import Path

from pkpdsim_core import build_model, merge_unit_definitions
from sbmlsim_core.sbml import pretty_xml
from sbmlutils import native
from sbmlutils.factory import flatten_sbml_doc
from sbmlutils.io import read_sbml, validate_sbml, write_sbml
from sbmlutils.validation import ValidationOptions

from pkpdsim.sbml.cache import has_external_models


def validate_model(
    doc: native.RustDocument, path: Path, options: ValidationOptions
) -> None:
    """Run the sbmlutils checks, resolving external models relative to the build."""
    result = validate_sbml(doc, validation_options=options, filepath=path)
    if result.error_count:
        raise ValueError(f"The model '{path}' has {result.error_count} SBML errors.")


def flatten_model(path: Path) -> str:
    """Build flat SBML in memory, laid out with one element per line.

    The elements of the submodels keep the indentation of their model
    definitions when they are merged. The layout of sbmlsim-core indents them
    again and changes only whitespace without a meaning, so the flat model
    is not read and written by libsbml once more.
    """
    comp = path.read_bytes()
    try:
        if has_external_models(comp):
            # External models need the source path for relative resolution.
            flat = flatten_sbml_doc(read_sbml(path), leave_ports=False, validate=False)
            xml = write_sbml(flat)
            assert xml is not None
            merged = merge_unit_definitions(xml)
        else:
            merged = build_model(comp.decode("utf-8"))
    except ValueError as exc:
        raise ValueError(f"The comp model '{path}' cannot be flattened: {exc}") from exc
    return pretty_xml(merged, indent=2)
