"""Names and functions of SBML Level 3 infix formulas."""

from functools import lru_cache
from xml.etree import ElementTree as ET

from sbmlsim_core.sbml import formula_mathml

MATH = "{http://www.w3.org/1998/Math/MathML}"


@lru_cache(maxsize=4096)
def _references(formula: str) -> tuple[frozenset[str], frozenset[str], bool]:
    """Read identifiers, function calls and time from native Content MathML."""
    try:
        root = ET.fromstring(formula_mathml(formula))
    except ValueError as exc:
        raise ValueError(f"formula '{formula}' cannot be parsed: {exc}") from exc
    # In a function call the first child of apply is the function identifier.
    calls = {
        node[0] for node in root.iter(MATH + "apply") if node[0].tag == MATH + "ci"
    }
    names = frozenset(
        (node.text or "").strip()
        for node in root.iter(MATH + "ci")
        if node not in calls
    )
    functions = frozenset((node.text or "").strip() for node in calls)
    time = any(
        node.get("definitionURL") == "http://www.sbml.org/sbml/symbols/time"
        for node in root.iter(MATH + "csymbol")
    )
    return names, functions, time


def math_names(formula: str | None, *, include_time: bool = False) -> set[str]:
    """Get model identifiers read by the formula, optionally including time."""
    if formula is None:
        return set()
    names, _, time = _references(formula)
    return set(names) | ({"time"} if time and include_time else set())


def math_functions(formula: str) -> set[str]:
    """Get the user-defined functions called by the formula."""
    return set(_references(formula)[1])
