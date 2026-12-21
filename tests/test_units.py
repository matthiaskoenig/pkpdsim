"""The unit definitions of pkpdsim: an id which pint knows is pint's unit.

sbmlsim reads the unit of an entity of a model with pint, by the id of its
unit definition where pint knows that id (`sbmlsim.units`), so a unit
definition whose id is a unit of pint must be that unit. A temperature of
degree Celsius was `degC`, defined as a kelvin step, while pint's `degC` is
the temperature with the offset of 273.15 kelvin; the id is `delta_degC`,
pint's kelvin step.

The unit definitions are collected and not listed: every module of pkpdsim is
imported and its unit definitions are taken from its names, the mappings
among them and the classes of units (`sbmlutils.factory.Units`), so a unit
definition added later is checked the day it is added.
"""

import importlib
import pkgutil
from collections.abc import Iterator
from types import ModuleType

import libsbml
import pint
import pytest
from sbmlsim.units import UnitsInformation
from sbmlutils.factory import UnitDefinition, Units

import pkpdsim

UREG = pint.UnitRegistry()
"""pint as it is, without the units sbmlsim or pkpdsim define."""


def _modules() -> list[ModuleType]:
    """Import every module of pkpdsim; a module which does not import fails."""

    def fail(name: str) -> None:
        raise ImportError(name)

    return [pkpdsim] + [
        importlib.import_module(m.name)
        for m in pkgutil.walk_packages(pkpdsim.__path__, "pkpdsim.", onerror=fail)
    ]


def _definitions(value: object) -> Iterator[UnitDefinition]:
    """The unit definitions of a name of a module."""
    if isinstance(value, UnitDefinition):
        yield value
    elif isinstance(value, dict):
        yield from (v for v in value.values() if isinstance(v, UnitDefinition))
    elif isinstance(value, type) and issubclass(value, Units):
        for name in dir(value):
            attribute = getattr(value, name)
            if isinstance(attribute, UnitDefinition):
                yield attribute


def _unit_definitions() -> dict[str, UnitDefinition]:
    """Every unit definition of pkpdsim by its id and definition, each once."""
    found: dict[str, UnitDefinition] = {}
    for module in _modules():
        for value in list(vars(module).values()):
            for udef in _definitions(value):
                # the unit kinds of SBML (`Units.second`, a kind of libsbml)
                # are no unit definitions of a model
                if not isinstance(udef.definition, int):
                    found.setdefault(f"{udef.sid}={udef.definition}", udef)
    return dict(sorted(found.items()))


DEFINITIONS = _unit_definitions()


def _pint_unit(sid: str | None) -> pint.Quantity | None:
    """pint's unit of an id, `None` for an id pint does not know."""
    if sid is None:
        return None
    try:
        return UREG.Quantity(1.0, sid)
    except pint.UndefinedUnitError, AttributeError, TypeError, ValueError:
        return None


def test_the_collection_finds_the_unit_definitions_of_every_layer() -> None:
    """The walk reaches the kit, the PBPK library, zonation and perfusion."""
    ids = {udef.sid for udef in DEFINITIONS.values()}
    assert {"mM", "delta_degC", "mmHg", "hr", "Pa", "m2_per_s"} <= ids
    assert "degC" not in ids


def _problem(udef: UnitDefinition) -> str | None:
    """Why a unit definition is not pint's unit of its id, `None` if it is or pint lacks the id.

    pint's unit has no offset, and its dimension and factor are those of the
    unit definition as SBML writes it (rel 1e-12).
    """
    known = _pint_unit(udef.sid)
    if known is None:
        return None
    zero = UREG.Quantity(0.0, udef.sid).to_base_units()
    if zero.magnitude != 0.0:
        return (
            f"the id '{udef.sid}' is a unit of pint with an offset ({zero} at 0), "
            f"the unit definition '{udef.definition}' has none"
        )
    doc = libsbml.SBMLDocument(3, 2)
    sbml = udef.create_sbml(doc.createModel())
    if sbml is None:
        return f"the unit definition '{udef.sid}' writes no SBML"
    # the expression sbmlsim reads of the unit definition of a model
    xml = libsbml.writeSBMLToString(doc)
    expression = UnitsInformation.from_sbml(xml, ureg=UREG).unit_ids[sbml.getId()]
    defined = UREG.parse_expression(expression).to_base_units()
    expected = known.to_base_units()
    if defined.dimensionality != expected.dimensionality:
        return (
            f"'{udef.sid}' is {defined.dimensionality} in the unit definition, "
            f"{expected.dimensionality} in pint"
        )
    if defined.magnitude != pytest.approx(expected.magnitude, rel=1e-12):
        return f"'{udef.sid}' is {defined} in the unit definition, {expected} in pint"
    return None


@pytest.mark.parametrize("key", list(DEFINITIONS))
def test_a_unit_definition_whose_id_pint_knows_is_pint_unit(key: str) -> None:
    """Dimension and factor of pint's unit of the id (rel 1e-12); no offset unit."""
    assert _problem(DEFINITIONS[key]) is None


@pytest.mark.parametrize(
    "udef",
    [
        UnitDefinition("degC", "kelvin"),
        UnitDefinition("mM", "mole/liter"),
        UnitDefinition("hr", "min"),
        UnitDefinition("Pa", "pascal*second"),
    ],
    ids=["offset", "factor", "time", "dimension"],
)
def test_the_check_refuses_a_unit_definition_which_is_not_pint_unit(
    udef: UnitDefinition,
) -> None:
    """The temperature of 0.49.0 (`degC` as a kelvin step) and wrong factors fail."""
    assert _problem(udef) is not None


def test_the_check_takes_a_unit_definition_pint_lacks_or_agrees_with() -> None:
    assert _problem(UnitDefinition("delta_degC", "kelvin")) is None
    assert _problem(UnitDefinition("per_K", "1/kelvin")) is None
