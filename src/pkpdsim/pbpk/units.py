"""The units of the PBPK models.

Time is in min, substance in mmole, volume in litre and area in m2, the
`model_units` of the models. Every unit of `U` is a unit definition of every
model; a unit outside `U` (`EXTRA_UNITS`, `ML_PER_MIN_1P73M2`) is one only of
a model which uses it.

`U` and `MODEL_UNITS` are the SBML writing kit's (`pkpdsim.sbml.units`), which
every library of pkpdsim shares. The units outside `U` and the labels of the
figures are the library's own.
"""

from collections.abc import Mapping
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

from sbmlutils.factory import UnitDefinition

if TYPE_CHECKING:
    from sbmlsim.plot import Axis

__all__ = [
    "EXTRA_UNITS",
    "HOUR",
    "KG_PER_MIN",
    "L_PER_MIN_M2",
    "MG_PER_DAY",
    "MIN_PER_DAY",
    "ML_PER_MIN_1P73M2",
    "MMOLE_PER_HR_M2",
    "UNIT_LABELS",
    "WEEK",
    "axis",
    "unit_label",
]


ML_PER_MIN_1P73M2 = UnitDefinition(
    "ml_per_min_1p73m2", "ml/min/(1.73*meter^2)", name="ml/min/1.73 m2"
)
"""Millilitre per minute per 1.73 m2 body surface area, the unit of a clearance or a
GFR per body surface area (eGFR, `CLrenal/BSA`).

`1 ml/min/1.73 m2 = 1e-3/1.73 l/min/m2`: a quantity in l/min divided by the
body surface area `BSA` (m2) is `1730` times the number in this unit, in
consistent units `GFR / BSA * 1730 ml_per_min_1p73m2 * 1 m2 / 1 l_per_min`.
Not a unit of `U`, so the models without it keep their unit definitions; a
model defines it wherever it uses it (an observer, a parameter of the
definition, a custom reaction, a number of a formula).
"""

HOUR = UnitDefinition("hr", "hr", name="hour")
"""The hour, the unit of the clock time of the circadian rhythms (`CLOCK`, the
acrophases); a model defines it only when it has the rhythms."""

WEEK = UnitDefinition("week", "week", name="week")
"""The week, the unit of the gestational age `GA` of a pregnancy
(`pkpdsim.pbpk.pregnancy`); a model defines it only when it is pregnant."""

KG_PER_MIN = UnitDefinition("kg_per_min", "kg/min", name="kg/min")
"""Kilogram per minute, the unit of the rate rule of the body weight of a model
with an effect on the weight (`pkpdsim.pbpk.adipose`); a model defines it only
when its weight changes."""

MG_PER_DAY = UnitDefinition("mg_per_day", "mg/day", name="mg/day")
"""Milligram per day, the unit of the nominal release of a drug delivery
device (`TDRATE_<s>`, `VAGRATE_<s>`); a model defines it only when it has a
device route (`Route.transdermal`, `Route.vaginal`)."""

MIN_PER_DAY = UnitDefinition("min_per_day", "min/day", name="min/day")
"""Minute per day, which turns the nominal release of a device into the rate
of its application; a model defines it only when it has a device route."""

L_PER_MIN_M2 = UnitDefinition("l_per_min_m2", "l/min/meter^2", name="l/min/m2")
"""Litre per minute per m2 body surface area, the unit of the alveolar
ventilation per body surface area (`QalvBSA`, `pkpdsim.pbpk.respiration`); a
model defines it only when a substance is exhaled."""

MMOLE_PER_HR_M2 = UnitDefinition(
    "mmole_per_hr_m2", "mmole/hr/meter^2", name="mmole/hr/m2"
)
"""Millimole per hour per m2 body surface area, the unit of the CO2 production
per body surface area (`P_CO2BSA`, `pkpdsim.pbpk.respiration`); a model
defines it only when a substance is exhaled."""

EXTRA_UNITS: tuple[UnitDefinition, ...] = (
    ML_PER_MIN_1P73M2,
    HOUR,
    WEEK,
    KG_PER_MIN,
    MG_PER_DAY,
    MIN_PER_DAY,
    L_PER_MIN_M2,
    MMOLE_PER_HR_M2,
)
"""The units of the library outside `U`: a model defines one when it uses it, as
the unit of an element or by its id in a formula."""

UNIT_LABELS: Mapping[str, str] = MappingProxyType(
    {
        "ml_per_min_1p73m2": "ml/min/1.73\u00a0m²",
        "hr": "h",
        "week": "week",
        "kg_per_min": "kg/min",
        "mg_per_day": "mg/day",
        "min_per_day": "min/day",
        "l_per_min_m2": "l/min/m²",
        "mmole_per_hr_m2": "mmol/h/m²",
    }
)
"""The text of a unit of `EXTRA_UNITS` on a figure, by the unit id.

sbmlsim writes a unit which pint does not read (a unit id of the model,
`ml_per_min_1p73m2`) on an axis as it is given; the figures show this text
instead (`unit_label`, `axis`). The words of a text are joined by a
non-breaking space (U+00A0, `1.73 m²`): a renderer may wrap a label which is
longer than its axis at its spaces, and a unit is not broken. The unit definition
keeps its name in the SBML."""


def unit_label(unit: str | None) -> str:
    """The text of a unit on a figure.

    Args:
        unit: the unit of an axis, a unit id of the model or a unit which
            pint reads.

    Returns:
        The text of `UNIT_LABELS` for a unit of `EXTRA_UNITS` by id, else the
        short form of sbmlsim (`h` for `hr`, empty for `dimensionless`).
    """
    if unit is not None and unit in UNIT_LABELS:
        return UNIT_LABELS[unit]
    from sbmlsim.units import short_unit

    return short_unit(unit)


def axis(label: str, unit: str | None, **kwargs: Any) -> Axis:  # noqa: ANN401
    """An axis of sbmlsim in a unit, with the text of the unit on the figure.

    The unit stays what the data and the model are converted to
    (`ml_per_min_1p73m2`, a unit of the model), the label of the axis is
    `<label> [<unit_label(unit)>]`: a clearance per body surface area reads
    `[ml/min/1.73 m²]`, not the unit id which sbmlsim writes.

    Args:
        label: the label of the axis.
        unit: the unit of the axis.
        **kwargs: further arguments of `sbmlsim.plot.Axis` (`scale`, `min`, ...).

    Returns:
        The axis, its `name` the label with the text of the unit.
    """
    from sbmlsim.plot import Axis

    text = unit_label(unit)
    name = f"{label} [{text}]" if text else label
    return Axis(label=label, unit=unit, name=name, **kwargs)
