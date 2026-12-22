"""The respiration of the body: the alveolar ventilation and the CO2 production.

A substance with an exhalation (`Excretion(exhalation=Exhalation(...))`,
`pkpdsim.pbpk.substance`) leaves the plasma of the lung with the breath,

```
J_exh_<s>: Cpl_<s> -> Abreath_<s> = CLexh_<s> * Cpl_<s>
```

(`pkpdsim.pbpk.organ`), into the exhaled amount `Abreath_<s>` of the
compartment `Vbreath` (`pkpdsim.pbpk.sinks`). The respiration which the
clearance `CLexh_<s>` is derived from is a part of the physiology of a model
with an exhaled substance, and only of such a model (a model without one has
none of these parameters):

- the alveolar ventilation `Qalv = QalvBSA * BSA` (l/min), the air which
  takes part in the gas exchange: a volatile substance in equilibrium between
  the alveolar air and the blood leaving the lung is carried out with it,
  `CLexh_<s> = Qalv * BP / Kba_<s>` (`Exhalation(partition=...)`);
- the CO2 production `P_CO2 = P_CO2BSA * BSA / 60` (mmole/min), with which a
  tracer of CO2 is exhaled at its enrichment in the plasma,
  `CLexh_<s> = P_CO2 / CO2_pl` with the total CO2 of the plasma of the model
  (`Exhalation(clearance=Formula("P_CO2 / CO2_pl", U.l_per_min))`), and which
  the readouts of the breath tests divide the exhalation rate by.

Both are the values at rest per m2 body surface area of
`database/tables/respiration_human.toml` and scale with the body surface area
of the individual, as the GFR does. The species of the table is the human: a
laboratory animal has no respiration of the library, its exhaled substance
states the clearance itself.
"""

from typing import TYPE_CHECKING

from sbmlutils.factory import Parameter, Sbase, UnitDefinition
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.annotation import annotate
from pkpdsim.pbpk.data import cite, value
from pkpdsim.pbpk.substance import Substance
from pkpdsim.sbml.annotation import initial_assignment
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Value
from pkpdsim.species import Species

if TYPE_CHECKING:
    from pkpdsim.pbpk.definition import PBPKDefinition

__all__ = ["RESPIRATION_SPECIES", "exhaled", "respiration_objects"]

TABLE = "respiration_human"
"""The table of the respiration at rest."""

RESPIRATION_SPECIES: tuple[Species, ...] = (Species.HUMAN,)
"""The species with a respiration of the library (`Qalv`, `P_CO2`)."""

_SBO_PARAMETER = SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER


def exhaled(definition: PBPKDefinition) -> list[Substance]:
    """Get the substances of a definition which are exhaled.

    Args:
        definition: the definition.

    Returns:
        The substances with an exhalation, in the order of the definition.
    """
    return [s for s in definition.substances if s.excretion.exhalation is not None]


def respiration_objects(definition: PBPKDefinition) -> list[Sbase]:
    """Get the respiration of a definition with an exhaled substance.

    Args:
        definition: the definition.

    Returns:
        The alveolar ventilation and the CO2 production of the individual with
        their values per body surface area, parameters of the top model with
        their initial assignments; nothing for a definition without an exhaled
        substance and for a species without a respiration of the library.
    """
    if not exhaled(definition) or definition.species not in RESPIRATION_SPECIES:
        return []
    ventilation = value(TABLE, definition.sex.value, "alveolar_ventilation")
    production = value(TABLE, "co2", "production")
    qalv = f"{ids.QALV_BSA} * {ids.BSA}"
    p_co2 = f"{ids.P_CO2_BSA} * {ids.BSA} / 60 {U.min_per_hr.sid}"
    return [
        annotate(
            _reference(
                ids.QALV_BSA,
                ventilation,
                "alveolar ventilation per body surface area [l/min/m2]",
                "Alveolar ventilation at rest of the adult reference individual "
                "of the sex per m2 body surface area, the air which takes part "
                "in the gas exchange.",
            ),
            "alveolar_ventilation",
        ),
        *_scaled(
            ids.QALV,
            qalv,
            U.l_per_min,
            "alveolar ventilation [l/min]",
            "Alveolar ventilation at rest of the individual, scaled with the "
            f"body surface area `{ids.BSA}`. It carries a volatile substance in "
            "equilibrium between the alveolar air and the blood leaving the "
            "lung out with the breath, a clearance of the blood of "
            "`Qalv/Kba_<s>` with its blood to air partition coefficient.",
            "alveolar_ventilation",
        ),
        annotate(
            _reference(
                ids.P_CO2_BSA,
                production,
                "CO2 production per body surface area [mmole/hr/m2]",
                "CO2 production at rest per m2 body surface area.",
            ),
            "co2_production",
        ),
        *_scaled(
            ids.P_CO2,
            p_co2,
            U.mmole_per_min,
            "CO2 production [mmole/min]",
            "CO2 production at rest of the individual, scaled with the body "
            f"surface area `{ids.BSA}`: the CO2 which the breath carries out. A "
            "tracer of CO2 is exhaled with it at its enrichment in the plasma "
            "of the lung, and the readouts of a breath test relate the "
            "exhalation rate of the tracer to it.",
            "co2_production",
        ),
    ]


def _reference(pid: str, v: Value, name: str, text: str) -> Parameter:
    """A constant parameter of a value of the table, its source in the notes."""
    return Parameter(
        pid,
        v.value,
        v.unit,
        constant=True,
        name=name,
        sboTerm=_SBO_PARAMETER,
        notes=f"{text} {v.notes}\n\nSource:\n\n- {cite(str(v.source))}",
    )


def _scaled(
    pid: str, formula: str, unit: UnitDefinition, name: str, text: str, kind: str
) -> list[Sbase]:
    """A constant parameter with its initial assignment, annotated as `kind`."""
    return [
        annotate(
            Parameter(
                pid,
                None,
                unit,
                constant=True,
                name=name,
                sboTerm=_SBO_PARAMETER,
                notes=f"{text}\n\n`{pid} = {formula}`",
            ),
            kind,
        ),
        initial_assignment(pid, formula, unit, name),
    ]
