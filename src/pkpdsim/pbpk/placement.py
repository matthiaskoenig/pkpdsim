"""The placement of the chemistry in the parts of the standard organ.

A process of the chemistry acts in one part of the organ: a metabolism in the
part which holds the tissue of its substrate (intracellular in the full form,
the merged tissue, the whole organ when flow-limited, the plasma without
tissue), a transport across the membrane of the cell (basolateral between
interstitium and cell, apical between cell and the sink of the organ: bile,
urine or the intestinal lumen; the standard kidney has no uptake from the
cumulative urine), a custom reaction in the part it names.

Every rate acts on the unbound concentration of its part and is an amount per
time: the Vmax of a process is per litre of organ, so the whole organ has the
capacity `Vmax * V<o>`; the clearance `k` of a first order process is per
litre of organ as well (`FirstOrder.per_volume`, the default, 1/min), so the
whole organ has `k * V<o>` as with a Vmax; with `per_volume=False` it is the
clearance of the whole organ (l/min). The activity `f_<protein>` of its
protein multiplies the rate (times the turnover state
`E_<protein>` when a substance of the definition inactivates or induces the
protein). The organ may give a factor of its capacity, which multiplies the
rate of every metabolism and transport as well: the functional fraction
`f_functional` of the liver, the share of the capacity in the functional
tissue, and the tubular capacity of the kidney, which follows the renal
function `f_renal_function` (the intact nephron hypothesis); a custom
reaction states its rate itself and is not scaled.

The reversible inhibitors of the protein enter the rate of every process of
the protein with their unbound concentration `I` in the compartment from
which the process takes its substrate (the part of the substrate of a
metabolism, the interstitium of a basolateral influx, the cell of an efflux,
the sink of an apical influx): the inhibitor species of the same part, else
of the equivalent tissue part, else plasma. With the competitive sum
`c = sum I/Ki` (competitive, mixed with its competitive constant,
noncompetitive, and mechanism-based inhibition with `Ki = KI`) and the
uncompetitive sum `u = sum I/Kiu` (uncompetitive, mixed, noncompetitive), the
rate laws of mutually exclusive inhibitors (Segel 1975) are

```
MM           Vmax*V*C / (Km*(1 + c) + C*(1 + u))
Hill         Vmax*V/(1 + u) * x^n / (1 + x^n),  x = C/(Km*(1 + c)/(1 + u))
first order  k*C / (1 + c), per volume k*V*C / (1 + c)
```

i.e. `Vmax_app = Vmax/(1 + u)` and `Km_app = Km*(1 + c)/(1 + u)`; the first
order rate is the limit `C << Km`, which an uncompetitive inhibitor does not
change.

A reversible carrier (`ReversibleMM`, a transport) acts on the unbound
concentrations of both sides of the membrane, `S` where the direction of the
transport takes the substance from and `P` where it carries it to, and its
net flux follows the gradient; the inhibitors enter as in the
Michaelis-Menten law, of which it is the extension by the return:

```
reversible   Vmax*V/Km * (S - P/Keq) / ((1 + c) + (S/Km + P/Km_product)*(1 + u))
```

The regulation of a transport (`Transport.regulation`) is a dimensionless
formula over the ids of the organ which multiplies its rate, e.g. the
fraction of the carrier in the membrane; the species it reads are modifiers
of the reaction, in a zone it reads the ids of the zone (`zone_ids`).

A zonated organ (`pkpdsim.pbpk.variants.liver_zonated`) places every
metabolism and transport into the parts of each of its zones (`zone`), with
the ids of the zone (`Cti_z1_<s>`, `DRG2M_z1`) and the share of the zone of
the capacity of the organ (`capacity`); the apical sink is that of the organ.
A custom reaction is placed once per zone as well (`CUSTOM_z1`), with the
ids of its zone (`zone_ids`) and its rate law as the modeller states it: a
rate which is extensive in the volume of its part (`k*Vti_z1*Cti_z1_<s>`)
keeps the rate of the whole organ, one stated for the whole organ is then
stated per zone.

A constant of a process given as `RateOf` is the initial assignment
`<p>_Vmax = <p>_Vmax_ratio * <other>_Vmax` over local ids of the organ
(`OrganFormulaParameter`). A metabolism whose product fractions are values or
the remainder `REST` has them as the constants `f_<p>_<s>` of the organ: its
reaction consumes the substrate, and one reaction per product forms the
product with its fraction of the rate (`<p>_to_<s>`, rate `f_<p>_<s> * <p>`),
so the products are formed by the fractions which a fit or an experiment
sets; numbers which sum to 1 are the stoichiometry of the one reaction.

A variant with a lumen of its own on the apical side of the cell gives it
(`Apical`): the nephron kidney (`pkpdsim.pbpk.variants.kidney_nephron`)
places the apical transport between the cells of the kidney and the lumen of
the proximal tubule, an efflux secretes into it, an influx reabsorbs from it
(with the inhibitors of its protein in the lumen).

The parameter of a number with its provenance (`value_parameter`,
`value_notes`) and the parameter of a formula over the top model
(`FormulaParameter`, `formula_assignment`) are the SBML writing kit's
(`pkpdsim.sbml.parameters`), which every library of pkpdsim shares. The
placement of a process in the parts of an organ stays here.
"""

import copy
import re
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

from sbmlutils.factory import InitialAssignment, Parameter, Reaction, UnitDefinition
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.annotation import annotate
from pkpdsim.pbpk.chemistry import (
    MM,
    CustomReaction,
    Direction,
    FirstOrder,
    Hill,
    Membrane,
    Metabolism,
    RateOf,
    Rest,
    ReversibleMM,
    Transport,
)
from pkpdsim.pbpk.impairment import organ_activity
from pkpdsim.pbpk.organs import Organ, Part
from pkpdsim.pbpk.parts import Parts
from pkpdsim.pbpk.proteins import Inhibition
from pkpdsim.pbpk.subcellular import ORGANELLES, Organelle
from pkpdsim.pbpk.substance import KpMethod, Substance
from pkpdsim.sbml.formula import math_names
from pkpdsim.sbml.parameters import (
    value_parameter,
    with_domain,
)
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import ModelParameter, Q, Value

if TYPE_CHECKING:
    from pkpdsim.pbpk.organ import OrganContext

__all__ = [
    "MEMBRANE_COMPARTMENTS",
    "ONE",
    "Apical",
    "Inhibitors",
    "OrganFormulaParameter",
    "Sink",
    "SpeciesStart",
    "apical_sink",
    "built_parts",
    "custom_species",
    "formula_ids",
    "formula_problems",
    "fraction_parameters",
    "fractions_are_constants",
    "has_turnover",
    "in_zone",
    "inhibition_parameters",
    "inhibitor_terms",
    "inhibitor_unbound",
    "kp_id",
    "membrane_compartment",
    "metabolism_part",
    "place",
    "process_source",
    "product_reaction",
    "rate_law",
    "reads_zone",
    "species_compartment",
    "species_start",
    "start_formula",
    "stoichiometry",
    "turnover_proteins",
    "unbound",
    "with_modifiers",
    "zone_ids",
]

_PART_NAMES = {
    Part.PLASMA: "plasma",
    Part.BLOOD_CELLS: "blood cells",
    Part.INTERSTITIAL: "interstitial",
    Part.INTRACELLULAR: "intracellular",
    Part.TISSUE: "tissue",
    Part.ORGAN: "organ",
}
"""The parts in names."""


ONE = "1 dimensionless"
"""The number one in a formula."""


_EQUIVALENT_PARTS: dict[Part, tuple[Part, ...]] = {
    Part.INTRACELLULAR: (Part.INTRACELLULAR, Part.TISSUE, Part.ORGAN, Part.PLASMA),
    Part.INTERSTITIAL: (Part.INTERSTITIAL, Part.TISSUE, Part.ORGAN, Part.PLASMA),
    Part.TISSUE: (Part.TISSUE, Part.INTRACELLULAR, Part.ORGAN, Part.PLASMA),
    Part.ORGAN: (Part.ORGAN, Part.TISSUE, Part.INTRACELLULAR, Part.PLASMA),
    Part.PLASMA: (Part.PLASMA, Part.ORGAN),
}
"""The part of another substance which corresponds to a part, in order: the
same part, the equivalent tissue part, plasma (the whole organ for a
flow-limited substance, which has no plasma species); where a product of a
metabolism goes and where an inhibitor acts."""


@dataclass(frozen=True)
class Sink:
    """The apical sink of an organ for a substance.

    Attributes:
        species: the id of the sink species (top model).
        compartment: the id of its compartment (top model).
        amount: the species is an amount (`hasOnlySubstanceUnits`), not a
            concentration.
    """

    species: str
    compartment: str
    amount: bool


@dataclass(frozen=True)
class Apical:
    """The apical side of the cell of a variant, instead of the sink of the organ.

    Attributes:
        name: the apical compartment in words, for the notes
            (`lumen of the proximal tubule`).
        species: the local id of the species of a substance (by its id) on
            the apical side; its concentration is unbound (a lumen without
            proteins).
    """

    name: str
    species: Callable[[str], str]


def apical_sink(organ: Organ, s: str) -> Sink:
    """Get the apical sink of an organ: bile, urine or the intestinal lumen.

    The lumen `Clumen_<s>` of a standard small intestine is an element of the
    body which the body has not: the intestine variants, which own the
    lumen, place the apical transport of the small intestine themselves, and
    the builder refuses it with the standard intestine.

    Args:
        organ: the organ.
        s: the substance id.

    Returns:
        The sink species of the substance and its compartment.

    Raises:
        ValueError: if the organ has no apical sink.
    """
    if organ is Organ.LIVER:
        return Sink(ids.bile(s), ids.VBILE, amount=False)
    if organ is Organ.KIDNEY:
        return Sink(ids.urine(s), ids.VURINE, amount=True)
    if organ is Organ.SMALL_INTESTINE:
        return Sink(ids.lumen(s), ids.VLUMEN, amount=False)
    raise ValueError(
        f"Organ '{organ.value}' has no apical sink: apical transport is defined "
        f"for the liver (bile), the kidney (urine) and the small intestine (lumen)."
    )


def built_parts(parts: Parts) -> tuple[Part, ...]:
    """Get the parts of an organ which hold a species of a substance.

    Args:
        parts: the parts of the substance in the organ.

    Returns:
        The parts with a species of the substance.
    """
    if parts.tissue == "organ":
        return (Part.ORGAN,)
    built = [Part.PLASMA]
    if parts.blood_cells:
        built.append(Part.BLOOD_CELLS)
    if parts.tissue == "merged":
        built.append(Part.TISSUE)
    elif parts.tissue == "full":
        built += [Part.INTERSTITIAL, Part.INTRACELLULAR]
    return tuple(built)


def metabolism_part(parts: Parts) -> Part:
    """Get the part in which a substance is metabolized: the part of its tissue.

    Args:
        parts: the parts of the substance in the organ.

    Returns:
        Intracellular (full form), the merged tissue, the whole organ
        (flow-limited) or plasma (no tissue).
    """
    return {
        "full": Part.INTRACELLULAR,
        "merged": Part.TISSUE,
        "organ": Part.ORGAN,
        "none": Part.PLASMA,
    }[parts.tissue]


def species_compartment(
    part: Part, s: str, parts: Parts, zone: str | None = None
) -> str:
    """Get the local compartment of the species of a substance in a part.

    The plasma species of a substance with erythrocytes in equilibrium lives
    in the vascular volume times the blood to plasma ratio (`Vpl_<s>`), so
    that it holds the amount of the blood; every other species lives in the
    compartment of its part.

    Args:
        part: the part.
        s: the substance id.
        parts: the parts of the substance in the organ.
        zone: the zone of a zonated organ, `None` for the organ.

    Returns:
        The local compartment id.
    """
    if part is Part.PLASMA and parts.flow_carrier == "blood_bp":
        return ids.plasma_capacity(s, zone)
    return ids.compartment(part, zone)


def start_formula(substance: Substance, coefficient: str | None = None) -> str | None:
    """Get the initial concentration of a species of an endogenous substance, as formula.

    The species of a substance with a baseline start at the equilibrium of
    their exchange with plasma: the plasma at the baseline, every other part
    at the baseline times its coefficient to plasma (`Kbc`, `Kp`,
    `K_int_pls`, `K_cell_pls`, `K_or`, `K_mu`).

    Args:
        substance: the substance.
        coefficient: the coefficient of the part to plasma at the equilibrium
            of its exchange (an id), `None` for plasma.

    Returns:
        `baseline_<s>` or `<coefficient> * baseline_<s>`; `None` for a
        substance without baseline, whose species start at 0.
    """
    if substance.baseline is None:
        return None
    b = ids.baseline(substance.sid)
    return b if coefficient is None else f"{coefficient} * {b}"


class SpeciesStart(InitialAssignment):
    """The initial assignment of a species of an endogenous substance (`start_formula`).

    It stays an initial assignment when it reads a dynamic quantity
    (`pkpdsim.pbpk.builder`): the species starts once, its reactions change
    it afterwards.
    """


def species_start(sid: str, formula: str, name: str) -> SpeciesStart:
    """Get the start of a species of an endogenous substance, with a name and an SBO term.

    Args:
        sid: the id of the species.
        formula: the initial concentration (mM), `start_formula`.
        name: the name of the species.

    Returns:
        The initial assignment.
    """
    return SpeciesStart(
        sid, formula, U.mM, name=name, sboTerm=SBO.MATHEMATICAL_EXPRESSION
    )


def kp_id(substance: Substance, organ: Organ) -> str | None:
    """Get the id of the whole tissue to plasma coefficient of a substance in an organ.

    Args:
        substance: the substance.
        organ: the organ.

    Returns:
        `Kp_<o>_<s>` for an organ with an override, a Kp method or the
        interstitial shares, `Kp_<s>` otherwise, `None` if the substance does
        not enter the tissue of the organ.
    """
    dist = substance.distribution
    if dist is None or (dist.organs is not None and organ not in dist.organs):
        return None
    if (
        isinstance(dist, KpMethod)
        or organ in dist.overrides
        or dist.interstitial is not None
    ):
        return ids.kp_organ(organ, substance.sid)
    return ids.kp(substance.sid)


def unbound(
    part: Part, substance: Substance, organ: Organ, zone: str | None = None
) -> str:
    """Get the unbound concentration of a substance in a part, as formula.

    Args:
        part: the part.
        substance: the substance.
        organ: the organ.
        zone: the zone of a zonated organ, `None` for the organ.

    Returns:
        `fu*C` in plasma, `fu/K*C` with the coefficient of the part to plasma
        elsewhere (`K_int_pls`, `K_cell_pls`, `Kp`, `K_or`).

    Raises:
        ValueError: for the blood cells, or the merged tissue of a substance
            which does not enter the tissue of the organ.
    """
    s = substance.sid
    fu, c = ids.fu(s), ids.species(part, s, zone)
    if part is Part.PLASMA:
        return f"{fu} * {c}"
    if part is Part.INTERSTITIAL:
        return f"{fu} / {ids.k_int_pls(s)} * {c}"
    if part is Part.INTRACELLULAR:
        return f"{fu} / {ids.k_cell_pls(s)} * {c}"
    if part is Part.ORGAN:
        return f"{fu} / {ids.k_organ(s)} * {c}"
    kp = kp_id(substance, organ)
    if part is Part.TISSUE and kp is not None:
        return f"{fu} / {kp} * {c}"
    raise ValueError(
        f"{s}: no unbound concentration in part '{part.value}' of organ "
        f"'{organ.value}'."
    )


def process_source(
    process: Metabolism | Transport, parts: Mapping[str, Parts]
) -> Part | None:
    """Get the part from which a process takes its substrate.

    Args:
        process: the metabolism or transport.
        parts: the parts of the substances in the organ by substance id.

    Returns:
        The part of the substrate of a metabolism, the interstitium of a
        basolateral influx, the cell of an efflux, `None` for the sink of an
        apical influx.
    """
    if isinstance(process, Metabolism):
        return metabolism_part(parts[process.substrate])
    if process.direction is Direction.EFFLUX:
        return Part.INTRACELLULAR
    if process.membrane is Membrane.BASOLATERAL:
        return Part.INTERSTITIAL
    return None


def inhibitor_unbound(
    source: Part | None,
    inhibitor: Substance,
    organ: Organ,
    parts: Mapping[str, Parts],
    zone: str | None = None,
) -> str:
    """Get the unbound concentration of an inhibitor where a process takes its substrate.

    Args:
        source: the part of the substrate (`process_source`), `None` for the
            apical sink.
        inhibitor: the inhibiting (or inducing) substance.
        organ: the organ.
        parts: the parts of the substances in the organ by substance id.
        zone: the zone of a zonated organ, `None` for the organ.

    Returns:
        The unbound concentration (formula) of the inhibitor species of the
        same part, else of the equivalent tissue part, else of plasma; the
        concentration of the inhibitor in the sink of an apical influx.
    """
    return _inhibitor_site(source, inhibitor, organ, parts, zone)[1]


def _inhibitor_site(
    source: Part | None,
    inhibitor: Substance,
    organ: Organ,
    parts: Mapping[str, Parts],
    zone: str | None = None,
    apical: Apical | None = None,
) -> tuple[str, str]:
    """The species of an inhibitor where a process takes its substrate and its unbound concentration.

    `source` `None` is the apical side: the sink of the organ, or the
    apical compartment of a variant.
    """
    if source is None:
        if apical is not None:
            species = apical.species(inhibitor.sid)
        else:
            species = apical_sink(organ, inhibitor.sid).species
        return species, species
    built = built_parts(parts[inhibitor.sid])
    part = next(p for p in _EQUIVALENT_PARTS[source] if p in built)
    return (
        ids.species(part, inhibitor.sid, zone),
        unbound(part, inhibitor, organ, zone),
    )


def has_turnover(protein: str, ctx: OrganContext) -> bool:
    """Check whether a protein has a turnover state.

    A protein has one when a substance of the definition inactivates it
    (mechanism-based), induces it or stabilises it.

    Args:
        protein: the protein id.
        ctx: the context of the organ.

    Returns:
        `True` if the protein needs the state `E_<protein>`.
    """
    return (
        any(i.protein == protein and i.kind == "mechanism" for _, i in ctx.inhibitions)
        or any(i.protein == protein for _, i in ctx.inductions)
        or any(i.protein == protein for _, i in ctx.stabilisations)
    )


def turnover_proteins(
    substances: Iterable[Substance],
    chemistry: Iterable[Metabolism | Transport | CustomReaction],
) -> set[str]:
    """Get the proteins with a turnover state in some organ.

    A protein which a substance inactivates (mechanism-based), induces or
    stabilises and which a metabolism or transport of the chemistry uses.

    Args:
        substances: the substances of the definition.
        chemistry: the processes of the definition.

    Returns:
        The ids of the proteins.
    """
    regulated: set[str] = set()
    for s in substances:
        regulated |= {i.protein for i in s.inhibits if i.kind == "mechanism"}
        regulated |= {i.protein for i in (*s.induces, *s.stabilises)}
    used = {p.protein for p in chemistry if p.protein is not None}
    return regulated & used


def _activity(protein: str | None, ctx: OrganContext) -> str:
    """The factor of the protein on a rate: `f_<protein>`, times `E_<protein>`.

    In the liver times the factor of the impairment `fimp_<protein>` of a
    protein with data of impairment (`pkpdsim.pbpk.impairment`).
    """
    if protein is None:
        return ""
    factor = f"{ids.activity(protein)} * "
    impaired = organ_activity(ctx.organ, protein)
    if impaired is not None:
        factor += f"{impaired} * "
    if has_turnover(protein, ctx):
        factor += f"{ids.enzyme(protein)} * "
    return factor


@dataclass(frozen=True)
class Inhibitors:
    """The inhibitors of the protein of a process.

    Attributes:
        competitive: `(1 + sum I/Ki)` of the competitive part (competitive,
            mixed, noncompetitive, mechanism-based with `Ki = KI`), `None`
            without one.
        uncompetitive: `(1 + sum I/Kiu)` of the uncompetitive part
            (uncompetitive, mixed with `Kiu`, noncompetitive with
            `Kiu = Ki`), `None` without one.
        modifiers: the inhibitor species which the rate reads.
    """

    competitive: str | None = None
    uncompetitive: str | None = None
    modifiers: tuple[str, ...] = ()


def _inhibitors(
    process: Metabolism | Transport,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    zone: str | None,
    apical: Apical | None = None,
) -> Inhibitors:
    """The competitive and the uncompetitive terms of the inhibitors of the protein."""
    source = process_source(process, parts) if process.protein is not None else None
    return inhibitor_terms(
        process,
        ctx,
        lambda s: _inhibitor_site(source, s, ctx.organ, parts, zone, apical),
    )


def inhibitor_terms(
    process: Metabolism | Transport,
    ctx: OrganContext,
    site: Callable[[Substance], tuple[str, str]],
) -> Inhibitors:
    """Get the competitive and the uncompetitive terms of the inhibitors of a process.

    Args:
        process: the metabolism or transport.
        ctx: the context of the organ.
        site: the species of an inhibitor where the process takes its
            substrate and its unbound concentration (formula).

    Returns:
        The terms of the inhibitors of the protein of the process.
    """
    if process.protein is None:
        return Inhibitors()
    competitive: list[str] = []
    uncompetitive: list[str] = []
    modifiers: list[str] = []
    for sid, inh in ctx.inhibitions:
        if inh.protein != process.protein:
            continue
        species, i = site(_substance(ctx, sid))
        if species not in modifiers:
            modifiers.append(species)
        ki = ids.ki(inh.protein, sid)
        if inh.kind in ("competitive", "mixed", "noncompetitive", "mechanism"):
            competitive.append(f"({i}) / {ki}")
        if inh.kind in ("uncompetitive", "noncompetitive"):
            uncompetitive.append(f"({i}) / {ki}")
        elif inh.kind == "mixed":
            uncompetitive.append(f"({i}) / {ids.kiu(inh.protein, sid)}")
    return Inhibitors(
        competitive=f"({ONE} + {' + '.join(competitive)})" if competitive else None,
        uncompetitive=(
            f"({ONE} + {' + '.join(uncompetitive)})" if uncompetitive else None
        ),
        modifiers=tuple(modifiers),
    )


def inhibition_parameters(sid: str, inh: Inhibition) -> list[tuple[str, str]]:
    """Get the ids of the constants of an inhibition and their quantity.

    Args:
        sid: the inhibitor id.
        inh: the inhibition.

    Returns:
        (id, field of `Inhibition`) of `Ki`, and `Kiu` of a mixed, `kinact`
        of a mechanism-based inhibition.
    """
    pars = [(ids.ki(inh.protein, sid), "ki")]
    if inh.kind == "mixed":
        pars.append((ids.kiu(inh.protein, sid), "kiu"))
    if inh.kind == "mechanism":
        pars.append((ids.kinact(inh.protein, sid), "kinact"))
    return pars


class OrganFormulaParameter(Parameter):
    """A constant of an organ whose value is a formula over other constants of the organ.

    The capacity of a process which is a ratio of another (`RateOf`,
    `<p>_Vmax_ratio * <other>_Vmax`) and the remainder of the product
    fractions of a metabolism (`REST`, `1 - f_<p>_<a> - ...`): the parameter
    has no value, the organ gives it the initial assignment of the formula
    (`OrganBuilder.model_definition`) and refuses an id of the formula which
    is no constant of the organ.

    Attributes:
        expression: the formula (SBML L3 infix) over local ids of the organ.
        reads: the local ids of the formula.
    """

    def __init__(
        self,
        pid: str,
        expression: str,
        reads: tuple[str, ...],
        unit: UnitDefinition,
        name: str,
        sbo: str,
        notes: str,
    ) -> None:
        """Create the parameter of a formula of the organ."""
        super().__init__(
            pid,
            None,
            unit,
            constant=True,
            name=name,
            sboTerm=sbo,
            notes=f"{notes}\n\n`{pid} = {expression}`",
        )
        self.expression = expression
        self.reads = reads


def formula_ids(expression: str) -> set[str]:
    """Get the ids a formula reads (SBML L3 infix), `time` for the simulation time.

    The units of its numbers (`1 per_min`) and the names of its functions
    are no ids.

    Raises:
        ValueError: if the formula cannot be parsed.
    """
    return math_names(expression, include_time=True)


def formula_problems(
    where: str, expression: str, top: Mapping[str, tuple[str, object]]
) -> list[str]:
    """Check the ids of a formula against the elements of the top model.

    Args:
        where: what the formula belongs to, the start of a problem.
        expression: the formula.
        top: the elements of the top model, id -> (kind, unit), with the kinds
            `parameter`, `compartment`, `species` and `variable`.

    Returns:
        The problems: the ids which are no element of the top model, the ids
        of species and of variables (observers, outputs, elements with a
        rule), which change during the simulation.
    """
    ids_ = formula_ids(expression)
    unknown = sorted(s for s in ids_ if s not in top)
    states = sorted(
        s for s in ids_ if s in top and top[s][0] not in ("parameter", "compartment")
    )
    problems: list[str] = []
    if unknown:
        problems.append(
            f"{where} reads ids which are unknown in the top model: {unknown}"
        )
    if states:
        problems.append(
            f"{where} reads species or observers of the top model, which change "
            f"during the simulation: {states}"
        )
    return problems


MEMBRANE_COMPARTMENTS: dict[Membrane, str] = {
    Membrane.BASOLATERAL: ids.VBASO,
    Membrane.APICAL: ids.VAPICAL,
}
"""The compartments of the membranes of the hepatocytes, `Vbaso` and `Vapical`."""


def membrane_compartment(organ: Organ, membrane: Membrane) -> str | None:
    """Get the compartment of a membrane of the cells of an organ.

    The liver has the two membranes of its hepatocytes as compartments
    (areas), in which the reactions across them are located: the passive
    exchange and the transport between the interstitium and the cells in
    the basolateral (sinusoidal) membrane `Vbaso`, the transport between the
    cells and the bile in the apical (canalicular) membrane `Vapical`. The
    liver has one pair of them, which its zones and lobes share. The
    compartment of a reaction enters no rate.

    Args:
        organ: the organ.
        membrane: the membrane.

    Returns:
        The local id of the compartment, `None` for an organ without
        membrane compartments (every organ but the liver).
    """
    return MEMBRANE_COMPARTMENTS[membrane] if organ is Organ.LIVER else None


def place(
    process: Metabolism | Transport | CustomReaction,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    capacity: str | None = None,
    zone: str | None = None,
    apical: Apical | None = None,
) -> list[Reaction]:
    """Place a process of the chemistry in the parts of the standard organ.

    The reactions reference the ids of the standard organ (species, `fu_<s>`,
    the coefficients of the parts, `V<o>`, `f_<protein>`, the sink species),
    which the organ creates; in a zone the ids of the zone.

    Args:
        process: the process, of the organ of `ctx`.
        ctx: the context of the organ.
        parts: the parts of the substances in the organ by substance id.
        capacity: the factor (formula) of the capacity of the organ which
            multiplies the rate of a metabolism or a transport: the
            functional fraction (`f_functional` of the liver), in a zone times
            the share of the zone, the tubular capacity of the kidney (with
            `f_renal_function`); `None` for none. A custom reaction states
            its rate itself and is not scaled.
        zone: the zone of a zonated organ in which the process is placed,
            `None` for the organ. A custom reaction placed in a zone reads
            the species, compartments and observers of that zone
            (`zone_ids`), so its rate law spans the parts of its zone; it is
            placed once per zone and its rate is not scaled, which is why a
            rate law which reads no id of its zone is refused (`reads_zone`):
            such a rate is stated for the whole organ and every zone would
            run it in full.
        apical: the apical side of the cell of a variant (the lumen of the
            proximal tubule of the nephron kidney), `None` for the sink of
            the organ.

    Returns:
        The reactions of the process.

    Raises:
        ValueError: if the process is of another organ, transports a substance
            without interstitial and intracellular species, is apical in an
            organ without sink, is an apical influx from the urine of the
            standard kidney, acts in a part which is not built, or is a
            custom reaction of a zone whose rate law reads no id of that
            zone.
    """
    if process.organ is not ctx.organ:
        raise ValueError(
            f"Process '{process.sid}' is of organ '{process.organ.value}', not "
            f"of '{ctx.organ.value}'."
        )
    if isinstance(process, Metabolism):
        return _metabolism(process, ctx, parts, capacity, zone)
    if isinstance(process, Transport):
        return [_transport(process, ctx, parts, capacity, zone, apical)]
    return [_custom(process, ctx, parts, zone)]


def _substance(ctx: OrganContext, sid: str) -> Substance:
    """Get a substance of the context by id."""
    for s in ctx.substances:
        if s.sid == sid:
            return s
    raise ValueError(f"Unknown substance '{sid}' in organ '{ctx.organ.value}'.")


def rate_law(
    process: Metabolism | Transport,
    ctx: OrganContext,
    cu: str,
    capacity: str | None,
    inhibitors: Inhibitors,
    product: str | None = None,
) -> tuple[str, list[Parameter]]:
    """Get the rate law of a process on the unbound concentration `cu`.

    The activity of the protein (with its turnover state) and the factor of
    the capacity of the organ `capacity` multiply it; the inhibitors of the
    protein enter as the competitive and uncompetitive sums (module
    docstring). A first order clearance per volume is multiplied by the
    organ volume, as a Vmax. A reversible carrier (`ReversibleMM`) reads the
    unbound concentration of the other side of the membrane as well.

    Args:
        process: the metabolism or transport.
        ctx: the context of the organ.
        cu: the unbound concentration (formula) the process acts on.
        capacity: the factor (formula) of the capacity, `None` for none.
        inhibitors: the terms of the inhibitors of the protein.
        product: the unbound concentration (formula) of the side a reversible
            carrier carries the substance to, `None` for a process in one
            direction.

    Returns:
        The rate (mmole/min) and the parameters of the process.

    Raises:
        ValueError: for a reversible carrier without the concentration of
            its other side: it is placed where the process has one side only.
    """
    pid, k = process.sid, process.kinetics
    kinds = _parameter_kinds(process)
    factor = _activity(process.protein, ctx)
    if capacity is not None:
        factor += f"{capacity} * "
    c, u = inhibitors.competitive, inhibitors.uncompetitive
    v = ids.organ_volume(ctx.organ)
    if isinstance(k, FirstOrder):
        p_k = f"{pid}_k"
        if k.per_volume:
            rate = f"{factor}{p_k} * {v} * {cu}"
            unit, name, text, kind = (
                U.per_min,
                f"clearance per volume {pid} [1/min]",
                "Clearance per litre of organ on the unbound concentration; the "
                f"organ has `{p_k} * {v}`.",
                kinds["k_volume"],
            )
        else:
            rate = f"{factor}{p_k} * {cu}"
            unit, name, text, kind = (
                U.l_per_min,
                f"clearance {pid} [l/min]",
                "Clearance of the whole organ on the unbound concentration.",
                kinds["k"],
            )
        if c:
            rate += f" / {c}"
        return rate, _rate_constant(
            process,
            ctx.organ,
            "k",
            k.k,
            (unit, name, SBO.KINETIC_CONSTANT, text),
            kind,
        )
    vmax, km = f"{pid}_Vmax", f"{pid}_Km"
    pars = [
        *_rate_constant(
            process,
            ctx.organ,
            "Vmax",
            k.vmax,
            (
                U.mmole_per_min_l,
                f"Vmax {pid} [mmole/min/l]",
                SBO.MAXIMAL_VELOCITY,
                f"Maximal rate per litre of organ; the organ has `{vmax} * {v}`.",
            ),
            kinds["vmax"],
        ),
        annotate(
            value_parameter(
                km,
                k.km,
                U.mM,
                f"Km {pid} [mM]",
                SBO.MICHAELIS_CONSTANT,
                "On the unbound concentration.",
            ),
            kinds["km"],
            organ=ctx.organ,
            protein=process.protein,
        ),
    ]
    if isinstance(k, ReversibleMM):
        if product is None:
            raise ValueError(
                f"Process '{pid}' of organ '{ctx.organ.value}' is a reversible "
                "carrier (ReversibleMM), which needs a compartment on both sides "
                "of the membrane; it is placed where only one side is a "
                "compartment of the model."
            )
        keq = f"{pid}_Keq"
        pars.append(
            annotate(
                value_parameter(
                    keq,
                    k.keq,
                    U.dimensionless,
                    f"equilibrium constant {pid}",
                    SBO.EQUILIBRIUM_CONSTANT,
                    "The ratio of the unbound concentrations of the two sides "
                    "of the membrane at which the net flux of the carrier is "
                    "zero.",
                ),
                "keq",
                organ=ctx.organ,
                protein=process.protein,
            )
        )
        km_p = km
        if k.km_product is not None:
            km_p = f"{pid}_Km_product"
            pars.append(
                annotate(
                    value_parameter(
                        km_p,
                        k.km_product,
                        U.mM,
                        f"Km {pid} of the product side [mM]",
                        SBO.MICHAELIS_CONSTANT,
                        "On the unbound concentration of the side the carrier "
                        "carries the substance to.",
                    ),
                    kinds["km"],
                    organ=ctx.organ,
                    protein=process.protein,
                )
            )
        bound = f"({cu}) / {km} + ({product}) / {km_p}"
        if u:
            bound = f"({bound}) * {u}"
        return (
            f"{factor}{vmax} * {v} / {km} * (({cu}) - ({product}) / {keq}) / "
            f"({c or ONE} + {bound})",
            pars,
        )
    km_c = f"{km} * {c}" if c else km
    if isinstance(k, MM):
        s_u = f"({cu}) * {u}" if u else cu
        return f"{factor}{vmax} * {v} * ({cu}) / ({km_c} + {s_u})", pars
    assert isinstance(k, Hill)
    n = f"{pid}_n"
    pars.append(
        annotate(
            value_parameter(
                n, k.n, U.dimensionless, f"Hill coefficient {pid}", SBO.HILL_COEFFICIENT
            ),
            "hill",
            organ=ctx.organ,
            protein=process.protein,
        )
    )
    if u:
        vmax_app, km_app = f"{vmax} / {u}", f"({km_c} / {u})"
    else:
        vmax_app, km_app = vmax, f"({km_c})" if c else km
    # the power of the dimensionless ratio, so that the units of the rate are
    # checkable: `C^n/(Km^n + C^n) = x^n/(1 + x^n)` with `x = C/Km`
    x = f"(({cu}) / {km_app})"
    return (
        f"{factor}{vmax_app} * {v} * {x}^{n} / ({ONE} + {x}^{n})",
        pars,
    )


def _rate_constant(
    process: Metabolism | Transport,
    organ: Organ,
    constant: str,
    q: Q | RateOf,
    describe: tuple[UnitDefinition, str, str, str],
    kind: str,
) -> list[Parameter]:
    """The parameter of the `Vmax` or `k` of a process, and the ratio of a `RateOf`.

    Args:
        process: the metabolism or transport.
        organ: the organ.
        constant: `Vmax` or `k`, the suffix of the id `<p>_<constant>`.
        q: the value of the constant, or the ratio to the constant of
            another process of the organ.
        describe: the unit, name, SBO term and description of the constant.
        kind: the annotation kind of the constant.

    Returns:
        The constant with its value; for `RateOf` the constant with the
        initial assignment `<p>_<constant>_ratio * <other>_<constant>` and
        the ratio with its provenance.
    """
    pid = f"{process.sid}_{constant}"
    unit, name, sbo, text = describe
    if not isinstance(q, RateOf):
        return [
            annotate(
                value_parameter(pid, q, unit, name, sbo, text),
                kind,
                organ=organ,
                protein=process.protein,
            )
        ]
    ratio = ids.rate_ratio(process.sid, constant)
    other = f"{q.process}_{constant}"
    return [
        annotate(
            OrganFormulaParameter(
                pid,
                f"{ratio} * {other}",
                (ratio, other),
                unit,
                name,
                sbo,
                f"{text} A ratio of the {constant} of the process `{q.process}` "
                "of the organ, which it follows.",
            ),
            kind,
            organ=organ,
            protein=process.protein,
        ),
        annotate(
            value_parameter(
                ratio,
                q.factor,
                U.dimensionless,
                f"ratio {pid} to {other}",
                SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                f"The ratio of the {constant} of `{process.sid}` to the {constant} "
                f"of `{q.process}`: `{pid} = {ratio} * {other}`.",
            ),
            "rate_ratio",
            organ=organ,
            protein=process.protein,
        ),
    ]


def fractions_are_constants(process: Metabolism) -> bool:
    """Get whether the product fractions of a metabolism are constants of the organ.

    A `Value` or the remainder `REST` makes every fraction a constant
    `f_<p>_<s>`; numbers are the stoichiometry of the reaction.
    """
    return any(isinstance(f, Value | Rest) for f in process.products.values())


def fraction_parameters(process: Metabolism, organ: Organ) -> list[Parameter]:
    """The constants of the product fractions of a metabolism, `f_<p>_<s>`.

    A number or a `Value` is a constant with its provenance (and the
    uncertainty of a fit), the remainder `REST` the initial assignment
    `1 - f_<p>_<a> - ...` of the fractions of the other products.
    """
    pids = {p: ids.product_fraction(process.sid, p) for p in process.products}
    others = tuple(
        pids[p] for p, f in process.products.items() if not isinstance(f, Rest)
    )
    pars: list[Parameter] = []
    for product, f in process.products.items():
        pid, name = pids[product], f"fraction {process.sid} -> {product}"
        if isinstance(f, Rest):
            par: Parameter = OrganFormulaParameter(
                pid,
                " - ".join((ONE, *others)),
                others,
                U.dimensionless,
                name,
                SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                f"The remainder of the fractions of `{process.sid}`: the fraction "
                f"of the substrate which forms `{product}`, one less the "
                "fractions of the other products.",
            )
        else:
            par = value_parameter(
                pid,
                f,
                U.dimensionless,
                name,
                SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                f"The fraction of the substrate of `{process.sid}` which forms "
                f"`{product}`.",
            )
        pars.append(
            annotate(par, "product_fraction", organ=organ, protein=process.protein)
        )
    return pars


def product_reaction(
    process: Metabolism,
    product: str,
    species: str,
    compartment: str,
    zone: str | None,
    organ: Organ,
    segment: str | None = None,
) -> Reaction:
    """The formation of a product of a metabolism with its fraction of the rate.

    Args:
        process: the metabolism, whose product fractions are constants.
        product: the id of the product.
        species: the species of the product which it forms.
        compartment: the compartment of the species.
        zone: the zone or the segment of the metabolism, `None` for the organ.
        organ: the organ.
        segment: the segment of the annotation (the mucosa of the intestine).

    Returns:
        The reaction `<p>_to_<s>` (in a zone or segment `<p>_to_<s>_<zone>`)
        with the rate `f_<p>_<s> * <p>`, the fraction times the rate of the
        reaction of the metabolism.
    """
    rate = ids.segment_process(process.sid, zone)
    fraction = ids.product_fraction(process.sid, product)
    return annotate(
        Reaction(
            sid=ids.segment_process(ids.product_reaction(process.sid, product), zone),
            name=in_zone(
                f"{process.substrate} -> {product}"
                + (f" ({process.protein})" if process.protein else ""),
                zone,
            ),
            equation=f"-> {species}",
            formula=(f"{fraction} * {rate}", U.mmole_per_min),
            compartment=compartment,
            sboTerm=SBO.BIOCHEMICAL_REACTION,
            notes=f"The formation of `{product}` by `{rate}`, the fraction "
            f"`{fraction}` of its rate.",
        ),
        "metabolism_product",
        organ=organ,
        segment=segment,
        protein=process.protein,
    )


def _parameter_kinds(process: Metabolism | Transport) -> dict[str, str]:
    """The kinds (`pkpdsim.pbpk.annotation`) of the parameters of a process."""
    if isinstance(process, Metabolism):
        return {
            "k": "k_metabolism",
            "k_volume": "k_metabolism_volume",
            "vmax": "vmax",
            "km": "km",
        }
    side = "basolateral" if process.membrane is Membrane.BASOLATERAL else "apical"
    return {
        "k": "k_influx" if process.direction is Direction.INFLUX else "k_efflux",
        "k_volume": "k_transport_volume",
        "vmax": f"vmax_{side}",
        "km": f"km_{side}",
    }


def process_kind(process: Metabolism | Transport, organ: Organ) -> str:
    """Get the kind (`pkpdsim.pbpk.annotation`) of the reaction of a process.

    Args:
        process: the metabolism or transport.
        organ: the organ of the process.

    Returns:
        The kind: a metabolism (in the intestine the gut metabolism, else
        linear or saturable), or a transport (the apical efflux of the liver
        into the bile is the biliary excretion, of the kidney into the urine
        the renal secretion, the apical influx of the kidney the
        reabsorption and of the intestine the absorption).
    """
    if isinstance(process, Metabolism):
        if organ in {Organ.SMALL_INTESTINE, Organ.LARGE_INTESTINE}:
            return "gut_metabolism"
        return (
            "metabolism"
            if isinstance(process.kinetics, FirstOrder)
            else ("metabolism_saturable")
        )
    if process.membrane is Membrane.APICAL:
        efflux = process.direction is Direction.EFFLUX
        if organ is Organ.LIVER and efflux:
            return "biliary_excretion"
        if organ is Organ.KIDNEY:
            return "renal_secretion" if efflux else "reabsorption"
        if organ is Organ.SMALL_INTESTINE and not efflux:
            return "absorption"
    return "transport"


def with_modifiers(equation: str, modifiers: tuple[str, ...]) -> str:
    """An equation with the inhibitor species which its rate reads as modifiers.

    A species of the equation itself (an inhibitor of its own process) is not
    repeated.
    """
    sides = equation.replace("<->", "->").split("->")
    present = {
        part.strip().split(" ")[-1] for side in sides for part in side.split("+")
    }
    extra = [m for m in modifiers if m not in present]
    return f"{equation} [{', '.join(extra)}]" if extra else equation


def stoichiometry(fraction: float, species: str) -> str:
    """A product of an equation, the fraction left out if it is 1."""
    return species if fraction == 1.0 else f"{fraction!r} {species}"


def in_zone(text: str, zone: str | None) -> str:
    """Get a name or a note of an element, in a zone with the zone.

    Args:
        text: the name or note.
        zone: the zone of a zonated organ, `None` for the organ.

    Returns:
        The text, in a zone followed by `, zone <zone>`.
    """
    return text if zone is None else f"{text}, zone {zone}"


def _metabolism(
    process: Metabolism,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    capacity: str | None,
    zone: str | None,
) -> list[Reaction]:
    """The reaction of a metabolism in the part of the tissue of its substrate.

    A product goes into the first part of `_EQUIVALENT_PARTS` of the part of
    the substrate in which it has a species: the same part, else the
    equivalent tissue part (intracellular, merged tissue, whole organ), else
    plasma. Product fractions which are constants of the organ give the
    reaction of the substrate and one reaction per product
    (`product_reaction`).
    """
    substrate = _substance(ctx, process.substrate)
    part = metabolism_part(parts[substrate.sid])
    cu = unbound(part, substrate, ctx.organ, zone)
    constants = fractions_are_constants(process)
    targets: dict[str, Part] = {}
    products = []
    for product, fraction in process.products.items():
        built = built_parts(parts[product])
        targets[product] = next(t for t in _EQUIVALENT_PARTS[part] if t in built)
        if not constants:
            assert isinstance(fraction, float | int)
            products.append(
                stoichiometry(fraction, ids.species(targets[product], product, zone))
            )
    inhibitors = _inhibitors(process, ctx, parts, zone)
    rate, pars = rate_law(process, ctx, cu, capacity, inhibitors)
    if constants:
        pars += fraction_parameters(process, ctx.organ)
    names = ", ".join(process.products) or "elimination"
    reaction = Reaction(
        sid=ids.segment_process(process.sid, zone),
        name=in_zone(
            f"{process.substrate} -> {names}"
            + (f" ({process.protein})" if process.protein else ""),
            zone,
        ),
        equation=with_modifiers(
            f"{ids.species(part, substrate.sid, zone)} -> {' + '.join(products)}",
            inhibitors.modifiers,
        ),
        formula=(rate, U.mmole_per_min),
        pars=pars,
        compartment=species_compartment(
            part, substrate.sid, parts[substrate.sid], zone
        ),
        sboTerm=SBO.BIOCHEMICAL_REACTION,
        notes=in_zone(f"Metabolism in the {_PART_NAMES[part]} part", zone)
        + f" on the unbound concentration `{cu}`.",
    )
    reactions = [
        annotate(
            reaction,
            process_kind(process, ctx.organ),
            organ=ctx.organ,
            protein=process.protein,
        )
    ]
    if constants:
        reactions += [
            product_reaction(
                process,
                product,
                ids.species(target, product, zone),
                species_compartment(target, product, parts[product], zone),
                zone,
                ctx.organ,
            )
            for product, target in targets.items()
        ]
    return reactions


def _transport(
    process: Transport,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    capacity: str | None,
    zone: str | None,
    apical: Apical | None = None,
) -> Reaction:
    """The reaction of an active transport across the membrane of the cell.

    The reaction is located in its membrane where the organ has the
    membranes as compartments (`membrane_compartment`, the liver), else in
    the intracellular space.
    """
    substance = _substance(ctx, process.substance)
    s = substance.sid
    if parts[s].tissue != "full":
        raise ValueError(
            f"Transport '{process.sid}' needs the interstitial and intracellular "
            f"species of '{s}' in organ '{ctx.organ.value}', the parts are "
            f"'{parts[s].tissue}'."
        )
    cell = ids.species(Part.INTRACELLULAR, s, zone)
    if process.membrane is Membrane.BASOLATERAL:
        other = ids.species(Part.INTERSTITIAL, s, zone)
        outside = unbound(Part.INTERSTITIAL, substance, ctx.organ, zone)
        where = "interstitium"
    elif apical is not None:
        other = outside = apical.species(s)
        where = apical.name
    else:
        sink = apical_sink(ctx.organ, s)
        if process.direction is Direction.INFLUX and ctx.organ is Organ.KIDNEY:
            raise ValueError(
                f"Transport '{process.sid}': apical influx from the urine is not "
                "part of the standard kidney (the urine is cumulative); "
                "reabsorption is `Excretion.fraction_reabsorbed`, a saturable "
                "`Excretion.reabsorption` or the nephron variant."
            )
        other = outside = sink.species
        where = {
            Organ.LIVER: "bile",
            Organ.KIDNEY: "urine",
            Organ.SMALL_INTESTINE: "lumen",
        }[ctx.organ]
    reversible = isinstance(process.kinetics, ReversibleMM)
    if reversible and process.membrane is Membrane.APICAL and apical is None:
        raise ValueError(
            f"Transport '{process.sid}': a reversible carrier (ReversibleMM) of "
            f"the apical membrane of organ '{ctx.organ.value}' has no compartment "
            f"to return from, the {where} is a cumulative sink: the basolateral "
            "membrane, the nephron kidney and the intestine have both sides."
        )
    inside = unbound(Part.INTRACELLULAR, substance, ctx.organ, zone)
    arrow = "<->" if reversible else "->"
    if process.direction is Direction.INFLUX:
        equation, cu, product = f"{other} {arrow} {cell}", outside, inside
    else:
        equation, cu, product = f"{cell} {arrow} {other}", inside, outside
    inhibitors = _inhibitors(process, ctx, parts, zone, apical)
    rate, pars = rate_law(
        process, ctx, cu, capacity, inhibitors, product if reversible else None
    )
    modifiers = inhibitors.modifiers
    regulation = ""
    if process.regulation is not None:
        factor, read = _regulation(process, ctx, parts, zone)
        rate = f"({factor}) * {rate}"
        modifiers = (*modifiers, *(m for m in read if m not in modifiers))
        regulation = (
            f" The regulation `{factor}` multiplies the rate, a factor of the "
            "capacity which follows the state of the organ."
        )
    sides = f"`{cu}` and `{product}`" if reversible else f"`{cu}`"
    reaction = Reaction(
        sid=ids.segment_process(process.sid, zone),
        name=in_zone(
            ("carrier" if reversible else process.direction.value)
            + f" {s} {process.membrane.value}"
            + (f" ({process.protein})" if process.protein else ""),
            zone,
        ),
        equation=with_modifiers(equation, modifiers),
        formula=(rate, U.mmole_per_min),
        pars=pars,
        compartment=membrane_compartment(ctx.organ, process.membrane)
        or ids.compartment(Part.INTRACELLULAR, zone),
        sboTerm=SBO.TRANSPORT_REACTION,
        notes=in_zone(
            (
                f"{process.membrane.value.capitalize()} reversible carrier "
                f"(positive as {process.direction.value})"
                if reversible
                else f"{process.membrane.value.capitalize()} {process.direction.value}"
            )
            + f" between the cell and the {where}",
            zone,
        )
        + f" on the unbound concentration{'s' if reversible else ''} {sides}."
        + regulation,
    )
    return annotate(
        reaction,
        process_kind(process, ctx.organ),
        organ=ctx.organ,
        protein=process.protein,
    )


def custom_species(ctx: OrganContext) -> list[str]:
    """Get the ids of the species which the custom reactions of the organ bring."""
    return [
        str(sp.sid)
        for p in ctx.chemistry
        if isinstance(p, CustomReaction) and p.organ is ctx.organ
        for sp in p.species
    ]


def _regulation(
    process: Transport,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    zone: str | None,
) -> tuple[str, tuple[str, ...]]:
    """The regulation of a transport (of a zone) and the species it reads.

    In a zone the formula reads the ids of the zone (`zone_ids`, with the
    species of the custom reactions of the organ, which every zone has).
    The species of the organ which it reads, of the substances in their parts
    and of the custom reactions, are the modifiers of the reaction.
    """
    assert process.regulation is not None
    custom = custom_species(ctx)
    mapping = {} if zone is None else zone_ids(ctx, parts, zone, custom)
    formula = _in_zone(process.regulation, mapping)
    species = {mapping.get(sid, sid) for sid in custom} | {
        ids.species(part, s.sid, zone)
        for s in ctx.substances
        if s.sid in parts
        for part in built_parts(parts[s.sid])
    }
    return formula, tuple(sorted(formula_ids(formula) & species))


def zone_ids(
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    zone: str,
    extra: Iterable[str] = (),
) -> dict[str, str]:
    """Get the ids of a zone of a zonated organ by the id of the organ without zone.

    The compartments of the parts which are built, the species and the
    unbound concentrations of every part of every substance, the
    plasma-equivalent capacity of erythrocytes in equilibrium and the species
    a custom reaction brings itself (`extra`), each mapped onto the id of the
    zone: what a process placed in a zone reads instead of the ids of the
    whole organ (`place(..., zone=...)`).

    Args:
        ctx: the context of the organ.
        parts: the parts of the substances in the organ by substance id.
        zone: the zone.
        extra: further ids which get the zone appended (`<id>_<zone>`).

    Returns:
        The id of the zone by the id without zone.
    """
    mapping: dict[str, str] = {}
    for part in _built(parts.values()):
        mapping[ids.compartment(part)] = ids.compartment(part, zone)
    for s in ctx.substances:
        p = parts.get(s.sid)
        if p is None:
            continue
        for part in built_parts(p):
            mapping[ids.species(part, s.sid)] = ids.species(part, s.sid, zone)
            mapping[ids.unbound(part, s.sid)] = ids.unbound(part, s.sid, zone)
        if p.flow_carrier == "blood_bp" and p.tissue != "organ":
            mapping[ids.plasma_capacity(s.sid)] = ids.plasma_capacity(s.sid, zone)
    if ctx.subcellular:
        for organelle in (
            Organelle.CYTOSOL,
            *(Organelle(sub.organelle) for sub in ctx.subcellular),
        ):
            mapping[ids.organelle_volume(organelle)] = ids.organelle_volume(
                organelle, zone
            )
        cells = Part.INTRACELLULAR
        mapping[ids.compartment(cells)] = ids.compartment(cells, zone)
    for sid in extra:
        mapping[sid] = ids.segment_process(sid, zone)
    return mapping


def reads_zone(expression: str, mapping: Mapping[str, str]) -> bool:
    """Whether an expression reads an id which belongs to a zone (`zone_ids`).

    An id of the zone is an id the mapping renames, so an expression which
    the renaming leaves unchanged reads none of them: it is stated for the
    whole organ. Every id of `zone_ids` gets the zone appended, so no key is
    its own image and the comparison is exact.

    Args:
        expression: the equation or the rate law.
        mapping: the ids of the zone by the id without zone (`zone_ids`).

    Returns:
        Whether the expression reads one of them.
    """
    return _in_zone(expression, mapping) != expression


def _in_zone(expression: str, mapping: Mapping[str, str]) -> str:
    """An equation or a rate law with the ids of a zone (`zone_ids`).

    Only whole ids are replaced: `Cti_<s>` in `Cti_<s>_m` is no id of its own
    (`_` is a word character, so the boundaries do not match inside an id).
    """
    if not mapping:
        return expression
    pattern = re.compile(r"\b(" + "|".join(map(re.escape, mapping)) + r")\b")
    return pattern.sub(lambda m: mapping[m.group(0)], expression)


def _custom_compartment(process: CustomReaction, zone: str | None) -> str:
    """The compartment of a custom reaction (in a zone).

    The membrane of the hepatocytes or the organelle of the cells which the
    reaction names (it names at most one of them), else its part.
    """
    if process.membrane is not None:
        return MEMBRANE_COMPARTMENTS[process.membrane]
    if process.organelle is not None:
        return ids.organelle_volume(process.organelle, zone)
    return ids.compartment(process.part, zone)


def _custom(
    process: CustomReaction,
    ctx: OrganContext,
    parts: Mapping[str, Parts],
    zone: str | None = None,
) -> Reaction:
    """The reaction of a custom process in the part it names (of a zone).

    In a zone the equation and the rate law read the ids of the zone
    (`zone_ids`), the reaction is `<sid>_<zone>` and its species are those of
    the zone, the species of every custom reaction of the organ included (a
    reaction reads the pool which another one fills). A parameter id which custom reactions of another organ use as
    well gets the metaid of its flat id (`_custom_parameter`). A reaction
    with a protein runs with the factors of its activity (`_activity`),
    which multiply the rate law it states. A reaction with a membrane
    (`CustomReaction.membrane`) is located in that membrane of the
    hepatocytes instead of the compartment of its part.
    """
    shared = {
        str(q.sid)
        for c in ctx.chemistry
        if isinstance(c, CustomReaction) and c.organ is not process.organ
        for q in c.parameters
    }
    # the cells of an organ with organelles are built without a substance
    cells = {Part.INTRACELLULAR} if ctx.subcellular else set()
    if process.part not in _built(parts.values()) | cells:
        raise ValueError(
            f"Custom reaction '{process.sid}' acts in part '{process.part.value}' "
            f"of organ '{process.organ.value}', which no substance has there."
        )
    if process.membrane is not None and (
        membrane_compartment(process.organ, process.membrane) is None
        or Part.INTRACELLULAR not in _built(parts.values())
    ):
        raise ValueError(
            f"Custom reaction '{process.sid}' is located in the "
            f"{process.membrane.value} membrane of organ '{process.organ.value}': "
            "only the liver has its membranes as compartments, and only with "
            "cells (the intracellular species of a substance, "
            "`Mode.PERMEABILITY`)."
        )
    mapping = {} if zone is None else zone_ids(ctx, parts, zone, custom_species(ctx))
    if zone is not None and not reads_zone(process.formula, mapping):
        raise ValueError(
            f"Custom reaction '{process.sid}' cannot be placed in zone "
            f"'{zone}' of organ '{process.organ.value}': its rate law "
            f"'{process.formula}' reads no species, compartment or observer "
            "of the zone, so the rate is stated for the whole organ and "
            "every zone would run it in full, the organ at the zone count "
            "times its rate. Either write the rate over the ids of the zone, which the "
            "placement substitutes (the species `Cti_<zone>_<s>` and the "
            "volume `Vti_<zone>` of the zone, so the zones sum to the rate "
            "of the organ, or a constant rate scaled by `Vti_<zone>/Vli`), "
            "or build the organ as the standard variant, where the rate of "
            "the whole organ is what a custom reaction states."
        )
    return annotate(
        Reaction(
            sid=ids.segment_process(process.sid, zone),
            name=None if process.name is None else in_zone(process.name, zone),
            equation=_in_zone(process.equation, mapping),
            formula=(
                _activity(process.protein, ctx) + _in_zone(process.formula, mapping),
                U.mmole_per_min,
            ),
            pars=[
                annotate(
                    _custom_parameter(par, process.organ, str(par.sid) in shared),
                    "custom_parameter",
                    organ=process.organ,
                )
                for par in process.parameters
            ],
            compartment=_custom_compartment(process, zone),
            notes=in_zone(
                f"Custom reaction in the {_PART_NAMES[process.part]} part"
                if process.organelle is None
                else f"Custom reaction of the {ORGANELLES[process.organelle][0]} "
                "of the cells",
                zone,
            )
            + (
                "."
                if process.membrane is None
                else f", located in the {process.membrane.value} membrane of "
                "the hepatocytes."
            ),
        ),
        "custom_reaction",
        organ=process.organ,
    )


def _custom_parameter(
    par: ModelParameter | Parameter, organ: Organ, shared: bool
) -> Parameter:
    """The parameter of a custom reaction in its organ.

    A `ModelParameter` is a constant with its provenance and the uncertainty
    of a fitted value and its domain (a `Formula` a `FormulaParameter`, whose
    initial assignment the organ adds with inputs of the ids it reads), with
    the metaid of its flat id (`meta_MU__<id>`), unique in the document when two
    organs have a constant of the id. A sbmlutils `Parameter` is copied as
    it is; when another organ uses its id (`shared`) and it has no metaid,
    it gets the metaid of its flat id as well (the default metaid of its id
    would be given twice, an invalid document).
    """
    if isinstance(par, ModelParameter):
        p = with_domain(
            value_parameter(
                par.sid,
                par.value,
                par.unit,
                par.name or par.sid,
                SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                par.notes or "",
            ),
            par.domain,
        )
        p.metaId = f"meta_{ids.flat(organ, par.sid)}"
        return p
    p = copy.copy(par)
    if shared and p.metaId is None:
        p.metaId = f"meta_{ids.flat(organ, str(p.sid))}"
    return p


def _built(parts: Iterable[Parts]) -> set[Part]:
    """The parts which hold a species of any substance."""
    return {part for p in parts for part in built_parts(p)}
