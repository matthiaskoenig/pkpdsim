"""The elements of an organ component: the base of the standard organ and its variants.

An organ component builds a comp model definition whose elements of the body
(volumes, flows, hematocrit, fractions, substance parameters, pool and sink
species) are inputs with a port, which the body replaces
(`replacements`), and whose outputs replace parameters of the top model
(`outputs`). `OrganBuilder` collects the elements of one organ by id and
creates each element once: the inputs, the compartments and species of the
organ, the rules (for what reads a species), the initial assignments (for
what depends on parameters only), the constants with their provenance, the
reactions and the activity of the proteins of its processes. The standard
organ and the variants derive from it and add their kinetics.

A protein of a process of the organ has the base activity `f_<protein>`, a
constant of the organ (1, set by genotype and the experiments); in the liver
the impairment multiplies it by the input `fimp_<protein>`
(`pkpdsim.pbpk.impairment`).
When a substance of the definition inactivates it (mechanism-based),
induces it or stabilises it, the organ has the turnover state `E_<protein>`,
the amount of the protein relative to its baseline (initially 1),

```
dE/dt = kdeg*(1 + sum Emax*I/(EC50 + I)) - kdeg*E/(1 + sum I/Kstab)
        - sum kinact*I/(KI + I)*E
```

(Mayhew 2000, Almond 2009, Fahmi 2008; the stabilisation of Roberts 1995
slows the degradation, so the amount approaches
`(1 + sum Emax*I/(EC50 + I))*(1 + sum I/Kstab)` without an inactivation),
with the unbound concentration `I` of the inhibitor, inducer or stabiliser
in the cell (intracellular, else the equivalent tissue part, else plasma)
and the degradation rate `kdeg_<protein>`, that of the protein in the
definition (`PBPKDefinition.turnover`) or else of the organ; without a
stabilisation the degradation is `kdeg*E`. The rates of the protein are
multiplied by `E_<protein>`. The constants of the interactions (`Ki`,
`Kiu`, `kinact`, `Emax`, `EC50`, `Kstab`) are parameters of the body, read
through a port.
"""

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, NamedTuple

from sbmlutils.factory import (
    AssignmentRule,
    Compartment,
    InitialAssignment,
    ModelDefinition,
    Parameter,
    Port,
    PortType,
    RateRule,
    Reaction,
    Species,
    UnitDefinition,
    Units,
    UnitType,
)
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.annotation import annotate
from pkpdsim.pbpk.chemistry import (
    CustomReaction,
    Membrane,
    Metabolism,
    Saturable,
    Transport,
)
from pkpdsim.pbpk.data import cite
from pkpdsim.pbpk.impairment import organ_activity
from pkpdsim.pbpk.organs import Organ, Part, Pool
from pkpdsim.pbpk.parts import Parts
from pkpdsim.pbpk.placement import (
    MEMBRANE_COMPARTMENTS,
    ONE,
    Apical,
    OrganFormulaParameter,
    formula_ids,
    formula_problems,
    has_turnover,
    in_zone,
    inhibition_parameters,
    inhibitor_unbound,
    kp_id,
    place,
    species_compartment,
    species_start,
    start_formula,
)
from pkpdsim.pbpk.proteins import turnover
from pkpdsim.pbpk.substance import Substance
from pkpdsim.sbml.annotation import initial_assignment
from pkpdsim.sbml.parameters import (
    FormulaParameter,
    formula_assignment,
    value_parameter,
)
from pkpdsim.sbml.units import MODEL_UNITS, U
from pkpdsim.sbml.values import Q

if TYPE_CHECKING:
    from pkpdsim.pbpk.organ import OrganContext

__all__ = [
    "CAPACITY",
    "COMPARTMENT_KINDS",
    "ONE",
    "OrganBuilder",
    "Start",
    "label",
    "stationary_ids",
]

CAPACITY = (
    "Not a physical volume: the plasma-equivalent capacity of the blood of a "
    "substance with erythrocytes in equilibrium, the vascular volume times the "
    "blood to plasma ratio, so that the plasma concentration in it gives the "
    "amount in the blood."
)
"""The notes of a capacity of the blood."""

_INPUT = (
    "Input of the organ, replaced by the element of the body; the value is a "
    "placeholder."
)
"""The notes of an element of the body in the organ."""

_MEMBRANE_SIDES = {Membrane.BASOLATERAL: "sinusoidal", Membrane.APICAL: "canalicular"}
"""The sides of the hepatocyte the membranes face, in the notes."""

_POOL_PART = {Part.PLASMA: "plasma", Part.BLOOD_CELLS: "blood cells"}

_SPECIES_KINDS = {
    Part.PLASMA: "concentration_plasma",
    Part.BLOOD_CELLS: "concentration",
    Part.INTERSTITIAL: "concentration_tissue",
    Part.INTRACELLULAR: "concentration_tissue",
    Part.TISSUE: "concentration_tissue",
    Part.ORGAN: "concentration_tissue",
}
"""The kind (`pkpdsim.pbpk.annotation`) of the species of a part of an organ."""

COMPARTMENT_KINDS = {
    Part.PLASMA: "plasma",
    Part.BLOOD_CELLS: "blood_cells",
    Part.INTERSTITIAL: "interstitial",
    Part.INTRACELLULAR: "intracellular",
    Part.TISSUE: "tissue",
    Part.ORGAN: "organ",
}
"""The kind (`pkpdsim.pbpk.annotation`) of the compartment of a part of an organ."""


def stationary_ids(p: CustomReaction) -> set[str]:
    """Get the ids which the declared steady state of a custom reaction reads.

    A `Formula` of the rate, the formulas of a `Saturable`; `"linear"` reads
    the rate law, none for none.
    """
    s = p.stationary
    if isinstance(s, Saturable):
        return formula_ids(s.vmax) | formula_ids(s.km)
    expression = getattr(s, "expression", None)
    return set() if expression is None else formula_ids(expression)


class Start(NamedTuple):
    """The start of a species of an endogenous substance, built with the model definition.

    Attributes:
        sid: the id of the species.
        substance: the substance.
        part: the part of the species, whose coefficient the start at the
            equilibrium with the baseline reads, `None` for `coefficient`.
        coefficient: the coefficient of a species of no part (the mucosa, a
            slow pool) at the equilibrium with the baseline.
        zone: the zone of the species, `None` for an organ without zones.
        steady: the start of a substance with a generated steady state
            (`pkpdsim.pbpk.stationary`) which the organ knows when it
            records it, `None` for the start of its part
            (`OrganBuilder._steady_start`).
    """

    sid: str
    substance: Substance
    part: Part | None
    coefficient: str | None
    zone: str | None
    steady: str | None


def label(organ: Organ) -> str:
    """Get the organ in a name, `small intestine`."""
    return organ.name.lower().replace("_", " ")


class OrganBuilder:
    """The SBML elements of one organ, collected by id, and its boundary.

    Attributes:
        ctx: the context of the organ.
        organ: the organ.
        name: the name of the component, the prefix of the id of the model
            definition (`standard_li`).
        replacements: the elements of the body which replace an input, local
            id -> id in the body.
        outputs: the outputs of the organ, local id -> id in the body.
    """

    def __init__(self, ctx: OrganContext, name: str) -> None:
        """Start the collection of the elements of an organ.

        Args:
            ctx: the context of the organ.
            name: the name of the component.
        """
        self.ctx = ctx
        self.organ = ctx.organ
        self.name = name
        self.compartments: dict[str, Compartment] = {}
        self.species: dict[str, Species] = {}
        self.parameters: dict[str, Parameter] = {}
        self.rules: list[AssignmentRule] = []
        self.assignments: list[InitialAssignment] = []
        self.rate_rules: list[RateRule] = []
        self.reactions: list[Reaction] = []
        self.replacements: dict[str, str] = {}
        self.outputs: dict[str, str] = {}
        self.starts: list[Start] = []

    def _annotate[E: (Compartment, Parameter, Reaction, Species)](
        self,
        element: E,
        kind: str,
        pool: Pool | None = None,
        segment: str | None = None,
        protein: str | None = None,
        substance: Substance | None = None,
    ) -> E:
        """Annotate an element of the organ as `kind` (`pkpdsim.pbpk.annotation`).

        An input of the organ is annotated when the organ is composed, with
        the annotation of the element of the body which replaces it.
        """
        return annotate(
            element,
            kind,
            organ=self.organ,
            pool=pool,
            segment=segment,
            protein=protein,
            substance=substance,
        )

    def _input(self, pid: str, unit: UnitType, name: str, text: str = "") -> str:
        """A parameter of the body in the organ, with an input port."""
        if pid not in self.parameters:
            self.parameters[pid] = Parameter(
                pid,
                1.0,
                unit,
                constant=True,
                name=name,
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                notes=f"{text}\n\n{_INPUT}" if text else _INPUT,
                port=Port(f"{pid}_port", portType=PortType.INPUT_PORT),
            )
            self.replacements[pid] = pid
        return pid

    def _input_compartment(
        self, cid: str, name: str, text: str = "", sbo: str = SBO.PHYSICAL_COMPARTMENT
    ) -> str:
        """A compartment of the body in the organ, with an input port."""
        if cid not in self.compartments:
            self.compartments[cid] = Compartment(
                cid,
                1.0,
                U.litre,
                constant=True,
                name=name,
                sboTerm=sbo,
                notes=f"{text}\n\n{_INPUT}" if text else _INPUT,
                port=Port(f"{cid}_port", portType=PortType.INPUT_PORT),
            )
            self.replacements[cid] = cid
        return cid

    def _input_species(
        self, sid: str, compartment: str, name: str, amount: bool = False
    ) -> str:
        """A species of the body (pool or sink) which the organ reads and writes."""
        if sid not in self.species:
            self.species[sid] = Species(
                sid,
                compartment,
                initialAmount=0.0 if amount else None,
                initialConcentration=None if amount else 0.0,
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=amount,
                name=name,
                sboTerm=SBO.SIMPLE_CHEMICAL,
                notes=_INPUT,
                port=True,
            )
            self.replacements[sid] = sid
        return sid

    def _rule(
        self,
        pid: str,
        formula: str,
        unit: UnitDefinition,
        name: str,
        text: str,
        port: bool | Port = False,
        *,
        kind: str,
        pool: Pool | None = None,
        segment: str | None = None,
    ) -> str:
        """A parameter of the organ with its assignment rule (it reads species)."""
        self.parameters[pid] = self._annotate(
            Parameter(
                pid,
                None,
                unit,
                constant=False,
                name=name,
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                notes=f"{text}\n\n`{pid} = {formula}`",
                port=port,
            ),
            kind,
            pool=pool,
            segment=segment,
        )
        self.rules.append(AssignmentRule(pid, formula, unit))
        return pid

    def _initial(
        self,
        pid: str,
        formula: str,
        unit: UnitDefinition,
        name: str,
        text: str,
        *,
        kind: str,
        pool: Pool | None = None,
        segment: str | None = None,
        protein: str | None = None,
    ) -> str:
        """A constant parameter of the organ with its initial assignment.

        For a quantity of the parameters of the body (volumes, fractions,
        substance parameters), which changes with them before a simulation.
        """
        self.parameters[pid] = self._annotate(
            Parameter(
                pid,
                None,
                unit,
                constant=True,
                name=name,
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                notes=f"{text}\n\n`{pid} = {formula}`",
            ),
            kind,
            pool=pool,
            segment=segment,
            protein=protein,
        )
        self.assignments.append(initial_assignment(pid, formula, unit, name))
        return pid

    def _constant(
        self,
        pid: str,
        q: Q,
        unit: UnitDefinition,
        name: str,
        text: str = "",
        *,
        kind: str,
        segment: str | None = None,
    ) -> str:
        """A constant parameter of the organ with its provenance."""
        if pid not in self.parameters:
            self.parameters[pid] = self._annotate(
                value_parameter(
                    pid,
                    q,
                    unit,
                    name,
                    SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                    text,
                ),
                kind,
                segment=segment,
            )
        return pid

    def _membrane(
        self, side: Membrane, zone: str | None = None, *, segment: str | None = None
    ) -> str:
        """Create the membrane once per site. Its reference area never scales a rate."""
        site = segment if segment is not None else zone
        cid = ids.membrane(side, site)
        if cid not in self.compartments:
            shared = self.organ is Organ.LIVER and site is None
            if shared:
                name = f"{side.value} membrane"
                notes = (
                    f"{side.value.capitalize()} ({_MEMBRANE_SIDES[side]}) membrane of the "
                    "hepatocytes, a reference area: the rates of the transport do "
                    "not scale with it."
                )
            else:
                name = f"{side.value} plasma membrane"
                notes = "Reference area for transporter location. The rate law uses the existing organ capacity."
            self.compartments[cid] = self._annotate(
                Compartment(
                    cid,
                    1.0,
                    U.m2,
                    constant=True,
                    spatialDimensions=2,
                    name=name,
                    notes=notes,
                    port=shared,
                ),
                f"{side.value}_membrane",
                segment=segment,
            )
        return cid

    def _place_process(
        self,
        process: Metabolism | Transport | CustomReaction,
        capacity: str | None,
        zone: str | None = None,
        *,
        apical: Apical | None = None,
    ) -> list[Reaction]:
        """Place an organ process and declare the local membrane for a transporter."""
        if isinstance(process, Transport):
            self._membrane(process.membrane, zone)
        return place(process, self.ctx, self.ctx.parts, capacity, zone, apical)

    def _compartment(
        self,
        cid: str,
        formula: str,
        name: str,
        text: str = "",
        zone: str | None = None,
        *,
        kind: str,
        segment: str | None = None,
    ) -> None:
        """A constant compartment of the organ (of a zone) with its volume as initial assignment.

        It is annotated as `kind` (`pkpdsim.pbpk.annotation`), which gives its
        SBO term.
        """
        if cid in self.compartments:
            return
        self.compartments[cid] = self._annotate(
            Compartment(
                cid,
                None,
                U.litre,
                constant=True,
                name=in_zone(f"{name} {label(self.organ)}", zone),
                notes=f"{text}\n\n`{cid} = {formula}`"
                if text
                else f"`{cid} = {formula}`",
                port=True,
            ),
            kind,
            segment=segment,
        )
        self.assignments.append(
            initial_assignment(
                cid, formula, U.litre, in_zone(f"{name} {label(self.organ)}", zone)
            )
        )

    def _membranes(self) -> None:
        """Expose the shared liver membranes for passive exchange and custom reactions.

        Active transport in a zone or lobe also creates its own local surface.
        """
        for side in MEMBRANE_COMPARTMENTS:
            self._membrane(side)

    def _species(
        self, part: Part, s: Substance, parts: Parts, zone: str | None = None
    ) -> None:
        """The species of a substance in a part of the organ (of a zone of it)."""
        sid = ids.species(part, s.sid, zone)
        self.species[sid] = self._annotate(
            Species(
                sid,
                species_compartment(part, s.sid, parts, zone),
                initialConcentration=0.0,
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=False,
                name=f"{s.name} ({part.name.lower().replace('_', ' ')}, "
                + in_zone(label(self.organ), zone)
                + ")",
                sboTerm=SBO.SIMPLE_CHEMICAL,
                port=True,
            ),
            _SPECIES_KINDS[part],
            substance=s,
        )
        self._defer_start(sid, s, part, zone=zone)

    def _defer_start(
        self,
        sid: str,
        s: Substance,
        part: Part | None = None,
        coefficient: str | None = None,
        *,
        zone: str | None = None,
        steady: str | None = None,
    ) -> None:
        """Record the start of a species of an endogenous substance, built at the end.

        The starts are built when the model definition is created
        (`model_definition`), after every exchange: the elements they add
        (the input `baseline_<s>`, a coefficient, the initial assignments)
        come after those of the organ, which keep their order, so the model
        of a substance without baseline is unchanged and that of one with a
        baseline only gains elements.

        Args:
            sid: the id of the species.
            s: the substance; nothing is recorded without baseline.
            part: the part of the species, whose coefficient the start reads
                (`_equilibrium`), `None` for `coefficient`.
            coefficient: the coefficient of a species of no part (the
                mucosa).
            zone: the zone of the species.
            steady: the start of a substance with a generated steady state,
                if the organ knows it here (`Start.steady`).
        """
        if s.baseline is not None:
            self.starts.append(Start(sid, s, part, coefficient, zone, steady))

    def _generated(self, s: Substance) -> bool:
        """Whether a substance has a generated steady state (`pkpdsim.pbpk.stationary`)."""
        steady = self.ctx.steady
        return steady is not None and s.sid in steady.substances

    def _steady_start(self, start: Start) -> str:
        """The start of a species of a substance with a generated steady state.

        The organ components with such substances implement it
        (`StandardBuilder`).

        Raises:
            NotImplementedError: for a component without a steady state.
        """
        raise NotImplementedError(
            f"{start.substance.sid}: the organ '{self.organ.value}' ({self.name}) "
            f"has no steady state of the species '{start.sid}'."
        )

    def _set_start(self, sid: str, formula: str) -> None:
        """Give a species of the organ its start, an initial assignment."""
        species = self.species[sid]
        species.initialConcentration = None
        self.assignments.append(species_start(sid, formula, str(species.name)))

    def _equilibrium(self, part: Part, s: Substance) -> str | None:
        """The coefficient of a part to plasma at the equilibrium of its exchange.

        `Kbc` of the kinetic blood cells (`kex_bc*Vbc*(Cpl - Cbc/Kbc)`), the
        Kp of the merged tissue (`PS*fu*(Cpl - Cti/Kp)`), `K_int_pls` of the
        interstitium (`PS_vas*fu*(Cpl - Cis/K_int_pls)`), `K_cell_pls` of the
        cells (`PS*(fu/K_int_pls*Cis - fu/K_cell_pls*Cic)`), `K_or` of the
        flow-limited organ (it releases `Cor/K_or`); `None` for plasma.
        """
        if part is Part.BLOOD_CELLS:
            return self._input(
                ids.kbc(s.sid),
                U.dimensionless,
                f"blood cell to plasma coefficient {s.sid}",
            )
        if part is Part.TISSUE:
            return self._kp(s)
        if part is Part.INTERSTITIAL:
            return ids.k_int_pls(s.sid)
        if part is Part.INTRACELLULAR:
            return ids.k_cell_pls(s.sid)
        if part is Part.ORGAN:
            return ids.k_organ(s.sid)
        return None

    def _start(self, sid: str, s: Substance, coefficient: str | None) -> None:
        """The start of a species of an endogenous substance at its equilibrium with plasma.

        The initial assignment `coefficient * baseline_<s>` (`baseline_<s>`
        for plasma), the baseline an input of the organ; nothing for a
        substance without baseline, whose species start at 0.
        """
        start = start_formula(s, coefficient)
        if start is None:
            return
        self._input(ids.baseline(s.sid), U.mM, f"baseline {s.sid} [mM]")
        species = self.species[sid]
        species.initialConcentration = None
        self.assignments.append(species_start(sid, start, str(species.name)))

    def _reaction(
        self,
        sid: str,
        equation: str,
        rate: str,
        name: str,
        *,
        kind: str,
        pool: Pool | None = None,
        segment: str | None = None,
        compartment: str | None = None,
        protein: str | None = None,
    ) -> None:
        """A transport of the organ, the rate in mmole/min, annotated as `kind`.

        `compartment` is the compartment the reaction is located in (a
        membrane, for example), none for a reaction without one.
        """
        self.reactions.append(
            self._annotate(
                Reaction(
                    sid=sid,
                    equation=equation,
                    formula=(rate, U.mmole_per_min),
                    name=name,
                    compartment=compartment,
                    sboTerm=SBO.TRANSPORT_REACTION,
                ),
                kind,
                pool=pool,
                segment=segment,
                protein=protein,
            )
        )

    @property
    def v(self) -> str:
        """The organ volume."""
        return self._input(
            ids.organ_volume(self.organ), U.litre, f"volume {label(self.organ)} [l]"
        )

    @property
    def hct(self) -> str:
        """The hematocrit."""
        return self._input(ids.HCT, U.dimensionless, "hematocrit")

    @property
    def f_vas(self) -> str:
        """The vascular fraction of the organ volume."""
        return self._input(
            ids.vascular_fraction(self.organ),
            U.dimensionless,
            f"vascular fraction {label(self.organ)}",
        )

    @property
    def f_int(self) -> str:
        """The interstitial fraction of the organ volume."""
        return self._input(
            ids.interstitial_fraction(self.organ),
            U.dimensionless,
            f"interstitial fraction {label(self.organ)}",
        )

    def _flow(self, fid: str) -> str:
        """A blood flow."""
        return self._input(fid, U.l_per_min, f"blood flow {fid} [l/min]")

    def _bp(self, s: Substance) -> str:
        """The blood to plasma ratio of a substance."""
        return self._input(
            ids.bp(s.sid), U.dimensionless, f"blood to plasma ratio {s.sid}"
        )

    def _kp(self, s: Substance) -> str | None:
        """The whole-tissue to plasma coefficient of a substance in the organ."""
        kp = kp_id(s, self.organ)
        if kp is None:
            return None
        return self._input(kp, U.dimensionless, f"tissue to plasma coefficient {s.sid}")

    def _pool_species(self, pool: Pool, part: Part, s: Substance, parts: Parts) -> str:
        """The species of a substance in a pool, an element of the body."""
        if part is Part.PLASMA and parts.flow_carrier == "blood_bp":
            compartment = ids.pool_capacity(pool, s.sid)
            self._input_compartment(
                compartment,
                f"plasma-equivalent capacity V*BP of {s.sid}, {pool.name.lower()} pool",
                CAPACITY,
                SBO.IMPLICIT_COMPARTMENT,
            )
        else:
            compartment = ids.pool_compartment(pool, part)
            self._input_compartment(
                compartment, f"{pool.name.lower()} {_POOL_PART[part]}"
            )
        return self._input_species(
            ids.pool_species(pool, s.sid, part),
            compartment,
            f"{s.name} ({pool.name.lower()} {_POOL_PART[part]})",
        )

    def _fu(self, s: Substance) -> str:
        """The fraction unbound in plasma of a substance."""
        return self._input(ids.fu(s.sid), U.dimensionless, f"fraction unbound {s.sid}")

    def _activity(self, protein: str) -> None:
        """The base activity `f_<protein>` of a protein in the organ and its interactions.

        The constants of the inhibitions, inductions and stabilisations of
        the protein are inputs of the organ; a protein which a substance
        inactivates, induces or stabilises has the turnover state
        `E_<protein>`.
        """
        pid = ids.activity(protein)
        if pid in self.parameters:
            return
        self.parameters[pid] = self._annotate(
            Parameter(
                pid,
                1.0,
                U.dimensionless,
                constant=True,
                name=f"activity {protein}",
                sboTerm=SBO.RELATIVE_ACTIVITY,
                notes=f"Base activity of {protein} in the organ relative to normal "
                "(1.0), set by genotype, impairment and the experiments; it "
                "multiplies the rates of its processes. Inhibition and induction "
                "act on top of it (the turnover state and the inhibitor terms of "
                "the rates).",
                port=True,
            ),
            "activity",
            protein=protein,
        )
        impaired = organ_activity(self.organ, protein)
        if impaired is not None:
            self._input(
                impaired,
                U.dimensionless,
                f"impairment of {protein}",
                f"The factor of the impaired organ function on the activity of "
                f"{protein} in the organ (`pkpdsim.pbpk.impairment`); the rates "
                f"run with `{pid}` times it.",
            )
            self.replacements[impaired] = ids.impairment_activity(protein, self.organ)
        for sid, inh in self.ctx.inhibitions:
            if inh.protein != protein:
                continue
            for par, field in inhibition_parameters(sid, inh):
                unit = U.per_min if field == "kinact" else U.mM
                self._input(par, unit, f"{field} {protein} {sid}")
        for sid, ind in self.ctx.inductions:
            if ind.protein == protein:
                self._input(
                    ids.emax(protein, sid), U.dimensionless, f"Emax {protein} {sid}"
                )
                self._input(ids.ec50(protein, sid), U.mM, f"EC50 {protein} {sid}")
        for sid, stab in self.ctx.stabilisations:
            if stab.protein == protein:
                self._input(ids.kstab(protein, sid), U.mM, f"Kstab {protein} {sid}")
        if has_turnover(protein, self.ctx):
            self._turnover(protein)

    def _turnover(self, protein: str) -> None:
        """The turnover state `E_<protein>` under mechanism-based inhibition, induction and stabilisation.

        `dE/dt = kdeg*(1 + sum Emax*I/(EC50 + I)) - kdeg*E/(1 + sum I/Kstab)
        - sum kinact*I/(KI + I)*E` with the degradation rate of the protein
        in the definition (`PBPKDefinition.turnover`), else of the organ; the
        degradation is `kdeg*E` without a stabilisation.
        """
        kdeg = ids.kdeg(protein)
        given = self.ctx.turnover.get(protein)
        text = (
            f"First order degradation of {protein} in the organ; the synthesis "
            "of the baseline amount balances it."
        )
        if given is not None:
            text += (
                f" The degradation rate of {protein} of the definition "
                "(`PBPKDefinition.turnover`), in every organ."
            )
        self.parameters[kdeg] = self._annotate(
            value_parameter(
                kdeg,
                turnover(self.organ, given),
                U.per_min,
                f"degradation rate {protein} [1/min]",
                SBO.DECAY_CONSTANT,
                text,
            ),
            "kdeg",
            protein=protein,
        )
        synthesis = [ONE]
        stabilisation: list[str] = []
        inactivation: list[str] = []
        for sid, ind in self.ctx.inductions:
            if ind.protein != protein:
                continue
            i = self._unbound_in_cell(sid, protein)
            synthesis.append(
                f"{ids.emax(protein, sid)} * ({i}) / ({ids.ec50(protein, sid)} + {i})"
            )
        for sid, stab in self.ctx.stabilisations:
            if stab.protein != protein:
                continue
            i = self._unbound_in_cell(sid, protein)
            stabilisation.append(f"({i}) / {ids.kstab(protein, sid)}")
        for sid, inh in self.ctx.inhibitions:
            if inh.protein != protein or inh.kind != "mechanism":
                continue
            i = self._unbound_in_cell(sid, protein)
            inactivation.append(
                f"{ids.kinact(protein, sid)} * ({i}) / ({ids.ki(protein, sid)} + {i})"
            )
        e = ids.enzyme(protein)
        formula = f"{kdeg} * ({' + '.join(synthesis)}) - {kdeg} * {e}"
        degradation = "degradation `kdeg*E`"
        sources = ["Mayhew2000", "Almond2009", "Fahmi2008"]
        if stabilisation:
            formula += f" / ({' + '.join([ONE, *stabilisation])})"
            degradation = (
                "degradation `kdeg*E/(1 + sum I/Kstab)` slowed by the "
                "stabilisation of Roberts 1995"
            )
            sources.append("Roberts1995")
        if inactivation:
            formula += f" - ({' + '.join(inactivation)}) * {e}"
        cited = "\n".join(f"- {cite(key)}" for key in sources)
        self.parameters[e] = self._annotate(
            Parameter(
                e,
                1.0,
                U.dimensionless,
                constant=False,
                name=f"amount {protein} relative to baseline",
                sboTerm=SBO.RELATIVE_ACTIVITY,
                notes=f"Turnover of {protein} in the organ (initially 1): synthesis "
                "`kdeg*(1 + sum Emax*I/(EC50 + I))` with the induction of Almond "
                f"2009, {degradation} and the mechanism-based inactivation "
                "`kinact*I/(KI + I)*E` of Mayhew 2000, combined as in Fahmi 2008; "
                "`I` is the unbound concentration in the cell. It multiplies the "
                f"rates of {protein}.\n\n`d{e}/dt = {formula}`\n\nSources:\n\n"
                f"{cited}",
            ),
            "enzyme_amount",
            protein=protein,
        )
        self.rate_rules.append(
            RateRule(e, formula, U.per_min, name=f"turnover of {protein}")
        )

    def _unbound_in_cell(self, sid: str, protein: str) -> str:
        """The unbound concentration of a substance in the cell of the organ.

        Intracellular, else the equivalent tissue part (merged tissue, whole
        organ), else plasma; the same for every protein (a variant with
        several cells weights them by the protein).
        """
        del protein
        s = next(s for s in self.ctx.substances if s.sid == sid)
        return inhibitor_unbound(Part.INTRACELLULAR, s, self.organ, self.ctx.parts)

    def _local_constants(self) -> set[str]:
        """The constants of the organ: its constant parameters (those of the reactions) and compartments.

        The inputs are among them under the ids of the top model.
        """
        parameters = [
            *self.parameters.values(),
            *(p for r in self.reactions for p in (r.pars or [])),
        ]
        return {str(p.sid) for p in parameters if p.constant is not False} | {
            str(c.sid) for c in self.compartments.values() if c.constant is not False
        }

    def _custom_parameter_ids(self) -> set[str]:
        """The ids of the parameters of the custom reactions of the organ."""
        return {
            str(par.sid)
            for c in self.ctx.chemistry
            if isinstance(c, CustomReaction) and c.organ == self.organ
            for par in c.parameters
        }

    def _local_reads(
        self, formulas: Sequence[FormulaParameter], custom: set[str]
    ) -> dict[str, set[str]]:
        """The local constants which the formula of each custom parameter reads.

        A formula of a parameter of a custom reaction (`ModelParameter` with a
        `Formula`) may read the constants of its organ which are no ids of the
        top model (another parameter of a custom reaction of the organ,
        `Vti`), next to the constants of the top model.

        Raises:
            ValueError: for formulas which read each other in a cycle.
        """
        local = self._local_constants() - set(self.ctx.top)
        reads = {
            str(p.sid): formula_ids(p.formula.expression) & local
            for p in formulas
            if str(p.sid) in custom
        }
        cycle = _cycle(reads)
        if cycle:
            raise ValueError(
                f"The formulas of the parameters of organ '{self.organ.value}' read "
                f"each other in a cycle: {' -> '.join(cycle)}."
            )
        return reads

    def _formula(self, p: FormulaParameter, local: set[str] | None = None) -> None:
        """The initial assignment of a `Formula` of the organ and its inputs.

        Every id of the formula is a constant parameter or compartment of the
        top model (`OrganContext.top`), read through an input port of the
        organ whose local id is the id of the top model: an input the organ
        already has under that id is used, else the input is added; in the
        flat model the formula reads the elements of the top model. An input
        whose local id differs from the id of the top model (the liver reads
        `fimp_li_cyp3a4` as `fimp_cyp3a4`) is no id of a formula, and a
        local element of the organ under the id of the top model is refused.
        The formula of a parameter of a custom reaction reads the constants
        of the organ as well (`local`, see `_local_reads`).
        """
        pid = str(p.sid)
        where = (
            f"The formula of '{pid}' in organ '{self.organ.value}' "
            f"(`{p.formula.expression}`)"
        )
        problems: list[str] = []
        top: Mapping[str, tuple[str, object]] = self.ctx.top
        if local is not None:
            symbols = formula_ids(p.formula.expression)
            unknown = sorted(s for s in symbols - local if s not in top)
            if unknown:
                problems.append(
                    f"{where} reads ids which are neither constants of the organ "
                    f"nor ids of the top model: {unknown}"
                )
            top = {**top, **{s: ("parameter", None) for s in symbols if s not in top}}
        problems += formula_problems(where, p.formula.expression, top)
        clash: list[str] = []
        # the parameters of the reactions (of a custom reaction) are elements
        # of the organ as well: an input of their id would be a second element
        pars = {str(q.sid) for r in self.reactions for q in (r.pars or [])}
        for symbol in sorted(formula_ids(p.formula.expression)):
            kind = self.ctx.top.get(symbol, ("", None))[0]
            if kind not in ("parameter", "compartment"):
                continue
            if symbol in pars:
                clash.append(symbol)
                continue
            if self.replacements.get(symbol) == symbol:
                continue
            if (
                symbol in self.parameters
                or symbol in self.compartments
                or symbol in self.species
            ):
                clash.append(symbol)
            elif kind == "compartment":
                self._input_compartment(symbol, f"{symbol} (formula of {pid})")
            else:
                self._input(
                    symbol, self.ctx.top[symbol][1], f"{symbol} (formula of {pid})"
                )
        if clash:
            problems.append(
                f"{where} reads ids of the top model which are local elements of "
                f"the organ: {clash}"
            )
        if problems:
            raise ValueError("; ".join(problems) + ".")
        self.assignments.append(formula_assignment(p))

    def _organ_formula(
        self, p: OrganFormulaParameter, parameters: list[Parameter]
    ) -> None:
        """The initial assignment of a formula over constants of the organ.

        Raises:
            ValueError: if an id of the formula is no constant of the organ,
                e.g. the capacity of a process which `RateOf` names and the
                organ does not place.
        """
        constants = {str(q.sid) for q in parameters if q.constant}
        missing = sorted(set(p.reads) - constants)
        if missing:
            raise ValueError(
                f"The constant '{p.sid}' of organ '{self.organ.value}' "
                f"(`{p.sid} = {p.expression}`) reads {missing}, which are no "
                "constants of the organ: the process it names is not placed in "
                "the organ."
            )
        self.assignments.append(
            initial_assignment(str(p.sid), p.expression, p.unit, str(p.name))
        )

    def _custom_placed(
        self, p: CustomReaction, placed: set[str]
    ) -> frozenset[str] | None:
        """The ids of the reactions the organ placed for a custom process.

        The standard organ places one reaction under the id of the process;
        a variant which places it several times overrides this (the zonated
        liver, one reaction per zone).

        Args:
            p: the custom reaction of the definition.
            placed: the ids of the reactions of the organ.

        Returns:
            The ids of its reactions, `None` if the organ did not place it.
        """
        return frozenset({p.sid}) if p.sid in placed else None

    def _custom_read(self, p: CustomReaction) -> set[str]:
        """The ids which the placed reactions of a custom process read.

        The ids of its rate law and of its declared steady state; a variant
        which rewrites the rate law overrides this (the zonated liver, the
        ids of every zone).
        """
        return formula_ids(p.formula) | stationary_ids(p)

    def _regulated_placed(self, p: Transport, placed: set[str]) -> bool:
        """Whether the organ placed a transport with a regulation.

        The standard organ places one reaction under the id of the process;
        a variant which places it several times overrides this, as
        `_custom_placed`.
        """
        return p.organ is self.organ and p.sid in placed

    def _regulation_read(self, p: Transport) -> set[str]:
        """The ids which the regulation of a placed transport reads.

        A variant which rewrites the formula overrides this (the zonated
        liver, the ids of every zone), as `_custom_read`.
        """
        return formula_ids(p.regulation or "")

    def _custom_clashes(self, placed: set[str]) -> None:
        """Refuse a parameter of a custom reaction under the id of another element of the organ.

        A parameter of a custom reaction is a local id of the organ: an id of
        a compartment, species, parameter or reaction of the organ (`Vti`,
        `Kp_<s>`, `<p>_Vmax`) or of a parameter of another process would be
        defined twice.

        Raises:
            ValueError: naming the reaction, the ids and the organ.
        """
        custom = {
            rid
            for p in self.ctx.chemistry
            if isinstance(p, CustomReaction)
            for rid in self._custom_placed(p, placed) or ()
        }
        for r in self.reactions:
            if str(r.sid) not in custom:
                continue
            others = {
                *self.parameters,
                *self.compartments,
                *self.species,
                *placed,
                *(
                    str(q.sid)
                    for o in self.reactions
                    if o is not r
                    for q in o.pars or []
                ),
            }
            clash = sorted(str(q.sid) for q in r.pars or [] if str(q.sid) in others)
            if clash:
                raise ValueError(
                    f"Custom reaction '{r.sid}' of organ '{self.organ.value}' has "
                    f"the parameters {clash}, which are ids of other elements of "
                    "the organ (a compartment, a species, a parameter of the organ "
                    "or of another process); give them other ids."
                )

    def _custom_inputs(self) -> None:
        """The inputs of the ids of the top model which the custom reactions read.

        An id of the formula of a custom reaction, of its declared steady
        state (`CustomReaction.stationary`) or of the regulation of a
        transport (`Transport.regulation`) is an element of the organ
        (its species, compartments, parameters, the parameters of the
        reaction), `time`, or a constant parameter or compartment of the top
        model (`OrganContext.top`, a parameter of the definition, a
        covariate), which the organ reads through an input port under the
        same id, as for the ids of a `Formula`.

        Raises:
            ValueError: if an id is neither, naming the reaction and the ids,
                or a regulation reads a species of the body.
        """
        placed = {str(r.sid) for r in self.reactions}
        self._custom_clashes(placed)
        local = {
            *self.parameters,
            *self.compartments,
            *self.species,
            *placed,
            *(str(p.sid) for r in self.reactions for p in r.pars or []),
            "time",
        }
        for p in self.ctx.chemistry:
            if isinstance(p, CustomReaction):
                if self._custom_placed(p, placed) is None:
                    continue
                read, what = self._custom_read(p), f"Custom reaction '{p.sid}'"
            elif (
                isinstance(p, Transport)
                and p.regulation is not None
                and self._regulated_placed(p, placed)
            ):
                read = self._regulation_read(p)
                what = f"The regulation of transport '{p.sid}'"
                body = sorted(read & set(self.species) & set(self.replacements))
                if body:
                    raise ValueError(
                        f"{what} of organ '{self.organ.value}' reads {body}, "
                        "species of the body (a blood pool or a sink) and no "
                        "state of the organ: a regulation reads the species of "
                        "the parts of the organ (`Cpl_<s>`, the plasma of the "
                        "organ) and of its custom reactions"
                    )
            else:
                continue
            refused: list[str] = []
            for symbol in sorted(read - local):
                kind, unit = self.ctx.top.get(symbol, ("", None))
                if kind == "compartment":
                    self._input_compartment(symbol, f"{symbol} (read by {p.sid})")
                elif kind == "parameter":
                    self._input(symbol, unit, f"{symbol} (read by {p.sid})")
                else:
                    refused.append(symbol)
            if refused:
                raise ValueError(
                    f"{what} of organ '{self.organ.value}' reads "
                    f"{refused}, which are no elements of the organ nor constant "
                    "parameters or compartments of the top model (a parameter of "
                    "the definition, a covariate); a species or an observer of the "
                    "top model is not read by an organ"
                )
            local |= read

    def _units(self) -> type[Units]:
        """The unit definitions of the model of the organ.

        The units of the library (`pkpdsim.pbpk.units.U`); a variant which
        needs a unit outside them returns a subclass with it (the sinusoid of
        the zonated liver, the units of its geometry).
        """
        return U

    def model_definition(self, notes: str) -> ModelDefinition:
        """Get the model definition of the collected elements.

        Args:
            notes: the notes of the model definition.

        Returns:
            The model definition `<name>_<organ>`.

        Raises:
            ValueError: if a `Formula` of the organ reads an id which is no
                parameter or compartment of the top model, or an element of
                the organ which is no input, a custom reaction reads an id
                which is neither an element of the organ nor a parameter or
                compartment of the top model, or a formula of the organ
                (`RateOf`, `REST`) reads an id which is no constant of the
                organ.
        """
        for start in self.starts:
            if self._generated(start.substance):
                formula = start.steady
                if formula is None:
                    formula = self._steady_start(start)
                self._set_start(start.sid, formula)
                continue
            coefficient = start.coefficient
            if start.part is not None:
                coefficient = self._equilibrium(start.part, start.substance)
            self._start(start.sid, start.substance, coefficient)
        self.starts = []
        self._custom_inputs()
        parameters = [
            *self.parameters.values(),
            *(p for r in self.reactions for p in (r.pars or [])),
        ]
        local = self._local_reads(
            [p for p in parameters if isinstance(p, FormulaParameter)],
            self._custom_parameter_ids(),
        )
        for p in parameters:
            if isinstance(p, FormulaParameter):
                self._formula(p, local.get(str(p.sid)))
            elif isinstance(p, OrganFormulaParameter):
                self._organ_formula(p, parameters)
        return ModelDefinition(
            sid=f"{self.name}_{self.organ.value}",
            name=f"{label(self.organ)} ({self.name} organ)",
            notes=notes,
            units=self._units(),
            model_units=MODEL_UNITS,
            compartments=list(self.compartments.values()),
            species=list(self.species.values()),
            parameters=list(self.parameters.values()),
            rules=self.rules,
            assignments=self.assignments,
            rate_rules=self.rate_rules,
            reactions=self.reactions,
        )


def _cycle(reads: Mapping[str, set[str]]) -> list[str]:
    """A cycle of ids which read each other, empty for none (the first found).

    Args:
        reads: the ids which each id reads.

    Returns:
        The ids of the cycle, the first one again at the end.
    """
    state: dict[str, int] = {}
    path: list[str] = []

    def visit(sid: str) -> list[str]:
        state[sid] = 1
        path.append(sid)
        for other in sorted(reads.get(sid, set())):
            if state.get(other) == 1:
                return [*path[path.index(other) :], other]
            if other not in state:
                found = visit(other)
                if found:
                    return found
        path.pop()
        state[sid] = 2
        return []

    for sid in sorted(reads):
        if sid not in state:
            found = visit(sid)
            if found:
                return found
    return []
