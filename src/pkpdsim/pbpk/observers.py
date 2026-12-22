"""The observers of a PBPK model: assignment rules of the top model, no states.

An observer reads the pool species and the outflow concentrations of the
organs and changes nothing, so it conserves mass. Per substance `<s>`:

- `C<pool>_free_<s> = fu*C<pool>_<s>`, the unbound plasma concentration of a
  pool (`ar`, `ve`, `po`);
- `C<pool>_blood_<s>`, the blood concentration of a pool,
  `(1-HCT)*C + HCT*C_bc`: `BP*C` unless the blood cells are kinetic;
- `Chv_<s>`, the hepatic vein: the outflow of the liver mixed with the
  portosystemic shunt by their flows,
  `((1-f_shunt)*Qh*Cout_li + f_shunt*(Qha*Car + Qpo*Cpo))/Qh`, with
  `Chv_free_<s>` and `Chv_blood_<s>`;
- `Carm_<s> = sum w*C`, the arm vein (peripheral venous) sampling site: the
  venous plasma outflows of organs and the arterial plasma mixed with the
  weights `w_arm_<site>` of a preset of `database/tables/arm_vein.toml`
  (`PBPKDefinition.arm_vein`, by default the mix of skin and muscle of the
  PK-Sim documentation); `Carm_free_<s>` and `Carm_blood_<s>` as for the
  pools.

The tissue concentrations are the species of the organs themselves, their
unbound concentrations `Cu_<part>_<s>` observers of the organs, the amounts
in urine and feces the sink species, the urinary excretion rate
`Rurine_<s>` an output of the kidney.

A definition adds observers of its own (`Observer`, `PBPKDefinition.observers`,
e.g. the sum of two metabolites): parameters of the top model over the ids
of the top model, appended after the observers of the library. An observer
names a species or an unbound concentration of an organ by its flat id
(`MU__Cti_<s>`, `LI__Cu_ic_<s>`, an amount `MU__A<x>`), which the organ
exposes as a PD input is exposed (`pkpdsim.pbpk.builder`). An observer which
reads a state, directly or through other observers (a species, an observer
of the library, an output of an organ or a PD component, a dynamic
parameter, `time`), is an assignment rule; an observer of constants only is
a constant with an initial assignment, evaluated after the changes before
the simulation (an assignment rule of constants would slow the compile of
the model).

The intestine adds readouts on request (`PBPKDefinition.readouts`,
`intestine_readouts`): the dissolved amount in its lumen `Alumen_<s>` and
the summed fluxes of the absorption `Rabs_<s>`, the efflux into the lumen
`Reff_<s>` and the loss to the feces `Rfeces_<s>`, outputs of the intestine
as `Rurine_<s>` is one of the kidney.
"""

from collections.abc import Collection, Iterable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

from sbmlutils.factory import (
    PORT_SUFFIX,
    AssignmentRule,
    ModelDefinition,
    Parameter,
    Port,
    PortType,
    RateRule,
    Reaction,
    Sbase,
    Species,
    UnitDefinition,
    UnitType,
)
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.annotation import annotate
from pkpdsim.pbpk.data import load, value
from pkpdsim.pbpk.organs import Organ, Part, Pool
from pkpdsim.pbpk.routes import Route
from pkpdsim.pbpk.substance import Substance
from pkpdsim.sbml.annotation import initial_assignment
from pkpdsim.sbml.formula import math_functions, math_names
from pkpdsim.sbml.parameters import value_parameter
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Value

if TYPE_CHECKING:
    from pkpdsim.pbpk.definition import PBPKDefinition

__all__ = [
    "Observer",
    "OrganOutput",
    "arm_vein_weights",
    "definition_observer_objects",
    "formula_functions",
    "formula_symbols",
    "intestine_readouts",
    "observer_objects",
    "readout_ids",
]

_ONE = "1 dimensionless"
_SBO_PARAMETER = SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER
_OBSERVER = "An observer: an assignment rule which changes no state."


@dataclass(frozen=True)
class Observer:
    """An observer of a definition: a parameter of the top model with its formula.

    Attributes:
        sid: the id of the observer, an id of the top model.
        formula: the formula (SBML L3 infix) over the ids of the top model:
            the pools, the sinks, the observers of the library and of the
            definition, the covariates, the outputs of the organs, the
            readouts; and a species or an unbound concentration of an organ
            by its flat id (`MU__Cti_<s>`), which the organ exposes.
        unit: the unit of the formula; a unit which is no unit of `U` (the
            unit per body surface area `ML_PER_MIN_1P73M2`) is a unit
            definition of the model.
        name: the name of the observer.
        notes: the notes of the observer.
    """

    sid: str
    formula: str
    unit: UnitDefinition
    name: str
    notes: str | None = None


@dataclass(frozen=True)
class OrganOutput:
    """An output of an organ which replaces the parameter of the top model of its id.

    The parameter is created by the composition (`pkpdsim.pbpk.builder`):
    an element of an organ which a PD component or an observer reads, a
    readout of the intestine.

    Attributes:
        unit: the unit of the parameter.
        name: the name of the parameter.
        kind: the kind of its annotation (`pkpdsim.pbpk.annotation.KINDS`).
        text: the start of its notes, followed by `organ <organ>, replaced
            by the output of the organ`.
        constant: the output is a constant of the organ (a constant of the
            generated steady state), not an assignment rule.
    """

    unit: UnitType
    name: str
    kind: str
    text: str
    constant: bool = False


TIME = "time"
"""The symbol of the simulation time in the symbols of a formula."""


def formula_symbols(formula: str) -> set[str]:
    """Get the ids a formula reads, in SBML L3 infix.

    Args:
        formula: the formula; the units of its numbers (`1 dimensionless`)
            and the names of its functions are no ids.

    Returns:
        The ids of the formula, `time` for the simulation time.

    Raises:
        ValueError: if the formula cannot be parsed.
    """
    return math_names(formula, include_time=True)


def formula_functions(formula: str) -> set[str]:
    """Get the functions a formula calls which are no functions of SBML L3 infix.

    Such a call (`foo(x)`) reads a function definition of the model; the
    models of the library define none.

    Args:
        formula: the formula.

    Returns:
        The names of the called functions which are no built-in functions
        (`exp`, `piecewise`, ...).

    Raises:
        ValueError: if the formula cannot be parsed.
    """
    return math_functions(formula)


def definition_observer_objects(
    observers: Iterable[Observer], constant: Collection[str] = ()
) -> list[Sbase]:
    """Get the parameters and the rules of the observers of a definition.

    The ids, the symbols of the formulas and whether an observer reads a
    state are checked when the model is composed (`pkpdsim.pbpk.builder`).

    Args:
        observers: the observers of the definition, their formulas over the
            ids of the top model.
        constant: the ids of the observers which read constants only: a
            constant with an initial assignment, every other observer an
            assignment rule.

    Returns:
        The parameters with their assignment rules or initial assignments,
        annotated as observers.
    """
    objects: list[Sbase] = []
    for o in observers:
        text = f"{o.notes} " if o.notes else ""
        fixed = o.sid in constant
        what = (
            "A constant of constants with an initial assignment, evaluated after "
            "the changes before the simulation."
            if fixed
            else _OBSERVER
        )
        objects += [
            annotate(
                Parameter(
                    o.sid,
                    None,
                    o.unit,
                    constant=fixed,
                    name=o.name,
                    sboTerm=_SBO_PARAMETER,
                    notes=f"{text}An observer of the definition. {what}\n\n"
                    f"`{o.sid} = {o.formula}`",
                ),
                "observer",
            ),
            initial_assignment(o.sid, o.formula, o.unit, o.name)
            if fixed
            else AssignmentRule(o.sid, o.formula, o.unit, name=o.name),
        ]
    return objects


_READOUT_KINDS = (
    (ids.lumen_amount, "lumen"),
    (ids.absorption_rate, "absorption"),
    (ids.efflux_rate, "efflux"),
    (ids.feces_rate, "feces"),
    (ids.absorbed_amount, "absorbed"),
    (ids.absorbed_fraction, "fraction"),
)
"""The readouts of the intestine by their id function and what they sum."""


def readout_ids(substances: Iterable[str]) -> dict[str, tuple[str, str]]:
    """Get the ids of the readouts of the intestine of substances.

    Args:
        substances: the substance ids.

    Returns:
        By readout id (`Alumen_<s>`, `Rabs_<s>`, `Reff_<s>`, `Rfeces_<s>`,
        `Aabs_<s>`, `Fa_<s>`), what it sums (`lumen`, `absorption`, `efflux`,
        `feces`, `absorbed`, `fraction`) and its substance.
    """
    return {f(s): (what, s) for s in substances for f, what in _READOUT_KINDS}


_DEPOT_KINDS: tuple[ids.DepotKind, ...] = (
    "im",
    "sc",
    "rectal",
    "inhaled",
    "sublingual",
    "transdermal",
    "vaginal",
)
"""The kinds of the depot routes, whose dose states the given dose sums."""

_DEVICE_KINDS: tuple[ids.DepotKind, ...] = ("transdermal", "vaginal")
"""The depot routes of a device, which releases its dose without a dose state."""

_RECOVERY_SINKS: tuple[ids.RecoverySink, ...] = ("urine", "feces", "breath")
"""The sinks in which a fraction of the dose is recovered."""

_SINK_IDS = {"urine": ids.urine, "feces": ids.feces, "breath": ids.breath}
"""The id of the amount of a substance in a sink of a recovery."""


def body_readout_ids(substances: Iterable[str]) -> dict[str, tuple[str, str]]:
    """Get the ids of the readouts of the body of substances.

    Args:
        substances: the substance ids.

    Returns:
        By readout id (`Adose_<s>`, `Frec_urine_<s>`, `Frec_feces_<s>`,
        `Frec_breath_<s>`), what it is (`dose` or the sink of the recovery)
        and its substance.
    """
    known: dict[str, tuple[str, str]] = {}
    for s in substances:
        known[ids.dose_given(s)] = ("dose", s)
        for sink in _RECOVERY_SINKS:
            known[ids.recovered_fraction(sink, s)] = (sink, s)
    return known


def dosed_substances(readouts: Iterable[str], substances: Iterable[str]) -> list[str]:
    """Get the substances whose given dose the readouts of a definition need.

    Args:
        readouts: the readouts of the definition (`PBPKDefinition.readouts`).
        substances: the substance ids of the definition.

    Returns:
        The substances with the readout `Adose_<s>` or a recovery
        `Frec_<sink>_<s>`, in the order of the readouts.
    """
    known = body_readout_ids(substances)
    return list(dict.fromkeys(known[r][1] for r in readouts if r in known))


def body_readouts(
    readouts: Sequence[str],
    routes: Sequence[Route],
    substances: Sequence[str],
    objects: Sequence[Sbase],
    applied: Iterable[str],
) -> list[Sbase]:
    """Get the readouts of the body of a definition, elements of the top model.

    The dose of a substance given until the time, `Adose_<s>` (mmole), is
    what was put into the dose states of its routes and what their infusions
    and devices gave, whether the body has it yet or not:

    - the dose states of the substance (`IVDOSE_<s>`, `PODOSE_<s>`,
      `SOLDOSE_<s>`, the dose state of a depot route, mg) over `Mr_<s>`, what
      is not applied yet;
    - `Aapplied_<s>`, what the intravenous and the depot dose states have
      applied, the integral of their outflows (the negative of their rate
      rules without the infusion `Ri_<s>`, which is an inflow) and of the
      release of a device, a state of the top model;
    - `Aapp_<s>`, what the intestine has applied of the oral dose states, an
      output of the intestine (`intestine_readouts`);
    - the infusions into the lumen, `Ainfused_<s>_<seg>` over `Mr_<s>`.

    A dose which a route passes on to another dose state (the swallowed part
    of an inhaled or sublingual dose, into `PODOSE_<s>`) leaves the one and
    enters the other, so it is counted once. A dose added to a dose state
    during the simulation (a repeated dose) adds to the given dose, an
    infusion adds while it runs.

    The recovery `Frec_<sink>_<s>` is the amount of the substance in the
    urine, the feces or the breath over `Adose_<s>`, 0 before a dose.

    Args:
        readouts: the readouts of the definition (`PBPKDefinition.readouts`).
        routes: the routes of the definition.
        substances: the substance ids of the definition.
        objects: the objects of the top model, with the dose states of the
            routes and their rate rules.
        applied: the substances whose oral dose states the intestine
            applies, with its output `Aapp_<s>`.

    Returns:
        The parameters and rules of the readouts.

    Raises:
        ValueError: naming a readout of a substance without a route, or a
            recovery in the breath of a substance which is not exhaled.
    """
    known = body_readout_ids(substances)
    requested = [r for r in readouts if r in known]
    if not requested:
        return []
    applied = set(applied)
    parameters = {str(o.sid) for o in objects if isinstance(o, Parameter)}
    species = {str(o.sid) for o in objects if isinstance(o, Species)}
    reactions = {str(o.sid) for o in objects if isinstance(o, Reaction)}
    rules = {str(o.variable): o for o in objects if isinstance(o, RateRule)}
    result: list[Sbase] = []
    problems: list[str] = []
    for s in dosed_substances(readouts, substances):
        mr = ids.mr(s)
        own = [r for r in routes if r.substance == s]
        if not own:
            needing = [r for r in requested if known[r][1] == s]
            problems.append(
                f"readouts {needing}: the substance '{s}' has no route, so no "
                "dose is given (the recovery of a metabolite relative to the "
                f"dose of its parent is an observer over `{ids.dose_given('<parent>')}`)"
            )
            continue
        states = [
            d
            for d in (
                ids.iv_dose(s),
                ids.po_dose(s),
                ids.sol_dose(s),
                *(ids.depot_dose(kind, s) for kind in _DEPOT_KINDS),
            )
            if d in parameters
        ]
        # the outflows of the dose states of the top model and of the devices
        outflows = [f"-({rules[d].value}) / {mr}" for d in states if d in rules]
        if ids.iv_dose(s) in rules:
            outflows.append(f"{ids.infusion_rate(s)} / {mr}")
        outflows += [
            ids.depot_application(kind, s)
            for kind in _DEVICE_KINDS
            if ids.depot_application(kind, s) in reactions
        ]
        terms = [f"({' + '.join(states)}) / {mr}"] if states else []
        if outflows:
            state, rate = ids.dose_applied(s), " + ".join(outflows)
            name = f"dose applied {s} [mmole]"
            result += [
                annotate(
                    Parameter(
                        state,
                        0.0,
                        U.mmole,
                        constant=False,
                        name=name,
                        sboTerm=_SBO_PARAMETER,
                        notes="The dose which the dose states of the top model "
                        "(intravenous, the depot routes) have applied since the "
                        "start, the integral of their outflows and of the release "
                        "of a device. A state which nothing drains."
                        f"\n\n`d{state}/dt = {rate}`",
                    ),
                    "dose_applied",
                ),
                RateRule(state, rate, U.mmole_per_min, name=name),
            ]
            terms.append(state)
        if s in applied:
            terms.append(ids.oral_dose_applied(s))
        terms += [
            f"{ids.lumen_infused(s, r.segment)} / {mr}"
            for r in own
            if r.kind == "lumen" and r.segment is not None
        ]
        dose = ids.dose_given(s)
        formula = " + ".join(terms)
        result += [
            annotate(
                Parameter(
                    dose,
                    None,
                    U.mmole,
                    constant=False,
                    name=f"dose given {s} [mmole]",
                    sboTerm=_SBO_PARAMETER,
                    notes=f"{_OBSERVER} The dose given until the time by every "
                    "route of the substance: what is left in its dose states and "
                    "what they have applied, what its infusions and devices gave. "
                    "A dose added during the simulation adds to it. A readout of "
                    f"the definition.\n\n`{dose} = {formula}`",
                ),
                "dose_given",
            ),
            AssignmentRule(dose, formula, U.mmole, name=f"dose given {s}"),
        ]
        for rid in requested:
            sink, substance = known[rid]
            if substance != s or sink == "dose":
                continue
            amount = _SINK_IDS[sink](s)
            if amount not in species:
                problems.append(
                    f"readout '{rid}': the substance '{s}' has no amount "
                    f"'{amount}' (it is exhaled with `Excretion(exhalation=...)`)"
                )
                continue
            formula = f"piecewise({amount} / {dose}, {dose} > 0 mmole, 0 dimensionless)"
            result += [
                annotate(
                    Parameter(
                        rid,
                        None,
                        U.dimensionless,
                        constant=False,
                        name=f"fraction of the dose {s} recovered in the {sink}",
                        sboTerm=_SBO_PARAMETER,
                        notes=f"{_OBSERVER} The amount of the substance in the "
                        f"{sink} over its given dose `{dose}`, 0 before a dose: the "
                        "cumulative recovery of the unchanged substance. A readout "
                        f"of the definition.\n\n`{rid} = {formula}`",
                    ),
                    "recovered_fraction",
                ),
                AssignmentRule(rid, formula, U.dimensionless),
            ]
    if problems:
        raise ValueError("; ".join(problems) + ".")
    return result


def intestine_readouts(
    md: ModelDefinition,
    readouts: Sequence[str],
    substances: Iterable[str],
    applied: Iterable[str] = (),
) -> dict[str, OrganOutput]:
    """Add the readouts of a definition to the model definition of its intestine.

    Every readout is a parameter of the intestine with its assignment rule
    and an output port, which replaces the parameter of its id in the top
    model, as the urinary excretion rate of the kidney does. The sums are
    taken over the species and the reactions of the intestine, so that they
    hold for every intestine with a lumen (segmented, single lumen):

    - `Alumen_<s>`: the dissolved amount in the lumen, `sum V*C` of the
      lumen species `Clumen_<seg>_<s>` (mmole);
    - `Rabs_<s>`: the fluxes from a lumen species into the wall of the
      substance (the mucosa `Cmu_<seg>_<s>`, else a species of the wall), the
      absorption and an apical influx (mmole/min);
    - `Reff_<s>`: the fluxes from the wall into the lumen, the apical efflux
      (mmole/min);
    - `Rfeces_<s>`: the net flux of the intestine into the feces `Afeces_<s>`
      (mmole/min); with an intestine with a lumen every flux into the feces
      is one of the intestine, so it integrates to `Afeces_<s>`;
    - `Aabs_<s>`: the amount absorbed since the start, the integral of the
      fluxes of `Rabs_<s>`, a state of the intestine (mmole);
    - `Fa_<s>`: the gross absorbed fraction of the oral dose, `Aabs_<s>`
      over the oral dose given until then (the dose states `PODOSE_<s>` and
      `SOLDOSE_<s>` over `Mr_<s>` plus what the intestine applied of them,
      the state `Aapp_<s>`), 0 before a dose: before the first pass of the
      wall and the liver, so above the bioavailability; the absorption of a
      substance which reaches the lumen otherwise (the bile, an efflux)
      counts as well, so it can exceed 1.

    `Aabs_<s>` and `Aapp_<s>` are states which nothing drains (accumulating
    states, which the equilibration sets back as it sets back the sinks).

    The given dose of the body (`body_readouts`) reads what the intestine
    has applied of the oral dose states of a substance, the state `Aapp_<s>`,
    which is then an output of the intestine.

    Args:
        md: the model definition of the intestine, changed in place.
        readouts: the readouts of the definition (`PBPKDefinition.readouts`),
            of which those of the intestine are built here.
        substances: the substance ids of the definition.
        applied: the substances whose applied oral dose `Aapp_<s>` the body
            reads; one without oral dose states has none.

    Returns:
        The outputs by id.

    Raises:
        ValueError: naming a readout of a substance without lumen species, or
            whose sum has no flux.
    """
    known = readout_ids(substances)
    species = {str(sp.sid): sp for sp in md.species or []}
    problems: list[str] = []
    outputs: dict[str, OrganOutput] = {}
    tokens = (None, *ids.GUT_SEGMENTS)
    absorbed: dict[str, str] = {}
    # in the order given, not the one of a set: the order of the elements of
    # the model must not depend on the hash seed of the interpreter
    ordered = list(dict.fromkeys(applied))
    exported = set(ordered)
    given_of: dict[str, str | None] = {}

    def oral_dose(s: str) -> str | None:
        """The oral dose given of a substance, its state `Aapp_<s>` built once."""
        if s not in given_of:
            given_of[s] = _oral_dose_given(md, s, port=s in exported)
            if given_of[s] is not None and s in exported:
                outputs[ids.oral_dose_applied(s)] = OrganOutput(
                    U.mmole,
                    f"oral dose applied {s} [mmole]",
                    "oral_dose_applied",
                    "Oral dose which the intestine has applied since the start, "
                    "a state of the ",
                )
        return given_of[s]

    for s in ordered:
        oral_dose(s)
    for rid in readouts:
        if rid not in known:
            continue  # a readout of the body (`body_readouts`)
        what, s = known[rid]
        lumen = [ids.lumen(s, seg) for seg in tokens if ids.lumen(s, seg) in species]
        if what != "feces" and not lumen:
            problems.append(
                f"readout '{rid}': the substance '{s}' has no lumen species in the "
                "intestine (it reaches the lumen by an oral route, the bile or a "
                "transport of the intestine)"
            )
            continue
        if what == "lumen":
            formula = " + ".join(f"{species[c].compartment} * {c}" for c in lumen)
        elif what in ("absorbed", "fraction"):
            if s not in absorbed:
                rate = _flux_sum(md, "absorption", s, set(lumen))
                if not rate:
                    problems.append(
                        f"readout '{rid}': the intestine has no flux "
                        f"{_FLUXES['absorption']} of '{s}'"
                    )
                    continue
                absorbed[s] = _state(
                    md,
                    ids.absorbed_amount(s),
                    rate,
                    f"amount absorbed {s} [mmole]",
                    "The amount absorbed from the lumen into the intestinal wall "
                    f"since the start, the integral of the absorption (`{rate}`).",
                    port=ids.absorbed_amount(s) in readouts,
                )
            if what == "absorbed":
                outputs[rid] = _readout_output(what, s)
                continue
            given = oral_dose(s)
            if given is None:
                problems.append(
                    f"readout '{rid}': the substance '{s}' has no oral route, the "
                    "absorbed fraction is that of the oral dose"
                )
                continue
            formula = (
                f"piecewise({absorbed[s]} / {given}, {given} > 0 mmole, "
                "0 dimensionless)"
            )
        else:
            formula = _flux_sum(md, what, s, set(lumen))
            if not formula:
                problems.append(
                    f"readout '{rid}': the intestine has no flux {_FLUXES[what]} "
                    f"of '{s}'"
                )
                continue
        output = _readout_output(what, s)
        md.parameters = [
            *(md.parameters or []),
            annotate(
                Parameter(
                    rid,
                    None,
                    output.unit,
                    constant=False,
                    name=output.name,
                    sboTerm=_SBO_PARAMETER,
                    notes=f"{_READOUT_NOTES[what]} A readout of the definition, an "
                    f"output of the intestine.\n\n`{rid} = {formula}`",
                    port=Port(f"{rid}{PORT_SUFFIX}", portType=PortType.OUTPUT_PORT),
                ),
                output.kind,
                organ=Organ.SMALL_INTESTINE,
            ),
        ]
        md.rules = [*(md.rules or []), AssignmentRule(rid, formula, output.unit)]
        outputs[rid] = output
    if problems:
        raise ValueError("; ".join(problems) + ".")
    return outputs


def _state(
    md: ModelDefinition,
    sid: str,
    rate: str,
    name: str,
    notes: str,
    *,
    port: bool,
) -> str:
    """Add an amount of the intestine which integrates a rate from 0 (mmole).

    With `port` it is an output of the intestine: the readout of its id
    (`Aabs_<s>`) or what the given dose of the body reads (`Aapp_<s>`).
    """
    absorbed = sid.startswith("Aabs_")
    md.parameters = [
        *(md.parameters or []),
        annotate(
            Parameter(
                sid,
                0.0,
                U.mmole,
                constant=False,
                name=name,
                sboTerm=_SBO_PARAMETER,
                notes=f"{notes} A state which nothing drains."
                + (
                    f" {_READOUT_NOTES['absorbed']} A readout of the definition, "
                    "an output of the intestine."
                    if port and absorbed
                    else " An output of the intestine, read by the given dose of "
                    "the body."
                    if port
                    else ""
                )
                + f"\n\n`d{sid}/dt = {rate}`",
                port=Port(f"{sid}{PORT_SUFFIX}", portType=PortType.OUTPUT_PORT)
                if port
                else None,
            ),
            "absorbed_amount" if absorbed else "oral_dose_applied",
            organ=Organ.SMALL_INTESTINE,
        ),
    ]
    md.rate_rules = [
        *(md.rate_rules or []),
        RateRule(sid, rate, U.mmole_per_min, name=name),
    ]
    return sid


def _oral_dose_given(md: ModelDefinition, s: str, *, port: bool = False) -> str | None:
    """The oral dose of a substance given until the time (mmole), `None` without an oral route.

    The dose states of the intestine (`PODOSE_<s>`, `SOLDOSE_<s>`, mg) over
    `Mr_<s>` plus the state `Aapp_<s>`, the integral of the outflows of the
    dose states (the negative of their rate rules over `Mr_<s>`): a dose
    added to a dose state adds to it, what the intestine applies of it
    moves from the state into `Aapp_<s>`.
    """
    doses = (ids.po_dose(s), ids.sol_dose(s))
    rules = [r for r in md.rate_rules or [] if r.variable in doses]
    if not rules:
        return None
    mr = ids.mr(s)
    applied = _state(
        md,
        ids.oral_dose_applied(s),
        " + ".join(f"-({r.value}) / {mr}" for r in rules),
        f"oral dose applied {s} [mmole]",
        "The oral dose which the intestine has applied: the outflows of the dose "
        "states (the dissolution and the emptying of a tablet, the application "
        "of a solution) since the start.",
        port=port,
    )
    states = " + ".join(f"{r.variable} / {mr}" for r in rules)
    return f"({states} + {applied})"


_FLUXES = {
    "absorption": "from the lumen into the wall",
    "efflux": "from the wall into the lumen (an apical efflux of the small intestine)",
    "feces": "into the feces",
}
"""What the fluxes of a readout are, in a message."""

_READOUT_NOTES = {
    "lumen": "The dissolved amount in the intestinal lumen, the sum over its "
    "segments (the undissolved drug of a tablet is not in it).",
    "absorption": "The rate of the absorption: the sum of the fluxes from the "
    "lumen into the intestinal wall (the absorption of every segment and an "
    "apical influx).",
    "efflux": "The rate of the efflux into the lumen: the sum of the fluxes from "
    "the intestinal wall into the lumen (the apical efflux of every segment).",
    "feces": "The rate of the fecal excretion: the net flux of the intestine "
    "into the feces.",
    "absorbed": "The amount absorbed: the integral of the fluxes from the lumen "
    "into the intestinal wall since the start.",
    "fraction": "The gross absorbed fraction of the oral dose: the amount "
    "absorbed from the lumen over the oral dose given until then, 0 before a "
    "dose; before the first pass of the wall and the liver (above the "
    "bioavailability), and with the absorption of what reaches the lumen "
    "otherwise (the bile, an efflux), which can make it exceed 1.",
}
"""The notes of the parameter of a readout in the intestine."""


def _readout_output(what: str, s: str) -> OrganOutput:
    """The output of a readout: its unit, name, kind and the notes in the top model."""
    if what == "lumen":
        return OrganOutput(
            U.mmole,
            f"dissolved amount {s} in the intestinal lumen [mmole]",
            "lumen_amount",
            "Dissolved amount in the lumen, the sum over its segments, of the ",
        )
    if what == "absorbed":
        return OrganOutput(
            U.mmole,
            f"amount absorbed {s} [mmole]",
            "absorbed_amount",
            "Amount absorbed from the lumen since the start, a state of the ",
        )
    if what == "fraction":
        return OrganOutput(
            U.dimensionless,
            f"absorbed fraction of the oral dose {s} (gross)",
            "absorbed_fraction",
            "Gross absorbed fraction of the oral dose, of the ",
        )
    process, kind = {
        "absorption": ("absorption", "intestine_absorption"),
        "efflux": ("efflux into the intestinal lumen", "intestine_efflux"),
        "feces": ("fecal excretion", "feces_rate"),
    }[what]
    return OrganOutput(
        U.mmole_per_min,
        f"rate of the {process} {s} [mmole/min]",
        kind,
        f"Rate of the {process}, a sum of the fluxes, of the ",
    )


def _stoichiometry(part: object) -> float:
    """The stoichiometry of a reactant or a product of a reaction, 1 if unset."""
    value = getattr(part, "stoichiometry", None)
    return 1.0 if value is None else float(value)


def _flux_sum(md: ModelDefinition, what: str, s: str, lumen: set[str]) -> str:
    """The sum of the fluxes of the intestine of a readout, empty without any.

    The amount which the reactions move into the targets (the wall of the
    absorption, the lumen of the efflux, the feces), each reaction weighted
    by the net stoichiometry of the targets: the reactions of the absorption
    take from the lumen, those of the efflux from the wall, any reaction
    counts for the feces (and one out of the feces less). The wall of a
    substance: its mucosa species and its species of the parts of the wall
    (`ids.species`).
    """
    tokens = (None, *ids.GUT_SEGMENTS)
    wall = {ids.mucosa(s, seg) for seg in tokens} | {ids.species(p, s) for p in Part}
    sources, targets = {
        "absorption": (lumen, wall),
        "efflux": (wall, lumen),
        "feces": (None, {ids.feces(s)}),
    }[what]
    terms: list[str] = []
    for r in md.reactions or []:
        reactants = r.equation.reactants
        if sources is not None and not {p.species for p in reactants} & sources:
            continue
        net = sum(
            _stoichiometry(p) for p in r.equation.products if p.species in targets
        )
        net -= sum(_stoichiometry(p) for p in reactants if p.species in targets)
        if net:
            sign = "-" if net < 0 else "+"
            factor = "" if abs(net) == 1 else f"{abs(net):g} dimensionless * "
            terms.append(f"{sign} {factor}{r.sid}")
    if not any(term.startswith("+") for term in terms):
        return ""
    terms.sort(key=lambda term: term.startswith("-"))
    return " ".join(terms).removeprefix("+ ")


def arm_vein_weights(preset: str) -> dict[Organ | Pool, Value]:
    """Get the weights of a preset of the arm vein.

    Args:
        preset: the name of the preset, e.g. `pksim_default`.

    Returns:
        The weight of every organ outflow or pool of the mix with its source.

    Raises:
        ValueError: if the preset is unknown or names neither an organ nor a
            pool.
    """
    data = load("arm_vein")
    if preset not in data:
        raise ValueError(
            f"Unknown arm_vein '{preset}', the presets are {sorted(data)}."
        )
    return {_site(preset, key): value("arm_vein", preset, key) for key in data[preset]}


def _site(preset: str, key: str) -> Organ | Pool:
    """Get the organ or the pool of a key of a preset, `skin`, `arterial`."""
    for enum in (Organ, Pool):
        if key.upper() in enum.__members__:
            return enum[key.upper()]
    raise ValueError(
        f"arm_vein.toml [{preset}] {key}: neither an organ nor a pool of the body."
    )


def observer_objects(definition: PBPKDefinition) -> list[Sbase]:
    """Get the observers of a definition.

    Args:
        definition: the definition.

    Returns:
        The weights of the arm vein and the parameters with their assignment
        rules of every substance.
    """
    weights = arm_vein_weights(definition.arm_vein)
    objects: list[Sbase] = [
        annotate(
            value_parameter(
                ids.arm_weight(site),
                w,
                U.dimensionless,
                f"weight of {_site_label(site)} in the arm vein",
                _SBO_PARAMETER,
                f"Share of the {_site_label(site)} in the arm vein sample "
                f"(preset '{definition.arm_vein}').",
            ),
            "arm_weight",
            organ=site if isinstance(site, Organ) else None,
            pool=site if isinstance(site, Pool) else None,
        )
        for site, w in weights.items()
    ]
    for s in definition.substances:
        objects += _substance(s, weights)
    return objects


def _site_label(site: Organ | Pool) -> str:
    """The venous outflow of an organ or the plasma of a pool in a name."""
    if isinstance(site, Pool):
        return f"{site.name.lower()} plasma"
    return f"venous outflow of the {site.name.lower().replace('_', ' ')}"


def _observer(
    pid: str,
    formula: str,
    name: str,
    text: str,
    kind: str,
    pool: Pool | None = None,
    site: str | None = None,
) -> list[Sbase]:
    """A concentration (mM) with its assignment rule, annotated as `kind`."""
    return [
        annotate(
            Parameter(
                pid,
                None,
                U.mM,
                constant=False,
                name=name,
                sboTerm=_SBO_PARAMETER,
                notes=f"{text} {_OBSERVER}\n\n`{pid} = {formula}`",
            ),
            kind,
            pool=pool,
            site=site,
        ),
        AssignmentRule(pid, formula, U.mM),
    ]


def _blood(s: Substance, plasma: str, cells: str) -> str:
    """The blood concentration of the plasma and blood cell concentrations, as formula."""
    ery = s.erythrocytes
    if ery is not None and ery.mode == "kinetic":
        return f"({_ONE} - {ids.HCT}) * {plasma} + {ids.HCT} * {cells}"
    return f"{ids.bp(s.sid)} * {plasma}"


def _hepatic(s: Substance, cells: bool) -> str:
    """The hepatic vein mix of the liver outflow and the shunt, as formula.

    `((1-f_shunt)*Qh*Cout_li + f_shunt*(Qha*Car + Qpo*Cpo))/Qh` of the plasma,
    or of the kinetic blood cells.
    """
    sid = s.sid
    part = Part.BLOOD_CELLS if cells else Part.PLASMA
    liver = (
        ids.organ_outflow_bc(Organ.LIVER, sid)
        if cells
        else ids.organ_outflow(Organ.LIVER, sid)
    )
    car = ids.pool_species(Pool.ARTERIAL, sid, part)
    cpo = ids.pool_species(Pool.PORTAL, sid, part)
    return (
        f"(({_ONE} - {ids.F_SHUNT}) * {ids.QH} * {liver} + {ids.F_SHUNT} * "
        f"({ids.QHA} * {car} + {ids.QPO} * {cpo})) / {ids.QH}"
    )


def _substance(s: Substance, weights: dict[Organ | Pool, Value]) -> list[Sbase]:
    """The observers of a substance."""
    sid, fu = s.sid, ids.fu(s.sid)
    objects: list[Sbase] = []
    for pool in Pool:
        c = ids.pool_species(pool, sid)
        label = pool.name.lower()
        objects += _observer(
            ids.free(pool, sid),
            f"{fu} * {c}",
            f"unbound plasma concentration {sid} {label} [mM]",
            f"Unbound plasma concentration of the {label} pool.",
            "free_concentration",
            pool=pool,
        )
        objects += _observer(
            ids.blood(pool, sid),
            _blood(s, c, ids.pool_species(pool, sid, Part.BLOOD_CELLS)),
            f"blood concentration {sid} {label} [mM]",
            f"Blood concentration of the {label} pool.",
            "blood_concentration",
            pool=pool,
        )

    hv = ids.hepatic_vein(sid)
    objects += _observer(
        hv,
        _hepatic(s, cells=False),
        f"hepatic vein plasma concentration {sid} [mM]",
        "Plasma concentration of the hepatic vein: the outflow of the liver "
        "mixed with the portosystemic shunt by their flows.",
        "plasma_concentration",
        site="hepatic_vein",
    )
    objects += _observer(
        ids.hepatic_vein_free(sid),
        f"{fu} * {hv}",
        f"hepatic vein unbound plasma concentration {sid} [mM]",
        "Unbound plasma concentration of the hepatic vein.",
        "free_concentration",
        site="hepatic_vein",
    )
    ery = s.erythrocytes
    kinetic = ery is not None and ery.mode == "kinetic"
    objects += _observer(
        ids.hepatic_vein_blood(sid),
        _blood(s, hv, f"({_hepatic(s, cells=True)})" if kinetic else ""),
        f"hepatic vein blood concentration {sid} [mM]",
        "Blood concentration of the hepatic vein.",
        "blood_concentration",
        site="hepatic_vein",
    )

    def mix(cells: bool) -> str:
        terms = []
        for site in weights:
            if isinstance(site, Pool):
                c = ids.pool_species(
                    site, sid, Part.BLOOD_CELLS if cells else Part.PLASMA
                )
            elif cells:
                c = ids.organ_outflow_bc(site, sid)
            else:
                c = ids.organ_outflow(site, sid)
            terms.append(f"{ids.arm_weight(site)} * {c}")
        return " + ".join(terms)

    arm = ids.arm(sid)
    objects += _observer(
        arm,
        mix(cells=False),
        f"arm vein plasma concentration {sid} [mM]",
        "Plasma concentration of an arm vein sample: the venous outflows of the "
        "organs and the arterial plasma mixed with the weights of the preset. "
        "Plasma data without a stated sampling site map to it.",
        "plasma_concentration",
        site="arm_vein",
    )
    objects += _observer(
        ids.arm_free(sid),
        f"{fu} * {arm}",
        f"arm vein unbound plasma concentration {sid} [mM]",
        "Unbound plasma concentration of an arm vein sample.",
        "free_concentration",
        site="arm_vein",
    )
    cells = f"({mix(cells=True)})" if kinetic else ""
    objects += _observer(
        ids.arm_blood(sid),
        _blood(s, arm, cells),
        f"arm vein blood concentration {sid} [mM]",
        "Blood concentration of an arm vein sample.",
        "blood_concentration",
        site="arm_vein",
    )
    return objects
