"""The definition of a PBPK model: the substances, the chemistry and the choices."""

import re
from collections.abc import Callable, Hashable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field

from sbmlutils.factory import Creator

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.adipose import Adipose
from pkpdsim.pbpk.cardiovascular import PressureFlow, check_circulation
from pkpdsim.pbpk.chemistry import (
    CustomReaction,
    Metabolism,
    Transport,
    check_custom_parameters,
    check_kinetics,
    check_products,
    check_rate_of,
    check_stationary,
    check_transport,
)
from pkpdsim.pbpk.circadian import Circadian
from pkpdsim.pbpk.data import load
from pkpdsim.pbpk.kp import check_kp_method
from pkpdsim.pbpk.observers import (
    Observer,
    body_readout_ids,
    formula_functions,
    readout_ids,
)
from pkpdsim.pbpk.organ import OrganComponent
from pkpdsim.pbpk.organs import Organ, Part, Pool, as_member, as_organ_keys
from pkpdsim.pbpk.pd import PDComponent
from pkpdsim.pbpk.physiology import DEFAULT_POPULATION, Sex
from pkpdsim.pbpk.placement import turnover_proteins
from pkpdsim.pbpk.plasma import PlasmaReaction, check_plasma_reactions
from pkpdsim.pbpk.populations import POPULATIONS
from pkpdsim.pbpk.pregnancy import Pregnancy
from pkpdsim.pbpk.proteins import PROTEINS
from pkpdsim.pbpk.respiration import RESPIRATION_SPECIES
from pkpdsim.pbpk.routes import Route, inhaled_split
from pkpdsim.pbpk.slow_pool import SlowPool, check_slow_pools
from pkpdsim.pbpk.subcellular import Organelle, Subcellular, check_subcellular
from pkpdsim.pbpk.substance import Erythrocytes, Kp, KpMethod, Mode, Substance
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import (
    SID,
    Formula,
    FrozenMap,
    ModelParameter,
    Q,
    Value,
    check_domain,
    check_positive,
    check_unit,
    equal_by_value,
    number,
    unit_text,
)
from pkpdsim.species import Species

__all__ = ["PBPKDefinition", "Variants"]


_RESERVED = (
    *(p.value for p in Part),
    *(p.value for p in Pool),
    "free",
    "blood",
    *ids.GUT_SEGMENTS,
    "im",
    "sc",
)
"""The tokens of the id scheme which a substance id must not start with (the
segment tokens follow `Clumen_`, `Cmu_` and `Asolid_`, the tokens of the depot
routes `ka_`, `f_` and `ti_`: `ka_im_<s>`, `f_rec_<s>`)."""

_ZONE = re.compile(r"z\d+_")
"""The zone tokens (`z1_`) of the id scheme, which follow the part in the ids
of a zonated organ (`Cpl_z1_<s>`); a substance id must not start with one."""


def _physiology_ids() -> frozenset[str]:
    """Get all ids of the physiology which a substance id must not take."""
    names = {
        value
        for name, value in vars(ids).items()
        if name.isupper() and name != "__all__" and isinstance(value, str)
    }
    for organ in Organ:
        names |= {
            ids.organ_volume(organ),
            ids.organ_flow(organ),
            ids.organ_mass(organ),
            ids.flow_fraction(organ),
        }
    for pool in Pool:
        names |= {ids.pool_volume(pool), ids.pool_fraction(pool)}
    return frozenset(names)


@dataclass(frozen=True)
class Variants:
    """The organ variants of a definition, the standard organ everywhere else.

    Attributes:
        organs: the variant of an organ, by name or as component; the names
            are resolved from the variant registry when the model is built.
            The organs may be given as `Organ` members, their values or their
            names (`"li"`, `"liver"`), normalised to `Organ` members.
        circulation: an optional pressure-driven circulation (`PressureFlow`
            or `DynamicHeart`); None retains the fractional-perfusion model.
    """

    organs: Mapping[Organ, str | OrganComponent] = field(default_factory=dict)
    circulation: PressureFlow | None = None

    def __post_init__(self) -> None:
        """Normalise the organs to `Organ` members."""
        object.__setattr__(
            self, "organs", as_organ_keys(self.organs, "Variants.organs")
        )


@dataclass(frozen=True)
class PBPKDefinition:
    """The definition of a PBPK model.

    Attributes:
        sid: the id of the model.
        substances: the substances.
        chemistry: the processes, each defined once per organ.
        variants: the organ variants.
        routes: the routes of administration.
        pd: the pharmacodynamic components.
        sex: the sex of the model, chosen when it is built: its reference
            values and default individual; a study of both sexes uses one
            model per sex, the builds of `create_archive(..., sexes=...)`. A
            `Sex` member or its value (`"female"`), normalised to the member.
        age: the physiology is a function of the age (`AGE`, a covariate):
            the reference values, the factors and the ontogeny of the
            proteins are the curves of `pkpdsim.pbpk.age` over the age, from
            the newborn to 100 years. Without it (the default) the model is
            that of the reference individual of 35 years (`AGE_REFERENCE`),
            it has no `AGE`, and its curves are constants: a model of adults
            pays nothing for the age (see `docs/pbpk/physiology.md`).
        species: the species of the model, chosen when it is built: the
            human (ICRP 89, the default) or a laboratory animal (`Species.RAT`,
            `MOUSE`, `PIG`) with the reference animal of
            `database/tables/physiology_<species>.toml` and its intestine; a
            `Species` member or its value (`"rat"`), normalised to the member.
            A laboratory animal has no age, no factors of the sex and the
            default population only.
        population: the population (`pkpdsim.pbpk.populations`), chosen when
            the model is built: its reference individual of the sex is the
            default individual (`BW`, `HEIGHT`, `AGE`); the reference anatomy
            stays ICRP 89.
        arm_vein: the preset of the weights of the arm vein sampling site
            (`database/tables/arm_vein.toml`), the PK-Sim default skin and muscle mix.
        dynamic: the parameters of the top model which change during a
            simulation (an impairment changed in the middle of a study, a PD
            output): every quantity which depends on them is an assignment
            rule instead of an initial assignment, so it follows the change;
            every other quantity follows a change before the simulation only.
        name: the name of the model.
        notes: the notes of the model.
        observers: the observers of the definition, parameters of the top
            model after the observers of the library (a sum of metabolites, a
            ratio, a species of an organ by its flat id): an assignment rule
            if it reads a state, else a constant with an initial assignment.
        creators: the creators of the model, its model history (sbmlutils
            `Creator`).
        parameters: the constant parameters of the top model which the model
            package states (`ModelParameter`), read by the formulas, the
            observers and the custom reactions of the definition.
        starts: the initial concentrations (mM) of species by their flat id
            (`MU__Cpl_crtn`, a pool `Cve_crtn`, a species of a custom
            reaction): a number, a `Value` or a `Formula` over the constants
            of the top model, the initial assignment of the species. For the
            organs which a production or an elimination of the chemistry
            moves away from the equilibrium with the baseline of an
            endogenous substance (`Substance.baseline`): their steady state,
            so that the body starts stationary. The library generates it from
            the declared rates of the custom reactions
            (`CustomReaction.stationary`, `pkpdsim.pbpk.stationary`), a start
            given here replaces the generated one; without declarations
            `pkpdsim.pbpk.steady_state` gives the formulas of the organs of
            the library.
        deltas: the observers of the top model (`Carm_<s>`, an observer of
            the definition) whose change over their value at the start a
            model reads: each gets the constant `<id>_0` (`ids.delta_base`, the
            base of the delta), its value at the
            start (an initial assignment), and the observer
            `<id>_delta = <id> - <id>_0`, e.g. the increase of an endogenous
            substance over the value before a dose.
        readouts: the readouts of the library which the model reads, by id.
            Outputs of the intestine with a lumen: the dissolved amount in
            the lumen `Alumen_<s>`, the summed fluxes of the absorption
            `Rabs_<s>`, the efflux into the lumen `Reff_<s>` and the loss to
            the feces `Rfeces_<s>` (`ids.lumen_amount`, ...), the amount
            absorbed `Aabs_<s>` and the gross absorbed fraction of the oral
            dose `Fa_<s>`. Readouts of the body: the dose given until the
            time by all routes of a substance `Adose_<s>` (`ids.dose_given`)
            and its fraction recovered in the urine, the feces or the breath
            `Frec_<sink>_<s>` (`ids.recovered_fraction`). A model without
            readouts has none of them.
        slow_pools: the slow (deep) pools of the tissues (`SlowPool`), one
            per substance: the species `Cslow_<s>` in the merged tissue of
            each of its organs with the exchange
            `kslow_<s>*Vti*(Kpslow_<s>*Cti_<s> - Cslow_<s>)` with the tissue
            (the default) or `kslow_<s>*Vti*(Kpslow_<s>*Cpl_<s> - Cslow_<s>)`
            with the plasma of the organ (`SlowPool.source`), or, for a
            saturable pool (`SlowPool.capacity`, `SlowPool.kd`), the mass
            action binding to its sites,
            `kslow_<s>*Vti*((Bmaxslow_<s> - Cslow_<s>)*Cti_<s>/Kdslow_<s> -
            Cslow_<s>)`; a model without them has none of their elements.
        subcellular: the subcellular compartments of the cells of the organs
            (`Subcellular`, `pkpdsim.pbpk.subcellular`): an organelle of an
            organ with its share of the cell volume, e.g. the mitochondria of
            the liver, has the compartment `Vmito = f_mito_li * Vic` in the
            organ, next to the cytosol `Vcyto`, the cell without its declared
            organelles. The species of the custom reactions of the organ are
            located in them; a model without them has none of their elements.
        plasma: the reactions of the plasma of the blood (`PlasmaReaction`,
            `pkpdsim.pbpk.plasma`): a substance which reacts in the plasma
            itself, not in a tissue - a prodrug hydrolysed by a plasma
            esterase, the thiol-disulfide exchange of a sulfhydryl drug - has
            its reaction written into the plasma of every blood pool with one
            rate law and one set of constants of the top model, `<sid>_<pool>`
            with the clearance `<sid>_k` per litre of plasma (1/min) or
            `<sid>_Vmax` and `<sid>_Km`; a model without them has none of
            their elements.
        circadian: the circadian rhythms of the physiology (`Circadian`,
            `pkpdsim.pbpk.circadian`): the clock time `CLOCK` at the start of
            a simulation and the factors `fcirc_<key>` of the rhythms over the
            day and the night; `None` (the default) for a model without them.
        pregnancy: the pregnancy of the female build (`Pregnancy`,
            `pkpdsim.pbpk.pregnancy`): the gestational age `GA`, the factors
            `fpreg_<key>` of the maternal physiology and the fetoplacental
            unit (the placenta and the fetus as compartments); `None` (the
            default) for a model without it.
        adipose: the adipose tissue, the body composition and the physiology
            of obesity (`Adipose`, `pkpdsim.pbpk.adipose`): the lean body
            weight, the body fat mass with its fraction and index and the
            visceral and subcutaneous adipose tissue, the factors
            `fobes_<key>` of overweight and obesity on the cardiac output, the
            flow fractions, the plasma proteins and the hepatic enzymes, and
            with an effect the body weight as a state which the physiology
            follows; `None` (the default) for a model without it.
        turnover: the degradation rate constants of proteins by their id
            (key of `PROTEINS`): a number or a `Value` in 1/hr with its
            source, as `[turnover]` of `database/tables/proteins.toml`, or a
            `Value` in 1/min (a fitted value of `kdeg_<protein>` with its
            uncertainty). It replaces the value of the organ in every organ
            where the protein has a turnover state
            (`<ORGAN>__kdeg_<protein>`, 1/min); a protein without it keeps
            the values of the organs.
        bile_transit: the rate constant of the transit of the bile
            (`k_bile`, 1/min), which replaces the value of
            `[bile] k_bile` of the intestine table of the species: a number,
            a `Value` with its source or a fitted value with its
            uncertainty. The table value is a choice of the library (the
            bile reaches the duodenum directly or after the gallbladder,
            which empties with the meals), so a model whose data resolve the
            transit - a biliary excretion measured in the bile or the feces,
            an enterohepatic circulation - fits it instead. `None` (the
            default) keeps the value of the table.
    """

    sid: str
    substances: Sequence[Substance]
    chemistry: Sequence[Metabolism | Transport | CustomReaction] = ()
    variants: Variants = field(default_factory=Variants)
    routes: Sequence[Route] = ()
    pd: Sequence[PDComponent] = ()
    sex: Sex = Sex.MALE
    age: bool = False
    species: Species = Species.HUMAN
    population: str = DEFAULT_POPULATION
    arm_vein: str = "pksim_default"
    dynamic: tuple[str, ...] = ()
    name: str | None = None
    notes: str | None = None
    observers: Sequence[Observer] = ()
    creators: Sequence[Creator] = ()
    parameters: Sequence[ModelParameter] = ()
    starts: Mapping[str, Q] = field(default_factory=dict)
    deltas: tuple[str, ...] = ()
    readouts: tuple[str, ...] = ()
    slow_pools: Sequence[SlowPool] = ()
    subcellular: Sequence[Subcellular] = ()
    plasma: Sequence[PlasmaReaction] = ()
    circadian: Circadian | None = None
    pregnancy: Pregnancy | None = None
    adipose: Adipose | None = None
    turnover: Mapping[str, Q] = field(default_factory=dict)
    bile_transit: Q | None = None

    def __post_init__(self) -> None:
        """Normalise the sex and the species and freeze the starts and the turnover."""
        object.__setattr__(self, "sex", as_member(Sex, self.sex, "PBPKDefinition.sex"))
        object.__setattr__(
            self, "species", as_member(Species, self.species, "PBPKDefinition.species")
        )
        object.__setattr__(self, "starts", FrozenMap(self.starts))
        object.__setattr__(self, "turnover", FrozenMap(self.turnover))

    @classmethod
    def combine(cls, *definitions: PBPKDefinition, sid: str) -> PBPKDefinition:
        """Couple the definitions of several packages into one physiology.

        The substances, the chemistry, the routes, the PD components, the
        dynamic parameters, the observers and parameters of the definitions,
        the deltas, the readouts, the slow pools, the turnover of the
        proteins and the creators are the unions of the definitions (the
        observers of the library follow from the substances), the organ
        variants are merged; there is
        one physiology, so the definitions must agree on sex, population and
        the arm vein preset. Substance ids are unique over all packages, so
        nothing is renamed: an id which two definitions define is accepted
        only if both define equal objects, compared by value (a shared
        metabolite; a fitted value which both take from their fit records,
        whose uncertainties are equal by their fields, `equal_by_value`; PD
        components are equal by the id of their model, their inputs and
        outputs; a creator is the same person when all its fields are
        equal). An
        organ variant is a requirement: an organ which a definition leaves
        out (the default organ) means no requirement, so the coupled model
        takes the variant another definition chooses (e.g. its zonated
        liver); two definitions which choose different variants of an organ
        raise.

        Args:
            *definitions: the definitions, e.g. of a drug and an inhibitor.
            sid: the id of the coupled model.

        Returns:
            The coupled definition, in the order of the definitions.

        Raises:
            ValueError: if no definition is given, the definitions differ in
                sex, population or arm vein preset, two definitions define an
                id (substance, process, route, PD component, observer,
                parameter, the slow pool of a substance, the turnover of a
                protein) differently, or
                choose different variants of an organ; naming the id.
        """
        if not definitions:
            raise ValueError(f"Combine '{sid}': no definitions given.")
        for attribute in (
            "age",
            "sex",
            "species",
            "population",
            "arm_vein",
            "circadian",
            "pregnancy",
            "adipose",
        ):
            values = {getattr(d, attribute) for d in definitions}
            if len(values) > 1:
                raise ValueError(
                    f"Combine '{sid}': the definitions differ in {attribute} "
                    f"{sorted(str(v) for v in values)}, a coupled model has one "
                    "physiology."
                )
        first = definitions[0]
        sids = ", ".join(d.sid for d in definitions)
        return cls(
            sid=sid,
            substances=_union(
                sid,
                "substance",
                (x for d in definitions for x in d.substances),
                lambda x: x.sid,
            ),
            chemistry=_union(
                sid,
                "process",
                (x for d in definitions for x in d.chemistry),
                lambda x: x.sid,
            ),
            variants=Variants(
                organs=_merge_variants(sid, [d.variants for d in definitions]),
                circulation=_merge_circulation(sid, definitions),
            ),
            routes=_union(
                sid,
                "route",
                (x for d in definitions for x in d.routes),
                lambda x: (x.kind, x.substance),
            ),
            pd=_union(
                sid,
                "PD component",
                (x for d in definitions for x in d.pd),
                lambda x: str(x.model.sid),
                "has different inputs or outputs in two definitions",
            ),
            age=first.age,
            sex=first.sex,
            species=first.species,
            population=first.population,
            circadian=first.circadian,
            pregnancy=first.pregnancy,
            adipose=first.adipose,
            arm_vein=first.arm_vein,
            dynamic=tuple(dict.fromkeys(p for d in definitions for p in d.dynamic)),
            notes=f"The coupled physiology of the definitions {sids}.",
            observers=_union(
                sid,
                "observer",
                (x for d in definitions for x in d.observers),
                lambda x: x.sid,
            ),
            creators=_creators(definitions),
            parameters=_union(
                sid,
                "parameter",
                (x for d in definitions for x in d.parameters),
                lambda x: x.sid,
            ),
            starts=dict(
                _union(
                    sid,
                    "start of the species",
                    (x for d in definitions for x in d.starts.items()),
                    lambda x: x[0],
                )
            ),
            deltas=tuple(dict.fromkeys(x for d in definitions for x in d.deltas)),
            readouts=tuple(dict.fromkeys(x for d in definitions for x in d.readouts)),
            slow_pools=_union(
                sid,
                "slow pool",
                (x for d in definitions for x in d.slow_pools),
                lambda x: x.substance,
            ),
            subcellular=_union(
                sid,
                "subcellular compartment",
                (x for d in definitions for x in d.subcellular),
                lambda x: f"{x.organelle} of {x.organ}",
            ),
            plasma=_union(
                sid,
                "plasma reaction",
                (x for d in definitions for x in d.plasma),
                lambda x: x.sid,
            ),
            turnover=dict(
                _union(
                    sid,
                    "turnover of the protein",
                    (x for d in definitions for x in d.turnover.items()),
                    lambda x: x[0],
                )
            ),
        )

    def parameter_value(self, sid: str) -> float:
        """Get the number of a constant parameter of the definition (`parameters`).

        A constant of a formulation or a dose, e.g. the factor of the
        dissolution of a prolonged release tablet, is a parameter of the
        definition, so the model and its archive carry it; the experiments
        read it here, the one place of the number, and set the parameter of
        the library from it (`f_dis_release_<s>` in the simulations of the
        prolonged release):

        ```python
        # not executed
        formulation_map = {
            "immediate release": 1.0,
            "prolonged release": DEFINITION.parameter_value("f_dis_pr_tor"),
        }
        ```

        Args:
            sid: the id of the parameter.

        Returns:
            The number in the unit of the parameter.

        Raises:
            ValueError: if the definition has no parameter of the id or its
                value is a formula, whose number only the model has.
        """
        by_sid = {p.sid: p for p in self.parameters}
        parameter = by_sid.get(sid)
        if parameter is None:
            raise ValueError(
                f"The definition '{self.sid}' has no parameter '{sid}'; its "
                f"parameters are {sorted(by_sid)}."
            )
        value = number(parameter.value)
        if value is None:
            raise ValueError(
                f"The parameter '{sid}' of the definition '{self.sid}' is a formula, "
                "whose number only the model has."
            )
        return float(value)

    def validate(self, *, symbols: bool = True) -> None:
        """Check the definition.

        The observers of the definition are checked against the top model:
        `validate` composes the model without them (`pkpdsim.pbpk.builder`;
        an element of an organ which an observer reads is exposed by the
        organ) and checks that an observer id is no id of the body nor of
        another observer, that every symbol of its formula is an id of the
        top model, an exposed element of an organ, a requested readout or
        another observer, and that the observers do not read each other in a
        cycle; an observer
        of constants only is accepted (a constant with an initial
        assignment). `compose` makes the same check on the model it composes
        and calls `validate` without it.

        Args:
            symbols: check the observers against the top model.

        Raises:
            ValueError: with all problems found, naming the offending ids.
        """
        check_circulation(self)
        problems: list[str] = []
        problems += self._check_substances()
        known = {s.sid for s in self.substances}
        problems += self._check_chemistry(known)
        problems += self._check_slow_pools(known)
        problems += self._check_subcellular()
        problems += self._check_plasma(known)
        problems += self._check_routes(known)
        problems += self._check_dynamic()
        problems += self._check_observers()
        problems += self._check_parameters()
        problems += self._check_starts()
        problems += self._check_turnover()
        problems += self._check_bile_transit()
        problems += self._check_deltas()
        problems += self._check_readouts()
        if self.population not in POPULATIONS:
            problems.append(
                f"population '{self.population}' is unknown, the populations are "
                f"{sorted(POPULATIONS)}"
            )
        presets = sorted(load("arm_vein"))
        if self.arm_vein not in presets:
            problems.append(
                f"arm_vein '{self.arm_vein}' is no preset of database/tables/arm_vein.toml, "
                f"the presets are {presets}"
            )
        if not problems and symbols and self.observers:
            # the builder imports the definition: imported on use
            from pkpdsim.pbpk.builder import observer_problems

            problems += observer_problems(self)
        if problems:
            raise ValueError(
                f"Invalid PBPK definition '{self.sid}':\n- " + "\n- ".join(problems)
            )

    def _check_observers(self) -> list[str]:
        """Check the ids and the formulas of the observers of the definition.

        Their symbols are checked against the top model by
        `pkpdsim.pbpk.builder.observer_problems`.
        """
        problems: list[str] = []
        sids = [o.sid for o in self.observers]
        twice = sorted({s for s in sids if sids.count(s) > 1})
        if twice:
            problems.append(f"duplicate observer ids: {twice}")
        for o in self.observers:
            if not SID.fullmatch(o.sid):
                problems.append(f"observer id '{o.sid}' is not an SBML SId")
            elif "__" in o.sid:
                problems.append(
                    f"observer id '{o.sid}' contains '__', the separator of the "
                    "ids of the organs in the flat model"
                )
            try:
                functions = formula_functions(o.formula)
            except ValueError as err:
                problems.append(f"observer '{o.sid}': {err}")
                continue
            if functions:
                problems.append(
                    f"observer '{o.sid}' calls {sorted(functions)}, which are no "
                    "functions of SBML L3 infix (exp, ln, piecewise, ...); the "
                    "model defines no function definitions"
                )
        return problems

    def _check_parameters(self) -> list[str]:
        """Check the ids and the units of the parameters of the definition.

        That an id is no other id of the top model nor a local id of an organ
        is checked by `compose` (`pkpdsim.pbpk.builder`).
        """
        problems: list[str] = []
        sids = [p.sid for p in self.parameters]
        twice = sorted({s for s in sids if sids.count(s) > 1})
        if twice:
            problems.append(f"duplicate parameter ids: {twice}")
        taken = _physiology_ids()
        submodels = {ids.submodel(organ) for organ in Organ}
        for p in self.parameters:
            if not SID.fullmatch(p.sid):
                problems.append(f"parameter id '{p.sid}' is not an SBML SId")
            elif "__" in p.sid:
                problems.append(
                    f"parameter id '{p.sid}' contains '__', the separator of the "
                    "ids of the organs in the flat model"
                )
            elif p.sid in taken:
                problems.append(
                    f"parameter '{p.sid}' is an id of the physiology of the library"
                )
            elif p.sid in submodels:
                problems.append(
                    f"parameter '{p.sid}' is the id of an organ submodel of the library"
                )
            problems += check_unit(f"parameter '{p.sid}'", "value", p.value, p.unit)
            problems += check_domain(f"parameter '{p.sid}'", "value", p.value, p.domain)
        return problems

    def _check_starts(self) -> list[str]:
        """Check the ids and the values of the starts of the species.

        That an id is a species of the model is checked by `compose`
        (`pkpdsim.pbpk.builder`).
        """
        problems: list[str] = []
        for sid, q in self.starts.items():
            if not SID.fullmatch(sid):
                problems.append(f"start '{sid}': the id is not an SBML SId")
                continue
            x = number(q)
            if x is not None and not x >= 0:
                problems.append(f"start '{sid}': must not be negative, got {x}")
            problems += check_unit(f"start '{sid}'", "value", q, U.mM)
        return problems

    def _check_bile_transit(self) -> list[str]:
        """Check the rate of the transit of the bile: a positive number or Value in 1/min."""
        q = self.bile_transit
        if q is None:
            return []
        where = "bile_transit"
        if isinstance(q, Formula):
            return [f"{where}: a number or a Value, not a Formula"]
        problems = check_positive(where, "k_bile", q)
        if isinstance(q, Value):
            unit = unit_text(q.unit)
            if unit != unit_text(U.per_min):
                problems.append(f"{where}: must be in 1/min, got {unit}")
        return problems

    def _check_turnover(self) -> list[str]:
        """Check the degradation rate constants of the proteins.

        A known protein which has a turnover state (a substance inactivates,
        induces or stabilises it and a process of the chemistry uses it), a
        positive number or `Value` in 1/hr, or a `Value` in 1/min; a fitted
        value with its uncertainty in 1/min, the unit of `kdeg_<protein>`.
        """
        problems: list[str] = []
        regulated = turnover_proteins(self.substances, self.chemistry)
        for protein, q in self.turnover.items():
            where = f"turnover of {protein}"
            if protein not in PROTEINS:
                problems.append(f"{where}: unknown protein '{protein}'")
                continue
            if protein not in regulated:
                problems.append(
                    f"{where}: {protein} has no turnover state, no substance "
                    "inactivates, induces or stabilises it in a process of the "
                    "chemistry"
                )
            if isinstance(q, Formula):
                problems.append(f"{where}: a number or a Value, not a Formula")
                continue
            problems += check_positive(where, "kdeg", q)
            if isinstance(q, Value):
                unit = unit_text(q.unit)
                if unit not in (unit_text(U.per_hr), unit_text(U.per_min)):
                    problems.append(f"{where}: must be in 1/hr or 1/min, got {unit}")
                elif q.uncertainties and unit != unit_text(U.per_min):
                    problems.append(
                        f"{where}: a fitted value with its uncertainty is in "
                        "1/min, the unit of kdeg_<protein>"
                    )
        return problems

    def _check_deltas(self) -> list[str]:
        """Check the ids of the deltas: SIds, each once.

        That an id is an observer of the top model and that `<id>_0` and
        `<id>_delta` are no ids of the model is checked by `compose`.
        """
        problems: list[str] = []
        twice = sorted({d for d in self.deltas if self.deltas.count(d) > 1})
        if twice:
            problems.append(f"duplicate deltas: {twice}")
        problems += [
            f"delta '{d}': the id is not an SBML SId"
            for d in self.deltas
            if not SID.fullmatch(d)
        ]
        return problems

    def _check_readouts(self) -> list[str]:
        """Check the readouts: readouts of a substance of the definition, each once.

        That the intestine can compute them (a lumen, lumen species of the
        substance, a flux) is checked by `compose`.
        """
        problems: list[str] = []
        twice = sorted({r for r in self.readouts if self.readouts.count(r) > 1})
        if twice:
            problems.append(f"duplicate readouts: {twice}")
        known = set(readout_ids(s.sid for s in self.substances)) | set(
            body_readout_ids(s.sid for s in self.substances)
        )
        problems += [
            f"readout '{r}' is no readout of the library: `Alumen_<s>`, "
            "`Rabs_<s>`, `Reff_<s>`, `Rfeces_<s>`, `Aabs_<s>` or `Fa_<s>` of the "
            "intestine, `Adose_<s>`, `Frec_urine_<s>`, `Frec_feces_<s>` or "
            "`Frec_breath_<s>` of the body, of a substance of the definition"
            for r in dict.fromkeys(self.readouts)
            if r not in known
        ]
        return problems

    def _check_substances(self) -> list[str]:
        """Check the ids and the mechanisms of the substances."""
        problems: list[str] = []
        sids = [s.sid for s in self.substances]
        duplicates = sorted({s for s in sids if sids.count(s) > 1})
        if duplicates:
            problems.append(f"duplicate substance ids: {duplicates}")
        taken = _physiology_ids()
        for s in self.substances:
            if not SID.fullmatch(s.sid):
                problems.append(f"substance id '{s.sid}' is not an SBML SId")
            if "__" in s.sid:
                problems.append(f"substance id '{s.sid}' contains '__'")
            for token in _RESERVED:
                if s.sid.startswith(f"{token}_"):
                    problems.append(
                        f"substance id '{s.sid}' starts with the reserved token "
                        f"'{token}_' of the id scheme"
                    )
            if zone := _ZONE.match(s.sid):
                problems.append(
                    f"substance id '{s.sid}' starts with the reserved zone token "
                    f"'{zone.group()}' of the id scheme"
                )
            if s.sid in taken:
                problems.append(f"substance id '{s.sid}' is an id of the physiology")
            problems += self._check_substance(s)
        return problems

    def _check_substance(self, s: Substance) -> list[str]:
        """Check the mechanisms of a substance."""
        problems: list[str] = []
        for inh in s.inhibits:
            if inh.protein not in PROTEINS:
                problems.append(
                    f"{s.sid}: unknown protein '{inh.protein}' (inhibition)"
                )
        for ind in s.induces:
            if ind.protein not in PROTEINS:
                problems.append(f"{s.sid}: unknown protein '{ind.protein}' (induction)")
        for stab in s.stabilises:
            if stab.protein not in PROTEINS:
                problems.append(
                    f"{s.sid}: unknown protein '{stab.protein}' (stabilisation)"
                )
        problems += _check_interactions(s)
        problems += check_positive(s.sid, "mr", s.mr)
        if s.binding is not None:
            problems += _in_unit_interval(s.sid, "fu", s.binding.fu, open_low=True)
        problems += _in_unit_interval(
            s.sid, "fraction_reabsorbed", s.excretion.fraction_reabsorbed
        )
        problems += _check_reabsorption(s)
        problems += _check_exhalation(s, self.species)
        if s.baseline is not None:
            problems += check_positive(s.sid, "baseline", s.baseline)
            problems += check_unit(s.sid, "baseline", s.baseline, U.mM)
        ery = s.erythrocytes
        if ery is not None:
            problems += _check_erythrocytes(s.sid, ery)
        dist = s.distribution
        if dist is not None:
            if isinstance(dist, Kp | KpMethod):
                problems += _check_distribution(s.sid, dist)
                problems += self._check_carriers(s.sid, dist)
            if isinstance(dist, Kp):
                problems += self._check_kp_coverage(s, dist)
            problems += check_kp_method(s)
            if (
                ery is not None
                and ery.mode == "kinetic"
                and dist.mode is Mode.PERFUSION
            ):
                problems.append(
                    f"{s.sid}: kinetic erythrocytes need a distribution with "
                    "exchange, not mode 'perfusion'"
                )
        return problems

    def _check_kp_coverage(self, s: Substance, dist: Kp) -> list[str]:
        """Check that a `Kp` gives every organ the substance enters a coefficient.

        Without a value every entered organ which is built needs an override,
        unless the interstitial shares give the others theirs; the shares need
        the fu as a number.
        """
        if dist.interstitial is not None:
            if s.binding is not None and isinstance(s.binding.fu, Formula):
                return [
                    f"{s.sid}: Kp interstitial needs the fu as a number, the "
                    "interstitial shares are numbers of the reference individuals"
                ]
            return []
        if dist.value is not None:
            return []
        # the builder imports the definition: imported on use
        from pkpdsim.pbpk.builder import built_organs

        try:
            organs = built_organs(self)
        except ValueError:
            return []  # the variants are refused by the build
        missing = sorted(
            organ.value
            for organ in organs
            if (dist.organs is None or organ in dist.organs)
            and organ not in dist.overrides
        )
        if missing:
            return [
                f"{s.sid}: Kp without a value needs an override of every organ it "
                f"enters (or interstitial): {missing}"
            ]
        return []

    def _check_carriers(self, sid: str, dist: Kp | KpMethod) -> list[str]:
        """Check that every organ of `carriers` has a transport of the substance."""
        carried = {
            p.organ
            for p in self.chemistry
            if isinstance(p, Transport) and p.substance == sid
        }
        missing = sorted(o.value for o in dist.carriers if o not in carried)
        if not missing:
            return []
        return [
            f"{sid}: the organs {missing} of carriers have no Transport of "
            f"'{sid}': without a passive exchange nothing would reach the cells"
        ]

    def _check_chemistry(self, known: set[str]) -> list[str]:
        """Check the processes of the chemistry."""
        problems: list[str] = []
        sids = [p.sid for p in self.chemistry]
        duplicates = sorted({s for s in sids if sids.count(s) > 1})
        if duplicates:
            problems.append(f"duplicate process ids: {duplicates}")
        by_sid = {p.sid: p for p in self.chemistry}
        custom: dict[Organ, set[str]] = {}
        for p in self.chemistry:
            if not SID.fullmatch(p.sid):
                problems.append(f"process id '{p.sid}' is not an SBML SId")
            used: list[str] = []
            if isinstance(p, Metabolism):
                used = [p.substrate, *p.products]
                problems += check_products(p)
            elif isinstance(p, Transport):
                used = [p.substance]
                problems += check_transport(p)
            else:
                problems += check_custom_parameters(
                    p, custom.setdefault(p.organ, set())
                )
                problems += check_stationary(p)
                if p.membrane is not None and p.organ is not Organ.LIVER:
                    problems.append(
                        f"{p.sid}: located in the {p.membrane.value} membrane of "
                        f"organ '{p.organ.value}', only the liver has its "
                        "membranes as compartments"
                    )
            if isinstance(p, Metabolism | Transport):
                problems += check_kinetics(p.sid, p.kinetics)
                problems += check_rate_of(p, by_sid)
            unknown = sorted(u for u in used if u not in known)
            if unknown:
                problems.append(f"{p.sid}: unknown substances {unknown}")
            if p.protein is not None and p.protein not in PROTEINS:
                problems.append(f"{p.sid}: unknown protein '{p.protein}'")
        return problems

    def _check_plasma(self, known: set[str]) -> list[str]:
        """Check the plasma reactions: each on its own, then against the chemistry.

        The id of a plasma reaction is an id of the top model, so it is no
        id of a process of an organ, whose reactions carry the prefix of
        their organ but whose constants (`<sid>_k`) do not.
        """
        problems = check_plasma_reactions(self.plasma, known)
        organs = {p.sid for p in self.chemistry}
        for r in self.plasma:
            if r.sid in organs:
                problems.append(
                    f"plasma reaction '{r.sid}': a process of the chemistry has "
                    "the same id, the constants of the two would collide"
                )
        return problems

    def _check_subcellular(self) -> list[str]:
        """Check the subcellular compartments: each on its own, their organs and their reactions.

        An organ with organelles is built by the standard organ or the
        zonated liver, which build the compartments in the cells; a custom
        reaction which names an organelle is one of the cells of an organ
        which declares it (the cytosol with any organelle).
        """
        problems = check_subcellular(self.subcellular)
        declared: dict[Organ, set[Organelle]] = {}
        for sub in self.subcellular:
            declared.setdefault(Organ(sub.organ), set()).add(Organelle(sub.organelle))
        for p in self.chemistry:
            if not isinstance(p, CustomReaction) or p.organelle is None:
                continue
            where = f"Custom reaction '{p.sid}'"
            organelles = declared.get(p.organ, set())
            if organelles:
                organelles = organelles | {Organelle.CYTOSOL}
            if p.organelle not in organelles:
                problems.append(
                    f"{where}: the organ '{p.organ.value}' has no subcellular "
                    f"compartment '{p.organelle.value}', declare it with "
                    "`PBPKDefinition.subcellular`"
                )
            if p.part is not Part.INTRACELLULAR:
                problems.append(
                    f"{where}: a reaction of an organelle is one of the cells "
                    f"(`Part.INTRACELLULAR`), not of the part '{p.part.value}'"
                )
        if problems or not self.subcellular:
            return problems
        # the builder imports the definition: imported on use
        from pkpdsim.pbpk.builder import built_organs, organ_component
        from pkpdsim.pbpk.organ import StandardOrgan
        from pkpdsim.pbpk.variants.liver_zonated import ZonatedLiver

        try:
            built = built_organs(self)
        except ValueError:
            return []  # the variants are refused by the build
        for organ in (o for o in Organ if o in declared):
            where = f"the subcellular compartments of organ '{organ.value}'"
            if organ not in built:
                problems.append(
                    f"{where}: the organ is not built, the intestine replaces it"
                )
                continue
            try:
                component = organ_component(self, organ)
            except ValueError:
                continue  # an unknown variant is refused by the build
            if not isinstance(component, StandardOrgan | ZonatedLiver):
                problems.append(
                    f"{where}: the variant '{type(component).__name__}' builds no "
                    "subcellular compartments, they are in the cells of a "
                    "standard organ or of the zonated liver"
                )
        return problems

    def _check_slow_pools(self, known: set[str]) -> list[str]:
        """Check the slow pools: each on its own, then its organs.

        Every organ of a pool is built by the standard organ (not a variant,
        not replaced by the intestine) and the substance has the merged tissue
        there (`Mode.TISSUE`, no transport of the substance in the organ),
        in whose volume `Vti` the pool lies, exchanging with its species
        `Cti_<s>` or with the plasma `Cpl_<s>` of the organ.
        """
        problems = check_slow_pools(self.slow_pools, known)
        if problems or not self.slow_pools:
            return problems
        # the builder imports the definition: imported on use
        from pkpdsim.pbpk.builder import built_organs, organ_component
        from pkpdsim.pbpk.organ import StandardOrgan
        from pkpdsim.pbpk.parts import parts_for

        try:
            built = built_organs(self)
        except ValueError:
            return []  # the variants are refused by the build
        by_sid = {s.sid: s for s in self.substances}
        for pool in self.slow_pools:
            where = f"slow pool of '{pool.substance}'"
            for organ in (o for o in Organ if o in pool.organs):
                if organ not in built:
                    problems.append(
                        f"{where}: organ '{organ.value}' is not built, the "
                        "intestine replaces it"
                    )
                    continue
                try:
                    component = organ_component(self, organ)
                except ValueError:
                    continue  # an unknown variant is refused by the build
                if not isinstance(component, StandardOrgan):
                    problems.append(
                        f"{where}: organ '{organ.value}' is the variant "
                        f"'{component.name}', the slow pool is placed in the "
                        "standard organ"
                    )
                    continue
                tissue = parts_for(by_sid[pool.substance], organ, self.chemistry).tissue
                if tissue != "merged":
                    problems.append(
                        f"{where}: organ '{organ.value}' has no merged tissue of "
                        f"the substance (its tissue is '{tissue}'), the pool "
                        "lies in the volume of the merged tissue (Mode.TISSUE, "
                        "no transport of the substance in the organ)"
                    )
        return problems

    def _check_dynamic(self) -> list[str]:
        """Check the names of the dynamic parameters.

        That they are parameters of the top model is checked by `compose`.
        """
        problems = [
            f"dynamic '{pid}' is not an SBML SId"
            for pid in self.dynamic
            if not SID.fullmatch(pid)
        ]
        twice = sorted({p for p in self.dynamic if self.dynamic.count(p) > 1})
        if twice:
            problems.append(f"dynamic names {twice} more than once")
        return problems

    def _check_routes(self, known: set[str]) -> list[str]:
        """Check the routes: their substances, and the oral route and split of an inhaled one.

        A sublingual dose splits into the part which the oral mucosa absorbs
        and the rest, which is swallowed into the oral dose state, so a
        sublingual route needs an oral route of its substance.

        An inhaled dose splits into its deposited and its swallowed fraction
        and the rest, which is the loss, so every fraction is between 0 and 1
        and a pair of numbers is at most the dose (a route which states one
        of them gets the rest of the dose as the other, see `inhaled_split`).
        A fitted fraction is checked at the value of its fit record; a
        `Formula`, which has no number before the simulation, is not checked,
        and `inhaled_split` says that the caller answers for its sum.
        """
        problems = [
            f"route {r.kind}: unknown substance '{r.substance}'"
            for r in self.routes
            if r.substance not in known
        ]
        oral = {r.substance for r in self.routes if r.kind == "oral"}
        problems += [
            f"the sublingual route of '{r.substance}' needs an oral route of "
            "that substance: the part which the oral mucosa does not absorb is "
            f"swallowed into the oral dose state '{ids.po_dose(r.substance)}'"
            for r in self.routes
            if r.kind == "sublingual" and r.substance not in oral
        ]
        for r in self.routes:
            if r.kind != "inhaled":
                continue
            if r.substance not in oral:
                problems.append(
                    f"the inhaled route of '{r.substance}' needs an oral route of "
                    "that substance: its swallowed fraction is added to the oral "
                    f"dose state '{ids.po_dose(r.substance)}'"
                )
            deposited, swallowed = (number(q) for q in inhaled_split(r))
            problems += [
                f"the inhaled route of '{r.substance}': the {what} fraction "
                f"{x} is no fraction of the dose, it must be between 0 and 1"
                for what, x in (("deposited", deposited), ("swallowed", swallowed))
                if x is not None and not 0.0 <= x <= 1.0
            ]
            if deposited is None or swallowed is None:
                continue
            if deposited + swallowed > 1 + 1e-9:
                problems.append(
                    f"the inhaled route of '{r.substance}': the deposited "
                    f"fraction {deposited} and the swallowed fraction {swallowed} "
                    "sum above the dose, which leaves a negative loss"
                )
        return problems


def _union[T](
    sid: str,
    what: str,
    items: Iterable[T],
    key: Callable[[T], Hashable],
    differs: str = "is defined differently by two definitions",
) -> list[T]:
    """The union of the items of several definitions by their id, in order.

    Two items of one id are the same item when they are equal by value
    (`equal_by_value`): a fitted value which two packages take from their
    fit records is the same value, although sbmlutils compares its
    uncertainties by identity.

    Raises:
        ValueError: if two items of one id differ, naming the id and how
            they differ (`differs`).
    """
    result: dict[Hashable, T] = {}
    for item in items:
        k = key(item)
        if k in result and not equal_by_value(result[k], item):
            name = " ".join(k) if isinstance(k, tuple) else k
            raise ValueError(f"Combine '{sid}': the {what} '{name}' {differs}.")
        result.setdefault(k, item)
    return list(result.values())


def _creators(definitions: Iterable[PBPKDefinition]) -> list[Creator]:
    """The creators of several definitions, each person once, in order.

    A sbmlutils `Creator` compares and hashes by value: two creators are the
    same person when all their fields are equal.
    """
    return list(dict.fromkeys(c for d in definitions for c in d.creators))


def _merge_circulation(
    sid: str, definitions: Sequence[PBPKDefinition]
) -> PressureFlow | None:
    """Merge compatible circulation requirements; an omitted choice adds none."""
    choices = [
        d.variants.circulation
        for d in definitions
        if d.variants.circulation is not None
    ]
    if choices and any(
        not equal_by_value(choices[0], choice) for choice in choices[1:]
    ):
        raise ValueError(
            f"Combine '{sid}': the definitions choose different circulations."
        )
    return choices[0] if choices else None


def _merge_variants(
    sid: str, variants: Sequence[Variants]
) -> dict[Organ, str | OrganComponent]:
    """The organ variants of several definitions.

    Raises:
        ValueError: if two definitions choose different variants of an organ.
    """
    merged: dict[Organ, str | OrganComponent] = {}
    for v in variants:
        for organ, choice in v.organs.items():
            if organ in merged and not equal_by_value(merged[organ], choice):
                raise ValueError(
                    f"Combine '{sid}': the definitions choose different variants "
                    f"of organ '{organ.value}'."
                )
            merged.setdefault(organ, choice)
    return merged


def _check_erythrocytes(sid: str, ery: Erythrocytes) -> list[str]:
    """Check the parameters of the erythrocytes of a substance."""
    problems = [
        *check_positive(sid, "bp", ery.bp),
        *check_positive(sid, "kbc", ery.kbc),
        *check_positive(sid, "k_exchange", ery.k_exchange),
    ]
    if problems:
        return problems
    if ery.mode == "equilibrium":
        if (ery.bp is None) == (ery.kbc is None):
            return [f"{sid}: equilibrium erythrocytes need exactly one of bp and kbc"]
        if ery.k_exchange is not None:
            return [f"{sid}: equilibrium erythrocytes have no k_exchange"]
    elif ery.kbc is None or ery.k_exchange is None:
        return [f"{sid}: kinetic erythrocytes need kbc and k_exchange"]
    elif ery.bp is not None:
        return [f"{sid}: kinetic erythrocytes have no bp"]
    return []


def _check_distribution(sid: str, dist: Kp | KpMethod) -> list[str]:
    """Check the distribution of a substance."""
    problems: list[str] = []
    entered = dist.organs
    if dist.mode in {Mode.TISSUE, Mode.PERMEABILITY} and dist.ftissue is None:
        # an organ with an exchange of its own (`ps`) has no share of ftissue
        shared = sorted(
            o.value
            for o in (entered or Organ)
            if o not in dist.ps and o not in dist.carriers
        )
        if shared:
            problems.append(
                f"{sid}: mode '{dist.mode.value}' requires ftissue for the "
                f"organs without ps: {shared}"
            )
    both = sorted(o.value for o in dist.carriers if o in dist.ps)
    if both:
        problems.append(
            f"{sid}: the organs {both} are in carriers and have a ps: the "
            "membrane of an organ of carriers has no passive exchange"
        )
    named: dict[str, Mapping[Organ, object] | frozenset[Organ]] = {
        "ps": dist.ps,
        "carriers": dist.carriers,
        "ckd_floor": dist.ckd_floor,
    }
    for organ, reason in dist.ckd_floor.items():
        if not isinstance(reason, str) or not reason.strip():
            problems.append(
                f"{sid}: ckd_floor '{organ.value}' needs the reason why the model "
                "accepts the floor of the cell partition in chronic kidney disease"
            )
    if isinstance(dist, Kp):
        named["override"] = dist.overrides
        problems += check_positive(sid, "Kp", dist.value)
        problems += check_positive(sid, "Kp interstitial", dist.interstitial)
        if dist.value is not None and dist.interstitial is not None:
            problems.append(
                f"{sid}: Kp value and interstitial exclude each other: with "
                "interstitial every organ without an override has its share, no "
                f"organ reads {ids.kp(sid)}"
            )
        for organ, value in dist.overrides.items():
            problems += check_positive(sid, f"Kp override '{organ.value}'", value)
    else:
        problems += check_positive(sid, "factor", dist.factor)
    if dist.ftissue is not None:
        problems += check_positive(sid, "ftissue", dist.ftissue)
    ps_unit = U.per_min if dist.ps_per_volume else U.l_per_min
    for organ, value in dist.ps.items():
        problems += check_positive(sid, f"ps '{organ.value}'", value)
        problems += check_unit(sid, f"ps '{organ.value}'", value, ps_unit)
    if entered is not None:
        for what, mapping in named.items():
            outside = sorted(o.value for o in mapping if o not in entered)
            if outside:
                problems.append(f"{sid}: {what} for organs not entered: {outside}")
    return problems


def _in_unit_interval(
    where: str, name: str, q: Q | None, *, open_low: bool = False
) -> list[str]:
    """Check that a number is a fraction, in (0, 1] or [0, 1]."""
    x = number(q)
    if x is None:
        return []
    low_ok = x > 0 if open_low else x >= 0
    if not (low_ok and x <= 1):
        interval = "(0, 1]" if open_low else "[0, 1]"
        return [f"{where}: {name} must be in {interval}, got {x}"]
    return []


def _check_reabsorption(s: Substance) -> list[str]:
    """Check a saturable reabsorption: of a filtrate, alone, positive constants in their units."""
    excretion = s.excretion
    saturable = excretion.reabsorption
    if saturable is None:
        return []
    where = f"{s.sid} (saturable reabsorption)"
    problems: list[str] = []
    if not excretion.urine:
        problems.append(
            f"{where}: no filtrate to reabsorb, the substance needs "
            "Excretion(urine=True)"
        )
    if number(excretion.fraction_reabsorbed) != 0:
        problems.append(
            f"{where}: the constant fraction_reabsorbed must stay 0, the "
            "reabsorption replaces it"
        )
    for name, q, unit in (
        ("threshold", saturable.threshold, U.mM),
        ("n", saturable.n, U.dimensionless),
    ):
        problems += check_positive(where, name, q)
        problems += check_unit(where, name, q, unit)
    return problems


def _check_exhalation(s: Substance, species: Species) -> list[str]:
    """Check an exhalation: one of partition and clearance, positive, in its unit.

    A partition coefficient needs the alveolar ventilation of the library,
    which is the human one, and a constant blood to plasma ratio (no kinetic
    erythrocytes).
    """
    exhalation = s.excretion.exhalation
    if exhalation is None:
        return []
    where = f"{s.sid} (exhalation)"
    if (exhalation.partition is None) is (exhalation.clearance is None):
        return [
            f"{where}: exactly one of partition (the blood to air partition "
            "coefficient of a volatile substance) and clearance (the clearance "
            "of the plasma of the lung) states the exhalation"
        ]
    problems: list[str] = []
    for name, q, unit in (
        ("partition", exhalation.partition, U.dimensionless),
        ("clearance", exhalation.clearance, U.l_per_min),
    ):
        problems += check_positive(where, name, q)
        problems += check_unit(where, name, q, unit)
    if exhalation.partition is None:
        return problems
    if species not in RESPIRATION_SPECIES:
        problems.append(
            f"{where}: a partition coefficient needs the alveolar ventilation of "
            f"the library, which the {species.value} does not have (the "
            "respiration of "
            f"{', '.join(sp.value for sp in RESPIRATION_SPECIES)}); state the "
            "clearance"
        )
    if s.erythrocytes is not None and s.erythrocytes.mode == "kinetic":
        problems.append(
            f"{where}: a partition coefficient needs a constant blood to plasma "
            "ratio, which kinetic erythrocytes do not have; give the substance "
            "erythrocytes in equilibrium or state the clearance"
        )
    return problems


def _check_interactions(s: Substance) -> list[str]:
    """Check the inhibitions, inductions and stabilisations of a substance.

    One inhibition, one induction and one stabilisation per protein (a
    mechanism-based inhibition includes the competitive part), the constants
    of the kind of the inhibition and none other, positive constants.
    """
    problems: list[str] = []
    for what, proteins in (
        ("inhibitions", [i.protein for i in s.inhibits]),
        ("inductions", [i.protein for i in s.induces]),
        ("stabilisations", [i.protein for i in s.stabilises]),
    ):
        twice = sorted({p for p in proteins if proteins.count(p) > 1})
        if twice:
            problems.append(f"{s.sid}: several {what} of {twice}")
    for inh in s.inhibits:
        where = f"{s.sid} ({inh.kind} inhibition of {inh.protein})"
        if (inh.kiu is None) is (inh.kind == "mixed"):
            problems.append(
                f"{where}: kiu is required for a mixed inhibition and only there"
            )
        if (inh.kinact is None) is (inh.kind == "mechanism"):
            problems.append(
                f"{where}: kinact is required for a mechanism-based inhibition "
                "and only there"
            )
        for name in ("ki", "kiu", "kinact"):
            problems += check_positive(where, name, getattr(inh, name))
    for ind in s.induces:
        where = f"{s.sid} (induction of {ind.protein})"
        problems += check_positive(where, "emax", ind.emax)
        problems += check_positive(where, "ec50", ind.ec50)
    for stab in s.stabilises:
        problems += check_positive(
            f"{s.sid} (stabilisation of {stab.protein})", "ki", stab.ki
        )
    return problems
