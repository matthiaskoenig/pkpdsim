"""The definition of a PBPK model: the substances, the chemistry and the choices."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, fields
from typing import dataclass_transform

from pkpdsim_core import PBPKDefinition as _NativeDefinition
from sbmlutils.factory import Creator

from pkpdsim.pbpk.adipose import Adipose
from pkpdsim.pbpk.cardiovascular import PressureFlow
from pkpdsim.pbpk.chemistry import CustomReaction, Metabolism, Transport
from pkpdsim.pbpk.circadian import Circadian
from pkpdsim.pbpk.observers import Observer
from pkpdsim.pbpk.organ import OrganComponent
from pkpdsim.pbpk.organs import Organ, as_organ_keys
from pkpdsim.pbpk.pd import PDComponent
from pkpdsim.pbpk.physiology import DEFAULT_POPULATION, Sex
from pkpdsim.pbpk.plasma import PlasmaReaction
from pkpdsim.pbpk.pregnancy import Pregnancy
from pkpdsim.pbpk.routes import Route
from pkpdsim.pbpk.slow_pool import SlowPool
from pkpdsim.pbpk.subcellular import Subcellular
from pkpdsim.pbpk.substance import Substance
from pkpdsim.sbml.values import ModelParameter, Q
from pkpdsim.species import Species

__all__ = ["PBPKDefinition", "Variants"]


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


@dataclass_transform(frozen_default=True, field_specifiers=(field,))
def _native_record[T](cls: type[T]) -> type[T]:
    """Supply dataclass metadata and equality while Rust owns construction and storage."""
    record = dataclass(cls, frozen=True, init=False)
    # A default on the Python subclass would hide the extension's read-only
    # descriptor. Keep defaults in Field metadata for replace() and inspection.
    for item in fields(record):
        if item.name in vars(record):
            delattr(record, item.name)
    return record


@_native_record
class PBPKDefinition(_NativeDefinition):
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
            `kslow_<s>*Vtissue*(Kpslow_<s>*Cti_<s> - Cslow_<s>)` with the tissue
            (the default) or `kslow_<s>*Vtissue*(Kpslow_<s>*Cpl_<s> - Cslow_<s>)`
            with the plasma of the organ (`SlowPool.source`), or, for a
            saturable pool (`SlowPool.capacity`, `SlowPool.kd`), the mass
            action binding to its sites,
            `kslow_<s>*Vtissue*((Bmaxslow_<s> - Cslow_<s>)*Cti_<s>/Kdslow_<s> -
            Cslow_<s>)`; a model without them has none of their elements.
        subcellular: the subcellular compartments of the cells of the organs
            (`Subcellular`, `pkpdsim.pbpk.subcellular`): an organelle of an
            organ with its share of the cell volume, e.g. the mitochondria of
            the liver, has the compartment `Vmito = f_mito_li * Vcell` in the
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

    sid: str = field()
    substances: Sequence[Substance] = field()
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
