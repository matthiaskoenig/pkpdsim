"""Substances and how the body treats them: binding, erythrocytes, distribution."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Literal

from sbmlutils.metadata import BQB

from pkpdsim.pbpk.organs import Organ, as_member, as_organ_keys, as_organs
from pkpdsim.pbpk.proteins import Induction, Inhibition, Stabilisation
from pkpdsim.sbml.values import (
    DIFFUSION_UNITS,
    Formula,
    Q,
    Value,
    check_literals,
    number,
    unit_text,
)

__all__ = [
    "Binding",
    "Erythrocytes",
    "Excretion",
    "Exhalation",
    "Kp",
    "KpMethod",
    "Mode",
    "Substance",
    "ThresholdReabsorption",
]


@dataclass(frozen=True)
class Binding:
    """The binding to plasma proteins.

    Attributes:
        fu: the fraction unbound in plasma of the reference individual.
        dynamic: the fraction unbound as an expression, for a substance whose
            binding changes during a simulation - a drug which induces or
            displaces its binding protein, the sex hormone binding globulin
            of a contraceptive. `fu` is then the reference value, which the
            partition coefficients and the scaling of the impairments use,
            and the expression drives `fu_<s>` itself. It reads the
            parameters of the top model, so what makes it change must be one
            of them: a parameter of the definition which a PD component
            writes, or one of `PBPKDefinition.dynamic`.
        protein: the binding protein.
        ckd: whether the CKD factor of the binding acts on the fu of the
            substance (the CKD profile of albumin or alpha-1-acid
            glycoprotein, `fimp_albumin_ckd`, `fimp_agp_ckd`; the binding
            capacity `fimp_plasma_protein` for an unknown protein); `False`
            for a substance whose binding is measured unchanged in renal
            impairment (fu then follows only the factor of its binding
            protein).
    """

    fu: Q
    protein: Literal["albumin", "agp", "unknown"] = "unknown"
    ckd: bool = True
    dynamic: Formula | None = None

    def __post_init__(self) -> None:
        """Check the protein against its choices."""
        check_literals(self)


@dataclass(frozen=True)
class Erythrocytes:
    """The distribution into the erythrocytes.

    Attributes:
        mode: `equilibrium` (instantaneous, given by `bp` or `kbc`) or
            `kinetic` (explicit blood cell species with exchange rates).
        bp: the blood to plasma ratio (equilibrium).
        kbc: the blood cell to plasma coefficient (equilibrium or kinetic).
        k_exchange: the exchange rate between plasma and blood cells (kinetic).
    """

    mode: Literal["equilibrium", "kinetic"]
    bp: Q | None = None
    kbc: Q | None = None
    k_exchange: Q | None = None

    def __post_init__(self) -> None:
        """Check the mode against its choices."""
        check_literals(self)


class Mode(StrEnum):
    """How a substance is exchanged between plasma and tissue."""

    PERFUSION = "perfusion"
    """Flow-limited: the tissue is in equilibrium with the blood leaving it."""
    TISSUE = "tissue"
    """Merged tissue with finite exchange `PS * fu * (Cpl - Cti/Kp)`."""
    PERMEABILITY = "permeability"
    """Interstitial and intracellular space with a permeability each."""


@dataclass(frozen=True, kw_only=True)
class _Exchange:
    """What the Kp and the Kp method share.

    The mode, the organs of `organs` and the keys of `ps` may be given as
    members, their values or their names (`"tissue"`, `"li"`, `"liver"`): they
    are normalised to the members, anything else raises a `ValueError`.

    Attributes:
        organs: the organs the substance enters, all if `None` (a set,
            frozenset, list or tuple of organs, kept as frozenset).
        mode: the exchange between plasma and tissue.
        ftissue: the whole-body exchange (l/min), required for the modes
            `TISSUE` and `PERMEABILITY` when an entered organ has no `ps` of
            its own; an organ has the share
            `ftissue * Vtissue_o / Vti_total_ref` (reference tissue volume), and it
            multiplies `fu*(Cpl - Cti/Kp)`, so its values differ from the
            `ftissue` of the hand-written models.
        ps: the exchange of single organs instead of the share of
            `ftissue`, per litre of organ (1/min) by default; a transporter of
            a substance in mode `PERFUSION` gives the organ the full form,
            which needs `ps={organ: ...}` (or `ftissue`). The other organs
            of a substance in mode `PERFUSION` have no exchange, so a `ps`
            of one of them is refused by the validation.
        ps_per_volume: the values of `ps` are per litre of organ (the
            default), so an organ has the exchange `kps * V<o>` and follows
            the organ of the individual, as the share of `ftissue` and a
            `FirstOrder` per volume do; `False` keeps the exchange of the whole
            organ (l/min), which does not scale with the organ volume.
        carriers: the organs in which the membrane of the cells lets the
            substance pass by its carriers only (glucose, lactate, an ion):
            the organ has the interstitium and the cells of the substance
            (the full form) without a passive exchange between them, `PS_<s>`
            of the organ is 0, and every flux across the membrane is a
            `Transport` of the substance in the organ, which the organ needs
            at least one of. The organ takes no share of `ftissue` and has no
            `ps`; its Kp still sets the partition of the cells
            (`K_cell_pls_<s>`), on which the carriers act. A set, frozenset,
            list or tuple of organs, kept as frozenset.
        ckd_floor: the organs of the full form whose intracellular coefficient
            the model accepts floored at `K_CELL_FLOOR` at the fu of chronic
            kidney disease, with the reason (`distribution.kp_floor_stages`):
            the build does not warn for them (`KCellFloorWarning`) and writes
            the reason and the stages into the notes of `K_cell_pls_<s>` of
            the organ. Keys as in `ps`; a reason must not be empty.
    """

    organs: frozenset[Organ] | None = None
    mode: Mode = Mode.TISSUE
    ftissue: Q | None = None
    ps: Mapping[Organ, Q] = field(default_factory=dict)
    ps_per_volume: bool = True
    carriers: frozenset[Organ] = frozenset()
    ckd_floor: Mapping[Organ, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        """Normalise the mode, the organs and the keys of `ps` and `ckd_floor` to enum members."""
        name = type(self).__name__
        object.__setattr__(self, "mode", as_member(Mode, self.mode, f"{name}.mode"))
        if self.organs is not None:
            object.__setattr__(self, "organs", as_organs(self.organs, f"{name}.organs"))
        object.__setattr__(self, "ps", as_organ_keys(self.ps, f"{name}.ps"))
        object.__setattr__(
            self, "carriers", as_organs(self.carriers, f"{name}.carriers")
        )
        object.__setattr__(
            self, "ckd_floor", as_organ_keys(self.ckd_floor, f"{name}.ckd_floor")
        )


@dataclass(frozen=True)
class Kp(_Exchange):
    """A tissue to plasma coefficient of the whole tissue.

    Every organ the substance enters has the coefficient of its override, else
    the scale of `interstitial` times its interstitial share, else `value`.

    Attributes:
        value: the coefficient of the substance, `Kp_<s>`; `None` when every
            organ the substance enters has an override or `interstitial` is
            set (no `Kp_<s>` then; a value with `interstitial` is refused, no
            organ would read it).
        overrides: the coefficients of single organs, by `Organ` member, value
            or name (normalised to `Organ` members).
        interstitial: the scale of the interstitial share, the extracellular
            distribution of a substance which reaches the interstitial fluid
            and not the cells (a contrast agent, a marker of the extracellular
            volume, a highly bound acid): every organ without an override has
            `Kp_<o>_<s> = fKp_<s> * share`, the share
            `f_int*K_int_pls(fu)/(1 - f_vas)` of the organ at the fu of the
            substance and the fractions of the reference individual of the sex
            of the build (`distribution.interstitial_share`, the lower bound
            `check_kp` sets), so a female build has the female share. The scale is the parameter `fKp_<s>`: a
            number, a `Value` (fitted, `fitted(FITS.parameter("fKp_<s>"))`) or
            a `Formula`. `None` (the default) creates no `fKp_<s>`.
    """

    value: Q | None = None
    overrides: Mapping[Organ, Q] = field(default_factory=dict)
    interstitial: Q | None = None

    def __post_init__(self) -> None:
        """Normalise the organs, and the keys of `ps` and `overrides`."""
        super().__post_init__()
        object.__setattr__(
            self, "overrides", as_organ_keys(self.overrides, "Kp.overrides")
        )


@dataclass(frozen=True)
class KpMethod(_Exchange):
    """The tissue to plasma coefficients from a calculation method.

    Attributes:
        method: `rodgers_rowland` or `berezhkovskiy` (the Poulin and Theil
            method with the correction for protein binding in water).
        logp: the log10 of the octanol:water partition coefficient.
        pka: the pKa values. Use (acidic, basic) for an ordinary ampholyte
            (acidic > basic) or a zwitterion (acidic < basic).
        compound: the type of the compound. An `ampholyte` has a neutral
            reference species and a cation and anion.
        factor: a factor on all coefficients.
    """

    method: Literal["rodgers_rowland", "berezhkovskiy"]
    logp: float
    pka: tuple[float, ...]
    compound: Literal["neutral", "acid", "base", "zwitterion", "ampholyte"]
    factor: Q = 1.0

    def __post_init__(self) -> None:
        """Normalise as `Kp` does and check method and compound."""
        super().__post_init__()
        check_literals(self)


@dataclass(frozen=True)
class ThresholdReabsorption:
    """A reabsorption of the filtered load up to a renal threshold.

    The reabsorbed fraction of the filtrate at the plasma concentration `C`,
    `1/(1 + (fu*C/threshold)^n)^(1/n)`, of the unbound (filtered)
    concentration `fu*C`: the reabsorption `fu*GFR*C/(1 + (fu*C/threshold)^n)^(1/n)`
    takes almost all of a filtrate below the threshold and approaches the
    transport maximum `GFR*threshold` above it, and it never exceeds the
    filtration `fu*GFR*C` (the fraction is at most 1). `n` sets how sharp the
    threshold is: far below it the excreted fraction of the filtrate is about
    `(fu*C/threshold)^n/n`. The law of the reabsorption of creatine with its
    renal threshold (`CRREABS` of the creatinine model).

    Attributes:
        threshold: the renal threshold, a concentration of the filtrate (mM),
            `reab_threshold_<s>`.
        n: the sharpness of the threshold (dimensionless), `reab_n_<s>`.
    """

    threshold: Q
    n: Q


@dataclass(frozen=True)
class Exhalation:
    """The exhalation of a substance with the breath, in the lung.

    The plasma leaving the lung loses the substance into the exhaled air with
    the clearance `CLexh_<s>` (l/min), `J_exh_<s> = CLexh_<s> * Cpl_<s>` into
    the amount `Abreath_<s>`: the lung is one well-stirred compartment, so at
    its steady state the plasma leaving it is `Q*C_in/(Q + CLexh)` of the
    plasma entering it (per carrier of the blood flow), the equation of the
    gas exchange of the inhalation models. Exactly one of the two states the
    clearance:

    - `partition`, a volatile substance: the alveolar air is in equilibrium
      with the blood leaving the lung and the alveolar ventilation `Qalv`
      carries it out, a clearance of the blood of `Qalv/Kba_<s>` and of the
      plasma of `CLexh_<s> = Qalv * BP / Kba_<s>` with the blood to plasma
      ratio of the substance (`BP_<s>` with erythrocytes in equilibrium,
      `1 - HCT` without erythrocytes).
    - `clearance`, the clearance of the plasma itself: of a tracer of an
      endogenous gas, which is exhaled with the production of the gas at the
      enrichment of the gas in the plasma, the production over the
      concentration of the unlabelled gas, e.g. of 13C-CO2
      `Formula("P_CO2 / CO2_pl", U.l_per_min)` with the CO2 production
      `P_CO2` of the library and the total CO2 of the plasma of the model.

    The two are one law: the production of an endogenous gas is the alveolar
    ventilation times its alveolar concentration, so `P/C = Qalv/Kba` with
    the blood to air ratio of the gas.

    Attributes:
        partition: the blood to air partition coefficient (dimensionless),
            `Kba_<s>`.
        clearance: the clearance of the plasma of the lung by the exhalation
            (l/min), `CLexh_<s>`.
    """

    partition: Q | None = None
    clearance: Q | None = None


@dataclass(frozen=True)
class Excretion:
    """The excretion which is not a process of the chemistry.

    Attributes:
        urine: glomerular filtration `fu*GFR`.
        fraction_reabsorbed: the constant fraction of the filtrate which is
            reabsorbed, `f_reabsorbed_<s>`.
        reabsorption: a reabsorption which depends on the plasma
            concentration instead of the constant fraction (`ThresholdReabsorption`), `None`
            for the constant fraction; with it `fraction_reabsorbed` stays 0
            and the substance has no `f_reabsorbed_<s>`.
        exhalation: the exhalation with the breath in the lung
            (`Exhalation`), `None` for a substance which is not exhaled.
    """

    urine: bool = False
    fraction_reabsorbed: Q = 0.0
    reabsorption: ThresholdReabsorption | None = None
    exhalation: Exhalation | None = None


@dataclass(frozen=True)
class Substance:
    """A substance of the model.

    Attributes:
        sid: the short id, unique over all models (metabolites take the
            prefix of the parent, `api_m2`).
        name: the name.
        mr: the molecular weight (g/mole).
        annotations: the annotations (ChEBI, PubChem, NCIT).
        binding: the plasma protein binding, `None` is fu = 1.
        erythrocytes: the distribution into erythrocytes, `None` is none.
        distribution: the distribution into tissues, `None` is vascular only.
        excretion: the excretion.
        inhibits: the inhibitions of proteins by the substance.
        induces: the inductions of proteins by the substance.
        stabilises: the stabilisations of proteins by the substance (the
            protection of a protein from its degradation).
        baseline: the plasma concentration (mM) of an endogenous substance at
            the start, `baseline_<s>`; `None` starts every species at 0.
            Every plasma species starts at it, every other species of the
            blood and the tissue at the equilibrium of its exchange with
            plasma (e.g. `Kp*baseline` in the merged tissue), the lumen, the
            tubule and the sinks at 0. A `Formula` may read the parameters of
            the top model and the observers of the definition (a production
            over a clearance), not what changes during the simulation.
        diffusion: the aqueous diffusion coefficient, a `Value` in an area per
            time (`DIFFUSION_UNITS`); `None` derives it from the molar mass
            (`pkpdsim.zonation.transport`).
    """

    sid: str
    name: str
    mr: Q
    annotations: list[tuple[BQB, str]] = field(default_factory=list)
    binding: Binding | None = None
    erythrocytes: Erythrocytes | None = None
    distribution: Kp | KpMethod | None = None
    excretion: Excretion = field(default_factory=Excretion)
    inhibits: tuple[Inhibition, ...] = ()
    induces: tuple[Induction, ...] = ()
    stabilises: tuple[Stabilisation, ...] = ()
    baseline: Q | None = None
    diffusion: Value | None = None

    def __post_init__(self) -> None:
        """Check that the diffusion is a positive area per time."""
        d = self.diffusion
        if d is None:
            return
        if not isinstance(d, Value) or unit_text(d.unit) not in DIFFUSION_UNITS:
            raise ValueError(
                f"{self.sid}: diffusion must be a Value in an area per time "
                f"({', '.join(DIFFUSION_UNITS)}), got {d!r}"
            )
        if not (number(d) or 0.0) > 0.0:
            raise ValueError(f"{self.sid}: diffusion must be positive, got {d.value}")
