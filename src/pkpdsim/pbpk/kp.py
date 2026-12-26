"""The tissue to plasma coefficients of the Kp methods.

A Kp method computes the whole-tissue (interstitial + intracellular) to
plasma coefficient of every organ when the model is built (`KpMethod` of a
substance). The builder writes one `Kp_<o>_<s>` per organ, an initial
assignment `fKp_<s> * value` with the factor `fKp_<s>` of the method, so that a
fit scales every coefficient at once.

Berezhkovskiy (2004), modifying Poulin and Theil, predicts whole-tissue
Kp as a ratio of tissue and plasma capacities (Utsey 2020, Eqs. 2a and 2b).
Each capacity is `P * (f_nl + 0.3*f_ph) + 0.7*f_ph + f_water/fu`.
The unbound fraction scales the water term alone. The published comparison
uses octanol P for lean tissues and the oil distribution coefficient at pH
7.4 for adipose. The two methods have separate tissue composition tables.
Both use the same ionisation convention for multiple pKa values.

Rodgers & Rowland (Rodgers, Leahy & Rowland 2005 for moderate-to-strong bases,
Rodgers & Rowland 2006 for acids, very weak bases, neutrals and zwitterions)
predict the tissue to unbound plasma coefficient `Kpu` (`Kp = Kpu * fu`) in the
form stated by Yau 2020 (eqs. 1 to 5), from the composition of
`database/tables/tissue_composition.toml`:

- moderate-to-strong bases (a basic pKa >= 7), electrostatic binding to the
  acidic phospholipids `AP` of the tissue (eq. 1),
  `Kpu = X*f_iw/Y + f_ew + (P*f_nl + (0.3*P + 0.7)*f_np)/Y + Ka_AP*AP*(X - 1)/Y`,
  with the affinity from the erythrocytes (eqs. 3, 5),
  `Kpu_bc = (HCT - 1 + BP)/(fu*HCT)`,
  `Ka_AP = (Kpu_bc - X_bc*f_iw_bc/Y - (P*f_nl_bc + (0.3*P + 0.7)*f_np_bc)/Y)
  * Y/(AP_bc*(X_bc - 1))`;
- acids, very weak bases and zwitterions (albumin) and neutrals
  (lipoproteins), binding to the extracellular protein `PR` (eqs. 2, 4),
  `Kpu = X*f_iw/Y + f_ew + (P*f_nl + (0.3*P + 0.7)*f_np)/Y + Ka_PR*[PR]_T`,
  `Ka_PR*[PR]_T = (1/fu - 1 - (P*f_nl_p + (0.3*P + 0.7)*f_np_p)/Y) * [PR]_T/[PR]_P`;
- `P` is the octanol:water partition coefficient, the vegetable oil:water one
  `log P_vo:w = 1.115*log P - 1.35` in the lipid terms of adipose; `X` and `Y`
  are the ionisation terms of intracellular water and plasma, `1 + 10^(pKa -
  pH)` for a base, `1 + 10^(pH - pKa)` for an acid, 1 for a neutral; a
  negative affinity is set to zero (Yau 2020, citing Rodgers & Rowland 2006).

Choices of the library (not verified against the 2005/2006 papers, which were
not accessible): several pKa of an acid or a base give the ionisation of
successive dissociation, `1 + 10^(pH - pKa1) + 10^(2*pH - pKa1 - pKa2)` for an
acid (pKa ascending) and `1 + 10^(pKa1 - pH) + 10^(pKa1 + pKa2 - 2*pH)` for a
base (pKa descending); a zwitterion (`pka = (acidic, basic)`) has `1 + 10^(pH -
pKa_acid) + 10^(pKa_base - pH)` and binds to the acidic phospholipids if its
basic pKa is >= 7, to albumin otherwise.

For an ordinary ampholyte (acidic pKa > basic pKa), the two pKa values
describe the cation, neutral species and anion in order of increasing pH.
The ratios to the neutral species are `10^(pKa_basic - pH)`, 1 and
`10^(pH - pKa_acidic)`. The neutral species is the reference for logP.
See the sildenafil example in PMID 18068319. Applying the same binding
threshold to this class is an extrapolation. In the strong-base branch,
only the cation binds to acidic phospholipids.

The method applies the rat tissue composition to human tissues (Rodgers &
Rowland 2007, Coutinho 2024; the acidic phospholipids and the erythrocytes
of Utsey 2020); the inputs are the substance's reference `fu`
(`Binding.fu`), its blood to plasma ratio (`Erythrocytes.bp`, or `1 - HCT +
HCT*kbc`) and the reference hematocrit of the sex. The coefficients are
numbers of the build: a change of `fu` by an impairment (the binding factor of
`pkpdsim.pbpk.impairment`) or of the hematocrit does not recompute them.

A limitation of the full form (`Mode.PERMEABILITY`): its interstitium binds
the substance as `K_int_pls` of Schmitt 2008 (`pkpdsim.pbpk.distribution`),
not as the albumin ratio of Rodgers & Rowland. For a highly bound, hydrophilic
acid (e.g. fu 0.01, pKa 4, logP 1) the Kp of adipose (albumin ratio 0.049)
lies below the interstitial share, the full form would need `K_cell_pls <= 0`
and the build refuses it (`distribution.check_kp`); such a substance uses the
merged tissue or the perfusion-limited organ.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache
from typing import Any

import pkpdsim_core

from pkpdsim.pbpk.data import load
from pkpdsim.pbpk.organs import Organ
from pkpdsim.pbpk.physiology import Sex, reference_hematocrit
from pkpdsim.pbpk.substance import KpMethod, Substance
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Formula, Q, Value
from pkpdsim.species import Species

__all__ = [
    "AP_PKA",
    "Composition",
    "berezhkovskiy",
    "binds_phospholipids",
    "blood_to_plasma",
    "check_kp_method",
    "composition",
    "kp_sources",
    "kp_values",
    "rodgers_rowland",
]

AP_PKA = pkpdsim_core.AP_PKA
"""A base with a pKa at or above it binds to the acidic phospholipids (Yau 2020)."""

_KEYS = ("f_ew", "f_iw", "f_nl", "f_np", "albumin", "lipoprotein", "ap")
_UNITS = {"dimensionless", "mg/g"}


@dataclass(frozen=True)
class Composition:
    """The composition of a tissue of the Rodgers & Rowland method.

    Attributes:
        tissue: the tissue of `database/tables/tissue_composition.toml`.
        f_ew: the fractional volume of extracellular water.
        f_iw: the fractional volume of intracellular water.
        f_nl: the fractional volume of neutral lipids.
        f_np: the fractional volume of neutral phospholipids.
        albumin: the tissue to plasma ratio of albumin.
        lipoprotein: the tissue to plasma ratio of lipoproteins.
        ap: the acidic phospholipids (mg/g tissue).
        sources: the keys of the sources of the numbers.
    """

    tissue: str
    f_ew: float
    f_iw: float
    f_nl: float
    f_np: float
    albumin: float
    lipoprotein: float
    ap: float
    sources: tuple[str, ...] = ()


def _number(table: Mapping[str, Any], key: str) -> float:
    """A number of the composition file.

    Raises:
        ValueError: if its unit is not one of the file.
    """
    entry = table[key]
    if entry["unit"] not in _UNITS:
        raise ValueError(
            f"tissue_composition.toml: '{key}' has the unit '{entry['unit']}', "
            f"not one of {sorted(_UNITS)}."
        )
    return float(entry["value"])


@cache
def _data() -> dict[str, Any]:
    """The content of `database/tables/tissue_composition.toml`."""
    return load("tissue_composition")


@cache
def _compositions() -> dict[str, Composition]:
    """The compositions of the tissues by name."""
    found: dict[str, Composition] = {}
    for tissue, table in _data()["tissues"].items():
        found[tissue] = Composition(
            tissue,
            **{key: _number(table, key) for key in _KEYS},
            sources=tuple(dict.fromkeys(e["source"] for e in table.values())),
        )
    return found


def composition(organ: Organ) -> Composition:
    """Get the composition of the tissue of an organ.

    Args:
        organ: the organ.

    Returns:
        The composition of its tissue, a surrogate tissue for an organ
        without data of its own (`[organs]` of the data file).
    """
    return _compositions()[_data()["organs"][organ.value]["tissue"]]


def kp_sources(organ: Organ, method: KpMethod | None = None) -> tuple[str, ...]:
    """Get the source keys of a predicted Kp.

    Args:
        organ: the organ.
        method: the Kp method, Rodgers and Rowland by default.

    Returns:
        Sources for the equations, composition and tissue mapping.
    """
    choices = ["ModelChoice"] if method and method.compound == "ampholyte" else []
    if method is not None and method.method == "berezhkovskiy":
        keys = ["Berezhkovskiy2004", "Utsey2020"]
        if organ == Organ.ADIPOSE:
            keys.append("Yau2020")
        if organ == Organ.GONADS:
            keys.append("ModelChoice")
        return tuple(dict.fromkeys(keys + choices))
    data = _data()
    keys = [
        "Yau2020",
        *composition(organ).sources,
        data["organs"][organ.value]["source"],
    ]
    for section in ("plasma", "intracellular", "erythrocytes", "adipose"):
        keys += [e["source"] for e in data[section].values()]
    return tuple(dict.fromkeys(keys + choices))


def _coefficients(
    method: KpMethod,
    tissues: list[Composition],
    fu: float,
    bp: float | None,
    hct: float,
) -> list[float]:
    """Evaluate all tissues with a single reference individual and binding affinity."""
    data = _data()
    constants = {
        f"{section}_{key}": _number(data[section], key)
        for section in ("plasma", "intracellular", "erythrocytes")
        for key in data[section]
    }
    for key in ("vo_slope", "vo_intercept"):
        constants[key] = _number(data["adipose"], key)
    return pkpdsim_core.rodgers_rowland(
        method.compound, method.logp, method.pka, fu, bp, hct, tissues, constants
    )


def binds_phospholipids(method: KpMethod) -> bool:
    """Whether a substance binds to the acidic phospholipids (eq. 1 of Yau 2020).

    Args:
        method: the Kp method of the substance.

    Returns:
        True in the Rodgers and Rowland method for a base, zwitterion
        or ordinary ampholyte with a basic pKa of at least 7.
    """
    return pkpdsim_core.binds_phospholipids(method.compound, method.logp, method.pka)


@cache
def _berezhkovskiy_data() -> dict[str, Any]:
    """The tissue and plasma fractions from the comparison in Utsey 2020."""
    return load("berezhkovskiy")


def _tissue_key(organ: Organ) -> str:
    """Use muscle for gonads, the same surrogate as for Rodgers and Rowland."""
    return Organ.MUSCLE.value if organ == Organ.GONADS else organ.value


def _berezhkovskiy_coefficients(
    method: KpMethod, organs: list[Organ], fu: float
) -> list[float]:
    """Evaluate the requested tissues together against the same reference plasma."""
    data = _berezhkovskiy_data()
    fractions = data["fractions"]
    tissues = [
        (organ == Organ.ADIPOSE, fractions[_tissue_key(organ)]["value"])
        for organ in organs
    ]
    reference = _data()
    constants = {
        "plasma_ph": _number(reference["plasma"], "ph"),
        "vo_slope": _number(reference["adipose"], "vo_slope"),
        "vo_intercept": _number(reference["adipose"], "vo_intercept"),
        "binding_ratio": _number(data["reference"], "binding_ratio"),
    }
    return pkpdsim_core.berezhkovskiy(
        method.compound,
        method.logp,
        method.pka,
        fu,
        tissues,
        fractions["plasma"]["value"],
        constants,
    )


def berezhkovskiy(method: KpMethod, organ: Organ, fu: float) -> float:
    """Predict whole-tissue to plasma Kp by the modified Poulin and Theil method.

    Args:
        method: the compound type, octanol logP and pKa values.
        organ: the organ for the fractions in `berezhkovskiy.toml`.
        fu: the reference fraction unbound to plasma proteins.

    Returns:
        The coefficient before multiplication by the fitted factor.

    Raises:
        ValueError: for an invalid unbound fraction or chemical input.
    """
    return _berezhkovskiy_coefficients(method, [organ], fu)[0]


def rodgers_rowland(
    substance: KpMethod,
    organ: Organ,
    fu: float,
    bp: float | None,
    hct: float,
    *,
    tissue: Composition | None = None,
) -> float:
    """Get the whole-tissue to plasma coefficient of Rodgers & Rowland.

    Args:
        substance: the Kp method of the substance (logP, pKa, compound).
        organ: the organ.
        fu: the fraction unbound in plasma.
        bp: the blood to plasma ratio, required for a substance which binds to
            the acidic phospholipids.
        hct: the hematocrit.
        tissue: the composition, the tissue of the organ by default.

    Returns:
        `Kp = Kpu * fu`, without the factor of the method.

    Raises:
        ValueError: for invalid chemical inputs or a missing blood to plasma
            ratio when the substance binds to acidic phospholipids.
    """
    return _coefficients(substance, [tissue or composition(organ)], fu, bp, hct)[0]


def _number_of(q: Q) -> float:
    """The number of a plain float or a `Value`.

    Raises:
        TypeError: for a `Formula`, which has no number before the simulation.
    """
    if isinstance(q, Formula):
        raise TypeError(f"The formula `{q.expression}` has no number.")
    return q.value if isinstance(q, Value) else q


def blood_to_plasma(substance: Substance, hct: float) -> float | None:
    """Get the blood to plasma ratio of a substance at a hematocrit.

    Args:
        substance: the substance.
        hct: the hematocrit.

    Returns:
        `bp` of the erythrocytes, `1 - HCT + HCT*kbc` of a blood cell to plasma
        coefficient, `None` without erythrocyte distribution.
    """
    ery = substance.erythrocytes
    if ery is None:
        return None
    if ery.bp is not None:
        return _number_of(ery.bp)
    if ery.kbc is not None:
        return 1.0 - hct + hct * _number_of(ery.kbc)
    return None


def kp_values(
    substance: Substance, sex: Sex, species: Species = Species.HUMAN
) -> dict[Organ, Value]:
    """Get the coefficients of the Kp method of a substance for the organs it enters.

    Args:
        substance: the substance, with a `KpMethod` as distribution.
        sex: the sex of the model, whose reference hematocrit enters the
            affinity of a base to the acidic phospholipids.
        species: the species of the model (its reference hematocrit).

    Returns:
        The whole-tissue to plasma coefficient of every organ the substance
        enters, without the factor of the method, with its inputs as notes.

    Raises:
        ValueError: if the distribution of the substance is no Kp method.
    """
    method = substance.distribution
    if not isinstance(method, KpMethod):
        raise ValueError(f"{substance.sid}: the distribution is no Kp method.")
    fu = _number_of(substance.binding.fu) if substance.binding is not None else 1.0
    organs = [o for o in Organ if method.organs is None or o in method.organs]
    assumption = (
        " Ordinary ampholyte with a neutral reference species (PMID 18068319)."
        " Tissue binding is an extrapolation."
        if method.compound == "ampholyte"
        else ""
    )
    if method.method == "berezhkovskiy":
        coefficients = _berezhkovskiy_coefficients(method, organs, fu)
        return {
            organ: Value(
                kp,
                U.dimensionless,
                "Berezhkovskiy2004",
                f"Berezhkovskiy Kp of {organ.name.lower()} (Utsey 2020, "
                f"Eq. 2{'b' if organ == Organ.ADIPOSE else 'a'}, "
                f"PKSim_tissue_comp_PT_Berez.csv, row "
                f"{_berezhkovskiy_data()['fractions'][_tissue_key(organ)]['notes']}). "
                f"{method.compound}, logP {method.logp}, pKa {list(method.pka)}, "
                f"reference fu {fu}. Changes in fu during simulation do not "
                f"recompute this coefficient.{assumption}",
            )
            for organ, kp in zip(organs, coefficients, strict=True)
        }
    hct = reference_hematocrit(sex, species=species)
    bp = blood_to_plasma(substance, hct)
    binding = (
        "acidic phospholipids"
        if binds_phospholipids(method)
        else ("lipoproteins" if method.compound == "neutral" else "albumin")
    )
    values: dict[Organ, Value] = {}
    tissues = [composition(organ) for organ in organs]
    coefficients = _coefficients(method, tissues, fu, bp, hct)
    for organ, tissue, kp in zip(organs, tissues, coefficients, strict=True):
        values[organ] = Value(
            kp,
            U.dimensionless,
            "Yau2020",
            f"Rodgers & Rowland Kp of the tissue '{tissue.tissue}' ({method.compound}, "
            f"binding to {binding}): logP {method.logp}, pKa {list(method.pka)}, "
            f"fu {fu}, BP {bp}, HCT {hct} ({sex.value} reference individual). "
            "The reference fu: an impairment which changes fu or HCT does not "
            f"recompute the coefficient.{assumption}",
        )
    return values


def check_kp_method(substance: Substance) -> list[str]:
    """Check the Kp method of a substance.

    Args:
        substance: the substance.

    Returns:
        The problems: the number of pKa values of the compound type, a missing
        blood to plasma ratio of a substance which binds to the acidic
        phospholipids.
    """
    method = substance.distribution
    if not isinstance(method, KpMethod):
        return []
    sid = substance.sid
    problems: list[str] = []
    ery = substance.erythrocytes if method.method == "rodgers_rowland" else None
    numbers = {
        "fu": substance.binding.fu if substance.binding is not None else None,
        "bp": ery.bp if ery is not None else None,
        "kbc": ery.kbc if ery is not None else None,
    }
    formulas = sorted(k for k, q in numbers.items() if isinstance(q, Formula))
    if formulas:
        problems.append(
            f"{sid}: the Kp method computes with {formulas}, they must be numbers, "
            "not formulas"
        )
    try:
        binds = binds_phospholipids(method)
    except ValueError as exc:
        problems.append(f"{sid}: {exc}")
        return problems
    if (
        not problems
        and method.method == "rodgers_rowland"
        and binds
        and (ery is None or (ery.bp is None and ery.kbc is None))
    ):
        problems.append(
            f"{sid}: Rodgers & Rowland needs the blood to plasma ratio of a base "
            "with pKa >= 7 (the affinity to the acidic phospholipids follows from "
            "the erythrocytes, Rodgers, Leahy & Rowland 2005): give "
            "Erythrocytes(bp=...) or a kbc"
        )
    return problems
