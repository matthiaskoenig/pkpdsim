"""The subcellular compartments of the cells of an organ.

The cells of an organ are one compartment of the library, the intracellular
space `Vcell`, in which a substance distributes with the partition coefficient
of the whole cell. A model of the metabolism of a cell needs the organelles:
the mitochondrial pools of the gluconeogenesis and the cytosolic ones are
different pools, which carriers of the inner mitochondrial membrane couple.

`Subcellular(organ, organelle, fraction)` declares an organelle of the cells
of an organ with its share of the cell volume. The organ then has the
compartment of the organelle and the cytosol, the cell without its declared
organelles,

```
Vmito = f_mito_li * Vcell
Vcyto = Vcell - Vmito
```

with the fraction `f_<organelle>_<o>` a constant of the top model (a scan or
a fit changes it). The compartments are annotated with the term of the Gene
Ontology of the organelle (`ORGANELLES`) and lie in the cells of the organ.
The species of the library stay in `Vcell` (the whole cell, to which their
partition coefficients refer); the species which a custom reaction brings
(`CustomReaction.species`) name the compartment they are in, `Vcyto` or
`Vmito`, and a custom reaction between the two is the transport across the
membrane of the organelle (`CustomReaction.organelle` names the organelle as
the place of the reaction). A zonated liver has the compartments in every
zone (`Vmito_z1 = f_mito_li * Vcell_z1`), which the reaction of a zone reads.
"""

from collections.abc import Iterable
from dataclasses import dataclass
from enum import StrEnum

from pkpdsim.pbpk.organs import Organ, as_member
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Q, check_unit, number

__all__ = ["ORGANELLES", "Organelle", "Subcellular", "check_subcellular"]


class Organelle(StrEnum):
    """The subcellular compartments of a cell, by the token of their ids (`Vmito`)."""

    CYTOSOL = "cyto"
    MITOCHONDRION = "mito"
    ENDOPLASMIC_RETICULUM = "er"
    NUCLEUS = "nuc"
    LYSOSOME = "lys"
    PEROXISOME = "per"
    GOLGI = "golgi"


ORGANELLES: dict[Organelle, tuple[str, str]] = {
    Organelle.CYTOSOL: ("cytosol", "go/GO:0005829"),
    Organelle.MITOCHONDRION: ("mitochondrion", "go/GO:0005739"),
    Organelle.ENDOPLASMIC_RETICULUM: ("endoplasmic reticulum", "go/GO:0005783"),
    Organelle.NUCLEUS: ("nucleus", "go/GO:0005634"),
    Organelle.LYSOSOME: ("lysosome", "go/GO:0005764"),
    Organelle.PEROXISOME: ("peroxisome", "go/GO:0005777"),
    Organelle.GOLGI: ("Golgi apparatus", "go/GO:0005794"),
}
"""The name and the term of the cellular component of the Gene Ontology of an organelle."""


@dataclass(frozen=True)
class Subcellular:
    """An organelle of the cells of an organ with its share of the cell volume.

    Attributes:
        organ: the organ; a member, value or name, normalised to the `Organ`
            member in `__post_init__`.
        organelle: the organelle (`Organelle`), any but the cytosol, which is
            the cell without the declared organelles; a member, value or
            name, normalised to the member in `__post_init__`.
        fraction: the volume of the organelle per volume of the cells of the
            organ (dimensionless, in (0, 1)), `f_<organelle>_<o>`: a number,
            a `Value` with its source or a `Formula`.
    """

    organ: Organ | str
    organelle: Organelle | str
    fraction: Q

    def __post_init__(self) -> None:
        """Normalise the organ and the organelle to their enum members."""
        object.__setattr__(
            self, "organ", as_member(Organ, self.organ, "Subcellular.organ")
        )
        object.__setattr__(
            self,
            "organelle",
            as_member(Organelle, self.organelle, "Subcellular.organelle"),
        )


def check_subcellular(declared: Iterable[Subcellular]) -> list[str]:
    """Check the subcellular compartments of a definition, each on its own and per organ.

    No cytosol (it is the rest of the cell), an organelle once per organ, a
    fraction in (0, 1) without unit, and the organelles of an organ together
    less than the cell.

    Args:
        declared: the subcellular compartments.

    Returns:
        The problems, naming the organ and the organelle.
    """
    problems: list[str] = []
    seen: set[tuple[Organ | str, Organelle | str]] = set()
    total: dict[Organ | str, float] = {}
    for sub in declared:
        name = ORGANELLES[Organelle(sub.organelle)][0]
        where = f"subcellular compartment '{name}' of organ '{Organ(sub.organ).value}'"
        if sub.organelle is Organelle.CYTOSOL:
            problems.append(
                f"{where}: the cytosol is the cell without its declared organelles "
                "(`Vcyto`), it is not declared"
            )
            continue
        if (sub.organ, sub.organelle) in seen:
            problems.append(f"{where}: declared twice")
        seen.add((sub.organ, sub.organelle))
        problems += check_unit(where, "fraction", sub.fraction, U.dimensionless)
        x = number(sub.fraction)
        if x is None:
            continue
        if not 0 < x < 1:
            problems.append(f"{where}: fraction must be in (0, 1), got {x}")
        total[sub.organ] = total.get(sub.organ, 0.0) + x
    problems += [
        f"the subcellular compartments of organ '{Organ(organ).value}' take "
        f"{x:g} of the cell volume, which leaves no cytosol"
        for organ, x in total.items()
        if x >= 1
    ]
    return problems
