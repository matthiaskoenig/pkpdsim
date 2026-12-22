"""The annotation of every element the library creates (#63).

Every generator annotates an element when it creates it, with
`annotate(element, kind, ...)`: the kind names what the element is (an organ
volume, the plasma of an organ, a metabolism) and selects one row of the
table `KINDS`, which holds its SBO term and its ontology terms. The context
of the element adds the terms of where it is: the organ (UBERON and the
compartment terms of `pkpdsim.annotations`, the PBPKO compartment), the
blood pool, the lumen segment, the protein of a process (UniProt, NCIT) and
the substance of a species (the annotations of its specification).

The PBPKO terms are those of the pinned pymetadata (`PBPKO`): a kind gives
its PBPKO term, and an organ-specific term (`VOLUME_OF_LIVER`) where PBPKO
has one for the organ. Where PBPKO has no term, the kind takes the nearest
broader PBPKO term and names the missing one (`requested`); every missing
term is listed in `docs/pbpk/annotation.md` ("terms requested upstream",
`requested_terms`).

Every resource of a collection which identifiers.org registers is written
in the `collection/term` of `pkpdsim.annotations`: `uberon/UBERON:0002107`,
`uniprot/P08684`. identifiers.org does not register PBPKO, so a PBPKO term
is the url which resolves it, `PBPKO.<name>.url` of pymetadata:
`https://bioregistry.io/PBPKO:00558`.

The qualifiers: `BQB.IS` for what the element is (the PBPKO term, the kind's
terms, the protein of a process, the substance of a species); the location
is `BQB.IS_PART_OF` for a compartment, `BQB.IS_PROPERTY_OF` for a parameter
and `BQB.OCCURS_IN` for a reaction; a parameter of a protein (activity,
inhibition constant) is `BQB.IS_PROPERTY_OF` the protein.

The annotations which every library of pkpdsim writes, the initial assignment
of a constant (`initial_assignment`) and the taxon of a build (`TAXA`), are
the SBML writing kit's (`pkpdsim.sbml.annotation`).

`annotate`, `KINDS` and the places (`ORGANS`, `POOLS`, `SEGMENTS`, `SITES`)
stay here, and on purpose. `annotate` is called by this library only: the
zonation engine and the machine perfusion library write their own
annotations and take `initial_assignment` and `TAXA` from the kit. And the
PBPKO term of a kind is resolved through the vocabulary of this library,
`_resolve` over the organ, the blood pool and the tokens of a `_Place`.
Moving the table down would mean a registry which this library fills with its
kinds and a hook which it fills with its resolver - machinery for one
registrant, and a rewrite of the function whose output is the byte-pinned
SBML of `tests/pbpk/data`.

The condition under which it should move: a **second** library of pkpdsim
needs `annotate`. Then `Kind`, `_Place` and the registry belong in
`pkpdsim.sbml.annotation`, every library registering its kinds and the
resolver of a place, and this module keeps the PBPK rows and the PBPK
resolver. Until then the smaller shape is the right one.
"""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from pymetadata.ontologies.pbpko import PBPKO
from sbmlsim.domains import DOMAIN, Domain
from sbmlutils.factory import (
    Compartment,
    Reaction,
    Sbase,
    Species,
)
from sbmlutils.metadata import BQB, SBO

from pkpdsim.annotations import compartments as _compartments
from pkpdsim.pbpk.organs import Organ, Pool
from pkpdsim.pbpk.proteins import PROTEINS
from pkpdsim.pbpk.substance import Mode, Substance
from pkpdsim.sbml.annotation import TAXA
from pkpdsim.sbml.domains import (
    BOOLEAN,
    FRACTION,
    NONNEGATIVE,
    REAL,
    domain_uncertainty,
)
from pkpdsim.species import Species as BuildSpecies

__all__ = [
    "KINDS",
    "Kind",
    "Term",
    "annotate",
    "model_annotations",
    "pbpko",
    "requested_terms",
]

Term = tuple[BQB, str]
"""An annotation: the qualifier and the resource, `collection/term`."""


def pbpko(name: str) -> str:
    """Get the resource of a term of the pinned PBPKO by its name.

    Args:
        name: the name of the term in the pymetadata enum, `LIVER_COMPARTMENT`.

    Returns:
        The url which resolves the term (`OntologyTerm.url`),
        `https://bioregistry.io/PBPKO:00558`: identifiers.org does not
        register PBPKO, so the url is the one of bioregistry.io.

    Raises:
        AttributeError: if PBPKO has no term of the name.
    """
    return getattr(PBPKO, name).url


def _has(name: str) -> bool:
    """Check whether the pinned PBPKO has a term of the name."""
    return hasattr(PBPKO, name)


# --- the organs, pools and segments ----------------------------------------


@dataclass(frozen=True)
class _Place:
    """The terms of a place: an organ, a blood pool or a lumen segment.

    Attributes:
        label: the name of the place in the requested terms.
        terms: the terms of the place (`pkpdsim.annotations`).
        compartment: the PBPKO compartment of the place, `None` if PBPKO has
            none.
        tokens: the tokens of the place in the names of the organ-specific
            PBPKO terms (`VOLUME_OF_{token}`), the first one PBPKO has is
            taken; none for no such terms.
    """

    label: str
    terms: tuple[Term, ...]
    compartment: str | None
    tokens: tuple[str, ...] = ()


def _location_terms(key: str) -> tuple[Term, ...]:
    """The terms of where a compartment of `pkpdsim.annotations` is, not of what it is.

    The blood pools and the veins of `pkpdsim.annotations` are plasma
    (`BQB.IS`) which is part of a vessel (`BQB.IS_PART_OF`); the place of an
    element in a pool is the vessel, the kind of the element says whether it
    is plasma.
    """
    return tuple(t for t in _compartments[key] if t[0] is BQB.IS_PART_OF)


def _organ(
    key: str, label: str, tokens: tuple[str, ...], compartment: str | None
) -> _Place:
    """An organ, its terms from the compartments of `pkpdsim.annotations`."""
    return _Place(
        label=label,
        terms=tuple(_compartments[key]),
        compartment=compartment,
        tokens=tokens,
    )


ORGANS: dict[Organ, _Place] = {
    Organ.LUNG: _organ("lu", "lung", ("LUNG",), "LUNG_COMPARTMENT"),
    Organ.HEART: _organ("he", "heart", ("HEART",), "HEART_COMPARTMENT"),
    Organ.BRAIN: _organ("br", "brain", ("BRAIN",), "BRAIN_COMPARTMENT"),
    Organ.LIVER: _organ("li", "liver", ("LIVER",), "LIVER_COMPARTMENT"),
    Organ.KIDNEY: _organ("ki", "kidney", ("KIDNEY",), "KIDNEY_COMPARTMENT"),
    Organ.STOMACH: _organ("stomach", "stomach", ("STOMACH",), "STOMACH_COMPARTMENT"),
    Organ.SMALL_INTESTINE: _organ(
        "si",
        "small intestine",
        ("SMALL_INTESTINE", "INTESTINE"),
        "SMALL_INTESTINE_COMPARTMENT",
    ),
    Organ.LARGE_INTESTINE: _organ(
        "la",
        "large intestine",
        ("LARGE_INTESTINE", "INTESTINE"),
        "LARGE_INTESTINE_COMPARTMENT",
    ),
    Organ.SPLEEN: _organ("sp", "spleen", ("SPLEEN",), "SPLEEN_COMPARTMENT"),
    Organ.PANCREAS: _organ("pa", "pancreas", ("PANCREAS",), "PANCREAS_COMPARTMENT"),
    Organ.MUSCLE: _organ("mu", "muscle", ("MUSCLE",), "MUSCLE_COMPARTMENT"),
    Organ.SKIN: _organ("sk", "skin", ("SKIN",), "SKIN_COMPARTMENT"),
    Organ.ADIPOSE: _organ("ad", "adipose", ("FAT",), "ADIPOSE_COMPARTMENT"),
    Organ.BONE: _organ("bo", "bone", ("BONE",), None),
    Organ.GONADS: _organ("go", "gonads", ("GONAD",), "GONAD_COMPARTMENT"),
}
"""The terms of the organs; the PBPKO token of adipose tissue is `FAT`, the
intestines take the terms of the intestine where PBPKO has none of their own
(`MAXIMUM_RATE_IN_INTESTINE`); PBPKO has no compartment of the bone (only of
the bone marrow)."""

POOLS: dict[Pool, _Place] = {
    Pool.ARTERIAL: _Place(
        "arterial blood",
        ((BQB.IS_PART_OF, "uberon/UBERON:0013755"), *_location_terms("ar")),
        "ARTERIAL_BLOOD_COMPARTMENT",
    ),
    Pool.VENOUS: _Place(
        "venous blood",
        ((BQB.IS_PART_OF, "uberon/UBERON:0013756"), *_location_terms("ve")),
        "VENOUS_BLOOD_COMPARTMENT",
    ),
    Pool.PORTAL: _Place(
        "portal vein blood",
        ((BQB.IS_PART_OF, "uberon/UBERON:0002017"), *_location_terms("po")),
        None,
    ),
}
"""The terms of the blood pools; PBPKO has no compartment of the portal vein."""

SEGMENTS: dict[str, _Place] = {
    "st": _Place("stomach", tuple(_compartments["stomach"]), "STOMACH_COMPARTMENT"),
    "du": _Place("duodenum", tuple(_compartments["duodenum"]), "DUODENUM_COMPARTMENT"),
    "jej1": _Place(
        "upper jejunum", tuple(_compartments["jejunum"]), "JEJUNUM_COMPARTMENT"
    ),
    "jej2": _Place(
        "lower jejunum", tuple(_compartments["jejunum"]), "JEJUNUM_COMPARTMENT"
    ),
    "ile1": _Place("upper ileum", tuple(_compartments["ileum"]), "ILEUM_COMPARTMENT"),
    "ile2": _Place("lower ileum", tuple(_compartments["ileum"]), "ILEUM_COMPARTMENT"),
    "cae": _Place("caecum", tuple(_compartments["caecum"]), "CECUM_COMPARTMENT"),
    "asc": _Place(
        "ascending colon",
        tuple(_compartments["ascending colon"]),
        "ASCENDING_COLON_COMPARTMENT",
    ),
    "tra": _Place(
        "transverse colon",
        tuple(_compartments["transverse colon"]),
        "TRANSVERSE_COLON_COMPARTMENT",
    ),
    "des": _Place(
        "descending colon",
        tuple(_compartments["descending colon"]),
        "DESCENDING_COLON_COMPARTMENT",
    ),
    "sig": _Place(
        "sigmoid colon",
        tuple(_compartments["sigmoid colon"]),
        "SIGMOID_COLON_COMPARTMENT",
    ),
    "rec": _Place("rectum", tuple(_compartments["rectum"]), "RECTUM_COMPARTMENT"),
    "pt": _Place(
        "proximal tubule",
        tuple(_compartments["proximal tubule"]),
        "PROXIMAL_TUBULE_COMPARTMENT",
    ),
    "lh": _Place(
        "loop of Henle",
        tuple(_compartments["loop of Henle"]),
        "LOOP_OF_HENLE_COMPARTMENT",
    ),
    "dt": _Place(
        "distal tubule",
        tuple(_compartments["distal tubule"]),
        "DISTAL_TUBULE_COMPARTMENT",
    ),
    "cd": _Place(
        "collecting duct",
        tuple(_compartments["collecting duct"]),
        "COLLECTING_DUCT_COMPARTMENT",
    ),
}
"""The terms of the lumen segments of the intestine and of the tubule of the
nephron kidney, by their id token."""

SITES: dict[str, _Place] = {
    "hepatic_vein": _Place(
        "hepatic vein",
        (*_location_terms("hv"), (BQB.IS_PART_OF, "uberon/UBERON:0001143")),
        None,
    ),
    "arm_vein": _Place("arm vein", _location_terms("fov"), None),
}
"""The terms of the sampling sites of the observers which are no blood pool."""


# --- the kinds -------------------------------------------------------------


@dataclass(frozen=True)
class Kind:
    """What an element is: its SBO term and its ontology terms.

    Attributes:
        sbo: the SBO term, `None` keeps the SBO term of the element.
        pbpko: the name of the PBPKO term, the broader term where PBPKO has
            no term for the kind (`requested`), `None` for no PBPKO term.
        organ: the name of the organ-specific PBPKO term with `{}` for the
            token of the organ (`VOLUME_OF_{}`), which replaces `pbpko`
            where PBPKO has it.
        pools: the PBPKO term of the kind by blood pool, which replaces
            `pbpko`.
        terms: further terms of the kind (`BQB.IS`, other ontologies).
        requested: the PBPKO term which is missing, if `pbpko` is a broader
            term.
        per_organ: the organ-specific terms which PBPKO lacks are requested
            for every organ (the physiology), not only where PBPKO has some
            (the kinetics of the processes, `MICHAELIS_CONSTANT__LIVER`).
        is_place: the element is the place itself (the whole organ of a
            flow-limited organ), so the terms of the place are `BQB.IS`.
        domain: the values the model accepts for an element of the kind (an
            interval, and whether every real number in it, the integers or
            the two truth values), written as its `domain` uncertainty.
            `None` for a kind whose element holds no number (a reaction) and for the two kinds
            of a constant the model states itself (`definition_parameter`,
            `custom_parameter`), whose `ModelParameter` states its own.
    """

    sbo: str | None
    pbpko: str | None
    organ: str | None = None
    pools: Mapping[Pool, str] = field(default_factory=dict)
    terms: tuple[Term, ...] = ()
    requested: str | None = None
    per_organ: bool = True
    is_place: bool = False
    domain: Domain | None = None


_PHYS = "PHYSIOLOGICAL_PARAMETER"
_BIOCHEM = "BIOCHEMICAL_PARAMETER"
_MISC = "MISCELLANEOUS_PARAMETER"
_P = SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER
_C = SBO.PHYSICAL_COMPARTMENT
_SPECIES = SBO.SIMPLE_CHEMICAL
_T = SBO.TRANSPORT_REACTION
_PLASMA = tuple(_compartments["plasma"])
_IV_ROUTE: Term = (
    BQB.IS_PROPERTY_OF,
    "ncit/C38276",  # intravenous route of administration
)
_IV_BOLUS: tuple[Term, ...] = (
    (BQB.IS_PROPERTY_OF, pbpko("INTRAVENOUS_BOLUS_EXPOSURE")),
    _IV_ROUTE,
)
_IV_INFUSION: tuple[Term, ...] = (
    (BQB.IS_PROPERTY_OF, pbpko("INTRAVENOUS_INFUSION_EXPOSURE")),
    _IV_ROUTE,
)
_BLOOD_CELLS: tuple[Term, ...] = ((BQB.IS, "cl/CL:0000232"),)  # erythrocyte


@dataclass(frozen=True)
class _DepotRoute:
    """The terms of a depot route: its exposure, its route and the site of its depot.

    Attributes:
        exposure: the PBPKO exposure of the route, `None` if PBPKO has none.
        route: the NCIT route of administration.
        site: the anatomical site of the depot (UBERON).
        label: the name of the route in the requested terms.
    """

    exposure: str | None
    route: str
    site: str
    label: str


_DEPOT_ROUTES: dict[str, _DepotRoute] = {
    "im": _DepotRoute(
        "INTRAMUSCULAR_EXPOSURE",
        "ncit/C28161",  # intramuscular route of administration
        "uberon/UBERON:0001134",  # skeletal muscle tissue
        "intramuscular",
    ),
    "sc": _DepotRoute(
        "SUBCUTANEOUS_EXPOSURE",
        "ncit/C38299",  # subcutaneous route of administration
        "uberon/UBERON:0002072",  # hypodermis
        "subcutaneous",
    ),
    "rectal": _DepotRoute(
        None,
        "ncit/C38295",  # rectal route of administration
        "uberon/UBERON:0001052",  # rectum
        "rectal",
    ),
    "inhaled": _DepotRoute(
        "INHALATION_EXPOSURE",
        "ncit/C38216",  # respiratory (inhalation) route of administration
        "uberon/UBERON:0002048",  # lung
        "inhaled",
    ),
    "transdermal": _DepotRoute(
        None,
        "ncit/C38305",  # transdermal route of administration
        "uberon/UBERON:0002097",  # skin of body
        "transdermal",
    ),
    "vaginal": _DepotRoute(
        None,
        "ncit/C38313",  # vaginal route of administration
        "uberon/UBERON:0000996",  # vagina
        "vaginal",
    ),
    "sublingual": _DepotRoute(
        None,
        "ncit/C38300",  # sublingual route of administration
        "uberon/UBERON:0001723",  # tongue
        "sublingual",
    ),
}
"""The depot routes by the kind of `Route`."""

_DEVICE_ROUTES = frozenset({"transdermal", "vaginal"})
"""The depot routes of a device, which releases at a rate while it is worn
(`pkpdsim.pbpk.routes.DEVICE`): they have no dose state, so no application
time, and they carry the nominal release of the device instead."""


def _depot_kinds() -> dict[str, Kind]:
    """The kinds of the elements of the depot routes, `<what>_<route kind>`.

    The parameters and the species are properties of the route (`BQB.IS_PROPERTY_OF`
    its exposure and NCIT route), the reactions are part of it
    (`BQB.IS_PART_OF`), the compartment of the depots is part of its site.
    """
    kinds: dict[str, Kind] = {}
    for key, r in _DEPOT_ROUTES.items():
        exposure = (
            pbpko(r.exposure) if r.exposure is not None else pbpko("ROUTE_OF_EXPOSURE")
        )
        # a route without its exposure in PBPKO is a version of the broader term
        prop = (
            (BQB.IS_PROPERTY_OF if r.exposure else BQB.IS_VERSION_OF, exposure),
            (BQB.IS_PROPERTY_OF, r.route),
        )
        part = (
            (BQB.IS_PART_OF if r.exposure else BQB.IS_VERSION_OF, exposure),
            (BQB.IS_PART_OF, r.route),
        )
        requested = None if r.exposure else f"{r.label} exposure"
        kinds |= {
            f"depot_site_{key}": Kind(
                _C,
                "COMPARTMENT",
                terms=((BQB.IS_PART_OF, r.site),),
                requested=f"{r.label} depot compartment",
                domain=NONNEGATIVE,
            ),
            f"depot_amount_{key}": Kind(
                _SPECIES,
                "AMOUNT_OF_COMPOUND_IN_COMPARTMENT",
                terms=prop,
                domain=NONNEGATIVE,
            ),
            **(
                {}
                if key in _DEVICE_ROUTES
                else {
                    f"depot_time_{key}": Kind(
                        _P,
                        "PARAMETER",
                        terms=prop,
                        requested="application time of a depot dose",
                        domain=NONNEGATIVE,
                    )
                }
            ),
            f"depot_rate_{key}": Kind(
                SBO.FORWARD_RATE_CONSTANT,
                "ABSORPTION_RATE_CONSTANT",
                terms=prop,
                domain=NONNEGATIVE,
            ),
            f"depot_fraction_{key}": Kind(
                _P, "UPTAKE_FRACTION_TO_BLOOD", terms=prop, domain=FRACTION
            ),
            f"depot_application_{key}": Kind(_T, None, terms=part, requested=requested),
            **(
                {
                    f"device_release_{key}": Kind(
                        _P,
                        None,
                        terms=prop,
                        requested=("nominal release rate of a drug delivery device"),
                        domain=NONNEGATIVE,
                    )
                }
                if key in _DEVICE_ROUTES
                else {}
            ),
            f"depot_absorption_{key}": Kind(_T, "ABSORPTION", terms=part),
            f"depot_loss_{key}": (
                Kind(_T, "FECAL_EXCRETION", terms=part)
                if key == "rectal"
                else Kind(
                    SBO.DEGRADATION,
                    None,
                    terms=part,
                    requested="loss of a depot dose at the site of the injection",
                )
            ),
        }
        if key != "rectal":
            # the sink of a depot dose which is not absorbed; a rectal dose
            # which is lost leaves with the feces (`depot_loss_rectal`)
            kinds[f"depot_loss_amount_{key}"] = Kind(
                _SPECIES,
                "AMOUNT_OF_COMPOUND_IN_COMPARTMENT",
                terms=prop,
                requested="cumulative amount of a depot dose which is not absorbed",
                domain=NONNEGATIVE,
            )
    return kinds


_DISEASES: dict[str, Term] = {
    "cirrhosis": (BQB.IS_PROPERTY_OF, "ncit/C2951"),  # cirrhosis
    "child_pugh": (BQB.IS, "ncit/C121007"),  # Child-Pugh clinical classification
    "ckd": (BQB.IS_PROPERTY_OF, "ncit/C80078"),  # chronic kidney disease
    "heart_failure": (BQB.IS_PROPERTY_OF, "ncit/C50577"),  # heart failure
    "cancer": (BQB.IS_PROPERTY_OF, "ncit/C9305"),  # malignant neoplasm
}

KINDS: dict[str, Kind] = {
    # compartments
    "plasma": Kind(
        _C,
        "PLASMA_COMPARTMENT",
        pools={
            Pool.ARTERIAL: "ARTERIAL_PLASMA",
            Pool.VENOUS: "VENOUS_PLASMA_COMPARTMENT",
        },
        terms=_PLASMA,
        domain=NONNEGATIVE,
    ),
    "blood_cells": Kind(
        _C, "RED_BLOOD_CELL_COMPARTMENT", terms=_BLOOD_CELLS, domain=NONNEGATIVE
    ),
    "capacity": Kind(
        SBO.IMPLICIT_COMPARTMENT,
        "COMPARTMENT",
        terms=((BQB.IS_VERSION_OF, pbpko("BLOOD_COMPARTMENT")),),
        requested="plasma-equivalent capacity of the blood (volume times BP)",
        domain=NONNEGATIVE,
    ),
    "organ": Kind(_C, "COMPARTMENT", is_place=True, domain=NONNEGATIVE),
    "tissue": Kind(
        _C,
        "COMPARTMENT",
        terms=((BQB.IS, "uberon/UBERON:0000479"),),  # tissue
        requested="tissue compartment (interstitial and intracellular space)",
        domain=NONNEGATIVE,
    ),
    "interstitial": Kind(
        _C,
        "COMPARTMENT",
        terms=(
            (BQB.IS, "uberon/UBERON:0000913"),  # interstitial fluid
            (BQB.IS, "ncit/C120839"),  # interstitial fluid
        ),
        requested="interstitial compartment",
        domain=NONNEGATIVE,
    ),
    "intracellular": Kind(
        _C,
        "COMPARTMENT",
        organ="{}_INTRACELLULAR_COMPARTMENT",
        terms=((BQB.IS, "go/GO:0005622"),),  # intracellular anatomical structure
        requested="intracellular space compartment",
        per_organ=False,
        domain=NONNEGATIVE,
    ),
    # an organelle of the cells of an organ or their cytosol; the term of the
    # Gene Ontology of the organelle is on the compartment itself
    "organelle": Kind(
        _C,
        "COMPARTMENT",
        requested="subcellular compartment of the cells of an organ",
        per_organ=False,
        domain=NONNEGATIVE,
    ),
    "basolateral_membrane": Kind(
        _C,
        "COMPARTMENT",
        terms=tuple(_compartments["basolateral"]),
        requested="basolateral membrane compartment",
        domain=NONNEGATIVE,
    ),
    "apical_membrane": Kind(
        _C,
        "COMPARTMENT",
        terms=tuple(_compartments["apical"]),
        requested="apical membrane compartment",
        domain=NONNEGATIVE,
    ),
    "urine": Kind(
        _C, "URINE_COMPARTMENT", terms=tuple(_compartments["urine"]), domain=NONNEGATIVE
    ),
    "feces": Kind(
        _C, "FECES_COMPARTMENT", terms=tuple(_compartments["feces"]), domain=NONNEGATIVE
    ),
    # the exhaled air which left the body, not the alveolar air of PBPKO
    "breath": Kind(
        _C,
        "EXCRETA_COMPARTMENT",
        terms=tuple(_compartments["breath"]),
        requested="exhaled air compartment",
        domain=NONNEGATIVE,
    ),
    "remodelled_tissue": Kind(
        SBO.IMPLICIT_COMPARTMENT,
        "COMPARTMENT",
        requested="compartment of the tissue a liver lobe has lost",
        domain=NONNEGATIVE,
    ),
    "bile": Kind(
        _C, "BILE_COMPARTMENT", terms=tuple(_compartments["bi"]), domain=NONNEGATIVE
    ),
    "lumen": Kind(
        _C,
        "GUT_LUMEN_COMPARTMENT",
        terms=tuple(_compartments["gu_lumen"]),
        domain=NONNEGATIVE,
    ),
    "mucosa": Kind(
        _C,
        "COMPARTMENT",
        terms=(
            (BQB.IS, "uberon/UBERON:0001242"),  # intestinal mucosa
            (BQB.IS_PART_OF, pbpko("INTESTINAL_TISSUE_COMPARTMENT")),
        ),
        requested="intestinal mucosa compartment (enterocytes)",
        domain=NONNEGATIVE,
    ),
    "gut_wall": Kind(
        _C,
        "COMPARTMENT",
        terms=((BQB.IS_PART_OF, pbpko("INTESTINAL_TISSUE_COMPARTMENT")),),
        requested="intestinal tissue compartment without the mucosa",
        domain=NONNEGATIVE,
    ),
    "tubule": Kind(_C, "FILTRATE_COMPARTMENT", domain=NONNEGATIVE),
    # covariates and the body
    "body_weight": Kind(_P, "BODYWEIGHT", domain=NONNEGATIVE),
    # REAL: the change of the body weight over its start, negative for a loss
    "body_weight_change": Kind(_P, "BODYWEIGHT", domain=REAL),
    "height": Kind(_P, "HEIGHT", domain=NONNEGATIVE),
    "age": Kind(_P, "AGE_IN_PBPK_MODEL", domain=NONNEGATIVE),
    "bmi": Kind(_P, "BODY_MASS_INDEX", domain=NONNEGATIVE),
    "bsa": Kind(
        _P, "SURFACE_AREA", terms=((BQB.IS, "ncit/C25157"),), domain=NONNEGATIVE
    ),
    "lean_mass": Kind(
        _P,
        _PHYS,
        terms=((BQB.IS, "ncit/C71258"),),
        requested="fat-free mass",
        domain=NONNEGATIVE,
    ),
    "scaling_factor": Kind(
        _P, _PHYS, requested="covariate scaling factor", domain=NONNEGATIVE
    ),
    "organ_mass": Kind(
        _P,
        _PHYS,
        organ="{}_MASS",
        requested="mass of organ",
        per_organ=False,
        domain=NONNEGATIVE,
    ),
    "organ_volume": Kind(
        _P, "VOLUME_OF_COMPARTMENT", organ="VOLUME_OF_{}", domain=NONNEGATIVE
    ),
    "blood_volume": Kind(_P, "VOLUME_OF_BLOOD", domain=NONNEGATIVE),
    "pool_volume": Kind(
        _P,
        "VOLUME_OF_COMPARTMENT",
        pools={
            Pool.ARTERIAL: "ARTERIAL_VOLUME",
            Pool.VENOUS: "VENOUS_VOLUME",
            Pool.PORTAL: "VOLUME_OF_PORTAL_VEIN",
        },
        domain=NONNEGATIVE,
    ),
    "pool_fraction": Kind(
        _P,
        _PHYS,
        requested="fraction of the blood volume in a blood pool",
        domain=FRACTION,
    ),
    "vascular_fraction": Kind(_P, "VOLUME_FRACTION_OF_BLOOD", domain=FRACTION),
    "interstitial_fraction": Kind(
        _P, _PHYS, requested="interstitial volume fraction of an organ", domain=FRACTION
    ),
    "tissue_volume": Kind(_P, "VOLUME_OF_COMPARTMENT", domain=NONNEGATIVE),
    "zone_fraction": Kind(
        _P, _PHYS, requested="volume fraction of a zone of the liver", domain=FRACTION
    ),
    # the lobes of the liver, perfused in parallel
    "lobe_volume": Kind(
        _P,
        "VOLUME_OF_COMPARTMENT",
        requested="volume of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "lobe_fraction": Kind(
        _P,
        _PHYS,
        requested="volume fraction of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "lobe_supply_fraction": Kind(
        _P,
        "FRACTION_OF_BLOOD_FLOW_TO_A_COMPARTMENT",
        requested="fraction of the hepatic blood flow to a lobe of the liver",
        domain=FRACTION,
    ),
    "lobe_flow": Kind(
        _P,
        "BLOOD_FLOW_RATE_TO_COMPARTMENT",
        requested="blood flow to a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "lobe_perfusion": Kind(
        _P,
        _PHYS,
        requested="blood flow per volume of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    # REAL: positive is hypertrophy of the lobe, negative atrophy
    "lobe_growth": Kind(
        _P,
        _PHYS,
        requested="rate of change of the volume of a lobe of the liver "
        "(positive hypertrophy, negative atrophy)",
        domain=REAL,
    ),
    "remodelling_time": Kind(
        _P,
        _PHYS,
        requested="time constant of the remodelling of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "lobe_patency": Kind(
        _P,
        _PHYS,
        requested="patency of a vascular branch of a lobe of the liver "
        "(1 open, 0 ligated)",
        domain=FRACTION,
    ),
    "lobe_present": Kind(
        _P,
        _PHYS,
        requested="presence of a lobe of the liver (1 in place, 0 resected)",
        domain=BOOLEAN,
    ),
    "resected_fraction": Kind(
        _P,
        _PHYS,
        requested="share of the liver which a resection removed",
        domain=FRACTION,
    ),
    "remnant_fraction": Kind(
        _P,
        _PHYS,
        requested="share of the liver which is left after a resection",
        domain=NONNEGATIVE,
    ),
    "lobe_pressure": Kind(
        _P,
        _PHYS,
        requested="blood pressure in the sinusoids of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "lobe_resistance": Kind(
        _P,
        _PHYS,
        requested="vascular resistance of a branch of a lobe of the liver",
        domain=NONNEGATIVE,
    ),
    "buffer_response": Kind(
        _P,
        _PHYS,
        requested="gain of the hepatic arterial buffer response",
        domain=NONNEGATIVE,
    ),
    "hematocrit": Kind(
        _P,
        "VOLUME_FRACTION_OF_RED_BLOOD_CELLS",
        terms=((BQB.IS_PROPERTY_OF, "uberon/UBERON:0000178"),),  # blood
        domain=FRACTION,
    ),
    "cardiac_output": Kind(_P, "CARDIAC_OUTPUT_RATE", domain=NONNEGATIVE),
    "flow_fraction": Kind(
        _P,
        "FRACTION_OF_BLOOD_FLOW_TO_A_COMPARTMENT",
        organ="FRACTION_OF_BLOOD_FLOW_TO_{}",
        domain=FRACTION,
    ),
    "organ_flow": Kind(
        _P,
        "BLOOD_FLOW_RATE_TO_COMPARTMENT",
        organ="BLOOD_FLOW_RATE_TO_{}",
        domain=NONNEGATIVE,
    ),
    "hepatic_artery_flow": Kind(
        _P,
        "BLOOD_FLOW_RATE_TO_COMPARTMENT",
        requested="hepatic artery blood flow",
        domain=NONNEGATIVE,
    ),
    "portal_flow": Kind(_P, "BLOOD_FLOW_RATE_TO_PORTAL_VEIN", domain=NONNEGATIVE),
    "hepatic_flow": Kind(_P, "HEPATIC_VEIN_BLOOD_FLOW", domain=NONNEGATIVE),
    "gfr": Kind(_P, "GLOMERULAR_FILTRATION_RATE", domain=NONNEGATIVE),
    # the respiration of a model with an exhaled substance
    "alveolar_ventilation": Kind(
        _P,
        _PHYS,
        terms=((BQB.IS_PROPERTY_OF, "go/GO:0007585"),),  # respiratory gaseous exchange
        requested="alveolar ventilation rate",
        domain=NONNEGATIVE,
    ),
    "co2_production": Kind(
        _P,
        _PHYS,
        terms=((BQB.IS_PROPERTY_OF, "chebi/CHEBI:16526"),),  # carbon dioxide
        requested="carbon dioxide production rate",
        domain=NONNEGATIVE,
    ),
    # the GFR at renal function 1 is not the GFR of the individual (a CKD
    # model has another): the broader term with a version of the GFR
    "gfr_base": Kind(
        _P,
        _PHYS,
        terms=((BQB.IS_VERSION_OF, pbpko("GLOMERULAR_FILTRATION_RATE")),),
        requested="glomerular filtration rate at normal renal function",
        domain=NONNEGATIVE,
    ),
    "egfr": Kind(
        _P,
        "GLOMERULAR_FILTRATION_RATE",
        terms=((BQB.IS, "ncit/C110935"),),
        domain=NONNEGATIVE,
    ),
    "organ_function": Kind(
        _P, _PHYS, requested="relative organ function", domain=NONNEGATIVE
    ),
    "tubular_share": Kind(
        _P,
        _PHYS,
        requested="share of the tubular capacity which follows the renal function",
        domain=FRACTION,
    ),
    "shunt": Kind(_P, _PHYS, requested="portosystemic shunt fraction", domain=FRACTION),
    # impairment
    "child_pugh": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["child_pugh"],),
        requested="severity of hepatic impairment",
        domain=Domain(0.0, 3.0),
    ),
    "heart_failure": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["heart_failure"],),
        requested="severity of heart failure",
        domain=Domain(0.0, 4.0),
    ),
    "cancer": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["cancer"],),
        requested="severity of cancer",
        domain=Domain(0.0, 1.0),
    ),
    "ckd": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["ckd"],),
        requested="switch of the hepatic changes of chronic kidney disease",
        domain=BOOLEAN,
    ),
    "cirrhosis_factor": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["cirrhosis"],),
        requested="impairment factor",
        domain=NONNEGATIVE,
    ),
    "ckd_factor": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["ckd"],),
        requested="impairment factor",
        domain=NONNEGATIVE,
    ),
    "heart_failure_factor": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["heart_failure"],),
        requested="impairment factor",
        domain=NONNEGATIVE,
    ),
    "cancer_factor": Kind(
        _P,
        _PHYS,
        terms=(_DISEASES["cancer"],),
        requested="impairment factor",
        domain=NONNEGATIVE,
    ),
    "impairment_factor": Kind(
        _P, _PHYS, requested="impairment factor", domain=NONNEGATIVE
    ),
    # age and sex
    "age_factor": Kind(
        _P,
        _PHYS,
        requested="factor of the age on a physiological quantity",
        domain=NONNEGATIVE,
    ),
    "sex_factor": Kind(
        _P,
        _PHYS,
        requested="factor of the sex on a physiological quantity",
        domain=NONNEGATIVE,
    ),
    # the body composition and the adipose tissue
    "body_composition": Kind(
        _P, _PHYS, requested="body composition of an individual", domain=NONNEGATIVE
    ),
    # REAL: the effect on the body weight and the change of the waist are negative
    # for a loss
    "body_composition_change": Kind(
        _P, _PHYS, requested="body composition of an individual", domain=REAL
    ),
    "fat_mass": Kind(_P, _PHYS, requested="body fat mass", domain=NONNEGATIVE),
    "adipose_depot": Kind(
        _P, _PHYS, requested="mass of an adipose tissue depot", domain=NONNEGATIVE
    ),
    "obesity_factor": Kind(
        _P,
        _PHYS,
        requested="factor of obesity on a physiological quantity",
        domain=NONNEGATIVE,
    ),
    "weight_change": Kind(
        SBO.KINETIC_CONSTANT,
        _PHYS,
        requested="rate of the change of the body weight",
        domain=NONNEGATIVE,
    ),
    # the pregnancy
    "gestational_age": Kind(
        _P, _PHYS, requested="gestational age of a pregnancy", domain=NONNEGATIVE
    ),
    "pregnancy": Kind(
        _P,
        _PHYS,
        requested="factor of the pregnancy on a physiological quantity",
        domain=NONNEGATIVE,
    ),
    "placenta": Kind(
        _C, "COMPARTMENT", requested="placenta compartment", domain=NONNEGATIVE
    ),
    "fetus": Kind(_C, "COMPARTMENT", requested="fetus compartment", domain=NONNEGATIVE),
    # circadian rhythms
    # [0, 24] is the closed superset of the [0, 24) which `circadian.py` enforces,
    # a closed interval is all a range span can state
    "clock_time": Kind(
        _P, _PHYS, requested="clock time of a simulation", domain=Domain(0.0, 24.0)
    ),
    "circadian": Kind(
        _P,
        _PHYS,
        requested="circadian rhythm of a physiological quantity",
        domain=NONNEGATIVE,
    ),
    # substances
    "molecular_weight": Kind(
        SBO.MOLECULAR_MASS, "MOLECULAR_WEIGHT", domain=NONNEGATIVE
    ),
    "fu": Kind(_P, "FRACTION_UNBOUND_PLASMA", domain=FRACTION),
    "fraction_reabsorbed": Kind(_P, "RESORPTION", domain=FRACTION),
    # PBPKO has the air to blood coefficient, the inverse
    "blood_air_partition": Kind(
        _P,
        "PARTITION_COEFFICIENT",
        requested="blood air partition coefficient (blood to air)",
        domain=NONNEGATIVE,
    ),
    "exhalation_clearance": Kind(
        _P,
        "CLEARANCE_RATE",
        terms=((BQB.IS_PROPERTY_OF, pbpko("EXHALATION")),),
        requested="clearance rate by exhalation",
        domain=NONNEGATIVE,
    ),
    "reabsorption_threshold": Kind(
        _P,
        _BIOCHEM,
        requested="renal threshold of a saturable reabsorption",
        domain=NONNEGATIVE,
    ),
    "reabsorption_n": Kind(
        _P,
        _BIOCHEM,
        requested="sharpness of the renal threshold of a saturable reabsorption",
        domain=NONNEGATIVE,
    ),
    "baseline": Kind(
        _P,
        "CONCENTRATION_IN_PLASMA",
        requested="endogenous baseline plasma concentration",
        domain=NONNEGATIVE,
    ),
    "steady_clearance": Kind(_P, "CLEARANCE_RATE", domain=NONNEGATIVE),
    # REAL: a declared rate which consumes the substance makes the net source negative
    "steady_rate": Kind(
        _P, _BIOCHEM, requested="net production rate at the steady state", domain=REAL
    ),
    "steady_vmax": Kind(SBO.MAXIMAL_VELOCITY, "MAXIMUM_RATE", domain=NONNEGATIVE),
    "steady_km": Kind(
        SBO.MICHAELIS_CONSTANT,
        _BIOCHEM,
        requested="Michaelis constant",
        domain=NONNEGATIVE,
    ),
    "steady_plasma": Kind(_P, "CONCENTRATION_IN_PLASMA", domain=NONNEGATIVE),
    "kp": Kind(_P, "TISSUE_PLASMA_PARTITION_COEFFICIENT", domain=NONNEGATIVE),
    "kp_organ": Kind(
        _P,
        "TISSUE_PLASMA_PARTITION_COEFFICIENT",
        organ="{}_PLASMA_PARTITION_COEFFICIENT",
        domain=NONNEGATIVE,
    ),
    "kp_factor": Kind(
        _P,
        _BIOCHEM,
        requested="factor of the partition coefficients",
        domain=NONNEGATIVE,
    ),
    "partition": Kind(_P, "PARTITION_COEFFICIENT", domain=NONNEGATIVE),
    "slow_pool_exchange": Kind(
        _P,
        _BIOCHEM,
        requested="exchange rate constant of a slow tissue pool per tissue volume",
        domain=NONNEGATIVE,
    ),
    "organelle_fraction": Kind(
        _P,
        _PHYS,
        requested="volume fraction of a subcellular compartment in the cells",
        domain=FRACTION,
    ),
    "tissue_composition": Kind(
        _P,
        _PHYS,
        requested="tissue composition (water, protein, lipid fractions)",
        domain=FRACTION,
    ),
    "concentration_ratio": Kind(
        _P,
        _PHYS,
        # the annotation of `tissue_composition`: the constant of the interstitial
        # protein is a ratio of two concentrations, not a share of a whole
        requested="tissue composition (water, protein, lipid fractions)",
        domain=NONNEGATIVE,
    ),
    "permeability": Kind(
        _P,
        _BIOCHEM,
        requested="permeability surface area product (exchange flow)",
        domain=NONNEGATIVE,
    ),
    "pore_permeability": Kind(
        _P,
        _BIOCHEM,
        requested="permeability of a solute through a membrane or a pore (a velocity)",
        domain=NONNEGATIVE,
    ),
    "diffusion": Kind(None, "DIFFUSION_COEFFICIENT", domain=NONNEGATIVE),
    "sinusoid_geometry": Kind(
        _P,
        _PHYS,
        requested=(
            "geometry of the hepatic sinusoid (the radius and the length of the "
            "lumen, the lateral area of an interface, the fenestral porosity of "
            "the endothelium)"
        ),
        domain=NONNEGATIVE,
    ),
    "bp": Kind(_P, "BLOOD_PLASMA_RATIO", domain=NONNEGATIVE),
    "kbc": Kind(_P, "RED_BLOOD_CELLS_PARTITION_COEFFICIENT", domain=NONNEGATIVE),
    "exchange_rate": Kind(
        _P,
        _BIOCHEM,
        requested="exchange rate constant of plasma and blood cells",
        domain=NONNEGATIVE,
    ),
    "endothelial_exchange": Kind(
        _P,
        _PHYS,
        requested="endothelial exchange rate constant per organ volume",
        domain=NONNEGATIVE,
    ),
    # proteins and interactions
    "activity": Kind(
        SBO.RELATIVE_ACTIVITY,
        _BIOCHEM,
        requested="relative activity of enzyme or transporter",
        domain=NONNEGATIVE,
    ),
    "enzyme_amount": Kind(
        SBO.RELATIVE_ACTIVITY,
        _BIOCHEM,
        requested="relative amount of enzyme or transporter",
        domain=NONNEGATIVE,
    ),
    "kdeg": Kind(SBO.DECAY_CONSTANT, "DEGRADATION_RATE_CONSTANT", domain=NONNEGATIVE),
    "ki": Kind(SBO.INHIBITORY_CONSTANT, "INHIBITION_CONSTANT", domain=NONNEGATIVE),
    "kinact": Kind(
        SBO.INACTIVATION_RATE_CONSTANT,
        _BIOCHEM,
        requested="maximal inactivation rate constant",
        domain=NONNEGATIVE,
    ),
    "emax": Kind(_P, _BIOCHEM, requested="maximal induction", domain=NONNEGATIVE),
    "ec50": Kind(
        SBO.EC50,
        _BIOCHEM,
        requested="half-maximal effective concentration",
        domain=NONNEGATIVE,
    ),
    "placement_weight": Kind(
        _P, _MISC, requested="abundance weight of a protein or process", domain=FRACTION
    ),
    # a relative abundance is normalised to a mean of 1, so a gradient puts values
    # above 1; its share (`placement_weight`) is the fraction
    "relative_abundance": Kind(
        _P,
        _MISC,
        requested="abundance weight of a protein or process",
        domain=NONNEGATIVE,
    ),
    # kinetics of the processes
    "vmax": Kind(
        SBO.MAXIMAL_VELOCITY,
        "MAXIMUM_RATE",
        organ="MAXIMUM_RATE_IN_{}",
        per_organ=False,
        domain=NONNEGATIVE,
    ),
    "vmax_basolateral": Kind(
        SBO.MAXIMAL_VELOCITY,
        "MAXIMUM_RATE_OF_BASOLATERAL_TRANSPORTER",
        domain=NONNEGATIVE,
    ),
    "vmax_apical": Kind(
        SBO.MAXIMAL_VELOCITY, "MAXIMUM_RATE_OF_APICAL_TRANSPORTER", domain=NONNEGATIVE
    ),
    "km": Kind(
        SBO.MICHAELIS_CONSTANT,
        _BIOCHEM,
        organ="MICHAELIS_CONSTANT__{}",
        requested="Michaelis constant",
        per_organ=False,
        domain=NONNEGATIVE,
    ),
    "km_basolateral": Kind(
        SBO.MICHAELIS_CONSTANT, "MICHAELIS_CONSTANT_BASO", domain=NONNEGATIVE
    ),
    "km_apical": Kind(
        SBO.MICHAELIS_CONSTANT, "MICHAELIS_CONSTANT_APICAL", domain=NONNEGATIVE
    ),
    "hill": Kind(SBO.HILL_COEFFICIENT, "HILL_COEFFICIENT", domain=NONNEGATIVE),
    "keq": Kind(
        SBO.EQUILIBRIUM_CONSTANT,
        _BIOCHEM,
        requested="equilibrium constant of a reversible transporter",
        domain=NONNEGATIVE,
    ),
    "k_metabolism": Kind(
        SBO.KINETIC_CONSTANT, "INTRINSIC_CLEARANCE_RATE", domain=NONNEGATIVE
    ),
    "k_influx": Kind(SBO.KINETIC_CONSTANT, "CLEARANCE_RATE", domain=NONNEGATIVE),
    "k_efflux": Kind(SBO.KINETIC_CONSTANT, "CLEARANCE_RATE", domain=NONNEGATIVE),
    # a clearance per litre of organ (1/min) is no clearance (a volume per
    # time) nor a rate constant of an amount: the broader term
    "k_metabolism_volume": Kind(
        SBO.KINETIC_CONSTANT,
        _BIOCHEM,
        terms=((BQB.IS_VERSION_OF, pbpko("INTRINSIC_CLEARANCE_RATE")),),
        requested="intrinsic clearance per organ volume",
        domain=NONNEGATIVE,
    ),
    "k_transport_volume": Kind(
        SBO.KINETIC_CONSTANT,
        _BIOCHEM,
        terms=((BQB.IS_VERSION_OF, pbpko("CLEARANCE_RATE")),),
        requested="transport clearance per organ volume",
        domain=NONNEGATIVE,
    ),
    "rate_ratio": Kind(
        _P,
        _BIOCHEM,
        requested="ratio of the capacity of a process to another process",
        domain=NONNEGATIVE,
    ),
    "product_fraction": Kind(
        _P,
        _BIOCHEM,
        requested="fraction of a metabolism which forms a product",
        domain=FRACTION,
    ),
    "custom_parameter": Kind(None, _MISC),
    "definition_parameter": Kind(None, _MISC),
    "custom_species": Kind(
        None, "CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    "custom_amount": Kind(
        None, "AMOUNT_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    # routes, intestine, sinks
    "dose": Kind(
        _P,
        "PARAMETER",
        terms=((BQB.IS, "ncit/C25488"),),
        requested="dose",
        domain=NONNEGATIVE,
    ),
    "iv_time": Kind(
        _P,
        "PARAMETER",
        terms=_IV_BOLUS,
        requested="injection time of an intravenous dose",
        domain=NONNEGATIVE,
    ),
    "iv_rate": Kind(
        SBO.FORWARD_RATE_CONSTANT,
        "PARAMETER",
        terms=_IV_BOLUS,
        requested="injection rate constant of an intravenous dose",
        domain=NONNEGATIVE,
    ),
    "infusion_rate": Kind(
        _P,
        "PARAMETER",
        terms=_IV_INFUSION,
        requested="infusion rate of an intravenous infusion",
        domain=NONNEGATIVE,
    ),
    "dissolution": Kind(
        _P, _MISC, requested="dissolution of a formulation", domain=NONNEGATIVE
    ),
    "application_rate": Kind(
        SBO.FORWARD_RATE_CONSTANT, "ABSORPTION_RATE_CONSTANT", domain=NONNEGATIVE
    ),
    "absorption_rate": Kind(
        SBO.FORWARD_RATE_CONSTANT,
        "ABSORPTION_RATE_CONSTANT_INTESTINE",
        domain=NONNEGATIVE,
    ),
    "transit_time": Kind(_P, "INTESTINAL_TRANSIT_TIME", domain=NONNEGATIVE),
    "gastric_transit_time": Kind(
        _P, _PHYS, requested="gastric emptying time", domain=NONNEGATIVE
    ),
    "fed": Kind(
        _P,
        _MISC,
        terms=((BQB.IS_VERSION_OF, "ncit/C65056"),),  # postprandial
        requested="prandial state (fed or fasted)",
        domain=FRACTION,
    ),
    "intestine_geometry": Kind(
        _P,
        _PHYS,
        requested="intestinal mucosa and absorption geometry",
        domain=NONNEGATIVE,
    ),
    "gut_flow": Kind(_P, "BLOOD_FLOW_RATE_TO_GUT", domain=NONNEGATIVE),
    "gut_volume": Kind(_P, "VOLUME_OF_GUT", domain=NONNEGATIVE),
    "mucosa_flow": Kind(
        _P,
        "BLOOD_FLOW_RATE_TO_COMPARTMENT",
        requested="blood flow rate to intestinal mucosa",
        domain=NONNEGATIVE,
    ),
    "mucosa_volume": Kind(_P, "ENTEROCYTE_VOLUME", domain=NONNEGATIVE),
    "bile_transit": Kind(
        SBO.FORWARD_RATE_CONSTANT,
        _PHYS,
        requested="bile transit rate constant",
        domain=NONNEGATIVE,
    ),
    "tubule_fraction": Kind(
        _P,
        _PHYS,
        requested="tubular flow fraction of the glomerular filtration rate",
        domain=FRACTION,
    ),
    "fraction_absorbed": Kind(_P, "UPTAKE_FRACTION_TO_BLOOD", domain=FRACTION),
    "colon_absorption": Kind(
        _P,
        _PHYS,
        requested="absorption factor of the large intestine",
        domain=NONNEGATIVE,
    ),
    "regional_absorption": Kind(
        _P,
        _BIOCHEM,
        requested="relative absorption of a substance in an intestinal segment",
        domain=NONNEGATIVE,
    ),
    "lumen_conversion_rate": Kind(
        SBO.FORWARD_RATE_CONSTANT,
        _BIOCHEM,
        requested="rate constant of a conversion in the intestinal lumen",
        domain=NONNEGATIVE,
    ),
    "arm_weight": Kind(
        _P,
        _PHYS,
        requested="weight of a tissue in the arm vein sampling site",
        domain=FRACTION,
    ),
    # observers and the outflow of the organs
    "outflow": Kind(
        _P, "TOTAL_VENOUS_CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    "outflow_blood_cells": Kind(
        _P, "CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    "outflow_lobe": Kind(
        _P, "TOTAL_VENOUS_CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    # a species of an organ which a PD component or an observer reads, exposed
    # by the organ
    "organ_concentration": Kind(
        _P, "CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    "organ_amount": Kind(_P, "AMOUNT_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE),
    # the rate of a reaction of an organ which an observer reads, a result of
    # the model as the urinary rate is; a reaction may run in both directions,
    # so its rate is not bounded below
    # the amount an intravenous infusion has given, a result of the model
    "infused_amount": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_PART_OF, pbpko("INTRAVENOUS_INFUSION_EXPOSURE")),),
        requested="amount given by an intravenous infusion up to a time",
        domain=NONNEGATIVE,
    ),
    "organ_flux": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="rate of a reaction of an organ (amount of compound per time)",
        domain=REAL,
    ),
    # a parameter or a compartment of an organ which a PD component or an
    # observer reads, exposed by the organ: a quantity of a custom reaction
    # (the phosphorylation state of an enzyme) has no sign the library knows
    "organ_parameter": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="value of a parameter of an organ, read outside of it",
        domain=REAL,
    ),
    "organ_compartment": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="volume of a compartment of an organ, read outside of it",
        domain=NONNEGATIVE,
    ),
    "plasma_concentration": Kind(_P, "CONCENTRATION_IN_PLASMA", domain=NONNEGATIVE),
    "free_concentration": Kind(
        _P, "UNBOUND_CONCENTRATION_IN_PLASMA", domain=NONNEGATIVE
    ),
    "blood_concentration": Kind(_P, "CONCENTRATION_IN_BLOOD", domain=NONNEGATIVE),
    "unbound_concentration": Kind(
        _P, "UNBOUND_CONCENTRATION_OF_COMPUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    # the amount per time into the urine is a result of the model; PBPKO's
    # urinary rate is a biochemical parameter (an input), so a version of it
    "urine_rate": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("URINARY_RATE")),),
        requested="urinary excretion rate (amount of compound per time)",
        domain=NONNEGATIVE,
    ),
    # the amount per time into the breath, a result of the model as the
    # urinary rate: a version of the process
    "breath_rate": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("EXHALATION")),),
        requested="exhalation rate (amount of compound per time)",
        domain=NONNEGATIVE,
    ),
    # the readouts of the intestine (`PBPKDefinition.readouts`): the dissolved
    # amount in the lumen and the summed fluxes, results of the model (the
    # rates are versions of their processes, as the urinary rate)
    "lumen_amount": Kind(_P, "AMOUNT_IN_LUMEN", domain=NONNEGATIVE),
    "intestine_absorption": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("ABSORPTION")),),
        requested="intestinal absorption rate (amount of compound per time)",
        domain=NONNEGATIVE,
    ),
    "intestine_efflux": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("DISTRIBUTION_PROCESS")),),
        requested="intestinal efflux rate into the lumen (amount of compound per time)",
        domain=NONNEGATIVE,
    ),
    "feces_rate": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("FECAL_EXCRETION")),),
        requested="fecal excretion rate (amount of compound per time)",
        domain=NONNEGATIVE,
    ),
    "absorbed_amount": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("ABSORPTION")),),
        requested="amount of compound absorbed from the intestinal lumen",
        domain=NONNEGATIVE,
    ),
    "absorbed_fraction": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_VERSION_OF, pbpko("ABSORPTION")),),
        requested="fraction of the oral dose absorbed from the intestinal lumen",
        # NONNEGATIVE: gross, the absorption flux is integrated and nothing drains
        # it, so drug which returns to the lumen and is absorbed again counts twice
        domain=NONNEGATIVE,
    ),
    "dose_given": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="amount of the dose given by all routes up to a time",
        domain=NONNEGATIVE,
    ),
    "dose_applied": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="amount of the dose applied from the dose states up to a time",
        domain=NONNEGATIVE,
    ),
    "recovered_fraction": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="fraction of the dose recovered in urine, feces or breath",
        domain=NONNEGATIVE,
    ),
    "oral_dose_applied": Kind(
        _P,
        "OUTPUT_PARAMETER",
        requested="amount of the oral dose applied to the intestinal lumen",
        domain=NONNEGATIVE,
    ),
    # an observer of a definition: what it computes is the definition's, the
    # library knows only that it is a result of the model
    # REAL: a change over the start (`PBPKDefinition.deltas`) is negative for a loss
    "observer": Kind(_P, "OUTPUT_PARAMETER", domain=REAL),
    # species
    "concentration": Kind(
        _SPECIES, "CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT", domain=NONNEGATIVE
    ),
    "concentration_plasma": Kind(
        _SPECIES, "CONCENTRATION_IN_PLASMA", domain=NONNEGATIVE
    ),
    "concentration_tissue": Kind(
        _SPECIES,
        "CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT",
        organ="CONCENTRATION_IN_{}",
        domain=NONNEGATIVE,
    ),
    "concentration_lumen": Kind(_SPECIES, "CONCENTRATION_IN_LUMEN", domain=NONNEGATIVE),
    "concentration_mucosa": Kind(
        _SPECIES, "CONCENTRATION_IN_INTESTINAL_TISSUE", domain=NONNEGATIVE
    ),
    "concentration_bile": Kind(_SPECIES, "CONCENTRATION_IN_BILE", domain=NONNEGATIVE),
    "concentration_tubule": Kind(
        _SPECIES, "CONCENTRATION_IN_FILTRATE", domain=NONNEGATIVE
    ),
    "amount_urine": Kind(_SPECIES, "CUMULATIVE_AMOUNT_IN_URINE", domain=NONNEGATIVE),
    "amount_feces": Kind(_SPECIES, "CUMULATIVE_AMOUNT_IN_FECES", domain=NONNEGATIVE),
    "amount_breath": Kind(
        _SPECIES,
        "AMOUNT_OF_COMPOUND_IN_COMPARTMENT",
        requested="cumulative amount in exhaled air",
        domain=NONNEGATIVE,
    ),
    "amount_undissolved": Kind(
        _SPECIES,
        "AMOUNT_IN_LUMEN",
        requested="amount of undissolved drug",
        domain=NONNEGATIVE,
    ),
    "amount_remodelled": Kind(
        _SPECIES,
        "AMOUNT_OF_COMPOUND_IN_COMPARTMENT",
        requested="cumulative amount carried away by atrophied tissue",
        domain=NONNEGATIVE,
    ),
    # reactions
    "blood_flow": Kind(
        _T,
        "DISTRIBUTION_PROCESS",
        terms=((BQB.IS, "go/GO:0008015"),),  # blood circulation
    ),
    "exchange": Kind(_T, "DISTRIBUTION_PROCESS"),
    "remodelling": Kind(
        _T,
        "DISTRIBUTION_PROCESS",
        requested="loss of a compound with the tissue a liver lobe has lost",
    ),
    "metabolism": Kind(
        SBO.BIOCHEMICAL_REACTION,
        "LINEAR_ELIMINATION",
        terms=((BQB.IS, "go/GO:0008152"),),  # metabolic process
    ),
    "metabolism_saturable": Kind(
        SBO.BIOCHEMICAL_REACTION,
        "NON_LINEAR_ELIMINATION",
        terms=((BQB.IS, "go/GO:0008152"),),
    ),
    "gut_metabolism": Kind(
        SBO.BIOCHEMICAL_REACTION, "GUT_METABOLISM", terms=((BQB.IS, "go/GO:0008152"),)
    ),
    # the formation of a product by its fraction of the rate of a metabolism
    "metabolism_product": Kind(
        SBO.BIOCHEMICAL_REACTION, None, terms=((BQB.IS_PART_OF, "go/GO:0008152"),)
    ),
    # a reaction of a substance in the plasma of a blood pool
    "plasma_reaction": Kind(
        SBO.BIOCHEMICAL_REACTION,
        "LINEAR_ELIMINATION",
        requested="chemical reaction in the plasma",
        terms=((BQB.IS, "go/GO:0008152"),),  # metabolic process
    ),
    "plasma_reaction_clearance": Kind(
        SBO.KINETIC_CONSTANT,
        "CLEARANCE_RATE",
        requested="clearance per volume of plasma of a plasma reaction",
        domain=NONNEGATIVE,
    ),
    "plasma_reaction_vmax": Kind(
        SBO.MAXIMAL_VELOCITY,
        "MAXIMUM_RATE",
        requested="maximal rate per volume of plasma of a plasma reaction",
        domain=NONNEGATIVE,
    ),
    "plasma_reaction_km": Kind(
        SBO.MICHAELIS_CONSTANT,
        _BIOCHEM,
        requested="Michaelis constant",
        domain=NONNEGATIVE,
    ),
    "transport": Kind(
        _T,
        "DISTRIBUTION_PROCESS",
        terms=((BQB.IS, "go/GO:0055085"),),  # transmembrane transport
    ),
    "biliary_excretion": Kind(
        _T, "BILIARY_ELIMINATION", terms=((BQB.IS, "go/GO:0055085"),)
    ),
    "renal_secretion": Kind(
        _T,
        "RENAL_EXCRETION",
        terms=((BQB.IS, "go/GO:0097254"),),  # renal tubular secretion
    ),
    "reabsorption": Kind(_T, "RESORPTION", terms=((BQB.IS, "go/GO:0055085"),)),
    "filtration": Kind(
        _T, "RENAL_EXCRETION", terms=((BQB.IS, "go/GO:0003094"),)
    ),  # glomerular filtration
    "tubular_flow": Kind(
        _T,
        None,
        terms=(
            (BQB.IS_PART_OF, pbpko("RENAL_EXCRETION")),
            (BQB.IS_PART_OF, "go/GO:0007588"),  # excretion
        ),
    ),  # excretion
    "absorption": Kind(
        _T, "ABSORPTION", terms=((BQB.IS, "go/GO:0050892"),)
    ),  # intestinal absorption
    "dissolution_reaction": Kind(
        _T,
        None,
        terms=((BQB.IS_PART_OF, pbpko("ABSORPTION")),),
        requested="dissolution process",
    ),
    "transit": Kind(
        _T,
        None,
        terms=((BQB.IS_VERSION_OF, "go/GO:0022600"),),  # digestive system process
        requested="gastrointestinal transit process",
    ),
    "fecal_excretion": Kind(_T, "FECAL_EXCRETION", terms=((BQB.IS, "go/GO:0007588"),)),
    "exhalation": Kind(
        _T, "EXHALATION", terms=((BQB.IS_PART_OF, "go/GO:0007585"),)
    ),  # respiratory gaseous exchange by respiratory system
    # a chemical or bacterial conversion of a substance in the lumen, not in the
    # tissue: a version of the gut metabolism of PBPKO
    "lumen_conversion": Kind(
        SBO.BIOCHEMICAL_REACTION,
        None,
        terms=((BQB.IS_VERSION_OF, pbpko("GUT_METABOLISM")),),
        requested="conversion in the intestinal lumen",
    ),
    "bile_flow": Kind(
        _T, None, terms=((BQB.IS_PART_OF, pbpko("ENTEROHEPATIC_RECIRCULATION")),)
    ),
    "iv_application": Kind(
        _T,
        None,
        terms=(
            (BQB.IS_VERSION_OF, pbpko("INTRAVENOUS_BOLUS_EXPOSURE")),
            (BQB.IS_VERSION_OF, pbpko("INTRAVENOUS_INFUSION_EXPOSURE")),
        ),
    ),
    "oral_application": Kind(_T, "ORAL_EXPOSURE"),
    **_depot_kinds(),
    "rectal_portal_fraction": Kind(
        _P,
        _PHYS,
        terms=(
            (BQB.IS_VERSION_OF, pbpko("ROUTE_OF_EXPOSURE")),
            (BQB.IS_PROPERTY_OF, _DEPOT_ROUTES["rectal"].route),
        ),
        requested="fraction of the absorbed rectal dose into the portal vein",
        domain=FRACTION,
    ),
    # the inhaled dose splits at the application: the deposited fraction is
    # the one which reaches the blood (`depot_fraction_inhaled`), the rest is
    # swallowed or lost, and neither is a loss at the site of an injection
    "inhaled_swallowed_fraction": Kind(
        _P,
        _PHYS,
        terms=(
            (BQB.IS_PROPERTY_OF, pbpko("INHALATION_EXPOSURE")),
            (BQB.IS_PROPERTY_OF, _DEPOT_ROUTES["inhaled"].route),
        ),
        requested="fraction of an inhaled dose which is swallowed",
        domain=FRACTION,
    ),
    "sublingual_swallow_rate": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=((BQB.IS_PART_OF, _DEPOT_ROUTES["sublingual"].route),),
        requested="swallowed part of a sublingual dose (mass per time)",
        domain=NONNEGATIVE,
    ),
    "inhaled_swallow_rate": Kind(
        _P,
        "OUTPUT_PARAMETER",
        terms=(
            (BQB.IS_PART_OF, pbpko("INHALATION_EXPOSURE")),
            (BQB.IS_PART_OF, _DEPOT_ROUTES["inhaled"].route),
        ),
        requested="swallowed part of an inhaled dose (mass per time)",
        domain=NONNEGATIVE,
    ),
    "depot_loss_inhaled": Kind(
        _T,
        None,
        terms=(
            (BQB.IS_PART_OF, pbpko("INHALATION_EXPOSURE")),
            (BQB.IS_PART_OF, _DEPOT_ROUTES["inhaled"].route),
        ),
        requested="loss of an inhaled dose which is neither deposited nor swallowed",
    ),
    "custom_reaction": Kind(
        SBO.BIOCHEMICAL_OR_TRANSPORT_REACTION,
        None,
        terms=((BQB.IS_VERSION_OF, "go/GO:0008150"),),  # biological process
    ),
}
"""The kinds of the elements the library creates."""


_DEFAULT_SBO = {
    "Compartment": _C,
    "Species": _SPECIES,
    "Parameter": _P,
    "Reaction": SBO.BIOCHEMICAL_OR_TRANSPORT_REACTION,
}
"""The SBO term of an element whose kind keeps the SBO term of the element, if it has none."""


def _resolve(kind: Kind, place: _Place | None, pool: Pool | None) -> str | None:
    """The PBPKO term of a kind at a place: organ-specific, of the pool or the kind's."""
    if pool is not None and pool in kind.pools:
        return kind.pools[pool]
    if place is not None and kind.organ is not None:
        for token in place.tokens:
            specific = kind.organ.format(token)
            if _has(specific):
                return specific
    return kind.pbpko


def _location(element: Sbase) -> BQB:
    """The qualifier of the place of an element."""
    if isinstance(element, Compartment):
        return BQB.IS_PART_OF
    if isinstance(element, Reaction):
        return BQB.OCCURS_IN
    return BQB.IS_PROPERTY_OF


def annotate[S: Sbase](
    element: S,
    kind: str,
    *,
    organ: Organ | None = None,
    pool: Pool | None = None,
    segment: str | None = None,
    site: str | None = None,
    protein: str | None = None,
    substance: Substance | None = None,
) -> S:
    """Annotate an element the library creates by its kind and its place.

    Args:
        element: the compartment, species, parameter or reaction.
        kind: the kind of the element, a key of `KINDS`.
        organ: the organ of the element.
        pool: the blood pool of the element.
        segment: the lumen segment of the element (`du`, `pt`), a key of
            `SEGMENTS`.
        site: the sampling site of an observer, a key of `SITES`.
        protein: the protein of a process or of its parameters; a protein
            which is not in the protein table adds no terms (a definition
            checks its proteins, `PBPKDefinition.validate`).
        substance: the substance of a species, whose annotations it takes.

    Returns:
        The element, with the SBO term of the kind (a kind which keeps the
        SBO term of the element gives a generic one to an element without)
        and its terms added to its annotations; a term of the place whose
        resource the element has already (as what it is) is not repeated.
        The domain of the kind is appended to its uncertainties, unless the
        element states a domain already (a `ModelParameter` does), so an
        element never carries two.

    Raises:
        KeyError: if the kind, the segment or the site is unknown.
    """
    k = KINDS[kind]
    place = ORGANS[organ] if organ is not None else None
    terms: list[Term] = []
    term = _resolve(k, place, pool)
    if term is not None:
        terms.append((BQB.IS, pbpko(term)))
    terms += k.terms
    if substance is not None:
        terms += substance.annotations
    where = BQB.IS if k.is_place else _location(element)
    places = [p for p in (place, POOLS.get(pool) if pool else None) if p is not None]
    if segment is not None:
        places.append(SEGMENTS[segment])
    if site is not None:
        places.append(SITES[site])
    if not isinstance(element, Species):
        present = {r for _, r in terms}
        for p in places:
            terms += [(where, r) for _, r in p.terms if r not in present]
            if isinstance(element, Compartment) and p.compartment is not None:
                terms.append((where, pbpko(p.compartment)))
    if protein is not None and protein in PROTEINS:
        entry = PROTEINS[protein]
        q = BQB.IS if isinstance(element, Reaction) else BQB.IS_PROPERTY_OF
        terms.append((q, f"uniprot/{entry.uniprot}"))
        if entry.ncit is not None:
            terms.append((q, f"ncit/{entry.ncit}"))
    if k.sbo is not None:
        element.sboTerm = k.sbo
    elif element.sboTerm is None:
        element.sboTerm = _DEFAULT_SBO[type(element).__name__]
    if k.domain is not None and not any(
        u.name == DOMAIN for u in element.uncertainties or []
    ):
        element.uncertainties = [
            *(element.uncertainties or []),
            domain_uncertainty(k.domain),
        ]
    existing = list(element.annotations or [])
    element.annotations = existing + [
        t for t in dict.fromkeys(terms) if t not in existing
    ]
    return element


def model_annotations(
    substances: Iterable[Substance], species: BuildSpecies = BuildSpecies.HUMAN
) -> list[Term]:
    """Get the annotations of a PBPK model: its type, the taxon and the approach.

    A model is perfusion-limited when every substance which enters tissue
    does so flow-limited (`Mode.PERFUSION`), permeability-limited when one
    has a finite exchange.

    Args:
        substances: the substances of the model.
        species: the species of the build, its taxon.

    Returns:
        The terms of the model.
    """
    modes = {s.distribution.mode for s in substances if s.distribution is not None}
    terms: list[Term] = [
        (BQB.IS, pbpko("PHYSIOLOGICALLY_BASED_PHARMACOKINETIC_MODEL")),
        (BQB.IS, pbpko("WHOLE_BODY_PBPK")),
        (BQB.HAS_TAXON, TAXA[species]),
        (BQB.HAS_PROPERTY, "mamo/MAMO_0000046"),  # ordinary differential equation model
        (BQB.HAS_PROPERTY, "ncit/C15299"),  # pharmacokinetics
    ]
    if modes == {Mode.PERFUSION}:
        terms.append((BQB.IS, pbpko("PERFUSION_LIMITED_MODEL")))
    elif modes:
        terms.append((BQB.IS, pbpko("PERMEABILITY_LIMITED_PBPK")))
    return terms


def requested_terms() -> dict[str, str]:
    """Get the PBPKO terms the library needs and the pinned PBPKO lacks.

    Returns:
        The missing terms with the broader PBPKO term the library uses
        instead: the `requested` terms of the kinds and the organ-specific
        terms of the kinds which PBPKO lacks for an organ.
    """
    missing: dict[str, str] = {}
    for k in KINDS.values():
        if k.requested is not None:
            missing[k.requested] = k.pbpko or "-"
        if k.organ is None or not k.per_organ:
            continue
        for place in ORGANS.values():
            names = [k.organ.format(token) for token in place.tokens]
            if not any(_has(name) for name in names):
                missing.setdefault(names[0], k.pbpko or "-")
    for place in [*ORGANS.values(), *POOLS.values()]:
        if place.compartment is None:
            missing[f"{place.label} compartment"] = "-"
    return missing


def _check() -> None:
    """Check that every PBPKO term the table names exists in the pinned PBPKO.

    Raises:
        AttributeError: naming the first term which does not.
    """
    names = [n for k in KINDS.values() for n in (k.pbpko, *k.pools.values()) if n]
    names += [
        p.compartment
        for p in (*ORGANS.values(), *POOLS.values(), *SEGMENTS.values())
        if p.compartment
    ]
    for name in names:
        if not _has(name):
            raise AttributeError(f"The pinned PBPKO has no term '{name}'.")


_check()
