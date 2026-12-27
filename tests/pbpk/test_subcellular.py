"""Tests of the subcellular compartments of the cells of an organ.

`Subcellular(organ, organelle, fraction)` gives an organ the compartment of
an organelle (`Vmito = f_mito_li * Vcell`) and the cytosol (`Vcyto`, the cell
without its declared organelles), annotated with their terms of the Gene
Ontology; the species of the custom reactions are located in them and a
custom reaction between them is the transport across the membrane of the
organelle. The zonated liver has them in every zone.
"""

import dataclasses
from pathlib import Path

import libsbml
import numpy as np
import pytest
from core_runner import CoreRunner
from sbmlutils.factory import Species

from pkpdsim.pbpk import (
    CustomReaction,
    ModelParameter,
    Observer,
    Organ,
    Organelle,
    Part,
    PBPKDefinition,
    Route,
    Subcellular,
    U,
    Value,
    Variants,
    ZonatedLiver,
    build,
    ids,
)
from pkpdsim.pbpk.subcellular import ORGANELLES
from pkpdsim.sbml.domains import NONNEGATIVE

from .conftest import definition, dose_amount, individual, load, total_amount

S, M = "drg", "drg_m"
F_MITO = 0.2
ZONES = ("z1", "z2", "z3")

_DOCUMENTS: dict[Path, libsbml.SBMLDocument] = {}
"""The documents of the read models: libsbml frees the model with its document."""


def _model(path: Path) -> libsbml.Model:
    """Read the model of an SBML file, whose document is kept alive."""
    if path not in _DOCUMENTS:
        _DOCUMENTS[path] = libsbml.readSBMLFromFile(str(path))
    return _DOCUMENTS[path].getModel()


def _pool(sid: str, compartment: str) -> Species:
    """A metabolite of the cells in a subcellular compartment (a concentration)."""
    return Species(
        sid,
        compartment,
        initialConcentration=0.0,
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,
    )


def _k(sid: str) -> ModelParameter:
    """A rate constant of a custom reaction."""
    return ModelParameter(sid, Value(0.05, U.per_min), U.per_min, domain=NONNEGATIVE)


def _network() -> list[CustomReaction]:
    """The drug forms pyruvate in the cytosol, which a carrier exchanges with the mitochondria."""
    return [
        CustomReaction(
            "PYRFORM",
            Organ.LIVER,
            Part.TISSUE,
            "Cti_drg -> pyr",
            "PYRFORM_k * Vtissue * Cti_drg",
            parameters=[_k("PYRFORM_k")],
            species=[_pool("pyr", "Vcyto")],
            name="pyruvate formation",
        ),
        CustomReaction(
            "PYRTM",
            Organ.LIVER,
            Part.INTRACELLULAR,
            "pyr <-> pyr_mito",
            "PYRTM_k * Vmito * (pyr - pyr_mito)",
            parameters=[_k("PYRTM_k")],
            species=[_pool("pyr_mito", "Vmito")],
            name="pyruvate transport (mitochondria)",
            organelle=Organelle.MITOCHONDRION,
        ),
    ]


def _definition(sid: str, **overrides: object) -> PBPKDefinition:
    """The simple drug with the mitochondria of the liver and the pyruvate network."""
    fields: dict[str, object] = {
        "sid": sid,
        "routes": [Route.iv(S)],
        "subcellular": [
            Subcellular(
                Organ.LIVER, Organelle.MITOCHONDRION, Value(F_MITO, U.dimensionless)
            )
        ],
    }
    fields.update(overrides)
    d = definition(**fields)
    if "chemistry" in overrides:
        return d
    return dataclasses.replace(d, chemistry=[*d.chemistry, *_network()])


def _zonated() -> Variants:
    """The liver of three zones."""
    return Variants(organs={Organ.LIVER: ZonatedLiver(n_zones=len(ZONES))})


def _li(local: str) -> str:
    """The flat id of a local id of the liver."""
    return ids.flat(Organ.LIVER, local)


def _amounts(r: CoreRunner, zones: tuple[str | None, ...] = (None,)) -> float:
    """The amount of the drug, its metabolite and the pyruvate pools (mmole)."""
    total = sum(total_amount(r, s) + dose_amount(r, s) for s in (S, M))
    for zone in zones:
        suffix = "" if zone is None else f"_{zone}"
        total += r[f"[{_li('pyr' + suffix)}]"] * r[_li("Vcyto" + suffix)]
        total += r[f"[{_li('pyr_mito' + suffix)}]"] * r[_li("Vmito" + suffix)]
    return total


def test_the_organelle_is_a_share_of_the_cells(tmp_path: Path) -> None:
    """`Vmito = f_mito_li * Vcell` and `Vcyto = Vcell - Vmito`, for every individual.

    The fraction is a constant of the top model, so a change before the
    simulation moves the volumes; the cells are unchanged by their
    organelles.
    """
    path = build(_definition("sub_volumes"), tmp_path).flat_path
    fraction = ids.organelle_fraction(Organ.LIVER, Organelle.MITOCHONDRION)
    assert fraction == "f_mito_li"
    assert ids.organelle_volume(Organelle.MITOCHONDRION) == "Vmito"
    assert ids.organelle_volume(Organelle.CYTOSOL, "z1") == "Vcyto_z1"
    for changes, f in (({}, F_MITO), ({fraction: 0.3, "BW": 100.0}, 0.3)):
        r = individual(path, **changes)
        cells = r[_li("Vcell")]
        assert cells > 0
        assert r[fraction] == f
        assert r[_li("Vmito")] == pytest.approx(f * cells, rel=1e-12)
        assert r[_li("Vcyto")] == pytest.approx((1 - f) * cells, rel=1e-12)


def test_the_organelles_are_annotated(tmp_path: Path) -> None:
    """The compartments carry the term of the Gene Ontology, the reaction its organelle."""
    model = _model(build(_definition("sub_annotation"), tmp_path).flat_path)

    def resources(sbase: libsbml.SBase) -> set[str]:
        return {
            sbase.getCVTerm(i).getResourceURI(j)
            for i in range(sbase.getNumCVTerms())
            for j in range(sbase.getCVTerm(i).getNumResources())
        }

    for organelle, go in (
        (Organelle.MITOCHONDRION, "GO:0005739"),
        (Organelle.CYTOSOL, "GO:0005829"),
    ):
        assert ORGANELLES[organelle][1] == f"go/{go}"
        compartment = model.getCompartment(_li(ids.organelle_volume(organelle)))
        found = resources(compartment)
        assert any(url.endswith(go) for url in found), found
        # in the liver, a physical compartment
        assert any("UBERON" in url.upper() for url in found), found
        assert compartment.getSBOTermID() == "SBO:0000290"
        assert compartment.getUnits() == "litre"
    assert model.getSpecies(_li("pyr")).getCompartment() == _li("Vcyto")
    assert model.getSpecies(_li("pyr_mito")).getCompartment() == _li("Vmito")
    assert model.getReaction(_li("PYRTM")).getCompartment() == _li("Vmito")
    fraction = model.getParameter("f_mito_li")
    assert fraction.getConstant()
    assert fraction.getUnits() == "dimensionless"


@pytest.mark.parametrize("zonated", [False, True], ids=["standard", "zonated"])
def test_the_pools_of_the_organelles_keep_the_mass(
    zonated: bool, tmp_path: Path
) -> None:
    """The cytosolic and the mitochondrial pool exchange and conserve the mass.

    The drug forms pyruvate in the cytosol, the carrier moves it into the
    mitochondria until the concentrations are equal; the amounts are then in
    the ratio of the volumes. The zonated liver has the pools in every zone.
    """
    variants = _zonated() if zonated else Variants()
    d = _definition(f"sub_balance_{zonated}", variants=variants)
    r = load(build(d, tmp_path))
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    zones = ZONES if zonated else (None,)
    r[ids.iv_dose(S)] = 10.0
    start = _amounts(r, zones)
    assert start > 0
    r.simulate(times=np.linspace(0.0, 2880.0, 97), selections=["time"])
    assert _amounts(r, zones) == pytest.approx(start, rel=1e-6)
    for zone in zones:
        suffix = "" if zone is None else f"_{zone}"
        cyto, mito = r[f"[{_li('pyr' + suffix)}]"], r[f"[{_li('pyr_mito' + suffix)}]"]
        assert cyto > 0
        # the mitochondria follow the cytosol, which the drug still fills
        assert mito == pytest.approx(cyto, rel=1e-2)
        assert r[_li("Vmito" + suffix)] == pytest.approx(
            F_MITO * r[_li("Vcell" + suffix)], rel=1e-12
        )


def test_the_zones_have_the_organelles_of_the_liver(tmp_path: Path) -> None:
    """The mitochondria of the zones sum to the share of the cells of the liver."""
    d = _definition("sub_zones", variants=_zonated())
    r = load(build(d, tmp_path))
    cells = sum(r[_li(f"Vcell_{z}")] for z in ZONES)
    mito = sum(r[_li(f"Vmito_{z}")] for z in ZONES)
    cyto = sum(r[_li(f"Vcyto_{z}")] for z in ZONES)
    assert mito == pytest.approx(F_MITO * cells, rel=1e-12)
    assert mito + cyto == pytest.approx(cells, rel=1e-12)
    model = _model(build(d, tmp_path / "again").flat_path)
    assert model.getReaction(_li("PYRTM_z2")).getCompartment() == _li("Vmito_z2")
    assert model.getSpecies(_li("pyr_mito_z2")).getCompartment() == _li("Vmito_z2")


def test_two_organelles_and_an_observer_of_them(tmp_path: Path) -> None:
    """The cytosol is the cell without every declared organelle; an observer reads them."""
    d = _definition(
        "sub_two",
        subcellular=[
            Subcellular(Organ.LIVER, "mito", 0.2),
            Subcellular("liver", Organelle.ENDOPLASMIC_RETICULUM, 0.1),
        ],
        observers=[
            Observer(
                "f_cyto",
                f"{_li('Vcyto')} / {_li('Vcell')}",
                U.dimensionless,
                "share of the cytosol in the cells of the liver",
            )
        ],
    )
    r = load(build(d, tmp_path))
    cells = r[_li("Vcell")]
    assert r[_li("Ver")] == pytest.approx(0.1 * cells, rel=1e-12)
    assert r[_li("Vcyto")] == pytest.approx(0.7 * cells, rel=1e-12)
    assert r["f_cyto"] == pytest.approx(0.7, rel=1e-12)


def test_a_definition_without_organelles_has_none_of_their_elements(
    tmp_path: Path,
) -> None:
    """No compartment and no fraction without `PBPKDefinition.subcellular`."""
    model = _model(build(definition(sid="sub_none"), tmp_path).flat_path)
    tokens = tuple(o.value for o in Organelle)
    for element in (*model.getListOfCompartments(), *model.getListOfParameters()):
        sid = element.getId()
        assert not any(f"V{t}" in sid or f"f_{t}_" in sid for t in tokens), sid


def _reaction(**overrides: object) -> CustomReaction:
    """The carrier of the mitochondria with overrides."""
    return dataclasses.replace(_network()[1], **overrides)


@pytest.mark.parametrize(
    ("overrides", "match"),
    [
        (
            {"subcellular": [Subcellular(Organ.LIVER, Organelle.CYTOSOL, 0.5)]},
            "the cytosol is the cell without its declared organelles",
        ),
        (
            {"subcellular": [Subcellular(Organ.LIVER, "mito", 0.2)] * 2},
            "subcellular compartment 'mitochondrion' of organ 'li': declared twice",
        ),
        (
            {"subcellular": [Subcellular(Organ.LIVER, "mito", 1.0)]},
            r"fraction must be in \(0, 1\), got 1.0",
        ),
        (
            {"subcellular": [Subcellular(Organ.LIVER, "mito", Value(0.2, U.mM))]},
            "subcellular compartment 'mitochondrion' of organ 'li': fraction",
        ),
        (
            {
                "subcellular": [
                    Subcellular(Organ.LIVER, "mito", 0.6),
                    Subcellular(Organ.LIVER, "er", 0.4),
                ]
            },
            "take 1 of the cell volume, which leaves no cytosol",
        ),
        (
            {"subcellular": [Subcellular(Organ.MUSCLE, "mito", 0.2)]},
            "Custom reaction 'PYRTM': the organ 'li' has no subcellular compartment "
            "'mito'",
        ),
        (
            {"chemistry": [_network()[0], _reaction(organelle=Organelle.NUCLEUS)]},
            "the organ 'li' has no subcellular compartment 'nuc'",
        ),
        (
            {"chemistry": [_network()[0], _reaction(part=Part.TISSUE)]},
            r"a reaction of an organelle is one of the cells \(`Part.INTRACELLULAR`\)",
        ),
        (
            {
                "subcellular": [Subcellular(Organ.KIDNEY, "mito", 0.2)],
                "chemistry": [],
                "variants": Variants(organs={Organ.KIDNEY: "nephron"}),
            },
            "organ 'ki': the variant 'NephronKidney' builds no subcellular",
        ),
        (
            {
                "subcellular": [Subcellular(Organ.SMALL_INTESTINE, "mito", 0.2)],
                "chemistry": [],
            },
            "organ 'si': the variant 'SegmentedIntestine' builds no subcellular",
        ),
        (
            {
                "subcellular": [Subcellular(Organ.LARGE_INTESTINE, "mito", 0.2)],
                "chemistry": [],
            },
            "organ 'la': the organ is not built, the intestine replaces it",
        ),
    ],
    ids=[
        "cytosol",
        "twice",
        "fraction",
        "unit",
        "no cytosol",
        "other organ",
        "organelle of the reaction",
        "part of the reaction",
        "variant",
        "intestine",
        "large intestine",
    ],
)
def test_wrong_subcellular_compartments_are_refused(
    overrides: dict[str, object], match: str
) -> None:
    """The validation names the organ, the organelle and the reaction."""
    with pytest.raises(ValueError, match=match):
        _definition("sub_wrong", **overrides).validate()


def test_an_unknown_organelle_is_refused() -> None:
    """An organelle is a member of `Organelle`, by member, value or name."""
    assert Subcellular("li", "MITOCHONDRION", 0.1).organelle is Organelle.MITOCHONDRION
    with pytest.raises(ValueError, match="vacuole"):
        Subcellular(Organ.LIVER, "vacuole", 0.1)
