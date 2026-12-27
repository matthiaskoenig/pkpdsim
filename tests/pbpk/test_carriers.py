"""Tests of the carriers of a substance: reversible transport, its regulation, no passive exchange.

A substance which passes the membrane of the cells by its carriers only
(`carriers` of its distribution) has the interstitium and the cells of the
organ without a passive exchange; a reversible carrier (`ReversibleMM`) moves
it along the gradient of the unbound concentrations, and the capacity of a
transport follows a state of the organ (`Transport.regulation`).
"""

import dataclasses
from pathlib import Path

import libsbml
import pytest
from core_runner import CoreRunner
from sbmlutils.factory import Parameter, Species
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import (
    MM,
    CustomReaction,
    Direction,
    Erythrocytes,
    Inhibition,
    Kp,
    Membrane,
    ModelParameter,
    NephronKidney,
    Organ,
    Part,
    PBPKDefinition,
    RateOf,
    ReversibleMM,
    Route,
    SegmentedIntestine,
    Substance,
    Transport,
    U,
    Value,
    Variants,
    ZonatedLiver,
    build,
    ids,
)
from pkpdsim.sbml.domains import NONNEGATIVE

from .conftest import dose_amount, load, total_amount

G = "glc"
CELLS = (Organ.LIVER, Organ.MUSCLE)


def _glucose(**distribution: object) -> Substance:
    """Glucose: in the blood, with cells in the liver and the muscle by carriers only."""
    fields: dict[str, object] = {
        "organs": CELLS,
        "overrides": dict.fromkeys(CELLS, 0.8),
        "carriers": CELLS,
    }
    fields.update(distribution)
    return Substance(
        G,
        name="glucose",
        mr=180.16,
        erythrocytes=Erythrocytes("equilibrium", bp=1.0),
        distribution=Kp(**fields),  # ty: ignore[invalid-argument-type]
    )


def _glut2(**fields: object) -> Transport:
    """GLUT2 of the liver: a reversible carrier of the basolateral membrane."""
    values: dict[str, object] = {
        "sid": "GLUT2",
        "organ": Organ.LIVER,
        "substance": G,
        "direction": Direction.INFLUX,
        "membrane": Membrane.BASOLATERAL,
        "kinetics": ReversibleMM(
            vmax=Value(1.0, U.mmole_per_min_l), km=Value(42.0, U.mM)
        ),
    }
    values.update(fields)
    return Transport(**values)  # ty: ignore[invalid-argument-type]


def _glut4(regulation: str | None = "GLUT4_membrane / GLUT4_total") -> Transport:
    """GLUT4 of the muscle, whose capacity follows its fraction in the membrane."""
    return Transport(
        "GLUT4",
        Organ.MUSCLE,
        G,
        "influx",  # ty: ignore[invalid-argument-type]
        "basolateral",  # ty: ignore[invalid-argument-type]
        ReversibleMM(vmax=0.5, km=5.0, keq=2.0, km_product=10.0),
        protein="SLC2A4",
        regulation=regulation,
    )


def _translocation() -> CustomReaction:
    """The translocation of GLUT4 between its pool and the membrane of the muscle."""
    return CustomReaction(
        "GLUT4_fusion",
        Organ.MUSCLE,
        Part.INTRACELLULAR,
        "GLUT4_pool <=> GLUT4_membrane",
        "k_fus * (f_fusion * GLUT4_pool - GLUT4_membrane)",
        parameters=[
            ModelParameter(
                "k_fus", Value(0.1, U.per_min), U.per_min, domain=NONNEGATIVE
            ),
            Parameter(
                "GLUT4_total",
                "GLUT4_membrane + GLUT4_pool",
                U.mmole,
                constant=False,
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            ),
        ],
        species=[
            Species(
                sid,
                compartment="Vcell",
                initialAmount=amount,
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=True,
                sboTerm=SBO.MACROMOLECULE,
            )
            for sid, amount in (("GLUT4_membrane", 0.25), ("GLUT4_pool", 0.75))
        ],
    )


def _definition(sid: str, **overrides: object) -> PBPKDefinition:
    """Glucose with GLUT2 in the liver and the regulated GLUT4 in the muscle."""
    fields: dict[str, object] = {
        "sid": sid,
        "substances": [_glucose()],
        "chemistry": [_glut2(), _glut4(), _translocation()],
        "routes": [Route.iv(G)],
        "parameters": [
            ModelParameter(
                "f_fusion",
                Value(1.0 / 3.0, U.dimensionless),
                U.dimensionless,
                domain=NONNEGATIVE,
            )
        ],
    }
    fields.update(overrides)
    return PBPKDefinition(**fields)  # ty: ignore[invalid-argument-type]


_DOCUMENTS: dict[Path, libsbml.SBMLDocument] = {}
"""The documents read, which own the reactions the tests look at."""


def _reaction(path: Path, rid: str) -> libsbml.Reaction:
    """A reaction of a model file."""
    if path not in _DOCUMENTS:
        _DOCUMENTS[path] = libsbml.readSBMLFromFile(str(path))
    reaction = _DOCUMENTS[path].getModel().getReaction(rid)
    assert reaction is not None, rid
    return reaction


def _law(path: Path, rid: str) -> str:
    """The rate law of a reaction of a model file."""
    return libsbml.formulaToL3String(_reaction(path, rid).getKineticLaw().getMath())


@pytest.fixture(scope="module")
def carriers(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The flat model of glucose with its carriers."""
    return build(_definition("carriers"), tmp_path_factory.mktemp("carriers")).flat_path


def _runner(path: Path) -> CoreRunner:
    """Load a flat model with tight tolerances."""
    r = CoreRunner(path)
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    return r


def test_the_cells_of_carriers_have_no_passive_exchange(carriers: Path) -> None:
    """`carriers`: interstitium and cells without `ps` or `ftissue`, `PS_<s>` is 0.

    The Kp of the organ still sets the partition of the cells, the other
    organs hold the substance in their blood only.
    """
    r = _runner(carriers)
    species = set(r.model.getFloatingSpeciesIds())
    for organ in CELLS:
        assert r[ids.flat(organ, ids.ps(G))] == 0.0
        assert ids.flat(organ, ids.species(Part.INTERSTITIAL, G)) in species
        assert ids.flat(organ, ids.species(Part.INTRACELLULAR, G)) in species
        assert (
            r[ids.flat(organ, ids.k_cell_pls(G))]
            != r[ids.flat(organ, ids.k_int_pls(G))]
        )
    assert ids.flat(Organ.BRAIN, ids.species(Part.INTRACELLULAR, G)) not in species
    parameters = set(r.model.getGlobalParameterIds())
    assert ids.ftissue(G) not in parameters
    assert ids.flat(Organ.LIVER, ids.kps(G)) not in parameters


def test_the_reversible_carrier_follows_the_gradient(carriers: Path) -> None:
    """`v = Vmax*V/Km * (S - P/Keq) / (1 + S/Km + P/Km)` on the unbound concentrations."""
    r = _runner(carriers)
    li = Organ.LIVER
    cis, cic = (
        ids.flat(li, ids.species(p, G)) for p in (Part.INTERSTITIAL, Part.INTRACELLULAR)
    )
    vmax, km, keq = (r[ids.flat(li, f"GLUT2_{x}")] for x in ("Vmax", "Km", "Keq"))
    assert (vmax, km, keq) == (1.0, 42.0, 1.0)
    assert ids.flat(li, "GLUT2_Km_product") not in r.model.getGlobalParameterIds()
    v = r[ids.organ_volume(li)] * r[ids.F_FUNCTIONAL]
    for outside, inside in ((8.0, 2.0), (2.0, 8.0), (5.0, 5.0)):
        r[f"[{cis}]"], r[f"[{cic}]"] = outside, inside
        s = r[ids.flat(li, ids.unbound(Part.INTERSTITIAL, G))]
        p = r[ids.flat(li, ids.unbound(Part.INTRACELLULAR, G))]
        expected = vmax * v / km * (s - p / keq) / (1 + s / km + p / km)
        assert r[ids.flat(li, "GLUT2")] == pytest.approx(expected, rel=1e-12)
    # equal total concentrations are no equilibrium, equal unbound ones are
    assert r[ids.flat(li, "GLUT2")] != 0.0
    reaction = _reaction(carriers, ids.flat(li, "GLUT2"))
    assert reaction.getReversible()
    assert reaction.getSBOTermID() == SBO.TRANSPORT_REACTION.replace("_", ":")
    assert [x.getSpecies() for x in reaction.getListOfReactants()] == [cis]
    assert [x.getSpecies() for x in reaction.getListOfProducts()] == [cic]


def test_the_cells_reach_the_equilibrium_of_the_carrier(carriers: Path) -> None:
    """The cells approach `P = Keq*S` unbound, through the carrier alone; the mass is kept."""
    r = _runner(carriers)
    r[ids.iv_dose(G)] = 900.0
    r.simulate(0, 3000, 20)
    given = 900.0 / r[ids.mr(G)]
    assert total_amount(r, G) + dose_amount(r, G) == pytest.approx(given, rel=1e-8)
    for organ, keq in ((Organ.LIVER, 1.0), (Organ.MUSCLE, 2.0)):
        s = r[ids.flat(organ, ids.unbound(Part.INTERSTITIAL, G))]
        p = r[ids.flat(organ, ids.unbound(Part.INTRACELLULAR, G))]
        assert s > 0.01
        assert p / s == pytest.approx(keq, rel=1e-6)


def test_the_regulation_scales_the_capacity(carriers: Path) -> None:
    """The rate is the regulation times the carrier, its species are modifiers.

    The fraction of GLUT4 in the membrane follows the translocation, which a
    parameter of the definition drives: the uptake follows it.
    """
    mu = Organ.MUSCLE
    reaction = _reaction(carriers, ids.flat(mu, "GLUT4"))
    assert [m.getSpecies() for m in reaction.getListOfModifiers()] == [
        ids.flat(mu, "GLUT4_membrane")
    ]
    law = _law(carriers, ids.flat(mu, "GLUT4"))
    assert law.startswith(
        "((MU__GLUT4_membrane / MU__GLUT4_total) * MU__f_slc2a4 * MU__GLUT4_Vmax"
    )
    assert "MU__GLUT4_Km_product" in law
    r = _runner(carriers)
    cis = ids.flat(mu, ids.species(Part.INTERSTITIAL, G))
    r[f"[{cis}]"] = 5.0
    quarter = r[ids.flat(mu, "GLUT4")]
    assert quarter > 0
    r[ids.flat(mu, "GLUT4_membrane")], r[ids.flat(mu, "GLUT4_pool")] = 0.5, 0.5
    assert r[ids.flat(mu, "GLUT4")] == pytest.approx(2 * quarter, rel=1e-12)
    r["f_fusion"] = 3.0
    r.simulate(0, 200, 10)
    assert r[ids.flat(mu, "GLUT4_membrane")] == pytest.approx(0.75, rel=1e-6)


def test_the_carriers_of_a_substance_without_distribution(tmp_path: Path) -> None:
    """A substance without a Kp has the cells by its transport, a reversible carrier too.

    A capacity as a ratio of another carrier of the organ (`RateOf`) follows it.
    """
    second = _glut2(
        sid="GLUT1",
        kinetics=ReversibleMM(vmax=RateOf("GLUT2", 0.5), km=Value(3.0, U.mM)),
    )
    d = _definition(
        "plain",
        substances=[dataclasses.replace(_glucose(), distribution=None)],
        chemistry=[_glut2(), second],
        parameters=[],
    )
    r = load(build(d, tmp_path))
    li = Organ.LIVER
    assert r[ids.flat(li, ids.ps(G))] == 0.0
    assert r[ids.flat(li, "GLUT1_Vmax")] == 0.5
    r[ids.iv_dose(G)] = 900.0
    r.simulate(0, 3000, 20)
    s = r[ids.flat(li, ids.unbound(Part.INTERSTITIAL, G))]
    p = r[ids.flat(li, ids.unbound(Part.INTRACELLULAR, G))]
    assert p / s == pytest.approx(1.0, rel=1e-6)
    assert total_amount(r, G) + dose_amount(r, G) == pytest.approx(
        900.0 / r[ids.mr(G)], rel=1e-8
    )


def test_the_inhibitors_of_a_reversible_carrier(tmp_path: Path) -> None:
    """Competitive and uncompetitive inhibitors enter as in the Michaelis-Menten law.

    `Vmax*V/Km * (S - P/Keq) / ((1 + c) + (S/Km + P/Km)*(1 + u))`, which is
    the Michaelis-Menten law with inhibitors at `P = 0`.
    """
    inhibitor = Substance(
        "inh",
        name="inhibitor",
        mr=300.0,
        distribution=Kp(1.0, ftissue=1.0),
        inhibits=(Inhibition("SLC2A2", ki=2.0, kind="mixed", kiu=4.0),),
    )
    d = _definition(
        "inhibited",
        substances=[_glucose(), inhibitor],
        chemistry=[_glut2(protein="SLC2A2"), _glut4(None)],
        parameters=[],
        routes=[Route.iv(G), Route.iv("inh")],
    )
    r = load(build(d, tmp_path))
    li = Organ.LIVER
    cis, cic = (
        ids.flat(li, ids.species(p, G)) for p in (Part.INTERSTITIAL, Part.INTRACELLULAR)
    )
    r[f"[{cis}]"], r[f"[{cic}]"] = 8.0, 2.0
    free = r[ids.flat(li, "GLUT2")]
    r[f"[{ids.flat(li, ids.species(Part.TISSUE, 'inh'))}]"] = 6.0
    r[f"[{ids.flat(li, ids.species(Part.PLASMA, 'inh'))}]"] = 6.0
    s = r[ids.flat(li, ids.unbound(Part.INTERSTITIAL, G))]
    p = r[ids.flat(li, ids.unbound(Part.INTRACELLULAR, G))]
    law = _law(d_path := tmp_path / "inhibited_flat.xml", ids.flat(li, "GLUT2"))
    assert d_path.exists()
    assert "Ki_slc2a2_inh" in law and "Kiu_slc2a2_inh" in law
    v = (
        r[ids.organ_volume(li)]
        * r[ids.F_FUNCTIONAL]
        * r[ids.flat(li, ids.activity("SLC2A2"))]
    )
    bound = s / 42.0 + p / 42.0
    assert free == pytest.approx(v / 42.0 * (s - p) / (1 + bound), rel=1e-12)
    inhibited = r[ids.flat(li, "GLUT2")]
    assert 0 < inhibited < free
    # the inhibitor concentration follows from the rate: c and u of one I
    i = ((v / 42.0 * (s - p) / inhibited) - 1 - bound) / (1 / 2.0 + bound / 4.0)
    assert i > 0
    expected = v / 42.0 * (s - p) / ((1 + i / 2.0) + bound * (1 + i / 4.0))
    assert inhibited == pytest.approx(expected, rel=1e-12)


def test_a_carrier_in_the_zones_of_the_liver(tmp_path: Path) -> None:
    """The zonated liver places the carrier and its regulation in every zone."""
    regulated = _glut2(regulation="Cpl_glc / (Cpl_glc + K_glc) * f_fusion")
    reaction = CustomReaction(
        "GLCUSE",
        Organ.LIVER,
        Part.INTRACELLULAR,
        "Cic_glc =>",
        "k_use * Vcell * Cic_glc",
        parameters=[
            ModelParameter(
                "k_use", Value(0.01, U.per_min), U.per_min, domain=NONNEGATIVE
            ),
            ModelParameter("K_glc", Value(5.0, U.mM), U.mM, domain=NONNEGATIVE),
        ],
    )
    d = _definition(
        "zonated",
        chemistry=[regulated, reaction],
        variants=Variants(organs={Organ.LIVER: ZonatedLiver(n_zones=3)}),
        substances=[
            _glucose(
                organs=(Organ.LIVER,),
                overrides={Organ.LIVER: 0.8},
                carriers=(Organ.LIVER,),
            )
        ],
    )
    result = build(d, tmp_path)
    for zone in ("z1", "z2", "z3"):
        rid = ids.flat(Organ.LIVER, f"GLUT2_{zone}")
        law = _law(result.flat_path, rid)
        assert law.startswith(
            f"((LI__Cpl_{zone}_glc / (LI__Cpl_{zone}_glc + LI__K_glc)) * f_fusion * "
        )
        assert f"LI__Cis_{zone}_glc" in law and f"LI__Cic_{zone}_glc" in law
        modifiers = _reaction(result.flat_path, rid).getListOfModifiers()
        assert [m.getSpecies() for m in modifiers] == [f"LI__Cpl_{zone}_glc"]
    r = load(result)
    r[ids.iv_dose(G)] = 900.0
    r.simulate(0, 600, 20)
    assert 0 < total_amount(r, G) + dose_amount(r, G) < 900.0 / r[ids.mr(G)]


def test_a_reversible_carrier_of_the_mucosa_and_the_tubule(tmp_path: Path) -> None:
    """The apical carrier of the intestine and of the nephron has a lumen on its other side."""
    apical = {
        "membrane": Membrane.APICAL,
        "kinetics": ReversibleMM(vmax=0.2, km=5.0),
    }
    d = _definition(
        "apical",
        substances=[dataclasses.replace(_glucose(), distribution=None)],
        chemistry=[
            _glut2(sid="SGLT_GU", organ=Organ.SMALL_INTESTINE, **apical),
            _glut2(sid="GLUT_KI", organ=Organ.KIDNEY, direction="efflux", **apical),
        ],
        parameters=[],
        routes=[Route.iv(G), Route.oral_solution(G)],
        variants=Variants(
            organs={
                Organ.SMALL_INTESTINE: SegmentedIntestine(),
                Organ.KIDNEY: NephronKidney(),
            }
        ),
    )
    result = build(d, tmp_path)
    gut = _reaction(result.flat_path, "GU__SGLT_GU_du")
    assert gut.getReversible()
    assert "GU__Clumen_du_glc" in _law(result.flat_path, "GU__SGLT_GU_du")
    assert "GU__Cmu_du_glc" in _law(result.flat_path, "GU__SGLT_GU_du")
    assert _reaction(result.flat_path, "KI__GLUT_KI").getReversible()
    r = load(result)
    r[ids.sol_dose(G)] = 900.0
    r.simulate(0, 600, 20)
    assert total_amount(r, G) + dose_amount(r, G) == pytest.approx(
        900.0 / r[ids.mr(G)], rel=1e-7
    )


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        (
            {"chemistry": [_glut2()]},
            r"the organs \['mu'\] of carriers have no Transport of 'glc'",
        ),
        (
            {
                "substances": [
                    _glucose(ps={Organ.LIVER: Value(1.0, U.per_min)}, ftissue=1.0)
                ]
            },
            r"the organs \['li'\] are in carriers and have a ps",
        ),
        (
            {"substances": [_glucose(carriers=(*CELLS, Organ.BRAIN))]},
            r"carriers for organs not entered: \['br'\]",
        ),
        (
            {"substances": [_glucose(carriers=(Organ.LIVER,))]},
            r"requires ftissue for the organs without ps: \['mu'\]",
        ),
        (
            {"chemistry": [_glut2(membrane="apical"), _glut4(), _translocation()]},
            "GLUT2: a reversible carrier .* has no compartment to return from",
        ),
        (
            {"chemistry": [_glut2(regulation="2 *"), _glut4(), _translocation()]},
            "GLUT2: the regulation cannot be parsed",
        ),
        (
            {"chemistry": [_glut2(regulation=" "), _glut4(), _translocation()]},
            "GLUT2: the regulation is empty",
        ),
        (
            {
                "chemistry": [
                    _glut2(kinetics=ReversibleMM(vmax=1.0, km=1.0, keq=0.0)),
                    _glut4(),
                    _translocation(),
                ]
            },
            "GLUT2: keq must be positive",
        ),
        (
            {
                "chemistry": [
                    _glut2(
                        sid="SGLT",
                        organ=Organ.SMALL_INTESTINE,
                        membrane="apical",
                        kinetics=MM(vmax=1.0, km=1.0),
                        regulation="f_fusion",
                    ),
                    _glut2(),
                    _glut4(),
                    _translocation(),
                ]
            },
            "SGLT: a regulation of a transport of the intestine is not placed",
        ),
    ],
    ids=[
        "no_transport",
        "ps",
        "not_entered",
        "ftissue",
        "apical_sink",
        "unparsable",
        "empty",
        "keq",
        "intestine",
    ],
)
def test_the_definition_refuses(overrides: dict[str, object], message: str) -> None:
    """The checks of the carriers of a definition, each with its message."""
    with pytest.raises(ValueError, match=message):
        _definition("refused", **overrides).validate()


def test_the_build_refuses_what_a_regulation_cannot_read(tmp_path: Path) -> None:
    """A regulation reads the organ and constants of the top model, nothing else.

    A reversible carrier into the urine of the standard kidney is refused by
    the build, which knows the variant.
    """
    unknown = _definition(
        "unknown", chemistry=[_glut2(regulation="Cve_glc / 5 mM")], parameters=[]
    )
    liver = dataclasses.replace(
        _glucose(),
        distribution=Kp(
            organs=frozenset({Organ.LIVER}),
            overrides={Organ.LIVER: 0.8},
            carriers=frozenset({Organ.LIVER}),
        ),
    )
    unknown = dataclasses.replace(unknown, substances=[liver])
    with pytest.raises(
        ValueError, match=r"The regulation of transport 'GLUT2' .* species of the body"
    ):
        build(unknown, tmp_path / "unknown")
    observer = dataclasses.replace(
        unknown, chemistry=[_glut2(regulation="Cve_free_glc / 5 mM")]
    )
    with pytest.raises(
        ValueError, match=r"The regulation of transport 'GLUT2' .* no elements"
    ):
        build(observer, tmp_path / "observer")
    urine = _definition(
        "urine",
        substances=[dataclasses.replace(_glucose(), distribution=None)],
        chemistry=[
            _glut2(
                sid="GLUT_KI",
                organ=Organ.KIDNEY,
                direction="efflux",
                membrane="apical",
            )
        ],
        parameters=[],
    )
    with pytest.raises(ValueError, match="the urine is a cumulative sink"):
        build(urine, tmp_path / "urine")
