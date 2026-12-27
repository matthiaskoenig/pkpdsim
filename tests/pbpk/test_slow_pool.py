"""The slow (deep) pool of a tissue: `SlowPool`."""

import dataclasses
from pathlib import Path
from typing import Any

import libsbml
import pytest

from pkpdsim.pbpk import (
    Binding,
    Excretion,
    Kp,
    Mode,
    Observer,
    Organ,
    Part,
    PBPKDefinition,
    Route,
    SlowPool,
    Substance,
    Transport,
    U,
    Value,
    Variants,
    build,
    ids,
)
from pkpdsim.pbpk.chemistry import Direction, FirstOrder, Membrane

from .conftest import (
    assert_reference_sbml,
    dose_amount,
    individual,
    individuals,
    reference_definition,
    total_amount,
)

K = 2e-3  # the exchange of the pool per litre of tissue (1/min)
KP = 1.5  # the pool to the tissue at equilibrium


def drug(**fields: Any) -> Substance:  # noqa: ANN401
    """Get a drug in the merged tissue of every organ, filtered into the urine."""
    values: dict[str, Any] = {
        "sid": "drg",
        "name": "drug",
        "mr": 300.0,
        "binding": Binding(fu=0.5, protein="albumin"),
        "distribution": Kp(2.0, ftissue=1.0),
        "excretion": Excretion(urine=True),
    }
    values.update(fields)
    return Substance(**values)


def pool(**fields: Any) -> SlowPool:  # noqa: ANN401
    """Get the slow pool of the drug in muscle and skin."""
    values: dict[str, Any] = {
        "substance": "drg",
        "organs": frozenset({Organ.MUSCLE, Organ.SKIN}),
        "k": K,
        "kp": KP,
    }
    values.update(fields)
    return SlowPool(**values)


def with_pool(
    *pools: SlowPool,
    substance: Substance | None = None,
    **fields: Any,  # noqa: ANN401
) -> PBPKDefinition:
    """Get the definition of the drug with slow pools, an iv route."""
    values: dict[str, Any] = {
        "sid": "slow",
        "substances": [substance or drug()],
        "routes": [Route.iv("drg")],
        "slow_pools": list(pools),
    }
    values.update(fields)
    return PBPKDefinition(**values)


def reaction_formula(path: Path, rid: str) -> str:
    """Get the rate law of a reaction of an SBML file as infix."""
    doc = libsbml.readSBMLFromFile(str(path))
    reaction = doc.getModel().getReaction(rid)
    assert reaction is not None, rid
    return libsbml.formulaToL3String(reaction.getKineticLaw().getMath())


def test_every_organ_of_the_pool_has_its_species_and_exchange(tmp_path: Path) -> None:
    result = build(with_pool(pool()), tmp_path)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    model = doc.getModel()
    for organ in (Organ.MUSCLE, Organ.SKIN):
        sid = ids.flat(organ, ids.slow_species("drg"))
        species = model.getSpecies(sid)
        assert species is not None, sid
        assert species.getCompartment() == ids.flat(organ, "Vtissue")
        assert not species.getHasOnlySubstanceUnits()
        rid = ids.flat(organ, ids.slow_reaction("drg"))
        assert reaction_formula(result.flat_path, rid) == (
            f"kslow_drg * {ids.flat(organ, 'Vtissue')} * (Kpslow_drg * "
            f"{ids.flat(organ, 'Cti_drg')} - {sid})"
        )
    assert model.getSpecies(ids.flat(Organ.LIVER, ids.slow_species("drg"))) is None
    assert model.getParameter(ids.kslow("drg")).getValue() == K
    assert model.getParameter(ids.kp_slow("drg")).getValue() == KP
    assert ids.slow_species("drg") == "Cslow_drg"
    assert ids.kslow("drg") == "kslow_drg"
    assert ids.kp_slow("drg") == "Kpslow_drg"
    assert ids.slow_reaction("drg") == "J_slow_drg"


def test_the_pool_keeps_the_mass(tmp_path: Path) -> None:
    """Dose = body + urine at every time; the pool takes up a part of it."""
    r = individual(build(with_pool(pool()), tmp_path).flat_path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    r[ids.iv_dose("drg")] = 100.0
    start = total_amount(r, "drg") + dose_amount(r, "drg")
    pools = [ids.flat(o, ids.slow_species("drg")) for o in (Organ.MUSCLE, Organ.SKIN)]
    for end in (10.0, 600.0, 6000.0):
        r.simulate(0, end, 3)
        assert total_amount(r, "drg") + dose_amount(r, "drg") == pytest.approx(
            start, rel=1e-8
        )
        assert all(r[f"[{sid}]"] > 0 for sid in pools)
        r.reset()
        r[ids.iv_dose("drg")] = 100.0


def test_the_exchange_scales_with_the_tissue_volume(tmp_path: Path) -> None:
    """`k*Vtissue*(kp*Cti - Cslow)`: the rate follows the tissue of the individual."""
    path = build(with_pool(pool()), tmp_path).flat_path
    cti = ids.flat(Organ.MUSCLE, ids.species(Part.TISSUE, "drg"))
    vti = ids.flat(Organ.MUSCLE, "Vtissue")
    rid = ids.flat(Organ.MUSCLE, ids.slow_reaction("drg"))
    rates, volumes = [], []
    person = individuals(path)
    for bw in (73.0, 110.0):
        r = person(**{ids.BW: bw})
        r[f"[{cti}]"] = 1.0
        rates.append(r[rid])
        volumes.append(r[vti])
        assert r[rid] == pytest.approx(K * r[vti] * KP * 1.0, rel=1e-12)
    assert volumes[1] > 1.2 * volumes[0]
    assert rates[1] / rates[0] == pytest.approx(volumes[1] / volumes[0], rel=1e-12)


def test_the_pool_reaches_kp_times_the_tissue(tmp_path: Path) -> None:
    """Without elimination the pool reaches `Cslow = kp*Cti` in every organ of it."""
    d = with_pool(pool(k=0.05), substance=drug(excretion=Excretion()))
    r = individual(build(d, tmp_path).flat_path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    r[ids.iv_dose("drg")] = 10.0
    r.simulate(0, 20000, 3)
    for organ in (Organ.MUSCLE, Organ.SKIN):
        cti = r[f"[{ids.flat(organ, ids.species(Part.TISSUE, 'drg'))}]"]
        cslow = r[f"[{ids.flat(organ, ids.slow_species('drg'))}]"]
        assert cti > 0
        assert cslow == pytest.approx(KP * cti, rel=1e-6)


def test_an_endogenous_pool_starts_at_its_equilibrium(tmp_path: Path) -> None:
    """With a baseline the pool starts at `Kpslow*Kp*baseline` and stays there."""
    baseline = 0.01
    d = with_pool(pool(), substance=drug(excretion=Excretion(), baseline=baseline))
    r = individual(build(d, tmp_path).flat_path)
    sid = f"[{ids.flat(Organ.MUSCLE, ids.slow_species('drg'))}]"
    assert r[sid] == pytest.approx(KP * 2.0 * baseline, rel=1e-12)
    r.simulate(0, 1000, 3)
    assert r[sid] == pytest.approx(KP * 2.0 * baseline, rel=1e-8)


def test_the_constants_take_values_with_provenance(tmp_path: Path) -> None:
    k = Value(K, U.per_min, source="fit", notes="the fitted exchange")
    result = build(with_pool(pool(k=k)), tmp_path)
    doc = libsbml.readSBMLFromFile(str(result.flat_path))
    p = doc.getModel().getParameter(ids.kslow("drg"))
    assert p.getValue() == K
    assert "Fitted value." in p.getNotesString()
    assert "the fitted exchange" in p.getNotesString()


def test_an_observer_reads_the_pool(tmp_path: Path) -> None:
    """The pool of an organ is exposed as `C<o>_slow_<s>` (one exposure rule)."""
    flat = ids.flat(Organ.MUSCLE, ids.slow_species("drg"))
    observer = Observer("Aslow_mu_drg", f"{flat} * 1 litre", U.mmole, "pool amount")
    result = build(with_pool(pool(), observers=[observer]), tmp_path)
    r = individual(result.flat_path)
    assert ids.organ_species(Organ.MUSCLE, ids.slow_species("drg")) == "Cmu_slow_drg"
    assert "Cmu_slow_drg" in r.model.getGlobalParameterIds()


def test_the_species_of_the_substance_include_the_pool() -> None:
    assert ids.species_of("drg", ["MU__Cslow_drg", "MU__Cslow_drg_m", "Cslow_x"]) == [
        "MU__Cslow_drg"
    ]


def test_without_a_pool_the_sbml_is_unchanged(tmp_path: Path) -> None:
    assert reference_definition().slow_pools == ()
    assert_reference_sbml(build(reference_definition(), tmp_path))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"substance": "xyz"}, r"slow pool of 'xyz': unknown substance"),
        ({"organs": frozenset()}, r"slow pool of 'drg': no organs"),
        ({"k": 0.0}, r"slow pool of 'drg': k must be positive"),
        ({"kp": -1.0}, r"slow pool of 'drg': kp must be positive"),
        (
            {"k": Value(K, U.l_per_min)},
            r"slow pool of 'drg': k must be in 1/min",
        ),
        (
            {"organs": frozenset({Organ.LARGE_INTESTINE})},
            r"slow pool of 'drg': organ 'la' is not built",
        ),
        (
            {"organs": frozenset({Organ.SMALL_INTESTINE})},
            r"slow pool of 'drg': organ 'si' is the variant 'segmented'",
        ),
    ],
)
def test_an_invalid_pool_is_refused(change: dict[str, Any], message: str) -> None:
    with pytest.raises(ValueError, match=message):
        with_pool(pool(**change)).validate()


def test_a_pool_needs_the_merged_tissue() -> None:
    """The pool exchanges with `Cti`: the flow-limited and the full form have none."""
    for dist in (
        Kp(2.0, mode=Mode.PERFUSION),
        Kp(2.0, mode=Mode.PERMEABILITY, ftissue=1.0),
        Kp(2.0, ftissue=1.0, organs=frozenset({Organ.LIVER})),
    ):
        with pytest.raises(ValueError, match=r"organ 'mu' has no merged tissue"):
            with_pool(pool(), substance=drug(distribution=dist)).validate()
    transport = Transport(
        "DRGIM",
        Organ.MUSCLE,
        "drg",
        Direction.INFLUX,
        Membrane.BASOLATERAL,
        FirstOrder(k=1.0),
    )
    with pytest.raises(ValueError, match=r"organ 'mu' has no merged tissue"):
        with_pool(pool(), chemistry=[transport]).validate()


def test_a_pool_in_a_variant_is_refused() -> None:
    d = with_pool(
        pool(organs=frozenset({Organ.LIVER})),
        variants=Variants(organs={Organ.LIVER: "zonated"}),
    )
    with pytest.raises(ValueError, match=r"organ 'li' is the variant 'zonated'"):
        d.validate()


def test_one_pool_per_substance() -> None:
    with pytest.raises(ValueError, match=r"several slow pools of \['drg'\]"):
        with_pool(pool(), pool(organs=frozenset({Organ.ADIPOSE}))).validate()


def test_combine_takes_the_pools_of_the_definitions() -> None:
    first = with_pool(pool())
    other = with_pool(substance=drug(), sid="other")
    combined = PBPKDefinition.combine(first, other, sid="both")
    assert list(combined.slow_pools) == [pool()]
    changed = with_pool(pool(k=2 * K), sid="changed")
    with pytest.raises(ValueError, match="the slow pool 'drg' is defined differently"):
        PBPKDefinition.combine(first, changed, sid="both")


def test_the_organs_are_normalised() -> None:
    """Members, values and names in any collection are held as a frozenset."""
    expected = frozenset({Organ.MUSCLE, Organ.SKIN})
    for organs in (
        ["mu", "skin"],
        ("MUSCLE", Organ.SKIN),
        {"mu", "sk"},
        frozenset({Organ.MUSCLE, "skin"}),
    ):
        p = SlowPool("drg", organs, k=K, kp=KP)
        assert isinstance(p.organs, frozenset)
        assert p.organs == expected
    p = pool(organs=["mu", "skin"])
    with pytest.raises(ValueError, match=r"SlowPool\.organs"):
        pool(organs=["nowhere"])
    assert dataclasses.replace(p, k=1.0).k == 1.0


# --- the pool fed from the plasma of the organ ------------------------------------


def test_the_pool_exchanges_with_the_tissue_by_default() -> None:
    assert pool().source is Part.TISSUE
    for text in ("pl", "plasma", "PLASMA", Part.PLASMA):
        assert pool(source=text).source is Part.PLASMA


def test_a_plasma_pool_exchanges_with_the_plasma_of_the_organ(tmp_path: Path) -> None:
    """`k*Vtissue*(kp*Cpl - Cslow)`: the pool in the tissue volume, fed from the plasma."""
    result = build(with_pool(pool(source=Part.PLASMA)), tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    for organ in (Organ.MUSCLE, Organ.SKIN):
        sid = ids.flat(organ, ids.slow_species("drg"))
        assert model.getSpecies(sid).getCompartment() == ids.flat(organ, "Vtissue")
        rid = ids.flat(organ, ids.slow_reaction("drg"))
        assert reaction_formula(result.flat_path, rid) == (
            f"kslow_drg * {ids.flat(organ, 'Vtissue')} * (Kpslow_drg * "
            f"{ids.flat(organ, 'Cpl_drg')} - {sid})"
        )
        reaction = model.getReaction(rid)
        assert [r.getSpecies() for r in reaction.getListOfReactants()] == [
            ids.flat(organ, "Cpl_drg")
        ]
        assert [r.getSpecies() for r in reaction.getListOfProducts()] == [sid]
    assert "Cpl" in model.getParameter(ids.kslow("drg")).getNotesString()
    assert model.getParameter(ids.kp_slow("drg")).getName() == (
        "slow pool to plasma coefficient drg"
    )


def test_a_plasma_pool_keeps_the_mass(tmp_path: Path) -> None:
    """Dose = body + urine at every time with the pool fed from the plasma."""
    r = individual(build(with_pool(pool(source=Part.PLASMA)), tmp_path).flat_path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    r[ids.iv_dose("drg")] = 100.0
    start = total_amount(r, "drg") + dose_amount(r, "drg")
    pools = [ids.flat(o, ids.slow_species("drg")) for o in (Organ.MUSCLE, Organ.SKIN)]
    for end in (10.0, 600.0, 6000.0):
        r.simulate(0, end, 3)
        assert total_amount(r, "drg") + dose_amount(r, "drg") == pytest.approx(
            start, rel=1e-8
        )
        assert all(r[f"[{sid}]"] > 0 for sid in pools)
        r.reset()
        r[ids.iv_dose("drg")] = 100.0


@pytest.mark.parametrize("source", [Part.TISSUE, Part.PLASMA])
def test_the_pool_reaches_kp_times_its_source(tmp_path: Path, source: Part) -> None:
    """Without elimination `Cslow = kp*Cti` (tissue) or `Cslow = kp*Cpl` (plasma)."""
    d = with_pool(pool(k=0.05, source=source), substance=drug(excretion=Excretion()))
    r = individual(build(d, tmp_path).flat_path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    r[ids.iv_dose("drg")] = 10.0
    r.simulate(0, 20000, 3)
    for organ in (Organ.MUSCLE, Organ.SKIN):
        c = r[f"[{ids.flat(organ, ids.species(source, 'drg'))}]"]
        cti = r[f"[{ids.flat(organ, ids.species(Part.TISSUE, 'drg'))}]"]
        cslow = r[f"[{ids.flat(organ, ids.slow_species('drg'))}]"]
        assert c > 0
        assert cslow == pytest.approx(KP * c, rel=1e-6)
        if source is Part.PLASMA:
            # the tissue at its Kp 2.0 of the plasma, the pool apart from it
            assert cti == pytest.approx(2.0 * c, rel=1e-6)


def test_an_endogenous_plasma_pool_starts_at_its_equilibrium(tmp_path: Path) -> None:
    """With a baseline the pool starts at `Kpslow*baseline` and stays there."""
    baseline = 0.01
    d = with_pool(
        pool(source=Part.PLASMA),
        substance=drug(excretion=Excretion(), baseline=baseline),
    )
    r = individual(build(d, tmp_path).flat_path)
    sid = f"[{ids.flat(Organ.MUSCLE, ids.slow_species('drg'))}]"
    assert r[sid] == pytest.approx(KP * baseline, rel=1e-12)
    r.simulate(0, 1000, 3)
    assert r[sid] == pytest.approx(KP * baseline, rel=1e-8)


def test_an_unknown_source_is_refused() -> None:
    with pytest.raises(ValueError, match=r"SlowPool\.source"):
        pool(source="nowhere")
    for part in (Part.INTERSTITIAL, Part.INTRACELLULAR, Part.BLOOD_CELLS, Part.ORGAN):
        with pytest.raises(
            ValueError,
            match=rf"slow pool of 'drg': the source '{part}' is neither the tissue "
            "nor the plasma",
        ):
            with_pool(pool(source=part)).validate()


def test_a_plasma_pool_needs_the_merged_tissue() -> None:
    """The pool lies in the volume of the merged tissue in both forms."""
    with pytest.raises(ValueError, match=r"organ 'mu' has no merged tissue"):
        with_pool(
            pool(source=Part.PLASMA),
            substance=drug(distribution=Kp(2.0, mode=Mode.PERFUSION)),
        ).validate()


# --- the saturable pool, the binding to a finite number of sites --------------

BMAX = 5e-4  # the capacity of the saturable pool per litre of tissue (mM)
KD = 2e-5  # the dissociation constant of the saturable pool (mM)


def saturable(**fields: Any) -> SlowPool:  # noqa: ANN401
    """Get the saturable slow pool of the drug in muscle and skin."""
    values: dict[str, Any] = {
        "substance": "drg",
        "organs": frozenset({Organ.MUSCLE, Organ.SKIN}),
        "k": K,
        "capacity": BMAX,
        "kd": KD,
    }
    values.update(fields)
    return SlowPool(**values)


def test_a_saturable_pool_is_the_capacity_and_the_dissociation_constant() -> None:
    """A pool with a capacity and a dissociation constant is saturable."""
    p = saturable()
    assert p.saturable
    assert p.kp is None
    assert not pool().saturable


def test_a_saturable_pool_writes_its_capacity_and_its_affinity(
    tmp_path: Path,
) -> None:
    """The top model carries `Bmaxslow_<s>` and `Kdslow_<s>`, not `Kpslow_<s>`."""
    model = build(with_pool(saturable()), tmp_path).flat_path
    doc = libsbml.readSBMLFromFile(str(model))
    sbml = doc.getModel()
    assert sbml.getParameter(ids.bmax_slow("drg")).getValue() == pytest.approx(BMAX)
    assert sbml.getParameter(ids.kd_slow("drg")).getValue() == pytest.approx(KD)
    assert sbml.getParameter(ids.kp_slow("drg")) is None
    assert sbml.getParameter(ids.kslow("drg")).getValue() == pytest.approx(K)


def test_a_saturable_pool_binds_by_mass_action(tmp_path: Path) -> None:
    """Its exchange is `kslow*Vtissue*((Bmaxslow - Cslow)*Cti/Kdslow - Cslow)`."""
    model = build(with_pool(saturable()), tmp_path).flat_path
    doc = libsbml.readSBMLFromFile(str(model))
    sbml = doc.getModel()
    reaction = sbml.getReaction(f"MU__{ids.slow_reaction('drg')}")
    assert reaction is not None
    formula = libsbml.formulaToL3String(reaction.getKineticLaw().getMath())
    for token in (
        ids.kslow("drg"),
        ids.bmax_slow("drg"),
        ids.kd_slow("drg"),
        ids.slow_species("drg"),
    ):
        assert token in formula, formula
    assert ids.kp_slow("drg") not in formula


def test_a_saturable_pool_saturates(tmp_path: Path) -> None:
    """Twice the dose does not put twice the amount into the pool."""
    path = build(with_pool(saturable()), tmp_path).flat_path
    pools = [ids.flat(o, ids.slow_species("drg")) for o in (Organ.MUSCLE, Organ.SKIN)]
    bound = []
    for dose in (1.0, 2.0):
        r = individual(path)
        r.integrator.absolute_tolerance = 1e-16
        r.integrator.relative_tolerance = 1e-12
        r[ids.iv_dose("drg")] = dose
        r.simulate(0, 600, 3)
        bound.append(sum(float(r[f"[{sid}]"]) for sid in pools))
    assert bound[0] > 0
    assert bound[1] < 2.0 * bound[0]


@pytest.mark.parametrize(
    ("fields", "expected"),
    [
        ({"kp": KP, "capacity": BMAX, "kd": KD}, "not the coefficient 'kp'"),
        ({"capacity": BMAX}, "needs 'kd'"),
        ({"kd": KD}, "needs 'capacity'"),
        ({}, "no 'kp'"),
    ],
)
def test_a_pool_states_either_a_coefficient_or_a_capacity(
    fields: dict[str, Any], expected: str
) -> None:
    """A pool is either linear with `kp` or saturable with `capacity` and `kd`."""
    values: dict[str, Any] = {
        "substance": "drg",
        "organs": frozenset({Organ.MUSCLE}),
        "k": K,
    }
    values.update(fields)
    with pytest.raises(ValueError, match=expected):
        with_pool(SlowPool(**values)).validate()
