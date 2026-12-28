"""The reactions of a substance in the plasma of the blood: `PlasmaReaction`."""

from pathlib import Path
from typing import Any

import libsbml
import pytest

from pkpdsim.pbpk import (
    MM,
    Binding,
    Excretion,
    Kp,
    PBPKDefinition,
    PlasmaReaction,
    Pool,
    Route,
    Substance,
    build,
    ids,
)
from pkpdsim.pbpk.chemistry import FirstOrder, Metabolism, RateOf
from pkpdsim.pbpk.organs import Organ

from .conftest import dose_amount, individual, individuals, total_amount

K = 0.02  # the clearance of the reaction per litre of plasma (1/min)


def drug(sid: str = "drg", **fields: Any) -> Substance:  # noqa: ANN401
    """Get a drug which distributes into every tissue."""
    values: dict[str, Any] = {
        "sid": sid,
        "name": f"drug {sid}",
        "mr": 300.0,
        "binding": Binding(fu=0.5, protein="albumin"),
        "distribution": Kp(2.0, ftissue=1.0),
        "excretion": Excretion(),
    }
    values.update(fields)
    return Substance(**values)


def reaction(**fields: Any) -> PlasmaReaction:  # noqa: ANN401
    """Get the conversion of the drug into its metabolite in the plasma."""
    values: dict[str, Any] = {
        "sid": "DRG2MET",
        "substrate": "drg",
        "products": {"met": 1.0},
        "kinetics": FirstOrder(k=K),
    }
    values.update(fields)
    return PlasmaReaction(**values)


def with_plasma(*reactions: PlasmaReaction, **fields: Any) -> PBPKDefinition:  # noqa: ANN401
    """Get the definition of the drug and its metabolite with plasma reactions."""
    values: dict[str, Any] = {
        "sid": "plasma",
        "substances": [drug(), drug("met")],
        "routes": [Route.iv("drg")],
        "plasma": list(reactions),
    }
    values.update(fields)
    return PBPKDefinition(**values)


def formula(path: Path, rid: str) -> str:
    """Get the rate law of a reaction of an SBML file as infix."""
    doc = libsbml.readSBMLFromFile(str(path))
    r = doc.getModel().getReaction(rid)
    assert r is not None, rid
    return libsbml.formulaToL3String(r.getKineticLaw().getMath())


def test_every_blood_pool_carries_the_reaction(tmp_path: Path) -> None:
    """One reaction per pool, on the unbound concentration, per litre of plasma."""
    result = build(with_plasma(reaction()), tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    for pool in Pool:
        rid = f"DRG2MET_{pool.value}"
        assert formula(result.flat_path, rid) == (
            f"DRG2MET_k * V{pool.value}_pl * fu_drg * C{pool.value}_drg"
        )
        r = model.getReaction(rid)
        assert [s.getSpecies() for s in r.getListOfReactants()] == [
            ids.pool_species(pool, "drg")
        ]
        assert [s.getSpecies() for s in r.getListOfProducts()] == [
            ids.pool_species(pool, "met")
        ]
    assert model.getParameter("DRG2MET_k").getValue() == K
    assert len(list(Pool)) == 3


def test_the_rate_follows_the_plasma_volume(tmp_path: Path) -> None:
    """`k*V<pool>_pl*fu*C`: a larger individual converts faster."""
    path = build(with_plasma(reaction()), tmp_path).flat_path
    person = individuals(path)
    rates, volumes = [], []
    for bw in (73.0, 110.0):
        r = person(**{ids.BW: bw})
        r["[Cve_drg]"] = 1.0
        rates.append(r["DRG2MET_ve"])
        volumes.append(r["Vve_pl"])
        assert r["DRG2MET_ve"] == pytest.approx(K * r["Vve_pl"] * r["fu_drg"], 1e-12)
    assert volumes[1] > 1.1 * volumes[0]
    assert rates[1] / rates[0] == pytest.approx(volumes[1] / volumes[0], rel=1e-12)


def test_the_reaction_keeps_the_mass(tmp_path: Path) -> None:
    """The substrate becomes the product, nothing is lost."""
    r = individual(build(with_plasma(reaction()), tmp_path).flat_path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    r[ids.iv_dose("drg")] = 100.0
    start = sum(total_amount(r, s) for s in ("drg", "met")) + dose_amount(r, "drg")
    for end in (10.0, 600.0, 6000.0):
        r.simulate(0, end, 3)
        assert sum(total_amount(r, s) for s in ("drg", "met")) + dose_amount(
            r, "drg"
        ) == pytest.approx(start, rel=1e-8)
        assert r["[Cve_met]"] > 0
        r.reset()
        r[ids.iv_dose("drg")] = 100.0


def test_a_reaction_without_a_product_eliminates(tmp_path: Path) -> None:
    """An empty `products` is an elimination: the substrate leaves the model."""
    r = individual(
        build(
            with_plasma(reaction(products={}, kinetics=FirstOrder(k=1.0))), tmp_path
        ).flat_path
    )
    r[ids.iv_dose("drg")] = 100.0
    amounts = []
    for end in (10.0, 600.0, 6000.0):
        r.simulate(0, end, 3)
        amounts.append(total_amount(r, "drg"))
        assert r["[Cve_met]"] == 0.0
        r.reset()
        r[ids.iv_dose("drg")] = 100.0
    assert amounts[0] > amounts[1] > amounts[2]
    assert amounts[2] < 0.1 * amounts[0]


def test_michaelis_menten_kinetics(tmp_path: Path) -> None:
    """`Vmax*V<pool>_pl*Cu/(Km + Cu)`, both constants of the top model."""
    d = with_plasma(reaction(kinetics=MM(vmax=0.1, km=0.4)))
    result = build(d, tmp_path)
    model = libsbml.readSBMLFromFile(str(result.flat_path)).getModel()
    assert formula(result.flat_path, "DRG2MET_ve") == (
        "DRG2MET_Vmax * Vve_pl * (fu_drg * Cve_drg) / (DRG2MET_Km + fu_drg * Cve_drg)"
    )
    assert model.getParameter("DRG2MET_Vmax").getValue() == 0.1
    assert model.getParameter("DRG2MET_Km").getValue() == 0.4


@pytest.mark.parametrize(
    ("fields", "message"),
    [
        ({"substrate": "nope"}, "unknown substrate 'nope'"),
        ({"products": {"nope": 1.0}}, "unknown product 'nope'"),
        ({"products": {"drg": 1.0}}, "is the substrate"),
        ({"products": {"met": 0.0}}, "which is not positive"),
        ({"kinetics": FirstOrder(k=-1.0)}, "k"),
        ({"kinetics": FirstOrder(k=K, per_volume=False)}, "'per_volume' is False"),
        ({"kinetics": FirstOrder(k=RateOf("OTHER", 1.0))}, "it is in no organ"),
    ],
)
def test_a_reaction_which_is_refused(fields: dict[str, Any], message: str) -> None:
    with pytest.raises(ValueError, match=message):
        with_plasma(reaction(**fields)).validate()


def test_two_reactions_with_one_id_are_refused() -> None:
    with pytest.raises(ValueError, match="several plasma reactions"):
        with_plasma(reaction(), reaction(products={})).validate()


def test_an_id_of_the_chemistry_is_refused() -> None:
    """The constants of a plasma reaction are of the top model, as `<sid>_k` is."""
    d = with_plasma(
        reaction(),
        chemistry=[
            Metabolism("DRG2MET", Organ.LIVER, "drg", {"met": 1.0}, FirstOrder(k=0.1))
        ],
    )
    with pytest.raises(ValueError, match="a process of the chemistry has the same id"):
        d.validate()
