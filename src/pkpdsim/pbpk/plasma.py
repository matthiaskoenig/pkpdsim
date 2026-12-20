"""The reactions of a substance in the plasma of the blood.

A substance which reacts in the plasma itself has no organ: it converts
wherever the plasma is, not in a tissue. A prodrug hydrolysed by a plasma
esterase, the thiol-disulfide exchange of a sulfhydryl drug with the small
thiols of the plasma, the decay of a chemically unstable compound - each is a
reaction of the blood, and placing it in one organ would make its rate follow
the volume and the blood flow of that organ.

A `PlasmaReaction` is written into the plasma of every blood pool (venous,
arterial, portal) with one rate law and one set of constants of the top model,
so the circulating plasma converts at one rate per litre,

```
<sid>_<pool>: C<pool>_<substrate> -> C<pool>_<product>
  = <sid>_k * V<pool>_pl * fu_<s> * C<pool>_<s>                   (FirstOrder)
  = <sid>_Vmax * V<pool>_pl * Cu / (<sid>_Km + Cu)                (MM)
```

with `V<pool>_pl` the plasma volume of the pool, `<sid>_k` the clearance per
litre of plasma (1/min) and `<sid>_Vmax` the maximal rate per litre of plasma
(mmole/min/l). The reaction acts on the unbound concentration `fu_<s> *
C<pool>_<s>`, which is the reacting one; a substance which does not bind
(`fu_<s>` 1) reacts at its plasma concentration.

The scope is the plasma of the blood pools. The vascular plasma inside the
organs is not part of it: a reaction fast against the circulation would
convert there as well, and the constant of such a reaction is the clearance
per litre of the plasma of the pools, not of all the plasma of the body.
"""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from sbmlutils.factory import UnitType

from pkpdsim.pbpk.chemistry import MM, FirstOrder, RateOf
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Q, check_positive, check_unit

__all__ = ["PlasmaReaction", "check_plasma_reactions"]


@dataclass(frozen=True)
class PlasmaReaction:
    """A reaction of a substance in the plasma of the blood pools.

    Attributes:
        sid: the id of the reaction, unique in the definition and no id of
            the chemistry of an organ; the reaction of a pool is
            `<sid>_<pool>`, the constants are `<sid>_k` or `<sid>_Vmax` and
            `<sid>_Km` of the top model.
        substrate: the id of the substance which reacts.
        products: the fractions of the substrate converted into each
            product, by the id of the product; an empty mapping is an
            elimination (the substrate leaves the model).
        kinetics: the rate law on the unbound concentration, per litre of
            plasma: `FirstOrder` (the clearance `<sid>_k`, 1/min) or `MM`
            (`<sid>_Vmax` in mmole/min/l and `<sid>_Km` in mM).
        name: the name of the reaction in the model; the default names it
            after the substrate and its products.
        notes: what the reaction is and where its values come from.
    """

    sid: str
    substrate: str
    products: Mapping[str, float] = field(default_factory=dict)
    kinetics: FirstOrder | MM = field(default_factory=lambda: FirstOrder(k=0.0))
    name: str | None = None
    notes: str | None = None

    def __post_init__(self) -> None:
        """Freeze the products."""
        object.__setattr__(self, "products", dict(self.products))


def check_plasma_reactions(
    reactions: Iterable[PlasmaReaction], known: set[str]
) -> list[str]:
    """Check the plasma reactions of a definition, each on its own.

    A unique id, a known substrate and known products, no product which is
    the substrate, positive fractions and the constants of the rate law
    positive in their units.

    Args:
        reactions: the plasma reactions.
        known: the ids of the substances of the definition.

    Returns:
        The problems, naming the reaction.
    """
    reactions = list(reactions)
    problems: list[str] = []
    sids = [r.sid for r in reactions]
    twice = sorted({s for s in sids if sids.count(s) > 1})
    if twice:
        problems.append(f"several plasma reactions with the id {twice}")
    for r in reactions:
        where = f"plasma reaction '{r.sid}'"
        if r.substrate not in known:
            problems.append(f"{where}: unknown substrate '{r.substrate}'")
        for product, fraction in r.products.items():
            if product not in known:
                problems.append(f"{where}: unknown product '{product}'")
            if product == r.substrate:
                problems.append(
                    f"{where}: the product '{product}' is the substrate, a "
                    "reaction converts a substance into another one"
                )
            if fraction <= 0.0:
                problems.append(
                    f"{where}: the fraction of '{product}' is {fraction}, "
                    "which is not positive"
                )
        k = r.kinetics
        if isinstance(k, FirstOrder):
            if not k.per_volume:
                problems.append(
                    f"{where}: 'per_volume' is False, the clearance of a plasma "
                    "reaction is per litre of plasma"
                )
            if isinstance(k.k, RateOf):
                problems.append(
                    f"{where}: 'k' is the rate of another process, which a "
                    "plasma reaction cannot follow: it is in no organ"
                )
            else:
                problems += _constant(where, "k", k.k, U.per_min)
        elif isinstance(k.vmax, RateOf):
            problems.append(
                f"{where}: 'vmax' is the rate of another process, which a "
                "plasma reaction cannot follow: it is in no organ"
            )
        else:
            problems += _constant(where, "Vmax", k.vmax, U.mmole_per_min_l)
            problems += _constant(where, "Km", k.km, U.mM)
    return problems


def _constant(where: str, name: str, q: Q, unit: UnitType) -> list[str]:
    """The problems of one constant of a rate law: positive and in its unit."""
    return check_positive(where, name, q) + check_unit(where, name, q, unit)
