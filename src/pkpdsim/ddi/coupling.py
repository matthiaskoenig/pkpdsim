"""Assemble PBPK definitions on one physiology without mutating inputs."""

import re
from collections.abc import Mapping, Sequence
from dataclasses import replace

from pkpdsim.pbpk import (
    Induction,
    Inhibition,
    Organ,
    PBPKDefinition,
    SegmentedIntestine,
    Sex,
    Stabilisation,
)
from pkpdsim.pbpk.routes import ORAL
from pkpdsim.sbml.values import equal_by_value

type Interaction = Inhibition | Induction | Stabilisation


def _shared[T](name: str, a: T | None, b: T | None) -> T | None:
    """Retain a specified setting and reject contradictory requirements."""
    if a is not None and b is not None and not equal_by_value(a, b):
        raise ValueError(f"Conflicting values for {name}.")
    return a if a is not None else b


def _intestine(
    left: PBPKDefinition, right: PBPKDefinition, gastric_source: PBPKDefinition | None
) -> tuple[PBPKDefinition, PBPKDefinition]:
    """Expand oral defaults within each package before joining the intestines."""
    organ = Organ.SMALL_INTESTINE
    a = left.variants.organs.get(organ)
    b = right.variants.organs.get(organ)
    if a is None and b is None:
        return left, right
    if a is None:
        a = SegmentedIntestine()
    if b is None:
        b = SegmentedIntestine()
    if not isinstance(a, SegmentedIntestine) or not isinstance(b, SegmentedIntestine):
        return left, right

    def settings(name: str) -> dict | None:
        values = {}
        for definition, gut in ((left, a), (right, b)):
            spec = getattr(gut, name)
            if spec is None:
                continue
            if not isinstance(spec, Mapping):
                spec = {r.substance: spec for r in definition.routes if r.kind in ORAL}
            for sid, value in spec.items():
                values[sid] = _shared(f"{name} of {sid}", values.get(sid), value)
        return values or None

    def transit[T](name: str, first: T | None, second: T | None) -> T | None:
        if gastric_source is not None:
            chosen = getattr(gastric_source.variants.organs.get(organ), name, None)
            if chosen is not None:
                return chosen
        return _shared(name, first, second)

    if a.mucosa_ps and b.mucosa_ps and a.mucosa_ps_per_volume != b.mucosa_ps_per_volume:
        raise ValueError("Conflicting units for mucosal exchange.")
    gut = SegmentedIntestine(
        ka=settings("ka"),
        fabs=settings("fabs"),
        f_ka_colon=settings("f_ka_colon"),
        regional=settings("regional"),
        conversions=(*a.conversions, *b.conversions),
        mucosa_ps=settings("mucosa_ps"),
        mucosa_ps_per_volume=(a if a.mucosa_ps else b).mucosa_ps_per_volume,
        ka_protein=settings("ka_protein"),
        ka_stomach=settings("ka_stomach"),
        t_stomach=transit("t_stomach", a.t_stomach, b.t_stomach),
        t_stomach_fed=transit("t_stomach_fed", a.t_stomach_fed, b.t_stomach_fed),
        fabs_fed=settings("fabs_fed"),
    )

    def updated(d: PBPKDefinition) -> PBPKDefinition:
        variants = replace(d.variants, organs={**d.variants.organs, organ: gut})
        return replace(d, variants=variants)

    return updated(left), updated(right)


def _pair(
    left: PBPKDefinition,
    right: PBPKDefinition,
    name: str,
    source: PBPKDefinition | None,
) -> PBPKDefinition:
    """Combine two packages, preserving route segments and substance settings."""
    left, right = _intestine(left, right, source)
    # pkpdsim keys routes by kind and substance. A direct lumen dose also
    # has a segment, so retain these separately (e.g. talinolol perfusions).
    lumen = {}
    for route in (*left.routes, *right.routes):
        if route.kind == "lumen":
            key = (route.substance, route.segment)
            lumen[key] = _shared(f"lumen route {key}", lumen.get(key), route)
    model = PBPKDefinition.combine(
        *(
            replace(d, routes=tuple(r for r in d.routes if r.kind != "lumen"))
            for d in (left, right)
        ),
        sid=name,
    )
    return replace(
        model,
        routes=(*model.routes, *lumen.values()),
        bile_transit=_shared("bile_transit", left.bile_transit, right.bile_transit),
    )


def couple(
    models: Mapping[str, PBPKDefinition],
    *,
    sex: Sex | None = None,
    gastric_emptying_from: str | None = None,
    pk_only: bool = False,
    interactions: Mapping[str, Sequence[Interaction]] | None = None,
) -> PBPKDefinition:
    """Combine two or more named definitions and apply explicit protein effects.

    Names must be unique SBML identifiers. To settle conflicts, supply a
    common sex and/or the model owning shared gastric transit. Each drug
    retains its absorption, partitioning and clearance. Effects are keyed
    by the acting substance ID. Input definitions remain unchanged.
    Removing PD is safe only when no PD component feeds back into the body.
    """
    if len(models) < 2:
        raise ValueError("At least two model packages are required.")
    if any(not re.fullmatch(r"[a-zA-Z_]\w*", name, re.ASCII) for name in models):
        raise ValueError("Model names must be SBML identifiers.")
    if gastric_emptying_from is not None and gastric_emptying_from not in models:
        raise ValueError("Choose one of the models for gastric_emptying_from.")
    definitions = []
    for definition in models.values():
        if pk_only:
            for component in definition.pd:
                if component.outputs:
                    raise ValueError(
                        f"Cannot remove PD component {component.model.sid!r} "
                        f"with feedback to {sorted(component.outputs)}."
                    )
            definition = replace(definition, pd=())
        if sex is not None:
            definition = replace(definition, sex=sex)
        definitions.append(definition)

    # Apply only the settings actually defined in the selected source.
    # A missing fed transit time must not hide a conflict between other drugs.
    source = models[gastric_emptying_from] if gastric_emptying_from else None
    model = definitions[0]
    sid = "_".join(models) + "_body"
    for other in definitions[1:]:
        model = _pair(model, other, sid, source)
    if interactions:
        substances = {s.sid: s for s in model.substances}
        for sid, effects in interactions.items():
            if sid not in substances:
                raise ValueError(f"Unknown interacting substance {sid!r}.")
            for effect in effects:
                substance = substances[sid]
                match effect:
                    case Inhibition():
                        substance = replace(
                            substance, inhibits=(*substance.inhibits, effect)
                        )
                    case Induction():
                        substance = replace(
                            substance, induces=(*substance.induces, effect)
                        )
                    case Stabilisation():
                        substance = replace(
                            substance, stabilises=(*substance.stabilises, effect)
                        )
                    case _:
                        raise ValueError(f"Unsupported interaction for {sid!r}.")
                substances[sid] = substance
        model = replace(model, substances=tuple(substances.values()))
    model.validate()
    return model
