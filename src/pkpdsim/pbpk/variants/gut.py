"""The builder of the intestine variants: wall, mucosa and chemistry.

`GutBuilder` builds the submodel `GU` of the segmented intestine and of the
single lumen (`pkpdsim.pbpk.variants.intestine`): the wall is the standard
organ of small and large intestine, the lumen that of `LumenBuilder`, the
mucosa and the chemistry of the small intestine are placed here.
"""

from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import replace

from sbmlutils.factory import ModelDefinition, Reaction
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.chemistry import (
    CustomReaction,
    Direction,
    Membrane,
    Metabolism,
    ReversibleMM,
    Transport,
)
from pkpdsim.pbpk.data import cite, load, value
from pkpdsim.pbpk.organ import Boundary, OrganContext
from pkpdsim.pbpk.organ_builder import ONE
from pkpdsim.pbpk.organs import Organ, Part, Pool
from pkpdsim.pbpk.parts import Parts, parts_for
from pkpdsim.pbpk.placement import (
    built_parts,
    fraction_parameters,
    fractions_are_constants,
    inhibitor_terms,
    process_kind,
    product_reaction,
    rate_law,
    stoichiometry,
    with_modifiers,
)
from pkpdsim.pbpk.routes import ORAL, Route
from pkpdsim.pbpk.substance import Kp, Substance
from pkpdsim.pbpk.variants.gut_lumen import LumenBuilder
from pkpdsim.pbpk.variants.lumen_options import LumenConversion, converted
from pkpdsim.pbpk.variants.segments import Segment
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Q, Value

__all__ = [
    "GUT_ORGANS",
    "GutBuilder",
    "bile_substances",
    "gut_chemistry",
    "luminal_substances",
    "mucosal_substances",
    "wall_parts",
]

GUT_ORGANS = (Organ.SMALL_INTESTINE, Organ.LARGE_INTESTINE)
"""The organs the intestine variants replace."""

_PROFILED = {"CYP3A4": "cyp3a4"}
"""The proteins with an expression of the data, by their key (ABCB1 and ABCG2
are placed by mucosa volume until their abundances are verified)."""

_UNIFORM = "uniform"
"""The key of the placement by mucosa volume."""

_TISSUE = {
    Part.TISSUE: "tissue",
    Part.INTERSTITIAL: "interstitium",
    Part.INTRACELLULAR: "intracellular space",
    Part.ORGAN: "organ",
}
"""The parts of the wall the mucosa is carved out of, in names."""


def gut_chemistry(
    chemistry: Sequence[Metabolism | Transport | CustomReaction],
) -> tuple[
    list[Metabolism | Transport], tuple[Metabolism | Transport | CustomReaction, ...]
]:
    """Get the processes of the intestine (its mucosa) and the others.

    Args:
        chemistry: the processes of the definition.

    Returns:
        The metabolism and transport of the small intestine, placed into the
        mucosa, and the other processes: those of every other organ and the
        custom reactions of the small intestine, which the wall places.

    Raises:
        ValueError: for a process of the large intestine or a basolateral
            transport of the intestine.
    """
    gut: list[Metabolism | Transport] = []
    rest = []
    for p in chemistry:
        if p.organ not in GUT_ORGANS:
            rest.append(p)
            continue
        if p.organ is Organ.LARGE_INTESTINE:
            raise ValueError(
                f"Process '{p.sid}' is of the large intestine: the intestine "
                "places the chemistry of the small intestine (organ "
                "SMALL_INTESTINE) into the mucosa segments by the expression of "
                "its protein, by mucosa volume over the small intestine without "
                "expression data; the large intestine has no chemistry."
            )
        if isinstance(p, CustomReaction):
            # a custom reaction is one of the wall, which reads the lumen and
            # the mucosa of the intestine as its own elements
            rest.append(p)
            continue
        if isinstance(p, Transport) and p.membrane is Membrane.BASOLATERAL:
            raise ValueError(
                f"Transport '{p.sid}' is basolateral: the mucosa of the intestine "
                "exchanges with the mucosal blood passively (flow-limited, or "
                "through the permeability of 'mucosa_ps'), it has apical transport "
                "(lumen) only."
            )
        gut.append(p)
    return gut, tuple(rest)


def wall_parts(
    substance: Substance, chemistry: Sequence[Metabolism | Transport | CustomReaction]
) -> Parts:
    """Get the parts of a substance in the wall of the intestine.

    The wall is the standard organ of the small intestine without the
    processes of the intestine, which are in the mucosa.

    Args:
        substance: the substance.
        chemistry: the processes of the definition.

    Returns:
        The parts of the substance in the wall.
    """
    return parts_for(substance, Organ.SMALL_INTESTINE, gut_chemistry(chemistry)[1])


def bile_substances(
    substances: Iterable[Substance],
    chemistry: Sequence[Metabolism | Transport | CustomReaction],
) -> set[str]:
    """Get the substances excreted into the bile, which drains into the lumen.

    An apical efflux transport of the liver, or a custom reaction which
    names the bile of the substance (`ids.bile`) in its equation.

    Args:
        substances: the substances of the definition.
        chemistry: the processes of the definition.

    Returns:
        The ids of the substances.
    """
    return {
        p.substance
        for p in chemistry
        if isinstance(p, Transport)
        and p.organ is Organ.LIVER
        and p.membrane is Membrane.APICAL
        and p.direction is Direction.EFFLUX
    } | {
        s.sid
        for s in substances
        for p in chemistry
        if isinstance(p, CustomReaction) and ids.bile(s.sid) in p.equation.split()
    }


def luminal_substances(
    substances: Sequence[Substance],
    chemistry: Sequence[Metabolism | Transport | CustomReaction],
    routes: Iterable[Route],
    conversions: Sequence[LumenConversion] = (),
) -> set[str]:
    """Get the substances which reach the lumen of the intestine.

    A substance with an oral route, excreted into the bile
    (`bile_substances`), transported by the intestine, an inhibitor of an
    influx transporter of the intestine, and the products of the
    conversions in the lumen of these.

    Args:
        substances: the substances of the definition.
        chemistry: the processes of the definition.
        routes: the routes of the definition.
        conversions: the conversions in the lumen.

    Returns:
        The ids of the substances.

    Raises:
        ValueError: for chemistry the intestine cannot place, or a
            conversion of a substance which never reaches the lumen.
    """
    processes = gut_chemistry(chemistry)[0]
    influx = {
        p.protein
        for p in processes
        if isinstance(p, Transport) and p.direction is Direction.INFLUX
    }
    luminal = (
        {r.substance for r in routes if r.kind in ORAL}
        | bile_substances(substances, chemistry)
        | {p.substance for p in processes if isinstance(p, Transport)}
        | {s.sid for s in substances for i in s.inhibits if i.protein in influx}
    )
    return luminal | converted(conversions, luminal)


def mucosal_substances(
    substances: Iterable[Substance],
    chemistry: Sequence[Metabolism | Transport | CustomReaction],
) -> set[str]:
    """Get the substances with mucosa species in the intestine.

    A substrate, a product or a transported substance of a process of the
    small intestine, and an inhibitor, inducer or stabiliser of a protein of
    such a process.

    Args:
        substances: the substances of the definition.
        chemistry: the processes of the definition.

    Returns:
        The ids of the substances.

    Raises:
        ValueError: for chemistry the intestine cannot place
            (`gut_chemistry`).
    """
    processes = gut_chemistry(chemistry)[0]
    proteins = {p.protein for p in processes if p.protein is not None}
    mucosal = {
        sid
        for p in processes
        for sid in (
            [p.substrate, *p.products] if isinstance(p, Metabolism) else [p.substance]
        )
    }
    return mucosal | {
        s.sid
        for s in substances
        for d in (*s.inhibits, *s.induces, *s.stabilises)
        if d.protein in proteins
    }


def _check_wall(substances: tuple[Substance, ...]) -> None:
    """Check that no substance gives the large intestine a distribution of its own.

    Raises:
        ValueError: for a Kp or an exchange of the large intestine, which the
            intestine (with the distribution of the small intestine) ignores.
    """
    for s in substances:
        dist = s.distribution
        if dist is None:
            continue
        own = isinstance(dist, Kp) and Organ.LARGE_INTESTINE in dist.overrides
        if own or Organ.LARGE_INTESTINE in dist.ps:
            raise ValueError(
                f"{s.sid}: a Kp or exchange of the large intestine is not used, the "
                "intestine wall has the distribution of the small intestine."
            )


class GutBuilder(LumenBuilder):
    """The SBML objects of the intestine: wall, lumen segments, mucosa and chemistry."""

    def __init__(
        self,
        ctx: OrganContext,
        name: str,
        segments: tuple[Segment, ...],
        *,
        single: bool,
        fabs: frozenset[str] = frozenset(),
        colon: frozenset[str] = frozenset(),
        regional: Mapping[str, frozenset[str]] | None = None,
        ka_protein: Mapping[str, str] | None = None,
        gastric: Mapping[str, Q] | None = None,
        conversions: tuple[LumenConversion, ...] = (),
        mucosa_ps: Mapping[str, Q] | None = None,
        mucosa_ps_per_volume: bool = True,
        t_stomach: Value | None = None,
        t_stomach_fed: Value | None = None,
    ) -> None:
        """Start the collection of the elements of the intestine.

        The wall is the standard organ without the chemistry of the
        intestine, which goes into the mucosa.

        Args:
            ctx: the context of the small intestine.
            name: the name of the component.
            segments: the lumen segments.
            single: the single lumen.
            fabs: the substances of which the segments absorb the fraction
                `fabs_<s>`, the rest goes into the feces.
            colon: the substances which the large intestine absorbs with
                `f_ka_colon_<s>`.
            regional: the segments of a substance which absorb with its
                factor `f_ka_<seg>_<s>`, by substance.
            conversions: the conversions in the lumen.
            mucosa_ps: the exchange between the mucosal blood and the
                enterocytes of a substance, which makes its mucosa
                permeability-limited; the others keep the flow-limited
                mucosa.
            mucosa_ps_per_volume: the values of `mucosa_ps` are per litre of
                mucosa (1/min), else the exchange of the mucosa of the small
                intestine (l/min), of which a segment has its share by mucosa
                volume.
            ka_protein: the transporter which carries the absorption of a
                substance, by its id.
            gastric: the substances which the stomach absorbs, at their own
                rate `ka_st_<s>`.
            t_stomach: the transit time of the stomach of the model, which
                replaces the one of the data of the species; `None` keeps it.
            t_stomach_fed: the transit time of the stomach of the model in
                the fed state, which replaces the one of the data of the
                species; `None` keeps it.

        Raises:
            ValueError: for chemistry the intestine cannot place, a
                distribution of the large intestine, or a conversion of a
                substance which never reaches the lumen.
        """
        processes, rest = gut_chemistry(ctx.chemistry)
        _check_wall(ctx.substances)
        wall = replace(
            ctx,
            parts={s.sid: wall_parts(s, ctx.chemistry) for s in ctx.substances},
            chemistry=rest,
        )
        super().__init__(wall, name)
        self.processes = processes
        self.segments = segments
        self.table = segments[0].table
        self.single = single
        self.fabs = fabs
        self.colon = colon
        self.regional = dict(regional or {})
        self.conversions = conversions
        self.mucosa_ps = dict(mucosa_ps or {})
        self.mucosa_ps_per_volume = mucosa_ps_per_volume
        self.ka_protein = dict(ka_protein or {})
        self.gastric = dict(gastric or {})
        self.t_stomach = t_stomach
        self.t_stomach_fed = t_stomach_fed
        self.mucosa_segments = tuple(seg for seg in segments if seg.region)
        self.mucosal = mucosal_substances(ctx.substances, ctx.chemistry)
        self.bile = bile_substances(ctx.substances, ctx.chemistry)
        self.oral = {
            (r.kind, r.substance): r
            for r in ctx.routes
            if r.kind in ORAL and r.kind != "lumen"
        }
        self.lumen_routes = tuple(r for r in ctx.routes if r.kind == "lumen")
        self.luminal = luminal_substances(
            ctx.substances, ctx.chemistry, ctx.routes, conversions
        )

    def build(self) -> tuple[ModelDefinition, Boundary]:
        """Build the model definition and the boundary."""
        self._compartments()
        self._lumen_segments()
        if self.mucosal:
            self._mucosa()
        for s in self.ctx.substances:
            parts = self.ctx.parts[s.sid]
            self._substance(s)
            if s.sid in self.mucosal:
                self._mucosa_substance(s, parts)
            if s.sid in self.luminal:
                self._lumen(s, parts)
            else:
                self._bile_to_feces(s)
        self._conversions()
        self._chemistry()
        if not self.single:
            self._stomach_transit()
        kind = "single lumen" if self.single else "segmented"
        notes = (
            f"The {kind} intestine, which replaces small and large intestine: "
            "the intestinal wall, the lumen with the transit, dissolution and "
            "absorption, the mucosa and the chemistry of the intestine."
        )
        if not self.single:
            notes += (
                "\n\nThe segmentation of the lumen (stomach to rectum, a mucosa "
                f"per intestinal segment):\n\n- {cite('Thelen2011')}"
            )
        md = self.model_definition(notes)
        md.name = f"intestine ({self.name})"
        return md, Boundary(
            replacements=dict(self.replacements), outputs=dict(self.outputs)
        )

    # --- the wall: the standard organ of small and large intestine ---------

    @property
    def v(self) -> str:
        """The volume of the intestine, `Vsi + Vla`."""
        if ids.GUT_VOLUME not in self.parameters:
            vsi, vla = (
                self._input(
                    ids.organ_volume(o), U.litre, f"volume {o.name.lower()} [l]"
                )
                for o in GUT_ORGANS
            )
            self._initial(
                ids.GUT_VOLUME,
                f"{vsi} + {vla}",
                U.litre,
                "volume intestine [l]",
                "Volume of small and large intestine.",
                kind="gut_volume",
            )
        return ids.GUT_VOLUME

    def _fraction(self, pid: str, fraction: Callable[[Organ], str], name: str) -> str:
        """A fraction of the intestine, the volume-weighted fraction of both organs."""
        if pid not in self.parameters:
            v = self.v
            terms = [
                f"{ids.organ_volume(o)} * "
                + self._input(fraction(o), U.dimensionless, f"{name} {o.name.lower()}")
                for o in GUT_ORGANS
            ]
            self._initial(
                pid,
                f"({' + '.join(terms)}) / {v}",
                U.dimensionless,
                f"{name} intestine",
                f"The {name} of small and large intestine, weighted by volume.",
                kind="vascular_fraction"
                if pid == ids.GUT_VASCULAR_FRACTION
                else "interstitial_fraction",
            )
        return pid

    @property
    def f_vas(self) -> str:
        """The vascular fraction of the intestine."""
        return self._fraction(
            ids.GUT_VASCULAR_FRACTION, ids.vascular_fraction, "vascular fraction"
        )

    @property
    def f_int(self) -> str:
        """The interstitial fraction of the intestine."""
        return self._fraction(
            ids.GUT_INTERSTITIAL_FRACTION,
            ids.interstitial_fraction,
            "interstitial fraction",
        )

    def _flow(self, fid: str) -> str:
        """A blood flow: the local flows of the intestine or an input."""
        if fid in (ids.GUT_FLOW, ids.GUT_WALL_FLOW):
            return fid
        return super()._flow(fid)

    def _gut_flow(self) -> str:
        """The blood flow of the intestine, `Qsi + Qla`."""
        if ids.GUT_FLOW not in self.parameters:
            flows = [
                super(GutBuilder, self)._flow(ids.organ_flow(o)) for o in GUT_ORGANS
            ]
            self._initial(
                ids.GUT_FLOW,
                " + ".join(flows),
                U.l_per_min,
                "blood flow intestine [l/min]",
                "Blood flow of small and large intestine.",
                kind="gut_flow",
            )
        return ids.GUT_FLOW

    def _compartments(self) -> None:
        """The compartments of the wall, and those without the mucosa.

        A substance with mucosa species has its tissue species in the wall
        without the mucosa (`V<part>_wall`): the tissue parts times
        `f_wall = 1 - Vmu_total/Vtissue`, the flow-limited organ `Vorgan - Vmu_total`,
        so that wall and mucosa together have the capacity of the wall of a
        substance without mucosa.
        """
        super()._compartments()
        carved = {
            part
            for sid in self.mucosal
            for part in built_parts(self.ctx.parts[sid])
            if part in _TISSUE
        }
        if carved - {Part.ORGAN}:
            self._initial(
                ids.WALL_FRACTION,
                f"{ONE} - {ids.MUCOSA_VOLUME_TOTAL} / ({self.v} * ({ONE} - {self.f_vas}))",
                U.dimensionless,
                "fraction of the intestinal tissue without the mucosa",
                "The mucosa is carved out of the tissue of the wall for a substance "
                "with mucosa species.",
                kind="intestine_geometry",
            )
        for part in sorted(carved):
            base = ids.compartment(part)
            if part is Part.ORGAN:
                formula = f"{base} - {ids.MUCOSA_VOLUME_TOTAL}"
            else:
                formula = f"{base} * {ids.WALL_FRACTION}"
            self._compartment(
                ids.wall_compartment(part),
                formula,
                f"{_TISSUE[part]} without the mucosa",
                "Compartment of a substance with mucosa species: the mucosa is "
                "carved out of the wall.",
                kind="gut_wall",
            )

    def _species(
        self, part: Part, s: Substance, parts: Parts, zone: str | None = None
    ) -> None:
        """The species of a substance in a part of the wall, without the mucosa for a mucosal one."""
        super()._species(part, s, parts, zone)
        if s.sid in self.mucosal and part in _TISSUE:
            self.species[
                ids.species(part, s.sid, zone)
            ].compartment = ids.wall_compartment(part)

    def _k_organ(self, s: Substance, parts: Parts) -> str:
        """The organ to plasma coefficient of the flow-limited wall.

        Of a substance with mucosa species the wall without the mucosa,
        `(V*f_vas*vascular + (V*(1 - f_vas) - Vmu_total)*Kp)/(V - Vmu_total)`.
        """
        if s.sid not in self.mucosal:
            return super()._k_organ(s, parts)
        kp = self._kp(s)
        if kp is None:
            raise ValueError(f"{s.sid}: a flow-limited intestine needs a Kp.")
        if parts.flow_carrier == "blood_bp":
            vascular = self._bp(s)
        else:
            vascular = f"({ONE} - {self.hct})"
        v, f_vas, vmu = self.v, self.f_vas, ids.MUCOSA_VOLUME_TOTAL
        return self._initial(
            ids.k_organ(s.sid),
            f"({v} * {f_vas} * {vascular} + ({v} * ({ONE} - {f_vas}) - {vmu}) * {kp})"
            f" / ({v} - {vmu})",
            U.dimensionless,
            f"organ to plasma coefficient {s.sid}",
            "Organ to plasma coefficient of the flow-limited wall without the "
            "mucosa: wall and mucosa together hold `(Vplasma + Verythrocytes*Kbc + Vtissue*Kp)*Cpl`.",
            kind="partition",
        )

    def _flows(self, s: Substance) -> tuple[list[tuple[Pool, str]], str]:
        """The arterial inflow of the wall and its outflow into the portal vein.

        A substance with a mucosa perfuses the wall with the flow past the
        mucosa, any other the wall with the whole intestinal flow.
        """
        flow = self._gut_flow()
        if s.sid in self.mucosal:
            flow = ids.GUT_WALL_FLOW
        return [(Pool.ARTERIAL, flow)], flow

    # --- the mucosa -----------------------------------------------------

    def _mucosa(self) -> None:
        """The volumes and blood flows of the mucosa segments and the flow of the wall."""
        f_vol = self._constant(
            ids.F_MUCOSA_VOLUME,
            value(self.table, "mucosa", "volume_fraction"),
            U.dimensionless,
            "mucosa fraction of the intestinal tissue",
            kind="intestine_geometry",
        )
        f_flow = self._constant(
            ids.F_MUCOSA_FLOW,
            value(self.table, "mucosa", "flow_fraction"),
            U.dimensionless,
            "mucosa fraction of the intestinal blood flow",
            kind="intestine_geometry",
        )
        volumes, flows = [], []
        for seg in self.mucosa_segments:
            region = seg.region
            if region is None:
                raise ValueError(f"Lumen segment '{seg.key}' has no mucosa.")
            share = f"{seg.share:.6g} dimensionless"
            vo = self._input(
                ids.organ_volume(region), U.litre, f"volume {region.name.lower()} [l]"
            )
            fv = self._input(
                ids.vascular_fraction(region),
                U.dimensionless,
                f"vascular fraction {region.name.lower()}",
            )
            cid = ids.mucosa_volume(seg.token)
            self._compartment(
                cid,
                f"{f_vol} * {vo} * ({ONE} - {fv}) * {share}",
                f"mucosa {seg.label}",
                "Mucosa (enterocytes) of the segment: its share of the tissue of "
                "the region by the transit time.",
                kind="mucosa",
                segment=seg.token,
            )
            q = self._initial(
                ids.mucosa_flow(seg.token),
                f"{f_flow} * {super()._flow(ids.organ_flow(region))} * {share}",
                U.l_per_min,
                f"blood flow mucosa {seg.label} [l/min]",
                "Blood flow of the mucosa of the segment: its share of the blood "
                "flow of the region by the transit time.",
                kind="mucosa_flow",
                segment=seg.token,
            )
            volumes.append(cid)
            flows.append(q)
        self._initial(
            ids.MUCOSA_VOLUME_TOTAL,
            " + ".join(volumes),
            U.litre,
            "volume mucosa [l]",
            "Volume of the mucosa of all segments.",
            kind="mucosa_volume",
        )
        self._initial(
            ids.MUCOSA_FLOW_TOTAL,
            " + ".join(flows),
            U.l_per_min,
            "blood flow mucosa [l/min]",
            "Blood flow of the mucosa of all segments.",
            kind="mucosa_flow",
        )
        self._initial(
            ids.GUT_WALL_FLOW,
            f"{self._gut_flow()} - {ids.MUCOSA_FLOW_TOTAL}",
            U.l_per_min,
            "blood flow intestinal wall [l/min]",
            "Blood flow of the wall past the mucosa, for a substance with a mucosa.",
            kind="gut_flow",
        )

    def _mucosa_substance(self, s: Substance, parts: Parts) -> None:
        """The mucosa species of a substance and their arterial perfusion.

        Flow-limited: `Qmu*carrier*Car` in, `Qmu*carrier*Cmu/K_mu` out into
        the portal vein. Permeability-limited (`mucosa_ps`): the same two
        flows with the hybrid flow `Qgut` of the Qgut model in place of the
        mucosal blood flow, and the rest of the mucosal blood,
        `(Qmu*carrier - Qgut)*Car`, passes the enterocytes from the artery
        into the portal vein. The kinetic blood cells of the mucosal blood
        pass it either way.
        """
        sid = s.sid
        kp = self._kp(s)
        k = self._initial(
            ids.mucosa_coefficient(sid),
            kp if kp is not None else ONE,
            U.dimensionless,
            f"mucosa to plasma coefficient {sid}",
            "Mucosa to plasma coefficient of the flow-limited mucosa: the Kp of "
            "the small intestine, 1 for a substance without tissue distribution.",
            kind="partition",
        )
        if parts.flow_carrier == "blood_bp":
            carrier = self._bp(s)
        else:
            carrier = f"({ONE} - {self.hct})"
        car = self._pool_species(Pool.ARTERIAL, Part.PLASMA, s, parts)
        cpo = self._pool_species(Pool.PORTAL, Part.PLASMA, s, parts)
        for seg in self.mucosa_segments:
            blood = f"{ids.mucosa_flow(seg.token)} * {carrier}"
            c = self._gut_species(
                ids.mucosa(sid, seg.token),
                ids.mucosa_volume(seg.token),
                f"{s.name} (mucosa {seg.label})",
                kind="concentration_mucosa",
                substance=s,
                segment=seg.token,
            )
            # the mucosa releases `Cmu/K_mu`: at equilibrium `K_mu*baseline`,
            # at a generated steady state `K_mu*Car` (the intestine moves
            # nothing of the substance)
            self._defer_start(c, s, coefficient=k, steady=f"{k} * {car}")
            # the flow of the mucosa: the mucosal blood flow, or the hybrid
            # flow of the Qgut model, whose bypass takes the rest of the blood
            flow = blood
            if sid in self.mucosa_ps:
                flow = self._mucosa_bypass(s, seg, blood, car, cpo)
            self._reaction(
                ids.mucosa_reaction("in", sid, seg.token),
                f"{car} -> {c}",
                f"{flow} * {car}",
                f"inflow {sid} into mucosa {seg.label}",
                kind="blood_flow",
                pool=Pool.ARTERIAL,
                segment=seg.token,
            )
            self._reaction(
                ids.mucosa_reaction("out", sid, seg.token),
                f"{c} -> {cpo}",
                f"{flow} * {c} / {k}",
                f"outflow {sid} from mucosa {seg.label}",
                kind="blood_flow",
                pool=Pool.PORTAL,
                segment=seg.token,
            )
            self._rule(
                ids.mucosa_unbound(sid, seg.token),
                self._mucosa_unbound(s, seg),
                U.mM,
                f"unbound concentration {sid} mucosa {seg.label} [mM]",
                "Unbound concentration of the mucosa of the segment, `fu/K_mu*Cmu`; "
                "an observer.",
                kind="unbound_concentration",
                segment=seg.token,
            )
            if parts.blood_cells:
                car_bc = self._pool_species(Pool.ARTERIAL, Part.BLOOD_CELLS, s, parts)
                cpo_bc = self._pool_species(Pool.PORTAL, Part.BLOOD_CELLS, s, parts)
                self._reaction(
                    ids.mucosa_reaction("bc", sid, seg.token),
                    f"{car_bc} -> {cpo_bc}",
                    f"{ids.mucosa_flow(seg.token)} * {self.hct} * {car_bc}",
                    f"blood cells {sid} past mucosa {seg.label}",
                    kind="blood_flow",
                    segment=seg.token,
                )

    def _mucosa_volume_small(self) -> str:
        """The volume of the mucosa of the segments of the small intestine.

        `Vmu_si`, the volume over which the exchange of the mucosa of the
        small intestine is normalised (`mucosa_ps_per_volume=False`): the
        literature measures `CLperm` for the small intestine, which is also
        where the library places the chemistry of a protein without an
        expression profile. Created only for that form, and only for an
        intestine with a mucosa outside the small intestine: the one mucosa
        segment of the single lumen is the mucosa of the small intestine, so
        `Vmu_total` is that volume there and no second parameter is made.
        """
        volumes = [
            ids.mucosa_volume(seg.token)
            for seg in self.mucosa_segments
            if seg.region is Organ.SMALL_INTESTINE
        ]
        if len(volumes) == len(self.mucosa_segments):
            return ids.MUCOSA_VOLUME_TOTAL
        pid = ids.MUCOSA_VOLUME_SMALL
        if pid in self.parameters:
            return pid
        return self._initial(
            pid,
            " + ".join(volumes),
            U.litre,
            "volume mucosa small intestine [l]",
            "Volume of the mucosa of the segments of the small intestine, over "
            "which the exchange of the mucosa of the small intestine is normalised.",
            kind="mucosa_volume",
        )

    def _mucosa_exchange(self, s: Substance, seg: Segment) -> str:
        """The exchange between the mucosal blood and the enterocytes of a segment.

        `PS_mu_<seg>_<s>` (l/min), the permeability-surface product of the
        basolateral membrane: the exchange per litre of mucosa times the
        mucosa of the segment (`mucosa_ps_per_volume`, so it follows the
        mucosa of the individual), else the same exchange per litre of mucosa
        derived from the exchange of the mucosa of the small intestine
        (`PS_mu_ref_<s>*Vmu_<seg>/Vmu_si`): the segments of the small
        intestine then sum to the given value and the colon has its share at
        that density, so the drug absorbed there reaches the blood as well.
        """
        sid, vmu = s.sid, ids.mucosa_volume(seg.token)
        whole = (
            "Permeability-surface product between the mucosal blood and the "
            "enterocytes (the `CLperm` of the Qgut model), on the unbound "
            "concentrations"
        )
        if self.mucosa_ps_per_volume:
            kps = self._constant(
                ids.mucosa_kps(sid),
                self.mucosa_ps[sid],
                U.per_min,
                f"exchange per volume mucosal blood and mucosa {sid} [1/min]",
                f"{whole}, per litre of mucosa; a segment has "
                f"`{ids.mucosa_kps(sid)} * {ids.mucosa_volume()}_<seg>`.",
                kind="permeability",
            )
            formula = f"{kps} * {vmu}"
            text = (
                "Exchange between the mucosal blood and the enterocytes of the "
                "segment: the exchange per litre of mucosa times the mucosa of "
                "the segment, so it follows the mucosa of the individual."
            )
        else:
            ref = self._constant(
                ids.mucosa_ps_ref(sid),
                self.mucosa_ps[sid],
                U.l_per_min,
                f"exchange mucosal blood and mucosa {sid} [l/min]",
                f"{whole}, of the mucosa of the small intestine (the organ the "
                "literature measures it for and the organ of the gut chemistry); "
                "a segment has its share of it by mucosa volume, so the segments "
                "of the small intestine sum to it and the colon adds its share at "
                "the same exchange per litre of mucosa. The colonic share is an "
                "extrapolation of that density: the colon has no villi, so its "
                "surface per litre of mucosa is smaller and its permeability is "
                "overestimated, which moves it towards the flow-limited mucosa; "
                "an exchange of zero there would trap the drug absorbed in the "
                "colon in its enterocytes.",
                kind="permeability",
            )
            formula = f"{ref} * {vmu} / {self._mucosa_volume_small()}"
            text = (
                "Exchange between the mucosal blood and the enterocytes of the "
                "segment: the share of the exchange of the mucosa of the small "
                "intestine by the mucosa volume of the segment, so every segment "
                "has the same exchange per litre of mucosa."
            )
        return self._initial(
            ids.mucosa_ps(sid, seg.token),
            formula,
            U.l_per_min,
            f"exchange mucosal blood and mucosa {seg.label} {sid} [l/min]",
            text,
            kind="permeability",
            segment=seg.token,
        )

    def _mucosa_bypass(
        self, s: Substance, seg: Segment, blood: str, car: str, cpo: str
    ) -> str:
        """The hybrid flow of the permeability-limited mucosa of a segment and the bypass.

        The mucosal blood exchanges with the enterocytes through the
        permeability-surface product of the basolateral membrane on the
        unbound concentrations. Its volume is a fraction of the mucosa, so it
        is in quasi steady state, which leaves the hybrid flow of the Qgut
        model (Yang 2007),
        `Qgut = Qmu*carrier*fu*PS/(Qmu*carrier + fu*PS)`: the enterocytes see
        this flow instead of the mucosal blood flow, and the rest of the
        mucosal blood, `(Qmu*carrier - Qgut)*Car`, passes them from the artery
        into the portal vein (`J_mu_blood_<seg>_<s>`). A large `PS` is the
        flow-limited mucosa, whose flows this returns to.

        Returns:
            The id of the hybrid flow, the flow of the mucosa of the segment.
        """
        sid = s.sid
        fu = self._fu(s)
        ps = self._mucosa_exchange(s, seg)
        qgut = self._initial(
            ids.mucosa_qgut(sid, seg.token),
            f"{blood} * {fu} * {ps} / ({blood} + {fu} * {ps})",
            U.l_per_min,
            f"hybrid flow {sid} mucosa {seg.label} [l/min]",
            "The mucosal blood flow and the permeability clearance of the unbound "
            f"substance in series, the `Qgut` of the Qgut model ({cite('Yang2007')}): "
            "the clearance with which the enterocytes exchange with the arterial "
            "plasma. It is the blood flow of the mucosa for a large exchange (the "
            "flow-limited mucosa) and the permeability clearance for a small one.",
            kind="permeability",
            segment=seg.token,
        )
        self._reaction(
            ids.mucosa_reaction("blood", sid, seg.token),
            f"{car} -> {cpo}",
            f"({blood} - {qgut}) * {car}",
            f"mucosal blood {sid} past the mucosa {seg.label}",
            kind="blood_flow",
            pool=Pool.PORTAL,
            segment=seg.token,
        )
        return qgut

    def _mucosa_unbound(self, s: Substance, seg: Segment) -> str:
        """The unbound concentration of a substance in the mucosa of a segment."""
        fu = self._fu(s)
        return (
            f"{fu} / {ids.mucosa_coefficient(s.sid)} * {ids.mucosa(s.sid, seg.token)}"
        )

    def _unbound_in_cell(self, sid: str, protein: str) -> str:
        """The unbound concentration in the cell which drives the turnover of a protein.

        One turnover state `E_<protein>` for the intestine, driven by the
        mean unbound mucosa concentration weighted by the placement of the
        protein (`w_<protein>_<seg>`, sum 1): the segments without the
        protein (CYP3A4 in the colon) do not drive it, and with the same
        concentration in every expressing segment the state is that of this
        concentration.
        """
        if sid not in self.mucosal:
            return super()._unbound_in_cell(sid, protein)
        s = next(s for s in self.ctx.substances if s.sid == sid)
        terms = [
            f"{w} * {self._mucosa_unbound(s, seg)}"
            for seg in self.mucosa_segments
            if (w := self._weight(protein, seg)) is not None
        ]
        return f"({' + '.join(terms)})"

    # --- the chemistry --------------------------------------------------

    def _weight(self, protein: str | None, seg: Segment) -> str | None:
        """The share of a process of a protein in the mucosa of a segment.

        `w = e*Vmu/sum(e*Vmu)` with the expression `e` of the protein of the
        data; a protein without expression data (or no protein) is placed by
        mucosa volume (`e = 1`) over the segments of the small intestine, the
        organ of the process; `None` where the protein is not placed.
        """
        key = _UNIFORM if self.single else _PROFILED.get(protein or "", _UNIFORM)
        if key != _UNIFORM and key not in load(self.table)[self.segments[1].key]:
            # the species has no expression data of the protein
            key = _UNIFORM

        def expression(other: Segment) -> Value | None:
            if key == _UNIFORM:
                return None
            return value(other.table, other.key, key)

        def placed(other: Segment) -> bool:
            if key == _UNIFORM:
                return other.region is not Organ.LARGE_INTESTINE
            ex = expression(other)
            return ex is None or ex.value != 0.0

        if not placed(seg):
            return None
        pid = ids.placement_weight(key, seg.token)
        if pid in self.parameters:
            return pid

        def term(other: Segment) -> str:
            ex = expression(other)
            v = ids.mucosa_volume(other.token)
            return v if ex is None else f"{ex.value!r} dimensionless * {v}"

        total = " + ".join(term(o) for o in self.mucosa_segments if placed(o))
        if key == _UNIFORM:
            text = (
                "by mucosa volume over the segments of the small intestine (the "
                "protein has no expression data)"
            )
        else:
            sources = sorted(
                {str(x.source) for o in self.mucosa_segments if (x := expression(o))}
            )
            text = (
                "by the relative expression times the mucosa volume\n\nSources:\n\n"
                + "\n".join(f"- {cite(src)}" for src in sources)
            )
        self._initial(
            pid,
            f"{term(seg)} / ({total})",
            U.dimensionless,
            f"share {key} mucosa {seg.label}",
            f"Share of a process of the protein in the mucosa of the segment, {text}",
            kind="placement_weight",
            segment=seg.token,
            protein=protein,
        )
        return pid

    def _chemistry(self) -> None:
        """The processes of the small intestine: the mucosa segments and the wall.

        Metabolism and transport are placed in the mucosa segments. A custom
        reaction is placed once, in the part of the wall it names, as in the
        standard organ; the lumen segments and the mucosa are elements of
        the same model, so its rate law reads them by their local ids (the
        luminal glucose of the duodenum `Clumen_du_<s>` with the volume
        `Vlumen_du`, which drives the secretion of an incretin into the
        plasma of the wall `Cpl_<s>`, the blood which drains into the portal
        vein).
        """
        super()._chemistry()
        for p in self.processes:
            if p.protein is not None:
                self._activity(p.protein)
            for seg in self.mucosa_segments:
                weight = self._weight(p.protein, seg)
                if weight is not None:
                    self._place(p, seg, weight)

    def _site(
        self, seg: Segment, lumen: bool
    ) -> Callable[[Substance], tuple[str, str]]:
        """The species and unbound concentration of an inhibitor in a segment."""

        def site(inhibitor: Substance) -> tuple[str, str]:
            if lumen:
                sp = ids.lumen(inhibitor.sid, seg.token)
                return sp, sp
            return ids.mucosa(inhibitor.sid, seg.token), self._mucosa_unbound(
                inhibitor, seg
            )

        return site

    def _place(self, p: Metabolism | Transport, seg: Segment, weight: str) -> None:
        """A process of the chemistry in the mucosa of a segment."""
        by_id = {s.sid: s for s in self.ctx.substances}
        name = seg.label
        formed = []
        other: str | None = None
        if isinstance(p, Metabolism):
            s = by_id[p.substrate]
            cu = self._mucosa_unbound(s, seg)
            if fractions_are_constants(p):
                for par in fraction_parameters(p, Organ.SMALL_INTESTINE):
                    self.parameters.setdefault(str(par.sid), par)
                formed = [
                    product_reaction(
                        p,
                        product,
                        ids.mucosa(product, seg.token),
                        ids.mucosa_volume(seg.token),
                        seg.token,
                        Organ.SMALL_INTESTINE,
                        segment=seg.token,
                    )
                    for product in p.products
                ]
                products = ""
            else:
                products = " + ".join(
                    stoichiometry(f, ids.mucosa(product, seg.token))
                    for product, f in p.products.items()
                    if isinstance(f, float | int)
                )
            equation = f"{ids.mucosa(s.sid, seg.token)} -> {products}"
            lumen, sbo = False, SBO.BIOCHEMICAL_REACTION
            what = f"{p.substrate} -> {', '.join(p.products) or 'elimination'}"
        else:
            s = by_id[p.substance]
            cell, outside = ids.mucosa(s.sid, seg.token), ids.lumen(s.sid, seg.token)
            lumen = p.direction is Direction.INFLUX
            reversible = isinstance(p.kinetics, ReversibleMM)
            arrow = "<->" if reversible else "->"
            inside = self._mucosa_unbound(s, seg)
            if lumen:
                equation, cu = f"{outside} {arrow} {cell}", outside
            else:
                equation, cu = f"{cell} {arrow} {outside}", inside
            if reversible:
                other = inside if lumen else outside
            sbo = SBO.TRANSPORT_REACTION
            what = (
                f"carrier {s.sid} apical"
                if reversible
                else f"{p.direction.value} {s.sid} apical"
            )
        inhibitors = inhibitor_terms(p, self.ctx, self._site(seg, lumen))
        rate, pars = rate_law(p, self.ctx, cu, weight, inhibitors, other)
        for par in pars:
            self.parameters.setdefault(str(par.sid), par)
        self.reactions.append(
            self._annotate(
                Reaction(
                    sid=ids.segment_process(p.sid, seg.token),
                    name=f"{what} mucosa {name}"
                    + (f" ({p.protein})" if p.protein else ""),
                    equation=with_modifiers(equation, inhibitors.modifiers),
                    formula=(rate, U.mmole_per_min),
                    compartment=self._membrane(p.membrane, segment=seg.token)
                    if isinstance(p, Transport)
                    else ids.mucosa_volume(seg.token),
                    sboTerm=sbo,
                    notes=f"Process `{p.sid}` of the small intestine in the mucosa "
                    f"of the {name}, its share `{weight}` of the capacity, on "
                    f"`{cu}`.",
                ),
                process_kind(p, Organ.SMALL_INTESTINE),
                segment=seg.token,
                protein=p.protein,
            )
        )
        self.reactions += formed
