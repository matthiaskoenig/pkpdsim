"""The lumen of the intestine variants: transit, dissolution, absorption, bile, doses.

`LumenBuilder` adds the lumen segments to the standard organ of the
intestinal wall; `pkpdsim.pbpk.variants.gut.GutBuilder` derives from it and
sets the attributes (the segments, the substances which reach the lumen,
the mucosa) before it builds.
"""

from dataclasses import replace

from sbmlutils.factory import (
    AssignmentRule,
    Compartment,
    Parameter,
    PortType,
    RateRule,
    Species,
)
from sbmlutils.factory import Port as _Port
from sbmlutils.metadata import SBO

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.chemistry import Membrane
from pkpdsim.pbpk.circadian import circadian_factor
from pkpdsim.pbpk.data import cite, load, value
from pkpdsim.pbpk.impairment import GASTRIC_EMPTYING, SI_TRANSIT
from pkpdsim.pbpk.organ import StandardBuilder
from pkpdsim.pbpk.organ_builder import ONE
from pkpdsim.pbpk.organs import Organ, Part
from pkpdsim.pbpk.parts import Parts
from pkpdsim.pbpk.placement import formula_ids
from pkpdsim.pbpk.routes import (
    Route,
    dissolution_inputs,
    dissolution_rate,
    dissolution_reads_fed,
    is_enteric,
    is_weibull,
    weibull_onset,
)
from pkpdsim.pbpk.sex_differences import (
    COLON_TRANSIT,
    GASTRIC_EMPTYING_FED,
    sex_curves,
    sex_factor,
)
from pkpdsim.pbpk.substance import Substance
from pkpdsim.pbpk.variants.lumen_options import LumenConversion
from pkpdsim.pbpk.variants.segments import SMALL, Segment
from pkpdsim.sbml.annotation import initial_assignment
from pkpdsim.sbml.units import U
from pkpdsim.sbml.values import Formula, Q, Value

__all__ = ["LumenBuilder"]


def _fed_transit(table: str) -> Value:
    """The transit time of the stomach in the fed state of the data of a species.

    A species without a fed transit time in its data has the fasted one, with
    a note.
    """
    if "transit_time_fed" in load(table)["stomach"]:
        return value(table, "stomach", "transit_time_fed")
    fasted = value(table, "stomach", "transit_time")
    return replace(
        fasted,
        notes=f"no transit time of the fed state in {table}.toml: the fasted one "
        f"({fasted.notes})",
    )


_SBO_PARAMETER = SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER


class LumenBuilder(StandardBuilder):
    """The lumen segments of the intestine on top of the standard organ of the wall.

    Attributes:
        segments: the lumen segments in the order of the transit.
        single: the single lumen (absorption without area factor, no fed state).
        fabs: the substances of which the segments absorb the fraction
            `fabs_<s>` of their absorbed flux into the body, the rest into
            the feces.
        colon: the substances which the segments of the large intestine
            absorb with the factor `f_ka_colon_<s>`.
        regional: the segments of a substance which absorb with its factor
            `f_ka_<seg>_<s>` (`RegionalAbsorption`), by substance.
        conversions: the conversions of a substance into another in the
            lumen (`LumenConversion`).
        oral: the oral routes by (kind, substance).
        lumen_routes: the infusions into a lumen segment.
        bile: the substances excreted into the bile.
        luminal: the substances which reach the lumen.
        mucosal: the substances with mucosa species.
        ka_protein: the transporter which carries the absorption of a
            substance, by its id; its segments absorb with the activity
            factor `f_<protein>` of the organ, so an inhibition or an
            induction of the transporter changes the absorption.
        gastric: the absorption from the stomach of the substances which it
            absorbs (`SegmentedIntestine.ka_stomach`), their own rate
            `ka_st_<s>`, which the area factor of the stomach does not
            scale: the gastric absorption of a peptide given with a
            permeation enhancer. A number or a `Value` is a parameter of the
            top model which the stomach reads; a `Formula` is an assignment
            rule of the intestine itself, so that it may read the lumen (the
            enhancement by a permeation enhancer which is in the stomach).
        t_stomach: the transit time of the stomach of the model, which
            replaces the one of the data of the species; `None` keeps it.
        t_stomach_fed: the transit time of the stomach in the fed state of
            the model, which replaces the one of the data of the species;
            `None` keeps it.
    """

    segments: tuple[Segment, ...]
    single: bool
    fabs: frozenset[str]
    colon: frozenset[str]
    regional: dict[str, frozenset[str]]
    conversions: tuple[LumenConversion, ...]
    ka_protein: dict[str, str]
    gastric: dict[str, Q]
    oral: dict[tuple[str, str], Route]
    lumen_routes: tuple[Route, ...] = ()
    bile: set[str]
    luminal: set[str]
    mucosal: set[str]
    t_stomach: Value | None = None
    t_stomach_fed: Value | None = None

    def _lumen_segments(self) -> None:
        """The compartments, transit times and area factors of the lumen segments."""
        for seg in self.segments:
            v = value(seg.table, seg.key, "volume")
            cid = ids.lumen_volume(seg.token)
            self.compartments[cid] = self._annotate(
                Compartment(
                    cid,
                    v.value,
                    U.litre,
                    constant=True,
                    name=f"lumen {seg.label}",
                    sboTerm=SBO.PHYSICAL_COMPARTMENT,
                    notes=_notes("Fluid volume of the lumen segment.", v),
                    port=True,
                ),
                "lumen",
                segment=seg.token,
            )
            transit = value(seg.table, seg.key, "transit_time")
            if seg.token == "st" and self.t_stomach is not None:
                transit = self.t_stomach
            self._constant(
                ids.transit_time(seg.token),
                transit,
                U.min,
                f"transit time {seg.label} [min]",
                "Mean transit time of the lumen segment (fasted), the transit "
                "into the next segment is `V*C/T`.",
                kind="gastric_transit_time" if seg.token == "st" else "transit_time",
                segment=seg.token,
            )
            if seg.absorbs:
                self._constant(
                    ids.area_factor(str(seg.token)),
                    value(seg.table, seg.key, "area_factor"),
                    U.dimensionless,
                    f"absorption area factor {seg.label}",
                    "Mucosal surface per lumen volume relative to the small "
                    "intestine: the absorption of the segment is `ka*f_area`.",
                    kind="intestine_geometry",
                    segment=seg.token,
                )
        if not self.single:
            self._constant(
                ids.T_STOMACH_FED,
                self.t_stomach_fed
                if self.t_stomach_fed is not None
                else _fed_transit(self.segments[0].table),
                U.min,
                "transit time stomach fed [min]",
                "Mean transit time of the stomach in the fed state (`FED = 1`).",
                kind="gastric_transit_time",
                segment="st",
            )

    def _sex_input(self, key: str, name: str) -> str | None:
        """The factor of the sex on a transit time, an input of the body, if the build has one."""
        if key not in sex_curves(self.ctx.sex):
            return None
        return self._input(sex_factor(key), U.dimensionless, f"sex factor {name}")

    def _transit(self, seg: Segment) -> str:
        """The transit time of a segment, of the stomach by the prandial state.

        The impairment (chronic kidney disease) multiplies the transit time of
        the stomach and of the small intestine (its segments, the single
        lumen) by its factors, the female build the transit times of the large
        intestine by the factor of the sex (`fsex_t_colon`), inputs of the
        body. The time is returned in parentheses, so that a caller divides
        by the whole product.
        """
        t = ids.transit_time(seg.token)
        if seg.token == "st":
            return f"({self._stomach_time()})"
        if seg.token is None or seg.token in SMALL:
            factor = self._input(
                SI_TRANSIT,
                U.dimensionless,
                "impairment factor small intestinal transit time",
            )
            return f"({t} * {factor})"
        if (
            colon := self._sex_input(COLON_TRANSIT, "colonic transit time")
        ) is not None:
            return f"({t} * {colon})"
        return t

    def _stomach_time(self) -> str:
        """The transit time of the stomach of the condition, unbracketed.

        `(T_st + FED*(T_st_fed - T_st))*fimp_t_stomach`: the prandial state
        and the factor of the gastric emptying of chronic kidney disease
        (inputs of the body), in the female build `T_st_fed*fsex_t_stomach_fed`
        (the slower emptying of a meal, the fasted emptying alike); the one
        formula which the transit of the stomach (`_transit`) and its output
        `T_st_eff` (`_stomach_transit`) read.
        """
        t = ids.transit_time("st")
        fed = self._input(ids.FED, U.dimensionless, "fed state (0 fasted, 1 fed)")
        factor = self._input(
            GASTRIC_EMPTYING,
            U.dimensionless,
            "impairment factor gastric emptying time",
        )
        t_fed = ids.T_STOMACH_FED
        sex = self._sex_input(GASTRIC_EMPTYING_FED, "gastric emptying time fed")
        if sex is not None:
            t_fed = f"{t_fed} * {sex}"
        circadian = circadian_factor("t_stomach_fed")
        if circadian in self.ctx.top:
            factor_of_day = self._input(
                circadian, U.dimensionless, "circadian factor gastric emptying time fed"
            )
            t_fed = f"{t_fed} * {factor_of_day}"
        return f"({t} + {fed} * ({t_fed} - {t})) * {factor}"

    def _stomach_transit(self) -> None:
        """The transit time of the stomach as a constant and an output, `T_st_eff`.

        The formula of `_transit` of the stomach (the prandial state and the
        factor of chronic kidney disease), an initial assignment: a model reads
        the transit of the stomach of its condition from the top model (the
        rate of a conversion in the stomach) instead of copying the fasted
        value of the data. The transit of the stomach keeps its own formula.
        """
        seg = self.segments[0]
        if seg.token != "st":
            msg = f"The first segment of the segmented intestine is '{seg.token}', not the stomach."
            raise ValueError(msg)
        formula = self._stomach_time()
        sid = ids.T_STOMACH
        self.parameters[sid] = self._annotate(
            Parameter(
                sid,
                None,
                U.min,
                constant=True,
                name="transit time stomach [min]",
                sboTerm=_SBO_PARAMETER,
                notes="The transit time of the stomach of the prandial state and "
                "the impairment, which its transit reads: `T_st` fasted, `T_st_fed` "
                "fed (`FED = 1`"
                + (
                    "; times the factor of the sex"
                    if GASTRIC_EMPTYING_FED in sex_curves(self.ctx.sex)
                    else ""
                )
                + "), times the factor of the gastric emptying of chronic kidney "
                "disease; an output of the intestine, an id of the top model."
                f"\n\n`{sid} = {formula}`",
                port=_Port(f"{sid}_port", portType=PortType.OUTPUT_PORT),
            ),
            "gastric_transit_time",
            segment=seg.token,
        )
        self.assignments.append(
            initial_assignment(sid, formula, U.min, "transit time stomach")
        )
        self.outputs[sid] = sid

    def _gut_species(
        self,
        sid: str,
        compartment: str,
        name: str,
        amount: bool = False,
        *,
        kind: str,
        substance: Substance,
        segment: str | None,
    ) -> str:
        """A species of a substance in the intestine, initially zero."""
        self.species[sid] = self._annotate(
            Species(
                sid,
                compartment,
                initialAmount=0.0 if amount else None,
                initialConcentration=None if amount else 0.0,
                substanceUnit=U.mmole,
                hasOnlySubstanceUnits=amount,
                name=name,
                sboTerm=SBO.SIMPLE_CHEMICAL,
                port=True,
            ),
            kind,
            segment=segment,
            substance=substance,
        )
        return sid

    def _dose_input(self, pid: str, name: str) -> str:
        """A dose state of the body, which the rate rule of the intestine changes."""
        self.parameters[pid] = Parameter(
            pid,
            0.0,
            U.mg,
            constant=False,
            name=name,
            sboTerm=_SBO_PARAMETER,
            notes="Dose state of the body, replaced by it; the intestine applies "
            "it and its rate rule changes it.",
            port=_Port(f"{pid}_port", portType=PortType.INPUT_PORT),
        )
        self.replacements[pid] = pid
        return pid

    def _swallowed_input(self, sid: str) -> str | None:
        """The swallowed part of an inhaled or sublingual dose (mg/min), `None` without one.

        The rates `R_inh_swallow_<s>` and `R_sl_swallow_<s>` of the top model
        (`pkpdsim.pbpk.routes`), which the rate rule of the oral dose state
        adds: the swallowed part of an inhaled dose, and the part of a
        sublingual dose which the oral mucosa does not absorb, are the
        undissolved drug in the stomach, as a tablet is. A substance with
        both routes gets their sum.
        """
        rates = []
        for kind, which in (
            ("inhaled", ids.inhaled_swallow_rate),
            ("sublingual", ids.sublingual_swallow_rate),
        ):
            if not any(r.kind == kind and r.substance == sid for r in self.ctx.routes):
                continue
            pid = which(sid)
            self.parameters[pid] = Parameter(
                pid,
                0.0,
                U.mg_per_min,
                constant=False,
                name=f"swallowed dose rate {sid} ({kind}) [mg/min]",
                sboTerm=_SBO_PARAMETER,
                notes=f"Swallowed part of the {kind} dose of the body, replaced "
                "by it; the intestine adds it to the oral dose state.",
                port=_Port(f"{pid}_port", portType=PortType.INPUT_PORT),
            )
            self.replacements[pid] = pid
            rates.append(pid)
        if not rates:
            return None
        return " + ".join(rates)

    def _absorbed_into(self, s: Substance, parts: Parts, seg: Segment) -> str:
        """The species the absorbed drug enters: the mucosa, else the plasma of the wall."""
        if s.sid in self.mucosal:
            return ids.mucosa(s.sid, seg.token)
        part = Part.ORGAN if parts.tissue == "organ" else Part.PLASMA
        return ids.species(part, s.sid)

    def _lumen(self, s: Substance, parts: Parts) -> None:
        """The lumen of a substance: transit, absorption, bile and oral doses."""
        sid = s.sid
        lumen = [
            self._gut_species(
                ids.lumen(sid, seg.token),
                ids.lumen_volume(seg.token),
                f"{s.name} (lumen {seg.label})",
                kind="concentration_lumen",
                substance=s,
                segment=seg.token,
            )
            for seg in self.segments
        ]
        self._input_compartment(ids.VFECES, "feces")
        feces = self._input_species(
            ids.feces(sid), ids.VFECES, f"{s.name} (feces)", amount=True
        )
        ka = self._input(ids.absorption(sid), U.per_hr, f"absorption {sid} [1/hr]")
        for i, seg in enumerate(self.segments):
            c, v = lumen[i], ids.lumen_volume(seg.token)
            target = lumen[i + 1] if i + 1 < len(lumen) else feces
            self._reaction(
                ids.transit_reaction(sid, seg.token),
                f"{c} -> {target}",
                f"{v} * {c} / {self._transit(seg)}",
                f"transit {sid} {seg.label}",
                kind="transit",
                segment=seg.token,
            )
            if seg.absorbs or self.single:
                self._absorption(s, parts, seg, c, feces, ka)
            elif seg.token == "st" and sid in self.gastric:
                # the stomach of a substance which it absorbs, at its own
                # rate and without the area factor of the segment
                self._absorption(s, parts, seg, c, feces, self._gastric_rate(sid))
        self._bile(s, lumen[0 if self.single else 1])
        tablet = self.oral.get(("oral", sid))
        if tablet is not None:
            self._tablet(s, tablet, lumen, feces)
        if ("oral_solution", sid) in self.oral:
            self._solution(s, lumen[0])
        tokens = {str(seg.token): lumen[i] for i, seg in enumerate(self.segments)}
        for route in self.lumen_routes:
            if route.substance == sid:
                self._lumen_infusion(s, route, tokens)

    def _gastric_rate(self, sid: str) -> str:
        """The id of the absorption from the stomach of a substance it absorbs.

        A number or a `Value` is the parameter `ka_st_<s>` of the top model,
        which the intestine reads through an input port; a `Formula` is the
        assignment rule of the intestine itself, whose other ids are inputs
        of the top model, so that it may read the lumen of the stomach (the
        enhancement by a permeation enhancer which is in it).
        """
        pid = ids.gastric_absorption(sid)
        q = self.gastric[sid]
        name = f"absorption stomach {sid} [1/hr]"
        if not isinstance(q, Formula):
            return self._input(pid, U.per_hr, name)
        local = (
            set(self.parameters)
            | set(self.compartments)
            | set(self.species)
            # the lumen of every substance and segment, which the species of
            # a substance the loop has not reached yet is not yet among
            | {
                ids.lumen(x.sid, seg.token)
                for x in self.ctx.substances
                for seg in self.segments
            }
            | {ids.lumen_volume(seg.token) for seg in self.segments}
        )
        for symbol in sorted(formula_ids(q.expression)):
            if symbol not in local and symbol != "time":
                self._input(symbol, None, symbol)
        self.parameters[pid] = self._annotate(
            Parameter(
                pid,
                None,
                U.per_hr,
                constant=False,
                name=name,
                sboTerm=_SBO_PARAMETER,
                notes=(q.notes or "")
                + f"\n\nAbsorption from the stomach: `{pid} = {q.expression}`.",
            ),
            kind="absorption_rate",
            segment="st",
        )
        self.rules.append(AssignmentRule(pid, q.expression, U.per_hr, name=name))
        return pid

    def _absorption(
        self, s: Substance, parts: Parts, seg: Segment, c: str, feces: str, ka: str
    ) -> None:
        """The absorption from a lumen segment and its unabsorbed fraction.

        The rate `ka/60*f_area*V*C` (the single lumen without the area
        factor), in the large intestine times `f_ka_colon_<s>` (a substance
        of `colon`), in a segment of its regional profile times
        `f_ka_<seg>_<s>`; of a substance of `fabs` the fraction `fabs_<s>` of
        it enters the body, the rest the feces.
        """
        sid, v = s.sid, ids.lumen_volume(seg.token)
        into = self._absorbed_into(s, parts, seg)
        factors = [f"{ka} / 60 min_per_hr"]
        if seg.absorbs:
            factors.append(ids.area_factor(str(seg.token)))
        if sid in self.colon and seg.region is Organ.LARGE_INTESTINE:
            factors.append(
                self._input(
                    ids.colon_absorption_factor(sid),
                    U.dimensionless,
                    f"absorption factor large intestine {sid}",
                )
            )
        if seg.token in self.regional.get(sid, frozenset()):
            factors.append(
                self._input(
                    ids.regional_absorption_factor(sid, str(seg.token)),
                    U.dimensionless,
                    f"absorption factor {seg.label} {sid}",
                )
            )
        protein = self.ka_protein.get(sid)
        if protein is not None:
            self._activity(protein)
            factors.append(ids.activity(protein))
        rate = " * ".join([*factors, v, c])
        label = f" {seg.label}" if seg.token is not None else ""
        fabs = (
            self._input(
                ids.fraction_absorbed(sid), U.dimensionless, f"fraction absorbed {sid}"
            )
            if sid in self.fabs
            else None
        )
        self._reaction(
            ids.absorption_reaction(sid, seg.token),
            f"{c} -> {into}",
            f"{fabs} * {rate}" if fabs is not None else rate,
            f"absorption {sid}{label}",
            kind="absorption",
            segment=seg.token,
            compartment=self._membrane(Membrane.APICAL, segment=seg.token)
            if protein is not None
            else None,
            protein=protein,
        )
        if fabs is not None:
            self._reaction(
                ids.feces_reaction(sid, seg.token),
                f"{c} -> {feces}",
                f"({ONE} - {fabs}) * {rate}",
                f"unabsorbed fraction {sid}{label} into the feces",
                kind="fecal_excretion",
                segment=seg.token,
            )

    def _conversions(self) -> None:
        """The conversions in the lumen segments, `kconv/60*V*C` of the substrate.

        One mole of the product per mole of the substrate; the rate constant
        `kconv_<s>_<m>` (1/hr) is an input of the body.
        """
        for c in self.conversions:
            k = self._input(
                ids.lumen_conversion_rate(c.substrate, c.product),
                U.per_hr,
                f"conversion {c.substrate} to {c.product} in the lumen [1/hr]",
            )
            for seg in self.segments:
                if seg.token not in c.segments:
                    continue
                v = ids.lumen_volume(seg.token)
                substrate = ids.lumen(c.substrate, seg.token)
                self._reaction(
                    ids.lumen_conversion_reaction(
                        c.substrate, c.product, str(seg.token)
                    ),
                    f"{substrate} -> {ids.lumen(c.product, seg.token)}",
                    f"{k} / 60 min_per_hr * {v} * {substrate}",
                    f"conversion {c.substrate} to {c.product} lumen {seg.label}",
                    kind="lumen_conversion",
                    segment=seg.token,
                )

    def _bile(self, s: Substance, into: str) -> None:
        """The transit of the bile of a substance into the duodenum (or the feces).

        Every substance drains its bile: one with lumen species into the
        duodenum (the single lumen), any other into the feces, so nothing
        accumulates in the bile.
        """
        sid = s.sid
        self._input_compartment(ids.VBILE, "bile")
        bile = self._input_species(ids.bile(sid), ids.VBILE, f"{s.name} (bile)")
        k_bile = self._input(
            ids.K_BILE, U.per_min, "transit bile to intestinal lumen [1/min]"
        )
        into_feces = into == ids.feces(sid)
        self._reaction(
            ids.bile_reaction(sid),
            f"{bile} -> {into}",
            f"{k_bile} * {ids.VBILE} * {bile}",
            f"transit {sid} bile to "
            + ("feces (no lumen species)" if into_feces else "intestinal lumen"),
            kind="fecal_excretion" if into_feces else "bile_flow",
        )

    def _bile_to_feces(self, s: Substance) -> None:
        """The bile of a substance without lumen species drains into the feces."""
        self._input_compartment(ids.VFECES, "feces")
        feces = self._input_species(
            ids.feces(s.sid), ids.VFECES, f"{s.name} (feces)", amount=True
        )
        self._bile(s, feces)

    def _solution(self, s: Substance, stomach: str) -> None:
        """The oral solution: swallowed into the lumen of the stomach, dissolved."""
        sid = s.sid
        dose = self._dose_input(ids.sol_dose(sid), f"oral dose {sid} (solution) [mg]")
        mr = self._input(ids.mr(sid), U.g_per_mole, f"molecular weight {sid} [g/mole]")
        k = self._input(
            ids.solution(sid), U.per_hr, f"application rate {sid} (solution) [1/hr]"
        )
        reaction = ids.dose_reaction("sol", sid)
        self._reaction(
            reaction,
            f"-> {stomach}",
            f"{k} / 60 min_per_hr * {dose} / {mr}",
            f"oral application {sid} (solution)",
            kind="oral_application",
            segment=self.segments[0].token,
        )
        self.rate_rules.append(
            RateRule(dose, f"-{reaction} * {mr}", U.mg_per_min, name=f"oral dose {sid}")
        )

    def _lumen_infusion(
        self, s: Substance, route: Route, tokens: dict[str, str]
    ) -> None:
        """The infusion of a substance into a segment of the lumen through a tube.

        Raises:
            ValueError: if the route names no segment of the intestine.
        """
        sid, seg = s.sid, route.segment
        if seg is None or seg not in tokens:
            raise ValueError(
                f"The lumen route of '{sid}' names the segment '{seg}', which is "
                f"no segment of the intestine; its segments are {sorted(tokens)}."
            )
        ri = self._input(
            ids.lumen_rate(sid, seg),
            U.mg_per_min,
            f"infusion rate {sid} into the lumen {seg} [mg/min]",
        )
        mr = self._input(ids.mr(sid), U.g_per_mole, f"molecular weight {sid} [g/mole]")
        self._reaction(
            ids.dose_reaction(f"lumen_{seg}", sid),
            f"-> {tokens[seg]}",
            f"{ri} / {mr}",
            f"infusion {sid} into the lumen {seg}",
            kind="oral_application",
            segment=seg,
        )

    def _tablet(self, s: Substance, route: Route, lumen: list[str], feces: str) -> None:
        """The oral tablet: dissolution and transit of the undissolved drug.

        The dose state is the undissolved drug of the first segment; the
        other segments have the undissolved amount `Asolid_<seg>_<s>`. The
        swallowed part of an inhaled dose of the substance adds to the dose
        state (`_swallowed_input`). An enteric-coated tablet has no
        dissolution in the first segment, the
        stomach: it only empties, undissolved, with the transit of the
        stomach of the condition, and the undissolved amount which saturates
        a dose-dependent dissolution leaves the coated tablet in the stomach
        out.
        """
        sid = s.sid
        enteric = is_enteric(route)
        if enteric and self.single:
            msg = (
                f"The tablet of {sid} is enteric-coated (it does not dissolve in "
                "the stomach), but the single lumen has no stomach: use the "
                "segmented intestine."
            )
            raise ValueError(msg)
        dose = self._dose_input(ids.po_dose(sid), f"oral dose {sid} (tablet) [mg]")
        mr = self._input(ids.mr(sid), U.g_per_mole, f"molecular weight {sid} [g/mole]")
        if dissolution_reads_fed(route):
            if self.single:
                msg = (
                    f"The dissolution of {sid} has a factor of the fed state, but "
                    "the single lumen has no fed state: use the segmented intestine."
                )
                raise ValueError(msg)
            self._input(ids.FED, U.dimensionless, "fed state (0 fasted, 1 fed)")
        for pid, unit, name in dissolution_inputs(route):
            self._input(pid, unit, name)
        solids = [
            self._gut_species(
                ids.solid(sid, str(seg.token)),
                ids.lumen_volume(seg.token),
                f"{s.name} (undissolved, lumen {seg.label})",
                amount=True,
                kind="amount_undissolved",
                substance=s,
                segment=seg.token,
            )
            for seg in self.segments[1:]
        ]
        # the coated tablet in the stomach is not exposed to the intestinal
        # fluid: it does not saturate the dissolution of the emptied drug
        if enteric:
            undissolved = f"({mr} * ({' + '.join(solids)}))"
        elif solids:
            undissolved = f"({dose} + {mr} * ({' + '.join(solids)}))"
        else:
            undissolved = dose
        age = ids.dissolution_age(sid)
        if is_weibull(route):
            for rule in weibull_onset(route, age):
                self._rule(
                    rule.pid,
                    rule.formula,
                    rule.unit,
                    rule.name,
                    rule.text,
                    kind="dissolution",
                )
        kdis, reads = dissolution_rate(route, undissolved, age)
        if reads:
            kdis = self._rule(
                ids.dissolution_rate(sid),
                kdis,
                U.per_min,
                f"dissolution rate {sid} [1/min]",
                "Dissolution rate of the undissolved drug in every segment.",
                kind="dissolution",
            )
        else:
            kdis = f"({kdis})"
        dissolved: list[str] = []
        if not enteric:
            first = ids.dose_reaction("po", sid)
            self._reaction(
                first,
                f"-> {lumen[0]}",
                f"{kdis} * {dose} / {mr}",
                f"dissolution {sid} (tablet) {self.segments[0].label}",
                kind="dissolution_reaction",
                segment=self.segments[0].token,
            )
            dissolved.append(first)
        empty = ids.transit_reaction(sid, self.segments[0].token, solid=True)
        self._reaction(
            empty,
            f"-> {solids[0] if solids else feces}",
            f"{dose} / {mr} / {self._transit(self.segments[0])}",
            f"transit {sid} undissolved {self.segments[0].label}",
            kind="transit",
            segment=self.segments[0].token,
        )
        swallowed = self._swallowed_input(sid)
        self.rate_rules.append(
            RateRule(
                dose,
                f"-({' + '.join([*dissolved, empty])}) * {mr}"
                + (f" + {swallowed}" if swallowed is not None else ""),
                U.mg_per_min,
                name=f"oral dose {sid} (tablet)",
            )
        )
        last = empty
        for i, seg in enumerate(self.segments[1:], start=1):
            a = solids[i - 1]
            dis = ids.dissolution_reaction(sid, str(seg.token))
            self._reaction(
                dis,
                f"{a} -> {lumen[i]}",
                f"{kdis} * {a}",
                f"dissolution {sid} {seg.label}",
                kind="dissolution_reaction",
                segment=seg.token,
            )
            last = ids.transit_reaction(sid, seg.token, solid=True)
            self._reaction(
                last,
                f"{a} -> {solids[i] if i < len(solids) else feces}",
                f"{a} / {self._transit(seg)}",
                f"transit {sid} undissolved {seg.label}",
                kind="transit",
                segment=seg.token,
            )
            dissolved.append(dis)
        if is_weibull(route):
            self._age(
                sid,
                f"{dose} / {mr}" + "".join(f" + {a}" for a in solids),
                [
                    *dissolved,
                    last,
                ],
            )

    def _age(self, sid: str, pool: str, outflows: list[str]) -> None:
        """The mean time since the dose of the undissolved drug.

        `dW/dt = A - (sum J_out)*age`, `age = W/A` with the undissolved
        amount `A`: every undissolved particle ages, the outflows (dissolution
        and the transit into the feces) take the mean age with them.
        """
        w, age = ids.dissolution_clock(sid), ids.dissolution_age(sid)
        self.parameters[w] = self._annotate(
            Parameter(
                w,
                0.0,
                U.mmole_min,
                constant=False,
                name=f"age-weighted undissolved amount {sid} [mmole*min]",
                sboTerm=_SBO_PARAMETER,
                notes="The undissolved amount weighted by its time since the dose; "
                f"`{age} = {w}/A` is the mean age of the undissolved amount `A`.",
            ),
            "dissolution",
        )
        self.rate_rules.append(
            RateRule(
                w,
                f"{pool} - ({' + '.join(outflows)}) * {age}",
                U.mmole,
                name=f"age-weighted undissolved amount {sid}",
            )
        )
        self._rule(
            age,
            f"{w} / (({pool}) + 1e-18 mmole)",
            U.min,
            f"mean time since the dose of the undissolved drug {sid} [min]",
            "The time since the dose of a Weibull dissolution: exact for one "
            "dose, the amount-weighted mean of doses which overlap. The "
            "undissolved amount is guarded by 1e-18 mmole, so the age goes to "
            "0 with the amount instead of jumping to 0 when the last of it "
            "dissolves: CVODE stalls at such a jump and the integration of a "
            "model with a Weibull dissolution then fails for some parameter "
            "sets (pkdb_models, the lenvatinib model).",
            kind="dissolution",
        )


def _notes(text: str, v: Value) -> str:
    """The notes of a value of the data with its source."""
    notes = f"{text} {v.notes}" if v.notes else text
    return f"{notes}\n\nSource:\n\n- {cite(str(v.source))}"
