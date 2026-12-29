"""Shared helpers of the PBPK tests.

`simple_drug` and `definition` are plain functions (not fixtures), so a test
varies them with arguments: `definition(routes=[Route.iv("drg")])`.

A test loads a model as a `CoreRunner` (`tests/core_runner.py`): the model on
the engine core of sbmlsim with the state of a running model, which the test
reads, sets and simulates in steps.
"""

import difflib
import gzip
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pytest
from sbmlutils.factory import (
    AssignmentRule,
    Model,
    Parameter,
    Port,
    PortType,
    Species,
)
from sbmlutils.metadata import BQB, SBO

from pkpdsim.pbpk import (
    MM,
    MODEL_UNITS,
    Binding,
    CustomReaction,
    Direction,
    Erythrocytes,
    Excretion,
    FirstOrder,
    Formula,
    Induction,
    Inhibition,
    Kp,
    Membrane,
    Metabolism,
    Mode,
    ModelParameter,
    Organ,
    Part,
    PBPKDefinition,
    PDComponent,
    Route,
    SlowPool,
    Substance,
    Transport,
    U,
    Variants,
    ZonatedLiver,
    ids,
)
from pkpdsim.pbpk.builder import BuildResult
from pkpdsim.sbml.domains import NONNEGATIVE

if TYPE_CHECKING:
    from collections.abc import Callable

    from core_runner import CoreRunner


def simple_drug() -> Substance:
    """Get the simple drug: Mr 300, fu 0.1 (albumin), Kp 2, merged tissue, urine."""
    return Substance(
        sid="drg",
        name="drug",
        mr=300.0,
        binding=Binding(fu=0.1, protein="albumin"),
        distribution=Kp(2.0, ftissue=1.0),
        excretion=Excretion(urine=True),
    )


def definition(**overrides: Any) -> PBPKDefinition:  # noqa: ANN401
    """Get the definition of the simple drug with a liver metabolism `DRG2M`.

    Args:
        **overrides: fields of `PBPKDefinition` which replace the defaults.

    Returns:
        The definition.
    """
    fields: dict[str, Any] = {
        "sid": "simple",
        "substances": [
            simple_drug(),
            Substance(sid="drg_m", name="metabolite", mr=316.0),
        ],
        "chemistry": [
            Metabolism(
                sid="DRG2M",
                organ=Organ.LIVER,
                substrate="drg",
                products={"drg_m": 1.0},
                kinetics=MM(vmax=1e-3, km=0.01),
                protein="CYP3A4",
            )
        ],
        "routes": [Route.iv("drg"), Route.oral("drg")],
    }
    fields.update(overrides)
    return PBPKDefinition(**fields)


def cardiac_pd(
    sid: str = "cardio", emax: float = 0.5, ec50: float = 1e-4, reads: str = "drg"
) -> PDComponent:
    """Get a PD component which lowers the cardiac function with the drug.

    `f_cardiac = 1 - Emax*C/(EC50 + C)` of the unbound arm vein concentration
    `C` of the substance `reads`; the output replaces `f_cardiac_function`.
    Its elements are annotated, as a package would annotate its PD model.

    Args:
        sid: the id of the component.
        emax: the maximal reduction of the cardiac function.
        ec50: the concentration of half the reduction (mM).
        reads: the substance whose unbound arm vein concentration it reads.

    Returns:
        The component.
    """
    pd = [(BQB.IS, "ncit/C15720")]  # pharmacodynamics
    model = Model(
        sid,
        units=U,
        model_units=MODEL_UNITS,
        objects=[
            Parameter(
                "C_drug",
                0.0,
                U.mM,
                constant=False,
                name="unbound concentration",
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                annotations=pd,
                port=Port("C_drug_port", portType=PortType.INPUT_PORT),
            ),
            Parameter(
                "Emax",
                emax,
                U.dimensionless,
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                annotations=pd,
            ),
            Parameter("EC50", ec50, U.mM, sboTerm=SBO.EC50, annotations=pd),
            Parameter(
                "f_cardiac",
                None,
                U.dimensionless,
                constant=False,
                name="cardiac function",
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                annotations=pd,
                port=Port("f_cardiac_port", portType=PortType.OUTPUT_PORT),
            ),
            AssignmentRule(
                "f_cardiac",
                "1 dimensionless - Emax * C_drug / (EC50 + C_drug)",
                U.dimensionless,
            ),
        ],
    )
    return PDComponent(
        model=model,
        inputs={"C_drug": ids.arm_free(reads)},
        outputs={"f_cardiac": ids.F_CARDIAC_FUNCTION},
    )


def compiled(path: Path) -> CoreRunner:
    """Load a model as it is, on the engine core."""
    from core_runner import CoreRunner

    return CoreRunner(path)


def load(result: BuildResult) -> CoreRunner:
    """Load the flat model of a build with tight integrator tolerances."""
    r = compiled(result.flat_path)
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    return r


def individual(path: Path, **changes: float) -> CoreRunner:
    """Load a model with changes before its initialization, as an experiment does.

    The changes are the pre-initialization changes of sbmlsim, after which
    the initial assignments which read a changed parameter are evaluated.

    Args:
        path: the SBML file.
        **changes: the values of parameters by id, e.g. `BW=100.0`.

    Returns:
        The instance of the initialized model.
    """
    return individuals(path)(**changes)


def individuals(path: Path) -> Callable[..., CoreRunner]:
    """Load a model once and initialize it for one individual after the other.

    The returned function is `individual` of the one loaded model: every call
    initializes it with its changes before the initialization, as sbmlsim
    initializes the loaded model of a scan for each of its points, and
    returns the same instance; a test reads or simulates an individual
    before it initializes the next.

    Args:
        path: the SBML file.

    Returns:
        The function of the changes, the values of parameters by id, which
        returns the instance of the initialized model.
    """
    r = compiled(path)

    def initialized(**changes: float) -> CoreRunner:
        return r.initialize(**changes)

    return initialized


def initialized(
    model: Path | Callable[..., CoreRunner], **changes: float
) -> CoreRunner:
    """Get an individual of a model file (`individual`) or of `individuals` of one.

    Args:
        model: the SBML file, or the `individuals` of a model loaded once.
        **changes: the values of parameters by id, e.g. `BW=100.0`.

    Returns:
        The instance of the initialized model.
    """
    return individual(model, **changes) if isinstance(model, Path) else model(**changes)


def total_amount(r: CoreRunner, sid: str) -> float:
    """Get the total amount (mmole) of a substance: all species and the sinks.

    The amount of a species is decided from the SBML: a species with
    `hasOnlySubstanceUnits` is an amount, any other a concentration which is
    multiplied with the volume of its compartment. The species of the id
    scheme (`ids.species_of`: organs, pools, intestinal lumen, undissolved
    drug, mucosa, the depots of the depot routes) and the sinks: the urine
    and feces amounts, the exhaled amount, the bile, what an injected depot does not absorb and
    what an inhaled dose loses; the dose states are not counted
    (`dose_amount`).
    """
    by_id = {sp["id"]: sp for sp in r.document["species"]}
    sinks = {
        ids.urine(sid),
        ids.feces(sid),
        ids.breath(sid),
        ids.bile(sid),
        ids.depot_loss("im", sid),
        ids.depot_loss("sc", sid),
        ids.depot_loss("inhaled", sid),
    }
    selected = ids.species_of(sid, by_id) + [
        i for i in by_id if i.rsplit("__", 1)[-1] in sinks
    ]
    total = 0.0
    for i in selected:
        sp = by_id[i]
        if sp.get("has_only_substance_units"):
            total += float(r[i])
        else:
            total += float(r[f"[{i}]"]) * float(r[sp["compartment"]])
    return total


def dose_amount(r: CoreRunner, sid: str) -> float:
    """Get the amount (mmole) of a substance in its dose states, not yet applied."""
    doses = (
        ids.iv_dose(sid),
        ids.po_dose(sid),
        ids.sol_dose(sid),
        *(
            ids.depot_dose(kind, sid)
            for kind in ("im", "sc", "rectal", "inhaled", "sublingual")
        ),
    )
    mg = sum(float(r[d]) for d in doses if d in r.model.getGlobalParameterIds())
    return mg / float(r[ids.mr(sid)])


REFERENCE = Path(__file__).parent / "data"
"""The comp and flat SBML of `reference_definition()` built at pkpdsim f008d56, gzipped."""

_DATE = re.compile(r"<dcterms:(created|modified)\b|<dcterms:W3CDTF>")
"""A line of the model history with a date, which changes with every build."""


def reference_definition() -> PBPKDefinition:
    """The definition of the stored reference: every option of the library unset.

    `end` in the full form with kinetic erythrocytes (`Kbc`, `K_int_pls`,
    `K_cell_pls`), `mrg` in the merged tissue with a Kp override and
    erythrocytes in equilibrium (`Kp_<s>`, `Kp_ad_<s>`), with an IV and an
    oral route; no baseline, no parameters of the definition.
    """
    return PBPKDefinition(
        sid="baseline_reference",
        substances=[
            Substance(
                "end",
                name="endogenous substance",
                mr=150.0,
                binding=Binding(fu=0.5, protein="albumin"),
                erythrocytes=Erythrocytes("kinetic", kbc=2.0, k_exchange=1.0),
                distribution=Kp(2.0, mode=Mode.PERMEABILITY, ftissue=1.0),
            ),
            Substance(
                "mrg",
                name="merged substance",
                mr=200.0,
                erythrocytes=Erythrocytes("equilibrium", kbc=1.5),
                distribution=Kp(2.0, overrides={Organ.ADIPOSE: 5.0}, ftissue=1.0),
            ),
        ],
        routes=[Route.iv("mrg"), Route.oral("mrg")],
    )


def chemistry_reference_definition(liver: str = "standard") -> PBPKDefinition:
    """The stored chemistry reference: processes without custom parameters, rates and fractions.

    A metabolism into two products by numbers, a metabolism of the mucosa, a
    basolateral uptake and an apical secretion, and a custom reaction with a
    sbmlutils `Parameter` and a species, in the standard organs or with the
    zonated liver (`liver="zonated"`, at the eight zones of the reference,
    not the default of `ZonatedLiver`); the stored comp and flat SBML were
    built at pkpdsim 0c538ca, before the custom parameters with provenance,
    the shared rates and the fitted product fractions.
    """
    zonated = liver == "zonated"
    return PBPKDefinition(
        sid="chemistry_reference" + ("_zonated" if zonated else ""),
        substances=[
            simple_drug(),
            Substance("drg_m1", name="metabolite 1", mr=316.0),
            Substance("drg_m2", name="metabolite 2", mr=332.0),
        ],
        chemistry=[
            Metabolism(
                "DRG2M",
                Organ.LIVER,
                "drg",
                products={"drg_m1": 0.25, "drg_m2": 0.75},
                kinetics=MM(vmax=1e-3, km=0.01),
                protein="CYP3A4",
            ),
            Metabolism(
                "DRG2MGU",
                Organ.SMALL_INTESTINE,
                "drg",
                products={"drg_m1": 1.0},
                kinetics=FirstOrder(k=0.05),
                protein="CYP3A4",
            ),
            Transport(
                "DRGIM",
                Organ.LIVER,
                "drg",
                Direction.INFLUX,
                Membrane.BASOLATERAL,
                MM(vmax=1e-2, km=0.05),
                protein="SLCO1B1",
            ),
            Transport(
                "DRGSEC",
                Organ.KIDNEY,
                "drg",
                Direction.EFFLUX,
                Membrane.APICAL,
                FirstOrder(k=0.1, per_volume=False),
            ),
            CustomReaction(
                "DRGDEEP",
                Organ.MUSCLE,
                Part.TISSUE,
                "Cti_drg <-> Cdeep_drg",
                "k_deep * Vtissue * (Cti_drg - Cdeep_drg)",
                parameters=[Parameter("k_deep", 1e-3, U.per_min)],
                species=[
                    Species(
                        "Cdeep_drg",
                        "Vtissue",
                        initialConcentration=0.0,
                        substanceUnit=U.mmole,
                        hasOnlySubstanceUnits=False,
                    )
                ],
            ),
        ],
        variants=Variants(
            organs={Organ.LIVER: ZonatedLiver(n_zones=8) if zonated else liver}
        ),
        routes=[Route.iv("drg"), Route.oral("drg")],
    )


def nephron_reference_definition() -> PBPKDefinition:
    """The stored nephron reference: the nephron kidney without a threshold reabsorption.

    `drg` filtered with a constant fraction reabsorbed (0.2) and secreted by
    an apical efflux into the proximal tubule, `sec` secreted but not
    filtered; the stored comp and flat SBML were built at pkpdsim 311895c,
    before the threshold reabsorption.
    """
    return PBPKDefinition(
        sid="nephron_reference",
        substances=[
            Substance(
                sid="drg",
                name="drug",
                mr=300.0,
                binding=Binding(fu=0.1, protein="albumin"),
                distribution=Kp(2.0, ftissue=1.0),
                excretion=Excretion(urine=True, fraction_reabsorbed=0.2),
            ),
            Substance(
                sid="sec",
                name="secreted drug",
                mr=250.0,
                binding=Binding(fu=0.5),
                distribution=Kp(1.0, ftissue=1.0),
            ),
        ],
        chemistry=[
            Transport(
                "DRGSEC",
                Organ.KIDNEY,
                "drg",
                Direction.EFFLUX,
                Membrane.APICAL,
                FirstOrder(k=0.1, per_volume=False),
            ),
            Transport(
                "SECSEC",
                Organ.KIDNEY,
                "sec",
                Direction.EFFLUX,
                Membrane.APICAL,
                MM(vmax=1e-2, km=0.05),
            ),
        ],
        variants=Variants(organs={Organ.KIDNEY: "nephron"}),
        routes=[Route.iv("drg"), Route.iv("sec")],
    )


def endogenous_reference_definition() -> PBPKDefinition:
    """The definition of the stored endogenous reference: the starts at the equilibrium with the baseline.

    Three substances with a baseline and no declared steady state: `end` in
    the merged tissue, filtered, produced by an undeclared custom reaction of
    the muscle, with a slow pool of the muscle, taken up from the lumen into
    the mucosa (an apical influx) and given orally, with a start of the
    definition; `kin` in the full form with kinetic erythrocytes; `prf`
    flow-limited; the zonated liver (at the eight zones of the reference, not
    the default of `ZonatedLiver`) and the nephron kidney. The stored comp
    and flat SBML were built at pkpdsim 87a5e79, before the generated steady
    state refactored the starts (the `Start` records of `_defer_start`, the
    zones of the starts, the inputs of the custom reactions).
    """
    return PBPKDefinition(
        sid="endogenous_reference",
        substances=[
            Substance(
                "end",
                name="endogenous substance",
                mr=113.0,
                binding=Binding(fu=0.5, protein="albumin"),
                distribution=Kp(0.6, ftissue=6.0, overrides={Organ.MUSCLE: 0.8}),
                excretion=Excretion(urine=True, fraction_reabsorbed=0.1),
                baseline=0.02,
            ),
            Substance(
                "kin",
                name="kinetic substance",
                mr=150.0,
                erythrocytes=Erythrocytes("kinetic", kbc=2.0, k_exchange=1.0),
                distribution=Kp(2.0, mode=Mode.PERMEABILITY, ftissue=1.0),
                baseline=0.01,
            ),
            Substance(
                "prf",
                name="flow-limited substance",
                mr=200.0,
                distribution=Kp(1.5, mode=Mode.PERFUSION),
                excretion=Excretion(urine=True),
                baseline=0.005,
            ),
        ],
        chemistry=[
            CustomReaction(
                "PROD",
                Organ.MUSCLE,
                Part.TISSUE,
                "-> Cti_end",
                "k_prod",
            ),
            Transport(
                "ENDABS",
                Organ.SMALL_INTESTINE,
                "end",
                Direction.INFLUX,
                Membrane.APICAL,
                MM(vmax=1e-3, km=0.1),
            ),
        ],
        parameters=[
            ModelParameter("k_prod", 0.001, U.mmole_per_min, domain=NONNEGATIVE)
        ],
        slow_pools=[SlowPool("end", frozenset({Organ.MUSCLE}), k=0.001, kp=2.0)],
        variants=Variants(
            organs={Organ.LIVER: ZonatedLiver(n_zones=8), Organ.KIDNEY: "nephron"}
        ),
        routes=[Route.oral("end")],
        starts={"MU__Cpl_end": Formula("2 dimensionless * baseline_end", U.mM)},
    )


def turnover_reference_definition() -> PBPKDefinition:
    """The definition of the stored turnover reference: turnover states without its options.

    `drg` metabolised by CYP3A4 in the liver and the small intestine and by
    CYP2C19 in the liver; `inh` (fu 0.5, Kp 1.5, not eliminated) inactivates
    CYP3A4 (mechanism-based) and induces CYP2C19, so both proteins have their
    turnover state, without a degradation rate of the definition
    (`PBPKDefinition.turnover`) and without a stabilisation. The stored comp
    and flat SBML were built at pkpdsim f2d7c13, before both options.
    """
    return PBPKDefinition(
        sid="turnover_reference",
        substances=[
            simple_drug(),
            Substance(
                "inh",
                name="inhibitor",
                mr=400.0,
                binding=Binding(fu=0.5),
                distribution=Kp(1.5, ftissue=1.0),
                inhibits=(Inhibition("CYP3A4", "mechanism", 0.005, kinact=1e-3),),
                induces=(Induction("CYP2C19", 2.0, 0.01),),
            ),
        ],
        chemistry=[
            Metabolism(
                "DRG3A4",
                Organ.LIVER,
                "drg",
                {},
                MM(vmax=1e-3, km=0.01),
                protein="CYP3A4",
            ),
            Metabolism(
                "DRG2C19",
                Organ.LIVER,
                "drg",
                {},
                MM(vmax=5e-4, km=0.02),
                protein="CYP2C19",
            ),
            Metabolism(
                "DRGGU",
                Organ.SMALL_INTESTINE,
                "drg",
                {},
                MM(vmax=1e-3, km=0.01),
                protein="CYP3A4",
            ),
        ],
        routes=[Route.iv("drg"), Route.oral("drg"), Route.iv("inh")],
    )


def dateless(text: str) -> list[str]:
    """The lines of an SBML text without the dates of the model history."""
    return [line for line in text.splitlines() if not _DATE.search(line)]


def assert_reference_sbml(result: BuildResult) -> None:
    """Assert that a build is its stored reference, line by line.

    The order of the elements counts. The references are
    `tests/pbpk/data/<file>.gz` (`gzip -n`): `reference_definition()` built
    at f008d56, `chemistry_reference_definition()` at 0c538ca,
    `nephron_reference_definition()` at 311895c (with the notes of `fu` of
    its unknown protein with the CKD factor of 5793173, the one line
    replaced) and `endogenous_reference_definition()` at 87a5e79, all
    rebuilt with the CKD profile of the binding to albumin (their albumin
    substances; the build without the profile is the former reference, line
    by line but for the dates), and rebuilt with the output `T_st_eff` of the
    segmented intestine (additions only: the parameter, its initial
    assignment and port, the inputs `FED` and `fimp_t_stomach` of an
    intestine without a lumen species, no line removed), and the chemistry
    references rebuilt with the factors of cirrhosis on CYP3A4 and SLCO1B1
    of the consensus of the parameter database (`pkpdsim.database`, the
    factors and their notes only), and all rebuilt with the factors of
    cirrhosis on the albumin, the hematocrit and the cardiac index and of CKD
    on the hematocrit, the renal blood flow and the albumin of the binding of
    the consensus of the database (the factors, their notes and sources only),
    and with the heart failure factors of the consensus (Leithe 1984), the
    kidney volume and transit of CKD of Malik 2020 and the cirrhosis factors
    cited from Edginton 2008 (factors, notes and sources only), and all rebuilt with the factors of the sex of the female build and the constant factors of the age of a build without the physiology over age (`PBPKDefinition.age`, which is not the default: the reference values and the factors are those of the individual of 35 years, as before, and the parameters `fage_*` are their constant 1; the values of the default individual unchanged); a change of the library which changes the
    SBML of every model on purpose rebuilds them and says so, the endogenous references rebuilt with the `domain` uncertainty of the constant `k_prod` of their definition (additions only: the namespace of `distrib` in the root element and the uncertainty of the parameter), and all rebuilt with the notes of the age table read from the primary publications (`age_human.toml`; the notes of the age factors and the two sources Fomon 1982 and Jopling 2009 only, no value changed) and with the citation of NHANES which names the script of the waist regression (the one line of the sources of the hematocrit and the albumin; the waist itself belongs to the adipose option, which these references do not have), and with the citation of `ModelChoice` which names both libraries of pkpdsim, the PBPK and the machine perfusion library (that text only), and with the units of the flat model merged (`pkpdsim.sbml.flatten.merge_unit_definitions` in `flat_model`: the flat references carry 21 unit definitions instead of the 315 copies of them the flattening made, and every `units`, `substanceUnits` and unit of the math names the definition of the model instead of the copy of its organ, `mmole` instead of `LU__mmole`; line by line the former references otherwise, the comp references unchanged). `turnover_reference_definition()` was built at the commit before the degradation rate of a protein and the stabilisation; its flat reference is rebuilt with the merged units as well, its comp reference is unchanged. All twelve were rebuilt with the domain of
    every quantity (`pkpdsim.sbml.domains`: a `distrib` uncertainty named
    `domain` per parameter, compartment and species, the XSD datatype of a
    boolean or integer domain as its `externalParameter`; additions only, the
    namespace of `distrib` in the root element where it was missing, and no
    value, note or annotation changed; a parameter with the uncertainty of its
    source carries the domain last). The requested term of the `ckd` kind
    changed in the same branch and is in none of these files, because a
    requested term reaches the table of `docs/pbpk/annotation.md` and not the
    SBML; the switch `CKD_hepatic` itself is in every reference, off, and
    carries the boolean domain. All twelve were rewritten for libsbml 5.22.0,
    which writes the id and the name of an element of `comp` and `distrib` as
    the attributes `id` and `name` of SBML Level 3 Version 2 core, after
    `metaid` and `sboTerm`, where 5.21 wrote `comp:id`, `comp:name` and
    `distrib:name` after the attributes of the package, and the `id` and
    the `name` of a model definition first, where 5.21 wrote them after its
    units (the spelling and the order of these attributes only). All twelve
    were rebuilt with the condition cancer (`CA_severity` 0 and its factors
    `fca_albumin`, `fca_agp`, `fca_hematocrit` and `fca_<o>_<protein>` of the
    proteins the definition uses, 1 at the severity 0, in the products
    `fimp_HCT`, `fimp_albumin`, `fimp_agp` and `fimp_<o>_<protein>`, whose
    notes name cancer; no value changed, the flat models order their elements
    anew around the added ones). All twelve were rebuilt with the resected
    fraction of the liver (`f_resection` 0 and its factor in the initial
    assignment of `f_functional`, which is
    `fcp_functional_liver * (1 dimensionless - f_resection)` now; additions
    only, no value changed), and with the factor of
    the user on the blood flow of an organ (`f_Q<o>`, 1 by default, in the
    product of `fimp_Q<o>`): the parameter of every organ but the lung with
    its domain and its port, the factor in the initial assignment and in the
    notes of every `fimp_Q<o>`, and `fimp_CO` written as the sum over every
    organ with its own factor instead of the compact sum which grouped the
    organs that close the cardiac output under cirrhosis (the same value in
    health and under every condition, the terms in the order of the organs).
    The references with an intravenous route were rebuilt with the amount
    which an infusion has given (`Ainfused_<s>` [mg], the integral of the
    infusion rate `Ri_<s>`, which a study of an infusion reads): additions
    only, the parameter with its domain and port and its rate rule, no value
    changed, and the flat models order their elements anew around them. The
    references with cells in the liver (`baseline_reference`, both
    `chemistry_reference` and `endogenous_reference`, eight of the twelve)
    were rebuilt with the two membranes of the hepatocytes: the compartments
    `Vbaso` and `Vapical` of the liver with their ports (additions only), and
    the attribute `compartment` of the reactions across the basolateral
    membrane, `Vbaso` on the passive exchange `J_ic_<s>` of the liver, which
    had none, and on the basolateral transport in place of `Vic`; no rate
    law and no value changed, and the former and the rebuilt flat models
    simulate the same numbers.
    The chemistry (standard and zonated), nephron and endogenous pairs
    were rebuilt with the active transport membrane compartments. Only the
    new surfaces and the corresponding reaction locations changed.
    All twelve references were rebuilt with descriptive local compartment
    ids and updated names for compartments and their initial assignments.
    Apart from model history dates, reversing those renames reproduces
    every line of the previous references.
    The six flat references were rebuilt without the pass of the flat model
    through libsbml (`pkpdsim.sbml.flatten.flatten_model` lays it out with
    `sbmlsim_core.sbml.pretty_xml`): the lines of the notes are indented
    anew, and a product inside a product keeps the grouping of the comp
    model, `a * (b * c)`, where the writer of libsbml merged it into
    `a * b * c` (27 rate laws of four references, none in the baseline and
    the endogenous one). libsbml reads the former and the rebuilt reference
    as the same document, and they simulate the same numbers within the
    tolerances of the integrator (the order of the products differs, so not
    bit by bit). The comp references are unchanged.
    All twelve were rewritten for sbmlutils 0.32.0, whose Rust writer writes
    these models in place of libsbml: a number has all its digits (17 where
    libsbml wrote 15, `0.24677200000000005` for `0.246772`), the uncertainties
    of an element come before its `comp` lists, the attributes have another
    order and the comp references no indentation. Read as trees, with the
    numbers within 1e-13, they are the former references.
    """
    for path in (result.comp_path, result.flat_path):
        reference = gzip.decompress((REFERENCE / f"{path.name}.gz").read_bytes())
        expected = dateless(reference.decode("utf-8"))
        actual = dateless(path.read_text(encoding="utf-8"))
        if actual != expected:
            diff = list(
                difflib.unified_diff(
                    expected, actual, "f008d56", "now", n=0, lineterm=""
                )
            )
            pytest.fail(f"{path.name} differs:\n" + "\n".join(diff[:40]))
