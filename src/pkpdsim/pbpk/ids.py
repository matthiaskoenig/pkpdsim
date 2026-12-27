"""The id scheme of the PBPK models.

Every id of a generated model is built here, so that the organs, the
observers and the fits agree on them. A flat id is `<ORGAN>__<local id>`
(`LI__Cpl_api`), the ids of substances are suffixed by `_<substance>`.
"""

import re
from collections.abc import Iterable
from typing import Literal

from pkpdsim.pbpk.chemistry import Membrane
from pkpdsim.pbpk.organs import Organ, Part, Pool
from pkpdsim.pbpk.subcellular import Organelle

__all__ = [
    "AGE",
    "BFF",
    "BMI",
    "BSA",
    "BW",
    "BW_BASE",
    "BW_EFFECT",
    "BW_SET",
    "BW_TOTAL",
    "CA_SEVERITY",
    "CKD_HEPATIC",
    "CLOCK",
    "CO",
    "CO_BASE",
    "CO_EXPONENT",
    "CP_SEVERITY",
    "EGFR",
    "FED",
    "FFM",
    "FM",
    "FMI",
    "F_CARDIAC_FUNCTION",
    "F_FUNCTIONAL",
    "F_MUCOSA_FLOW",
    "F_MUCOSA_VOLUME",
    "F_REMNANT",
    "F_RENAL_FUNCTION",
    "F_RESECTION",
    "F_SHUNT",
    "F_TUBULAR",
    "F_VISCERAL",
    "F_WAIST",
    "F_ZONE",
    "GA",
    "GFR",
    "GFR_BASE",
    "GFR_EXPONENT",
    "GUT",
    "GUT_FLOW",
    "GUT_INTERSTITIAL_FRACTION",
    "GUT_SEGMENTS",
    "GUT_VASCULAR_FRACTION",
    "GUT_VOLUME",
    "GUT_WALL_FLOW",
    "HABR_GAIN",
    "HABR_TAU",
    "HCT",
    "HEIGHT",
    "HEPATIC_FLOWS",
    "HF_SEVERITY",
    "K_BILE",
    "K_BW",
    "LBW",
    "MLEAN",
    "MUCOSA_FLOW_TOTAL",
    "MUCOSA_VOLUME_SMALL",
    "MUCOSA_VOLUME_TOTAL",
    "PS_VAS",
    "P_CO2",
    "P_CO2_BSA",
    "QALV",
    "QALV_BSA",
    "QH",
    "QHA",
    "QPO",
    "Q_PLACENTA",
    "SAT",
    "SV_TIS",
    "TIME_OF_DAY",
    "TUBULE_SEGMENTS",
    "T_LUMEN",
    "T_STOMACH",
    "T_STOMACH_FED",
    "VAPICAL",
    "VAT",
    "VBASO",
    "VBILE",
    "VBLOOD",
    "VBREATH",
    "VFECES",
    "VLI_LOBES",
    "VLI_REF",
    "VLUMEN",
    "VURINE",
    "V_FETUS",
    "V_PLACENTA",
    "WAIST",
    "WAIST_BASE",
    "WALL_FRACTION",
    "WHTR",
    "absorbed_amount",
    "absorbed_fraction",
    "absorption",
    "absorption_rate",
    "absorption_reaction",
    "activity",
    "area_factor",
    "arm",
    "arm_blood",
    "arm_free",
    "arm_weight",
    "arterial_conductance",
    "arterial_fraction",
    "axial_reaction",
    "baseline",
    "bile",
    "bile_reaction",
    "blood",
    "blood_air",
    "bmax_slow",
    "bp",
    "breath",
    "breath_rate",
    "buffer_factor",
    "buffer_target",
    "colon_absorption_factor",
    "compartment",
    "condition_factor",
    "delta",
    "delta_base",
    "depot",
    "depot_absorption",
    "depot_absorption_rate",
    "depot_application",
    "depot_application_time",
    "depot_compartment",
    "depot_dose",
    "depot_fraction",
    "depot_loss",
    "depot_loss_reaction",
    "device_release",
    "dissolution",
    "dissolution_age",
    "dissolution_clock",
    "dissolution_dose50",
    "dissolution_fed_factor",
    "dissolution_lag",
    "dissolution_onset",
    "dissolution_onset_factor",
    "dissolution_rate",
    "dissolution_reaction",
    "dissolution_release_factor",
    "dissolution_shape",
    "dissolution_t50",
    "dissolution_time",
    "dose_applied",
    "dose_given",
    "dose_reaction",
    "ec50",
    "efflux_rate",
    "emax",
    "enzyme",
    "exchange_reaction",
    "exhalation_clearance",
    "exhalation_reaction",
    "feces",
    "feces_rate",
    "feces_reaction",
    "fetus_species",
    "filtration_reaction",
    "fkp",
    "flat",
    "flow_fraction",
    "fraction_absorbed",
    "fraction_absorbed_fasted",
    "fraction_absorbed_fed_factor",
    "fraction_reabsorbed",
    "free",
    "ftissue",
    "fu",
    "fu_ref",
    "gastric_absorption",
    "hepatic_vein",
    "hepatic_vein_blood",
    "hepatic_vein_free",
    "impairment_activity",
    "impairment_factor",
    "inflow_reaction",
    "infused",
    "infusion_rate",
    "inhaled_deposited_fraction",
    "inhaled_swallow_rate",
    "inhaled_swallowed_fraction",
    "injection_rate",
    "injection_time",
    "interstitial_fraction",
    "iv_dose",
    "k_cell_pls",
    "k_int_pls",
    "k_organ",
    "kbc",
    "kbc_exchange",
    "kd_slow",
    "kdeg",
    "ki",
    "kinact",
    "kiu",
    "kp",
    "kp_fetus",
    "kp_organ",
    "kp_placenta",
    "kp_slow",
    "kps",
    "kslow",
    "kstab",
    "lobe_balance",
    "lobe_flow",
    "lobe_growth",
    "lobe_outflow",
    "lobe_perfusion",
    "lobe_present",
    "lobe_pressure",
    "lobe_reference_flow",
    "lobe_reference_fraction",
    "lobe_resistance",
    "lobe_volume",
    "lobe_volume_fraction",
    "lumen",
    "lumen_amount",
    "lumen_conversion_rate",
    "lumen_conversion_reaction",
    "lumen_infused",
    "lumen_rate",
    "lumen_volume",
    "membrane",
    "mr",
    "mucosa",
    "mucosa_coefficient",
    "mucosa_flow",
    "mucosa_kps",
    "mucosa_ps",
    "mucosa_ps_ref",
    "mucosa_qgut",
    "mucosa_reaction",
    "mucosa_unbound",
    "mucosa_volume",
    "oral_dose_applied",
    "organ_element",
    "organ_flow",
    "organ_flow_factor",
    "organ_flux",
    "organ_mass",
    "organ_outflow",
    "organ_outflow_bc",
    "organ_species",
    "organ_volume",
    "organelle_fraction",
    "organelle_volume",
    "outflow_conc",
    "outflow_conc_bc",
    "outflow_reaction",
    "placement_profile",
    "placement_weight",
    "placenta_species",
    "plasma_capacity",
    "po_dose",
    "pool_capacity",
    "pool_compartment",
    "pool_exchange_reaction",
    "pool_fraction",
    "pool_species",
    "pool_volume",
    "portal_conductance",
    "portal_fraction",
    "product_fraction",
    "product_reaction",
    "ps",
    "ps_placenta",
    "ps_ref",
    "ps_vas",
    "rate_ratio",
    "reabsorption_n",
    "reabsorption_threshold",
    "recovered_fraction",
    "rectal_portal_fraction",
    "ref",
    "regional_absorption_factor",
    "remodelling_reaction",
    "segment_process",
    "shunt_reaction",
    "sinusoid_reaction",
    "site",
    "slow_reaction",
    "slow_species",
    "sol_dose",
    "solid",
    "solution",
    "species",
    "species_of",
    "steady_clearance",
    "steady_km",
    "steady_plasma",
    "steady_rate",
    "steady_vmax",
    "sublingual_swallow_rate",
    "submodel",
    "tissue_volume_total_ref",
    "transit_reaction",
    "transit_time",
    "tubule",
    "tubule_flow_fraction",
    "tubule_reabsorption_reaction",
    "tubule_reaction",
    "tubule_volume",
    "unbound",
    "urine",
    "urine_rate",
    "vascular_fraction",
    "wall_compartment",
    "zonal_mean",
    "zone",
]


BW = "BW"
"""The body weight (covariate)."""
HEIGHT = "HEIGHT"
"""The height (covariate)."""
AGE = "AGE"
"""The age (covariate)."""
GA = "GA"
"""The gestational age (weeks) of a pregnancy (`pkpdsim.pbpk.pregnancy`); 0 not
pregnant, 40 term. An initial value, as the covariates."""
BW_TOTAL = "BW_total"
"""The total body weight of a pregnant woman (kg): the body weight of the
covariates and the masses of the pregnancy."""
Q_PLACENTA = "Qpla"
"""The blood flow of the placenta (l/min)."""
V_PLACENTA = "Vpla"
"""The volume of the placenta (l)."""
V_FETUS = "Vfet"
"""The volume of the fetus (l)."""
CLOCK = "CLOCK"
"""The clock time (hr) at the start of a simulation, time 0, of a model with
circadian rhythms (`pkpdsim.pbpk.circadian`); an initial value."""
TIME_OF_DAY = "TOD"
"""The clock time (hr, 0 to 24) during a simulation of a model with circadian
rhythms, `CLOCK` plus the time of the simulation."""
BMI = "BMI"
"""The body mass index."""
BW_BASE = "BW0"
"""The body weight (kg) at the start of a simulation of a model whose body
weight changes (`pkpdsim.pbpk.adipose`)."""
BW_SET = "BW_set"
"""The body weight (kg) the individual approaches, the weight at the start and
the effect of the model, `BW0*(1 + f_bw)`."""
BW_EFFECT = "f_bw"
"""The fractional change of the body weight at the set point, the effect of a
model (negative for a loss)."""
K_BW = "k_bw"
"""The rate (1/min) at which the body weight approaches its set point."""
LBW = "LBW"
"""The lean body weight (kg), the body weight without the adipose tissue."""
FM = "FM"
"""The body fat mass (kg), the body weight without the fat-free mass."""
FMI = "FMI"
"""The fat mass index (kg/m2), the body fat mass over the squared height."""
BFF = "BFF"
"""The body fat fraction, the body fat mass over the body weight."""
VAT = "VAT"
"""The visceral adipose tissue mass (kg)."""
SAT = "SAT"
"""The subcutaneous adipose tissue mass (kg), the rest of the adipose tissue."""
F_VISCERAL = "f_vat"
"""The visceral share of the adipose tissue."""
WAIST = "WAIST"
"""The waist circumference (cm) at the site of the WHO protocol."""
WAIST_BASE = "WAIST_base"
"""The waist circumference (cm) predicted from the covariates of the build."""
F_WAIST = "f_waist"
"""The waist circumference over the waist predicted from the covariates."""
WHTR = "WHtR"
"""The waist-to-height ratio."""
BSA = "BSA"
"""The body surface area."""
FFM = "FFM"
"""The fat-free mass."""
HCT = "HCT"
"""The hematocrit."""
CO = "CO"
"""The cardiac output."""
CO_BASE = "CO_base"
"""The cardiac output without impairment, of which the organ flows are fractions."""
GFR = "GFR"
"""The glomerular filtration rate."""
GFR_BASE = "GFR_base"
"""The glomerular filtration rate at renal function 1, of which the renal function is the factor."""
VBLOOD = "Vblood"
"""The total blood volume."""
MLEAN = "Mlean"
"""The mass of the lean organ tissues without their blood."""
CO_EXPONENT = "b_CO"
"""The allometric exponent of the cardiac output on the body weight within a
species (the builds of the laboratory animals, `CO = CO_ref*(BW/BW_ref)^b_CO`)."""
GFR_EXPONENT = "b_GFR"
"""The allometric exponent of the GFR on the body weight within a species (the
builds of the laboratory animals)."""
SV_TIS = "SV_tis"
"""The scaling factor of the lean tissues, the blood and the cardiac output."""
QHA = "Qha"
"""The hepatic arterial blood flow."""
QPO = "Qpo"
"""The portal venous blood flow."""
QH = "Qh"
"""The total liver blood flow."""
HEPATIC_FLOWS = (QHA, QPO, QH)
"""The blood flows of the liver which a lobe has its own share of (`lobe_flow`)."""
F_RENAL_FUNCTION = "f_renal_function"
"""The renal function relative to normal."""
F_CARDIAC_FUNCTION = "f_cardiac_function"
"""The cardiac function (cardiac output) relative to normal."""
F_SHUNT = "f_shunt"
"""The portosystemic shunt: the fraction of the liver inflow which bypasses the liver."""
F_FUNCTIONAL = "f_functional"
"""The functional fraction of the liver tissue."""
F_TUBULAR = "f_tubular"
"""The share of the tubular capacity of the kidney which follows the renal function."""
CP_SEVERITY = "CP_severity"
"""The severity of liver cirrhosis: 0 healthy, 1, 2, 3 the Child-Pugh classes A, B, C."""
HF_SEVERITY = "HF_severity"
"""The severity of heart failure: 0 healthy, 1 to 4 the NYHA classes I to IV."""
CA_SEVERITY = "CA_severity"
"""The severity of cancer: 0 healthy, 1 the typical patient with advanced solid cancer."""
CKD_HEPATIC = "CKD_hepatic"
"""The switch (0 off, 1 on) of the hepatic changes of chronic kidney disease."""
EGFR = "eGFR"
"""The GFR per 1.73 m2 body surface area of the renal function, which gives the CKD stage."""
F_ZONE = "f_zone"
"""The volume fraction of a zone of a zonated organ, `1/n` of `n` zones."""
VLI_REF = "Vli_ref"
"""The id of the reference volume of the liver, the intact organ.

The liver volume the physiology derives from the body weight, which the
lobes share.
"""

VLI_LOBES = "Vli_lobes"
"""The id of the sum of the volumes of the lobes, the liver which is there."""

F_REMNANT = "f_remnant"
"""The share of the reference liver volume which is left: 1 intact, `1 - resected`."""
F_RESECTION = "f_resection"
"""The share of the liver which a resection removed: 0 intact, 0.5 a hemihepatectomy."""
VBILE = "Vbile"
"""The volume of the bile, the compartment of `Cbile_<s>`."""
VBASO = "Vbaso"
"""The local id of the basolateral (sinusoidal) membrane of the hepatocytes.

A compartment of the liver with cells, an area (m2): the place of the
reactions between the interstitium and the cells, the passive exchange and
the basolateral transport.
"""
VAPICAL = "Vapical"
"""The local id of the apical (canalicular) membrane of the hepatocytes.

A compartment of the liver with cells, an area (m2): the place of the apical
transport between the cells and the bile.
"""
VURINE = "Vurine"
"""The compartment of the urine amounts `Aurine_<s>`."""
VBREATH = "Vbreath"
"""The compartment of the exhaled amounts `Abreath_<s>`, in a model with an exhaled substance."""
QALV = "Qalv"
"""The alveolar ventilation at rest (l/min), in a model with an exhaled substance."""
QALV_BSA = "QalvBSA"
"""The alveolar ventilation at rest per body surface area (l/min/m2)."""
P_CO2 = "P_CO2"
"""The CO2 production of the body (mmole/min), in a model with an exhaled substance."""
P_CO2_BSA = "P_CO2BSA"
"""The CO2 production per body surface area (mmole/hr/m2)."""
VLUMEN = "Vlumen"
"""The local volume of the single intestinal lumen, the compartment of `Clumen_<s>`."""
VFECES = "Vfeces"
"""The compartment of the feces amounts `Afeces_<s>`."""
K_BILE = "k_bile"
"""The rate of the transit of the bile into the intestinal lumen."""
T_LUMEN = "t_lumen"
"""The local transit time of the single intestinal lumen into the feces."""
FED = "FED"
"""The prandial state, 0 fasted (default) and 1 fed: it slows the gastric emptying."""
GUT = "GU"
"""The id of the submodel of the intestine (the small intestine, or the
segmented and single lumen intestine, which replace small and large
intestine), the prefix of the hand-written models `GU__`."""
GUT_VOLUME = "Vgu"
"""The local volume of the intestine which replaces small and large intestine, `Vsi + Vla`."""
GUT_VASCULAR_FRACTION = "f_vas_gu"
"""The local vascular fraction of the intestine of small and large intestine."""
GUT_INTERSTITIAL_FRACTION = "f_int_gu"
"""The local interstitial fraction of the intestine of small and large intestine."""
GUT_FLOW = "Qgu"
"""The local blood flow of the intestine of small and large intestine, `Qsi + Qla`."""
GUT_WALL_FLOW = "Qgu_wall"
"""The local blood flow of the intestinal wall past the mucosa, `Qgu - Qmu_total`."""
MUCOSA_FLOW_TOTAL = "Qmu_total"
"""The local blood flow of the mucosa of all segments."""
MUCOSA_VOLUME_TOTAL = "Vmu_total"
"""The local volume of the mucosa of all segments."""
MUCOSA_VOLUME_SMALL = "Vmu_si"
"""The local volume of the mucosa of the segments of the small intestine, over
which the exchange of the mucosa of the small intestine of a
permeability-limited mucosa is normalised (`PS_mu_ref_<s>`); an intestine whose
whole mucosa is that of the small intestine (the single lumen) uses
`Vmu_total`."""
WALL_FRACTION = "f_wall"
"""The local fraction of the intestinal tissue without the mucosa, `1 - Vmu_total/Vtissue`."""
F_MUCOSA_VOLUME = "f_mucosa_volume"
"""The local fraction of the intestinal tissue which is mucosa."""
F_MUCOSA_FLOW = "f_mucosa_flow"
"""The local fraction of the intestinal blood flow which perfuses the mucosa."""
T_STOMACH_FED = "T_st_fed"
"""The local transit time of the stomach in the fed state."""
T_STOMACH = "T_st_eff"
"""The transit time of the stomach which the transit of the stomach reads: of
the prandial state (`FED`, `T_st` fasted to `T_st_fed` fed) times the factor
of the gastric emptying of chronic kidney disease, a constant of the segmented
intestine and its output, an id of the top model (min)."""
GUT_SEGMENTS: tuple[str, ...] = (
    "st",
    "du",
    "jej1",
    "jej2",
    "ile1",
    "ile2",
    "cae",
    "asc",
    "tra",
    "des",
    "sig",
    "rec",
)
"""The lumen segments of the segmented intestine, in the order of the transit:
stomach, duodenum, upper and lower jejunum, upper and lower ileum, caecum,
colon ascendens, transversum, descendens, sigmoid and rectum."""
TUBULE_SEGMENTS: tuple[str, ...] = ("pt", "lh", "dt", "cd")
"""The tubule segments of the nephron kidney, in the order of the tubular
flow: proximal tubule, loop of Henle, distal tubule and collecting duct."""
PS_VAS = "PS_vas"
"""The local id of the exchange between plasma and interstitium of an organ."""

HABR_GAIN = "habr_gain"
"""The gain of the hepatic arterial buffer response.

The fraction of a lost portal inflow of a lobe which the hepatic artery of
that lobe compensates (`pkpdsim.pbpk.lobes.HABR`, `liver_remodelling.toml`).
"""

HABR_TAU = "habr_tau"
"""The time constant of the hepatic arterial buffer response [min].

The factor of a lobe follows its target with this lag
(`pkpdsim.pbpk.lobes.HABR`, `liver_remodelling.toml`).
"""


def impairment_factor(pid: str) -> str:
    """The id of the factor of all impairments on a quantity, `fimp_GFR`.

    The product of the factors of the conditions (Child-Pugh, chronic kidney
    disease, heart failure, cancer) on the quantity `pid` of the body.
    """
    return f"fimp_{pid}"


def condition_factor(condition: str, key: str) -> str:
    """The id of the factor of one condition, `fcp_albumin`, `fckd_hematocrit`.

    Args:
        condition: the condition, `cp` (Child-Pugh), `ckd` (chronic kidney
            disease), `hf` (heart failure) or `ca` (cancer).
        key: the key of the factor in `database/tables/impairment.toml`, a protein in
            lower case.
    """
    return f"f{condition}_{key.lower()}"


def impairment_activity(protein: str, organ: Organ | None = None) -> str:
    """The id of the factor of the impairments on the activity of a protein in an organ.

    In the organ the local input `fimp_cyp3a4`, in the body `fimp_li_cyp3a4`;
    the rates of the protein in the organ run with `f_<protein>` times it, so
    that a genotype or an interaction which sets `LI__f_cyp3a4` acts on top
    of the impairment.
    """
    if organ is None:
        return f"fimp_{protein.lower()}"
    return f"fimp_{organ.value}_{protein.lower()}"


def ref(pid: str) -> str:
    """The id of the reference value of a parameter, `FFM_ref`, `Vli_ref`."""
    return f"{pid}_ref"


def submodel(organ: Organ) -> str:
    """The id of the submodel of an organ, the organ id in capitals, `LI`.

    The small intestine is the submodel `GU` (gut) for every intestine
    variant: the segmented and the single lumen intestine replace small and
    large intestine with it; with the standard organs as intestine the small
    intestine is `GU` and the large intestine `LA`.
    """
    if organ is Organ.SMALL_INTESTINE:
        return GUT
    return organ.value.upper()


def flat(organ: Organ, local: str) -> str:
    """The id of a local id in the flattened model, `LI__<local>`."""
    return f"{submodel(organ)}__{local}"


def zone(i: int) -> str:
    """The token of zone `i` of a zonated organ, `z1` (periportal) to `z<n>`."""
    return f"z{i}"


def site(lobe: str | None, zone: str | None) -> str | None:
    """The token of a place in the liver: a lobe, a zone, or a zone of a lobe.

    The lobe and the zone are the two spatial axes of the liver: the lobes
    are perfused in parallel, the zones of a lobe in series along its
    sinusoid. The composite token carries both, `lll_z3`, and is the token
    every zone keyed id takes (`compartment`, `species`, `exchange_reaction`,
    `sinusoid_reaction`, `placement_weight`), so a second axis costs those
    ids nothing. A liver of one lobe has no lobe token and a liver of one
    zone no zone token, so the ids of a model without lobes do not move.

    Args:
        lobe: the token of the lobe, `None` for a liver of one lobe.
        zone: the token of the zone, `None` for a lobe which is not zonated.

    Returns:
        The composite token, or `None` for the liver of one lobe and one zone.
    """
    if lobe is None:
        return zone
    if zone is None:
        return lobe
    return f"{lobe}_{zone}"


def _zoned(prefix: str, zone: str | None, s: str | None = None) -> str:
    """An id of an organ part in a zone, `<prefix>_<zone>_<s>`, without zone `<prefix>_<s>`."""
    return "_".join(p for p in (prefix, zone, s) if p is not None)


def lobe_volume(lobe: str) -> str:
    """The id of the volume of a lobe of the liver, `Vli_<lobe>` [l]."""
    return f"{organ_volume(Organ.LIVER)}_{lobe}"


def lobe_volume_fraction(lobe: str) -> str:
    """The id of the reference share of the liver volume of a lobe, `f_vol_<lobe>`."""
    return f"f_vol_{lobe}"


def lobe_present(lobe: str) -> str:
    """The id of the switch of a lobe, `f_present_<lobe>`: 1 in place, 0 resected."""
    return f"f_present_{lobe}"


def lobe_flow(flow: str, lobe: str) -> str:
    """The id of a hepatic blood flow of a lobe, `Qha_<lobe>`, `Qpo_<lobe>`, `Qh_<lobe>`.

    Args:
        flow: the whole liver flow, `QHA`, `QPO` or `QH`.
        lobe: the token of the lobe.

    Returns:
        The flow of the lobe.

    Raises:
        ValueError: for a flow which is not a hepatic flow of the liver.
    """
    if flow not in HEPATIC_FLOWS:
        raise ValueError(
            f"'{flow}' is no hepatic flow; the hepatic flows are {list(HEPATIC_FLOWS)}."
        )
    return f"{flow}_{lobe}"


def remodelling_reaction(part: Part, s: str, site: str) -> str:
    """The local id of the loss of `s` from a shrinking site, `J_remodel_<site>_<part>_<s>`.

    The tissue an atrophying lobe loses carries its content away, so every
    part of every site of the lobe has one.
    """
    return f"J_remodel_{site}_{part.value}_{s}"


def lobe_reference_fraction(lobe: str) -> str:
    """The id of the reference share of a lobe of the liver volume, `f_vol_ref_<lobe>`.

    The share of the intact liver which the lobe holds, the constant of the
    lobe table; the share `f_vol_<lobe>` follows the volume of the lobe and
    leaves it when the anatomy of the liver changes.
    """
    return f"f_vol_ref_{lobe}"


def lobe_growth(lobe: str) -> str:
    """The id of the growth of the volume of a lobe, `dVli_<lobe>` (l/min).

    The rate of change of the volume of the lobe, which the remodelling
    drives: positive is hypertrophy, negative atrophy. It is a quantity of
    the model and not a derivative of the solver, so the liver reads it for
    the amount which atrophied tissue carries away.
    """
    return f"dVli_{lobe}"


def arterial_fraction(lobe: str) -> str:
    """The id of the reference share of the hepatic artery inflow of a lobe, `f_ha_<lobe>`."""
    return f"f_ha_{lobe}"


def portal_fraction(lobe: str) -> str:
    """The id of the reference share of the portal vein inflow of a lobe, `f_po_<lobe>`."""
    return f"f_po_{lobe}"


def lobe_perfusion(lobe: str) -> str:
    """The id of the perfusion per volume of a lobe, `q_<lobe>` [1/min]."""
    return f"q_{lobe}"


def lobe_pressure(lobe: str) -> str:
    """The id of the sinusoidal pressure of a lobe, `CV_P_li_<lobe>` [mmHg].

    The node of the lobe of the pressure driven circulation, which the
    balance of its three branches solves. A lobe whose both branches are
    closed has no inflow, so its node sits at the venous pressure.
    """
    return f"CV_P_li_{lobe}"


def lobe_resistance(flow: str, lobe: str) -> str:
    """The id of the resistance of a branch of a lobe, `CV_R_ha_<lobe>` [mmHg*min/l].

    Args:
        flow: the whole liver flow of the branch, `QHA` (the hepatic artery),
            `QPO` (the portal vein) or `QH` (the hepatic vein).
        lobe: the token of the lobe.

    Returns:
        The resistance of the branch of the lobe.

    Raises:
        ValueError: for a flow which is not a hepatic flow of the liver.
    """
    if flow not in HEPATIC_FLOWS:
        raise ValueError(
            f"'{flow}' is no hepatic flow; the hepatic flows are {list(HEPATIC_FLOWS)}."
        )
    return f"CV_R_{flow.removeprefix('Q')}_{lobe}"


def lobe_balance(lobe: str) -> str:
    """The id of the volume balance of the node of a lobe, `CV_hepatic_balance_<lobe>`."""
    return f"CV_hepatic_balance_{lobe}"


def buffer_factor(lobe: str) -> str:
    """The id of the hepatic arterial buffer response of a lobe, `f_habr_<lobe>`.

    The factor on the conductance of the hepatic artery branch of the lobe:
    1 while the lobe has its reference portal inflow and more when it lost
    part of it (`pkpdsim.pbpk.lobes.HABR`). With a buffer response it is a
    state which follows `buffer_target` with the time constant `HABR_TAU`.
    """
    return f"f_habr_{lobe}"


def buffer_target(lobe: str) -> str:
    """The id of the target of the buffer response of a lobe, `f_habr_target_<lobe>`.

    The factor the arterial conductance of the lobe tends to at its present
    portal inflow, which `buffer_factor` follows (`pkpdsim.pbpk.lobes.HABR`).
    """
    return f"f_habr_target_{lobe}"


def lobe_reference_flow(flow: str, lobe: str) -> str:
    """The id of the reference flow of a branch of a lobe, `Qha_ref_<lobe>` [l/min].

    The flow of the branch of the intact, unimpaired individual, which the
    resistance of the branch is calibrated from and which the buffer
    response measures a loss against.

    Args:
        flow: the whole liver flow of the branch, `QHA`, `QPO` or `QH`.
        lobe: the token of the lobe.

    Returns:
        The reference flow of the branch of the lobe.

    Raises:
        ValueError: for a flow which is not a hepatic flow of the liver.
    """
    if flow not in HEPATIC_FLOWS:
        raise ValueError(
            f"'{flow}' is no hepatic flow; the hepatic flows are {list(HEPATIC_FLOWS)}."
        )
    return f"{flow}_ref_{lobe}"


def lobe_outflow(organ: Organ, lobe: str, s: str) -> str:
    """The id of the plasma concentration leaving a lobe, `Cout_li_<lobe>_<s>`.

    The organ drains the flow weighted mix of its lobes under the unchanged
    id `organ_outflow`; this is the concentration of the one lobe, which a
    study of a regional intervention reads and computes the exposure of a
    lobe from.
    """
    return f"Cout_{organ.value}_{lobe}_{s}"


def arterial_conductance(lobe: str) -> str:
    """The id of the patency of the hepatic artery branch of a lobe, `g_ha_<lobe>`.

    1 is the open branch, 0 the ligated one. An occlusion acts on the
    conductance and never on a resistance, so no rate law divides by zero.
    """
    return f"g_ha_{lobe}"


def portal_conductance(lobe: str) -> str:
    """The id of the patency of the portal vein branch of a lobe, `g_po_<lobe>`.

    1 is the open branch, 0 the ligated one (portal vein ligation).
    """
    return f"g_po_{lobe}"


_COMPARTMENT_IDS = {
    Part.PLASMA: "Vplasma",
    Part.BLOOD_CELLS: "Verythrocytes",
    Part.INTERSTITIAL: "Vinterstitial",
    Part.INTRACELLULAR: "Vcell",
    Part.TISSUE: "Vtissue",
    Part.ORGAN: "Vorgan",
}


def compartment(part: Part, zone: str | None = None) -> str:
    """The local id of a compartment of an organ, `Vplasma`; of a zone `Vplasma_z1`."""
    return _zoned(_COMPARTMENT_IDS[part], zone)


def membrane(side: Membrane, site: str | None = None) -> str:
    """The local membrane area of a cell, optionally in a zone, lobe or segment."""
    return _zoned(VBASO if side is Membrane.BASOLATERAL else VAPICAL, site)


def species(part: Part, s: str, zone: str | None = None) -> str:
    """The local id of a species of substance `s` in a part, `Cpl_<s>`; of a zone `Cpl_z1_<s>`."""
    return _zoned(f"C{part.value}", zone, s)


def zonal_mean(part: Part, s: str, periportal: bool, lobe: str | None = None) -> str:
    """The local id of a mean over a third of a zonated organ, `Cpl_pp_<s>`.

    The mean concentration of `s` in a part of the first (periportal, `pp`)
    or the last (pericentral, `pc`) third of the sinusoid, the observers of
    the zonation engine (`pkpdsim.zonation.observers`): the zones of the
    third weighted by their overlap with it. The tokens cannot be a zone
    (`z1` to `z<n>`), so a mean is no species of a zone.
    """
    third = "pp" if periportal else "pc"
    return _zoned(f"C{part.value}", site(lobe, third), s)


def pool_compartment(pool: Pool, part: Part) -> str:
    """The id of a compartment of a blood pool, `Vve_pl`."""
    return f"V{pool.value}_{part.value}"


def pool_species(pool: Pool, s: str, part: Part = Part.PLASMA) -> str:
    """The id of a species in a blood pool, `Cve_<s>` (plasma), `Cve_bc_<s>` (blood cells)."""
    if part is Part.PLASMA:
        return f"C{pool.value}_{s}"
    return f"C{pool.value}_{part.value}_{s}"


def organ_volume(organ: Organ) -> str:
    """The id of the volume of an organ, `Vli`."""
    return f"V{organ.value}"


def organ_flow(organ: Organ) -> str:
    """The id of the blood flow of an organ, `Qli`."""
    return f"Q{organ.value}"


def organ_flow_factor(organ: Organ) -> str:
    """The id of the factor of the user on the blood flow of an organ, `f_Qli`.

    1.0 is the blood flow of the individual; a value above or below it is a
    flow which a drug, a disease the model does not carry or a study of its
    own measured. The factor enters the impairment factor of the flow
    (`fimp_Q<o>`), so the cardiac output follows the flows it is the sum of.
    """
    return f"f_{organ_flow(organ)}"


def organ_mass(organ: Organ) -> str:
    """The id of the tissue mass of an organ without its blood, `Mad`."""
    return f"M{organ.value}"


def flow_fraction(organ: Organ) -> str:
    """The id of the blood flow of an organ as fraction of cardiac output, `fQli`."""
    return f"fQ{organ.value}"


def pool_volume(pool: Pool) -> str:
    """The id of the volume of a blood pool, `Vve`."""
    return f"V{pool.value}"


def pool_fraction(pool: Pool) -> str:
    """The id of the volume of a blood pool as fraction of the blood volume, `fVve`."""
    return f"fV{pool.value}"


def pool_capacity(pool: Pool, s: str) -> str:
    """The id of the compartment of a pool species of `s` with erythrocytes in equilibrium.

    The pool volume times the blood to plasma ratio, `Vve_pl_<s>`: the plasma
    species then holds the amount of the blood.
    """
    return f"V{pool.value}_{Part.PLASMA.value}_{s}"


def plasma_capacity(s: str, zone: str | None = None) -> str:
    """The local id of the compartment of `Cpl_<s>` with erythrocytes in equilibrium.

    The vascular volume of the organ times the blood to plasma ratio,
    `Vplasma_<s>` (of a zone `Vplasma_z1_<s>`): the plasma species then holds the
    amount of the blood.
    """
    return f"{compartment(Part.PLASMA, zone)}_{s}"


def vascular_fraction(organ: Organ) -> str:
    """The id of the vascular fraction of the organ volume, `f_vas_li`."""
    return f"f_vas_{organ.value}"


def organelle_fraction(organ: Organ, organelle: Organelle) -> str:
    """The id of the share of an organelle in the cell volume of an organ, `f_mito_li`."""
    return f"f_{organelle.value}_{organ.value}"


def organelle_volume(organelle: Organelle, zone: str | None = None) -> str:
    """The local id of the compartment of an organelle of an organ, `Vmito`; of a zone `Vmito_z1`.

    The cytosol, the cell without its declared organelles, is `Vcyto`.
    """
    return _zoned(f"V{organelle.value}", zone)


def interstitial_fraction(organ: Organ) -> str:
    """The id of the interstitial fraction of the organ volume, `f_int_li`."""
    return f"f_int_{organ.value}"


def tissue_volume_total_ref(s: str) -> str:
    """The id of the reference tissue volume of the organs `s` enters, `Vti_total_ref_<s>`.

    The tissue volume of the reference individual summed over the organs
    whose exchange is a share of `ftissue_<s>`; the exchange of an organ is
    `ftissue_<s> * Vtissue_o / Vti_total_ref_<s>`, so it scales with the individual.
    """
    return f"Vti_total_ref_{s}"


def ps(s: str) -> str:
    """The local id of the exchange of `s` between plasma and tissue, `PS_<s>`."""
    return f"PS_{s}"


def ps_ref(s: str) -> str:
    """The local id of the exchange of the whole healthy liver, `PS_ref_<s>`.

    The exchange of the whole liver in l/min (`ps` with
    `ps_per_volume=False`): the liver has `PS_<s> = PS_ref_<s> * f_functional`.
    """
    return f"PS_ref_{s}"


def ps_vas(s: str, zone: str) -> str:
    """The local id of the exchange of `s` through the endothelium of a zone, `PS_vas_z1_<s>`.

    The exchange between the plasma and the interstitium of a zone of a
    geometry which gives every zone and every substance its own conductance
    (the fenestrated endothelium of the sinusoid of the zonated liver), in
    l/min; the generic endothelium of an organ is the one `PS_VAS` of all of
    them, whose share a zone takes.
    """
    return _zoned(PS_VAS, zone, s)


def kps(s: str) -> str:
    """The local id of the exchange of `s` per litre of organ, `kps_<s>`.

    The exchange of an organ given per litre of organ (`ps` of the
    distribution with `ps_per_volume`, 1/min): the organ has
    `PS_<s> = kps_<s> * V<o>`.
    """
    return f"kps_{s}"


def slow_species(s: str) -> str:
    """The local id of the slow pool of `s` in the tissue of an organ, `Cslow_<s>`.

    A concentration in the tissue compartment `Vtissue` (`SlowPool`), exposed to
    the observers as `C<o>_slow_<s>` (`organ_species`).
    """
    return f"Cslow_{s}"


def kslow(s: str) -> str:
    """The id of the exchange of the slow pool of `s` per litre of tissue, `kslow_<s>` (1/min)."""
    return f"kslow_{s}"


def kp_slow(s: str) -> str:
    """The id of the slow pool of `s` to the tissue at equilibrium, `Kpslow_<s>`."""
    return f"Kpslow_{s}"


def bmax_slow(s: str) -> str:
    """The id of the capacity of the saturable slow pool of `s`, `Bmaxslow_<s>` (mM)."""
    return f"Bmaxslow_{s}"


def kd_slow(s: str) -> str:
    """The id of the dissociation constant of the saturable slow pool of `s`, `Kdslow_<s>` (mM)."""
    return f"Kdslow_{s}"


def slow_reaction(s: str) -> str:
    """The local id of the exchange of `s` between the tissue and its slow pool, `J_slow_<s>`."""
    return f"J_slow_{s}"


def k_int_pls(s: str) -> str:
    """The local id of the interstitial to plasma coefficient, `K_int_pls_<s>`."""
    return f"K_int_pls_{s}"


def k_cell_pls(s: str) -> str:
    """The local id of the intracellular to plasma coefficient, `K_cell_pls_<s>`."""
    return f"K_cell_pls_{s}"


def k_organ(s: str) -> str:
    """The local id of the organ to plasma coefficient (flow-limited), `K_or_<s>`."""
    return f"K_or_{s}"


def organ_outflow(organ: Organ, s: str) -> str:
    """The id of the plasma concentration leaving an organ, `Cout_li_<s>`."""
    return f"Cout_{organ.value}_{s}"


def organ_species(organ: Organ, local: str) -> str:
    """The id of the top model of an element of an organ which a PD component or an observer reads.

    The organ exposes the element as an output, which replaces this parameter
    of the top model: the organ token follows the prefix of the local id. A
    concentration `C<part>_<s>` is `C<o>_<part>_<s>`, `Cli_ic_api` for the
    cells of the liver (`LI__Cic_api` in the flat model); an unbound
    concentration `Cu_<part>_<s>` is `Cu_<o>_<part>_<s>` (`Cu_li_ic_api`), the
    one spelling of the unbound concentration of an organ (the pools keep
    theirs, `C<pool>_free_<s>`); an amount `A<x>` is `A<o>_<x>`
    (`Asi_solid_du_api`).

    Raises:
        ValueError: if the local id is no concentration `C...` and no amount
            `A...`.
    """
    if local[:1] not in ("C", "A") or len(local) < 2:
        raise ValueError(
            f"The element '{local}' of organ '{organ.value}' is no concentration "
            "`C...` and no amount `A...` of the id scheme; a PD component or an "
            "observer reads a concentration or an amount of an organ."
        )
    if local.startswith("Cu_"):
        return f"Cu_{organ.value}_{local.removeprefix('Cu_')}"
    return f"{local[0]}{organ.value}_{local[1:]}"


def organ_element(organ: Organ, local: str) -> str:
    """The id of the top model of an element of an organ outside the scheme of `organ_species`.

    A parameter of an organ (the variable of a rule of a custom reaction, a
    constant), a compartment, or a species which a custom reaction brings
    under an id of its own, which a PD component or an observer reads: the
    organ exposes it as an output, which replaces this parameter of the top
    model, `<id>_<o>`: `gamma_li` of `LI__gamma`, `Vcell_li` of `LI__Vcell`,
    `glc6p_li` of `LI__glc6p`.
    """
    return f"{local}_{organ.value}"


def organ_flux(organ: Organ, local: str) -> str:
    """The id of the top model of a flux of an organ which an observer reads.

    The organ exposes the rate of one of its reactions as an output, which
    replaces this parameter of the top model: `J_<o>_<reaction>`, the flux of
    `LI__TALEX` being `J_li_TALEX`. The reaction keeps its id; the flat model
    has the reaction `LI__TALEX` and the parameter `J_li_TALEX` of its rate.
    """
    return f"J_{organ.value}_{local}"


def organ_outflow_bc(organ: Organ, s: str) -> str:
    """The id of the blood cell concentration leaving an organ, `Cout_li_bc_<s>`.

    Only for a substance with kinetic blood cells.
    """
    return f"Cout_{organ.value}_{Part.BLOOD_CELLS.value}_{s}"


def inflow_reaction(pool: Pool, part: Part, s: str, site: str | None = None) -> str:
    """The local id of the inflow of `s` from a pool into an organ, `J_in_ar_pl_<s>`.

    `part` is the part of the blood which carries it, plasma or blood cells.
    A lobed liver has one inflow per lobe, into the first site of its chain,
    so the id carries that site: `J_in_ar_pl_<s>_lll_z1`.
    """
    return _zoned(f"J_in_{pool.value}_{part.value}_{s}", site)


def outflow_reaction(part: Part, s: str, site: str | None = None) -> str:
    """The local id of the outflow of `s` from an organ into its pool, `J_out_pl_<s>`.

    A lobed liver drains each lobe out of the last site of its chain, so the
    id carries that site: `J_out_pl_<s>_lll_z3`.
    """
    return _zoned(f"J_out_{part.value}_{s}", site)


def shunt_reaction(pool: Pool, part: Part, s: str, site: str | None = None) -> str:
    """The local id of the shunt of `s` from a pool past the liver, `J_shunt_po_pl_<s>`.

    `part` is the part of the blood which carries it, plasma or blood cells.
    A lobed liver shunts the inflow of each lobe, so the id carries its site.
    """
    return _zoned(f"J_shunt_{pool.value}_{part.value}_{s}", site)


def filtration_reaction(s: str) -> str:
    """The local id of the glomerular filtration of `s` into the urine, `J_gfr_<s>`."""
    return f"J_gfr_{s}"


def exhalation_reaction(s: str) -> str:
    """The local id of the exhalation of `s` out of the plasma of the lung, `J_exh_<s>`."""
    return f"J_exh_{s}"


def exchange_reaction(part: Part, s: str, zone: str | None = None) -> str:
    """The local id of the passive exchange of `s` into a part of an organ, `J_ti_<s>`.

    From plasma into the tissue, the interstitium or the blood cells, from
    the interstitium into the cells (`J_ic_<s>`); in a zone `J_ti_z1_<s>`.
    """
    return _zoned(f"J_{part.value}", zone, s)


def sinusoid_reaction(part: Part, s: str, zone: str) -> str:
    """The local id of the flow of `s` from a zone into the next one, `J_sin_z1_pl_<s>`.

    `part` is the part of the blood which carries it, plasma or blood cells
    (the whole organ of a flow-limited substance carries it as plasma).
    """
    return f"J_sin_{zone}_{part.value}_{s}"


def axial_reaction(part: Part, s: str, zone: str) -> str:
    """The local id of the axial diffusion of `s` from a zone into the next, `D_z1_pl_<s>`.

    `part` is the part the substance diffuses in along the sinusoid, the
    plasma or the interstitium (the space of Disse) of the zone.
    """
    return f"D_{zone}_{part.value}_{s}"


def outflow_conc(s: str, lobe: str | None = None) -> str:
    """The local id of the concentration leaving an organ, `Cout_<s>`.

    A lobed liver has one per lobe, `Cout_<lobe>_<s>`; the whole liver
    `Cout_<s>` is then the flow weighted mix of them, which is what the body
    receives.
    """
    return _zoned("Cout", lobe, s)


def outflow_conc_bc(s: str, lobe: str | None = None) -> str:
    """The local id of the blood cell concentration leaving an organ, `Cout_bc_<s>`."""
    return _zoned(f"Cout_{Part.BLOOD_CELLS.value}", lobe, s)


def mr(s: str) -> str:
    """The id of the molecular weight, `Mr_<s>`."""
    return f"Mr_{s}"


def fu(s: str) -> str:
    """The id of the unbound fraction in plasma, `fu_<s>`."""
    return f"fu_{s}"


def fu_ref(s: str) -> str:
    """The id of the reference unbound fraction in plasma, `fu_ref_<s>`."""
    return f"fu_ref_{s}"


def baseline(s: str) -> str:
    """The id of the plasma concentration of an endogenous substance at the start, `baseline_<s>`."""
    return f"baseline_{s}"


def kp(s: str) -> str:
    """The id of the tissue to plasma coefficient, `Kp_<s>`."""
    return f"Kp_{s}"


def kp_organ(organ: Organ, s: str) -> str:
    """The id of the tissue to plasma coefficient of an organ, `Kp_li_<s>`."""
    return f"Kp_{organ.value}_{s}"


def fkp(s: str) -> str:
    """The id of the factor of a Kp method or of the interstitial shares, `fKp_<s>`."""
    return f"fKp_{s}"


def ftissue(s: str) -> str:
    """The id of the whole-body exchange factor, `ftissue_<s>`."""
    return f"ftissue_{s}"


def placenta_species(s: str) -> str:
    """The id of the substance in the placenta, `Cpla_<s>`."""
    return f"Cpla_{s}"


def fetus_species(s: str) -> str:
    """The id of the substance in the fetus, `Cfet_<s>`."""
    return f"Cfet_{s}"


def kp_placenta(s: str) -> str:
    """The id of the placenta to plasma coefficient, `Kp_pla_<s>`."""
    return f"Kp_pla_{s}"


def kp_fetus(s: str) -> str:
    """The id of the fetus to fetal plasma coefficient, `Kp_fet_<s>`."""
    return f"Kp_fet_{s}"


def ps_placenta(s: str) -> str:
    """The id of the transfer clearance of the placenta, `PS_pla_<s>`."""
    return f"PS_pla_{s}"


def bp(s: str) -> str:
    """The id of the blood to plasma ratio, `BP_<s>`."""
    return f"BP_{s}"


def kbc(s: str) -> str:
    """The id of the blood cell to plasma coefficient, `Kbc_<s>`."""
    return f"Kbc_{s}"


def kbc_exchange(s: str) -> str:
    """The id of the exchange rate between plasma and blood cells, `kex_bc_<s>`."""
    return f"kex_bc_{s}"


def fraction_reabsorbed(s: str) -> str:
    """The id of the fraction of the filtrate which is reabsorbed, `f_reabsorbed_<s>`."""
    return f"f_reabsorbed_{s}"


def reabsorption_threshold(s: str) -> str:
    """The id of the renal threshold of a saturable reabsorption (mM), `reab_threshold_<s>`."""
    return f"reab_threshold_{s}"


def reabsorption_n(s: str) -> str:
    """The id of the sharpness of the threshold of a saturable reabsorption, `reab_n_<s>`."""
    return f"reab_n_{s}"


def blood_air(s: str) -> str:
    """The id of the blood to air partition coefficient of a volatile substance, `Kba_<s>`."""
    return f"Kba_{s}"


def exhalation_clearance(s: str) -> str:
    """The id of the clearance of the plasma of the lung by the exhalation (l/min), `CLexh_<s>`."""
    return f"CLexh_{s}"


def breath(s: str) -> str:
    """The id of the exhaled amount, `Abreath_<s>` (mmole)."""
    return f"Abreath_{s}"


def dose_given(s: str) -> str:
    """The id of the dose of `s` given until the time, `Adose_<s>` (mmole).

    A readout of the body (`PBPKDefinition.readouts`): the sum over the
    routes of the substance of what was put into their dose states and what
    their infusions and devices gave, whether it is applied yet or not; the
    reference of a recovery (`recovered_fraction`).
    """
    return f"Adose_{s}"


def dose_applied(s: str) -> str:
    """The id of the dose of `s` which its dose states of the top model have applied, `Aapplied_<s>` (mmole).

    The integral of the outflows of the intravenous and the depot dose
    states and of the release of a device, a state of the top model which
    the given dose `Adose_<s>` reads; the oral dose states are applied by
    the intestine (`oral_dose_applied`).
    """
    return f"Aapplied_{s}"


RecoverySink = Literal["urine", "feces", "breath"]
"""The sinks of a recovered fraction of the dose."""


def recovered_fraction(sink: RecoverySink, s: str) -> str:
    """The id of the fraction of the given dose of `s` recovered in a sink, `Frec_urine_<s>`.

    A readout of the body (`PBPKDefinition.readouts`): the amount of the
    substance in the urine, the feces or the breath over its given dose
    `Adose_<s>`, 0 before a dose.
    """
    return f"Frec_{sink}_{s}"


def breath_rate(s: str) -> str:
    """The id of the exhalation rate, `Rbreath_<s>` (mmole/min).

    The flux of the lung into the breath `Abreath_<s>`, an output of the lung
    which replaces the parameter of the top model.
    """
    return f"Rbreath_{s}"


def urine(s: str) -> str:
    """The id of the amount in urine, `Aurine_<s>`."""
    return f"Aurine_{s}"


def urine_rate(s: str) -> str:
    """The id of the urinary excretion rate, `Rurine_<s>` (mmole/min).

    The sum of the fluxes of the kidney into the urine `Aurine_<s>`, an output
    of the kidney which replaces the parameter of the top model.
    """
    return f"Rurine_{s}"


def feces(s: str) -> str:
    """The id of the amount in feces, `Afeces_<s>`."""
    return f"Afeces_{s}"


def feces_rate(s: str) -> str:
    """The id of the fecal excretion rate, `Rfeces_<s>` (mmole/min).

    A readout of the intestine (`PBPKDefinition.readouts`): the net flux of
    the reactions of the intestine into the feces `Afeces_<s>`, an output of
    the intestine which replaces the parameter of the top model.
    """
    return f"Rfeces_{s}"


def lumen_amount(s: str) -> str:
    """The id of the dissolved amount of `s` in the intestinal lumen, `Alumen_<s>` (mmole).

    A readout of the intestine (`PBPKDefinition.readouts`): the sum over the
    lumen segments of `Vlumen_<seg>*Clumen_<seg>_<s>`, an output of the
    intestine; the undissolved drug of a tablet is not in it.
    """
    return f"Alumen_{s}"


def absorption_rate(s: str) -> str:
    """The id of the absorption rate of `s`, `Rabs_<s>` (mmole/min).

    A readout of the intestine (`PBPKDefinition.readouts`): the sum of the
    fluxes from the lumen into the intestinal wall (the mucosa, else the
    wall), the absorption of every segment and an apical influx; not the
    absorption rate constant `ka_<s>` (`absorption`).
    """
    return f"Rabs_{s}"


def absorbed_amount(s: str) -> str:
    """The id of the amount of `s` absorbed from the lumen, `Aabs_<s>` (mmole).

    A readout of the intestine (`PBPKDefinition.readouts`): the integral of
    the absorption rate `Rabs_<s>` (the fluxes from the lumen into the wall,
    an apical influx included) since the start, a state of the intestine.
    """
    return f"Aabs_{s}"


def absorbed_fraction(s: str) -> str:
    """The id of the gross absorbed fraction of the oral dose of `s`, `Fa_<s>`.

    A readout of the intestine (`PBPKDefinition.readouts`): the absorbed
    amount `Aabs_<s>` over the oral dose given until then (tablet and
    solution, mmole), 0 before a dose; gross, before the first pass of the
    wall and the liver, so above the bioavailability.
    """
    return f"Fa_{s}"


def oral_dose_applied(s: str) -> str:
    """The local id of the oral dose of `s` which the intestine has applied, `Aapp_<s>` (mmole).

    The integral of the outflows of the oral dose states (dissolution and
    emptying of a tablet, the application of a solution), a state of the
    intestine which `Fa_<s>` reads: with the dose states it is the oral dose
    given, also over several doses.
    """
    return f"Aapp_{s}"


def efflux_rate(s: str) -> str:
    """The id of the efflux rate of `s` into the intestinal lumen, `Reff_<s>` (mmole/min).

    A readout of the intestine (`PBPKDefinition.readouts`): the sum of the
    fluxes from the intestinal wall into the lumen, the apical efflux of
    every segment.
    """
    return f"Reff_{s}"


def bile(s: str) -> str:
    """The id of the concentration in bile, `Cbile_<s>`."""
    return f"Cbile_{s}"


def _segment(prefix: str, s: str | None, seg: str | None) -> str:
    """An id of a lumen segment, `<prefix>_<seg>_<s>`, without segment `<prefix>_<s>`."""
    parts = [prefix, *(p for p in (seg, s) if p is not None)]
    return "_".join(parts)


def lumen(s: str, seg: str | None = None) -> str:
    """The local id of the concentration in an intestinal lumen segment, `Clumen_du_<s>`.

    Without a segment the single lumen, `Clumen_<s>`.
    """
    return _segment("Clumen", s, seg)


def lumen_volume(seg: str | None = None) -> str:
    """The local id of the volume of a lumen segment, `Vlumen_du` (single: `Vlumen`)."""
    return _segment("Vlumen", None, seg)


def solid(s: str, seg: str) -> str:
    """The local id of the undissolved amount of `s` in a lumen segment, `Asolid_du_<s>`.

    In the stomach (and the single lumen) the dose state `PODOSE_<s>` is the
    undissolved drug.
    """
    return _segment("Asolid", s, seg)


def tubule(s: str, seg: str) -> str:
    """The local id of the concentration in the lumen of a tubule segment, `Ctub_pt_<s>`.

    The segment is always part of the id (`TUBULE_SEGMENTS`), so the id
    names its substance without ambiguity.
    """
    return f"Ctub_{seg}_{s}"


def tubule_volume(seg: str) -> str:
    """The local id of the volume of the lumen of a tubule segment, `Vtub_pt`."""
    return f"Vtub_{seg}"


def tubule_flow_fraction(seg: str) -> str:
    """The local id of the tubular flow leaving a segment as fraction of the GFR, `f_tub_pt`."""
    return f"f_tub_{seg}"


def tubule_reaction(s: str, seg: str) -> str:
    """The local id of the tubular flow of `s` out of a segment, `J_tub_pt_<s>`.

    Out of the collecting duct the urinary excretion `J_tub_cd_<s>`.
    """
    return f"J_tub_{seg}_{s}"


def tubule_reabsorption_reaction(s: str) -> str:
    """The local id of the reabsorbed fraction of `s` out of the collecting duct, `J_reab_<s>`."""
    return f"J_reab_{s}"


def mucosa(s: str, seg: str | None = None) -> str:
    """The local id of the concentration in the mucosa of a segment, `Cmu_du_<s>`."""
    return _segment("Cmu", s, seg)


def mucosa_unbound(s: str, seg: str | None = None) -> str:
    """The local id of the unbound concentration in the mucosa of a segment, `Cu_mu_du_<s>`."""
    return _segment("Cu_mu", s, seg)


def wall_compartment(part: Part) -> str:
    """The local id of a tissue compartment of the intestinal wall without the mucosa, `Vtissue_wall`.

    The compartment of the tissue species of a substance with mucosa species:
    the mucosa is carved out of the wall, so the capacity of the intestine
    stays that of the wall without mucosa.
    """
    return f"{compartment(part)}_wall"


def mucosa_volume(seg: str | None = None) -> str:
    """The local id of the volume of the mucosa of a segment, `Vmu_du`."""
    return _segment("Vmu", None, seg)


def mucosa_flow(seg: str | None = None) -> str:
    """The local id of the blood flow of the mucosa of a segment, `Qmu_du`."""
    return _segment("Qmu", None, seg)


def mucosa_coefficient(s: str) -> str:
    """The local id of the mucosa to plasma coefficient, `K_mu_<s>`."""
    return f"K_mu_{s}"


def mucosa_kps(s: str) -> str:
    """The local id of the exchange of the mucosa per litre of mucosa, `kps_mu_<s>`.

    The permeability-surface product of the mucosa of a substance given per
    litre of mucosa (`mucosa_ps` of the intestine with
    `mucosa_ps_per_volume`, 1/min): a segment has
    `PS_mu_<seg>_<s> = kps_mu_<s> * Vmu_<seg>`.
    """
    return f"kps_mu_{s}"


def mucosa_ps_ref(s: str) -> str:
    """The local id of the exchange of the mucosa of the small intestine, `PS_mu_ref_<s>`.

    The permeability-surface product of the mucosa of the small intestine in
    l/min (`mucosa_ps` of the intestine with `mucosa_ps_per_volume=False`, the
    `CLperm` of the Qgut model, which the literature measures for that organ):
    a segment has its share of it by mucosa volume relative to the mucosa of
    the small intestine (`PS_mu_ref_<s>*Vmu_<seg>/Vmu_si`), so the segments of
    the small intestine sum to it and the colon has its own share at the same
    exchange per litre of mucosa.
    """
    return f"PS_mu_ref_{s}"


def mucosa_ps(s: str, seg: str | None = None) -> str:
    """The local id of the exchange of the mucosa of a segment, `PS_mu_du_<s>`.

    The permeability-surface product between the mucosal blood and the
    enterocytes of the segment (l/min), of the permeability-limited mucosa.
    """
    return _segment("PS_mu", s, seg)


def mucosa_qgut(s: str, seg: str | None = None) -> str:
    """The local id of the hybrid flow of the mucosa of a segment, `Qgut_du_<s>`.

    The `Qgut` of the Qgut model (Yang 2007) of the permeability-limited
    mucosa, the series of the mucosal blood flow and the permeability
    clearance of the unbound drug (l/min).
    """
    return _segment("Qgut", s, seg)


def transit_time(seg: str | None = None) -> str:
    """The local id of the transit time of a lumen segment, `T_du` (single: `t_lumen`)."""
    return T_LUMEN if seg is None else f"T_{seg}"


def area_factor(seg: str) -> str:
    """The local id of the absorption scaling of a lumen segment, `f_area_du`."""
    return f"f_area_{seg}"


def fraction_absorbed(s: str) -> str:
    """The id of the fraction of the absorbed flux entering the body, `fabs_<s>`."""
    return f"fabs_{s}"


def colon_absorption_factor(s: str) -> str:
    """The id of the factor of the absorption in the large intestine, `f_ka_colon_<s>`.

    Of the segmented intestine: scales `ka_<s>*f_area_<seg>` of the segments
    of the large intestine.
    """
    return f"f_ka_colon_{s}"


def regional_absorption_factor(s: str, seg: str) -> str:
    """The id of the factor of the absorption of `s` in a lumen segment, `f_ka_<seg>_<s>`.

    Of the regional absorption profile of the segmented intestine
    (`RegionalAbsorption`): scales `ka_<s>*f_area_<seg>` of the segment.
    """
    return f"f_ka_{seg}_{s}"


def lumen_conversion_rate(substrate: str, product: str) -> str:
    """The id of the rate constant of a conversion in the lumen (1/hr), `kconv_<s>_<m>`.

    Of a `LumenConversion` of the segmented intestine, a parameter of the
    top model: the substrate `<s>` converts into the product `<m>` with
    `kconv/60*V*C` in every segment of the conversion.
    """
    return f"kconv_{substrate}_{product}"


def lumen_conversion_reaction(substrate: str, product: str, seg: str) -> str:
    """The local id of a conversion in a lumen segment, `J_conv_<seg>_<s>_<m>`."""
    return f"J_conv_{seg}_{substrate}_{product}"


def transit_reaction(s: str, seg: str | None = None, solid: bool = False) -> str:
    """The local id of the transit of `s` out of a lumen segment, `J_tr_du_<s>`.

    The undissolved drug `J_trs_du_<s>`.
    """
    return _segment("J_trs" if solid else "J_tr", s, seg)


def dissolution_reaction(s: str, seg: str) -> str:
    """The local id of the dissolution of `s` in a lumen segment, `J_dis_du_<s>`."""
    return _segment("J_dis", s, seg)


def mucosa_reaction(kind: str, s: str, seg: str | None = None) -> str:
    """The local id of a flow of the mucosa of a segment, `J_mu_in_du_<s>`.

    `kind` is `in` (the arterial inflow of the mucosa), `out` (its outflow
    into the portal vein), `bc` (the blood cells of the mucosal blood, which
    pass it) or `blood` (of the permeability-limited mucosa: the mucosal blood
    which passes the enterocytes, from the artery into the portal vein).
    """
    return _segment(f"J_mu_{kind}", s, seg)


def placement_weight(key: str, seg: str | None) -> str:
    """The local id of the share of a process in a segment or a zone, `w_cyp3a4_du`.

    `key` is the protein (or profile) in lower case or `uniform` (by mucosa
    volume); in the zone of a zonated organ `w_cyp3a4_z1`.
    """
    return _segment(f"w_{key}", None, seg)


def placement_profile(key: str, zone: str) -> str:
    """The local id of the relative abundance of a profile in a zone, `p_cyp3a4_z1`."""
    return f"p_{key}_{zone}"


def segment_process(pid: str, seg: str | None) -> str:
    """The local id of a process of the chemistry in a segment or a zone, `CYP3A4_DRG_du`.

    In the mucosa of a segment of the intestine or a zone of a zonated organ
    (`CYP3A4_DRG_z1`).
    """
    return pid if seg is None else f"{pid}_{seg}"


def rate_ratio(process: str, constant: str) -> str:
    """The local id of the ratio of a constant of a process to another, `<p>_Vmax_ratio`.

    The factor of `RateOf`: the constant `<p>_Vmax` (or `<p>_k`) of the
    process is this ratio times the constant of the other process of the
    organ.

    Args:
        process: the id of the process.
        constant: the constant, `Vmax` or `k`.
    """
    return f"{process}_{constant}_ratio"


def product_fraction(process: str, product: str) -> str:
    """The local id of the fraction of a metabolism which forms a product, `f_<p>_<s>`.

    A constant of the organ when the fractions of the metabolism are values
    or the remainder `REST`, which is `1 - sum` of the others.
    """
    return f"f_{process}_{product}"


def product_reaction(process: str, product: str) -> str:
    """The local id of the formation of a product of a metabolism, `<p>_to_<s>`.

    The reaction of a metabolism with product fractions as constants forms
    the product with its fraction of the rate of the metabolism,
    `f_<p>_<s> * <p>` (in a zone or a segment `<p>_to_<s>_<zone>`).
    """
    return f"{process}_to_{product}"


def dissolution_rate(s: str) -> str:
    """The local id of the dissolution rate of a tablet (1/min), `kdis_<s>`.

    An assignment rule of the intestine for a Weibull or dose-dependent
    dissolution; a first order dissolution is the constant `Ka_dis_<s>`.
    """
    return f"kdis_{s}"


def dissolution_age(s: str) -> str:
    """The local id of the mean age of the undissolved dose (min), `age_dis_<s>`."""
    return f"age_dis_{s}"


def dissolution_onset(s: str) -> str:
    """The local id of the position in the onset window of a Weibull dissolution, `u_dis_<s>`.

    Dimensionless, 0 at the start and 1 at the end of the window
    `WEIBULL_ONSET*t50` centred on the lag time (`pkpdsim.pbpk.routes`).
    """
    return f"u_dis_{s}"


def dissolution_time(s: str) -> str:
    """The local id of the smoothed time since the lag time (min), `tau_dis_<s>`.

    0 before the onset window of a Weibull dissolution, the time since the
    lag time after it (`pkpdsim.pbpk.routes`).
    """
    return f"tau_dis_{s}"


def dissolution_onset_factor(s: str) -> str:
    """The local id of the derivative of the smoothed time, `fon_dis_<s>`.

    The factor of the hazard of a Weibull dissolution in its onset window,
    0 before and 1 after it (`pkpdsim.pbpk.routes`).
    """
    return f"fon_dis_{s}"


def dissolution_clock(s: str) -> str:
    """The local id of the age-weighted undissolved amount (mmole*min), `W_dis_<s>`.

    The state whose ratio to the undissolved amount is the mean time since
    the dose (`age_dis_<s>`) of a Weibull dissolution.
    """
    return f"W_dis_{s}"


def iv_dose(s: str) -> str:
    """The id of the intravenous dose state (mg), `IVDOSE_<s>`."""
    return f"IVDOSE_{s}"


def injection_time(s: str) -> str:
    """The id of the half-life of an intravenous injection (s), `ti_<s>`."""
    return f"ti_{s}"


def injection_rate(s: str) -> str:
    """The id of the rate of an intravenous injection, `Kiv_<s>`."""
    return f"Kiv_{s}"


def infusion_rate(s: str) -> str:
    """The id of the rate of an intravenous infusion (mg/min), `Ri_<s>`."""
    return f"Ri_{s}"


def infused(s: str) -> str:
    """The id of the amount an intravenous infusion has given (mg), `Ainfused_<s>`."""
    return f"Ainfused_{s}"


def lumen_rate(s: str, segment: str) -> str:
    """The id of the rate of an infusion into a lumen segment (mg/min), `Ri_<s>_<seg>`."""
    return f"Ri_{s}_{segment}"


def lumen_infused(s: str, segment: str) -> str:
    """The id of the amount a lumen infusion has given (mg), `Ainfused_<s>_<seg>`."""
    return f"Ainfused_{s}_{segment}"


def po_dose(s: str) -> str:
    """The id of the oral dose state of a tablet (mg), `PODOSE_<s>`."""
    return f"PODOSE_{s}"


def sol_dose(s: str) -> str:
    """The id of the oral dose state of a solution (mg), `SOLDOSE_<s>`."""
    return f"SOLDOSE_{s}"


type DepotKind = Literal[
    "im", "sc", "rectal", "inhaled", "sublingual", "transdermal", "vaginal"
]
"""The kinds of the depot routes (`Route.kind`)."""

_DEPOT_TOKENS: dict[str, str] = {
    "im": "im",
    "sc": "sc",
    "rectal": "rec",
    "inhaled": "inh",
    "sublingual": "sl",
    "transdermal": "td",
    "vaginal": "vag",
}
"""The token of a depot route in its ids: intramuscular, subcutaneous, rectal, inhaled, sublingual."""


def depot_dose(kind: DepotKind, s: str) -> str:
    """The id of the dose state of a depot route (mg), `IMDOSE_<s>`, `SCDOSE_<s>`, `RECDOSE_<s>`, `INHDOSE_<s>`."""
    return f"{_DEPOT_TOKENS[kind].upper()}DOSE_{s}"


def depot(kind: DepotKind, s: str) -> str:
    """The id of the depot of a depot route (mmole), `Aim_<s>`, `Asc_<s>`, `Arec_<s>`, `Ainh_<s>`.

    The amount at the site of the administration (muscle, subcutis, rectum,
    lung) which the dose state applies and which is absorbed from there, a
    species of the top model in the depot compartment of the route.
    """
    return f"A{_DEPOT_TOKENS[kind]}_{s}"


def depot_compartment(kind: DepotKind) -> str:
    """The id of the compartment of the depots of a route, `Vim`, `Vsc`, `Vrec`, `Vinh`.

    A compartment of amounts with the nominal volume 1 l, as the urine.
    """
    return f"V{_DEPOT_TOKENS[kind]}"


def depot_application_time(kind: DepotKind, s: str) -> str:
    """The id of the half-life of the application of a depot dose (s), `ti_im_<s>`."""
    return f"ti_{_DEPOT_TOKENS[kind]}_{s}"


def depot_absorption_rate(kind: DepotKind, s: str) -> str:
    """The id of the rate of the absorption from a depot (1/hr), `ka_im_<s>`, `ka_rec_<s>`."""
    return f"ka_{_DEPOT_TOKENS[kind]}_{s}"


def depot_fraction(kind: DepotKind, s: str) -> str:
    """The id of the fraction of a depot which is absorbed, `f_im_<s>`, `f_rec_<s>`.

    The inhaled route has no such fraction: its dose splits into the
    deposited and the swallowed fraction (`inhaled_deposited_fraction`,
    `inhaled_swallowed_fraction`).
    """
    return f"f_{_DEPOT_TOKENS[kind]}_{s}"


def rectal_portal_fraction(s: str) -> str:
    """The id of the fraction of the absorbed rectal dose which enters the portal vein, `f_rec_portal_<s>`."""
    return f"f_rec_portal_{s}"


def inhaled_deposited_fraction(s: str) -> str:
    """The id of the fraction of an inhaled dose deposited in the lung, `f_inh_deposited_<s>`.

    The part of the dose which enters the lung depot `Ainh_<s>` and is
    absorbed from there by the lung.
    """
    return f"f_inh_deposited_{s}"


def inhaled_swallowed_fraction(s: str) -> str:
    """The id of the fraction of an inhaled dose which is swallowed, `f_inh_swallowed_<s>`.

    The part of the dose which is added to the oral dose state `PODOSE_<s>`.
    """
    return f"f_inh_swallowed_{s}"


def inhaled_swallow_rate(s: str) -> str:
    """The id of the swallowed part of an inhaled dose (mg/min), `R_inh_swallow_<s>`.

    The rate at which the inhaled dose state adds to the oral dose state, an
    assignment rule of the top model which the intestine reads in the rate
    rule of `PODOSE_<s>`.
    """
    return f"R_inh_swallow_{s}"


def sublingual_swallow_rate(s: str) -> str:
    """The id of the swallowed part of a sublingual dose (mg/min), `R_sl_swallow_<s>`.

    The rate at which the part of the sublingual depot which the oral mucosa
    does not absorb is swallowed into the oral dose state `PODOSE_<s>`, an
    assignment rule of the top model which the intestine reads in the rate
    rule of that dose state.
    """
    return f"R_sl_swallow_{s}"


def depot_loss(kind: DepotKind, s: str) -> str:
    """The id of the amount of an injected depot which is not absorbed (mmole), `Aloss_im_<s>`.

    The sink of the intramuscular and the subcutaneous depot (degraded at
    the site of the injection) and of the inhaled dose (`Aloss_inh_<s>`,
    exhaled or left in the device and the mouth); the rectal depot which is
    not absorbed leaves into the feces `Afeces_<s>`, which this function
    gives for it.
    """
    if kind == "rectal":
        return feces(s)
    return f"Aloss_{_DEPOT_TOKENS[kind]}_{s}"


def device_release(kind: DepotKind, s: str) -> str:
    """The id of the nominal release of a device route (mg/day), `TDRATE_<s>`.

    A device route - a transdermal patch, a vaginal ring - releases its drug
    at a set rate while it is worn, instead of emptying a dose state: the
    experiment sets this rate when the device is applied and 0 when it is
    removed.
    """
    return f"{_DEPOT_TOKENS[kind].upper()}RATE_{s}"


def depot_application(kind: DepotKind, s: str) -> str:
    """The id of the application of a depot dose into the depot, `J_im_<s>`, `J_rec_<s>`.

    Of an inhaled dose (`J_inh_<s>`) the deposited part only, the rest is
    swallowed or lost (`depot_loss_reaction`).
    """
    return dose_reaction(_DEPOT_TOKENS[kind], s)


def depot_absorption(kind: DepotKind, s: str, portal: bool = False) -> str:
    """The id of the absorption from a depot, `J_im_abs_<s>`; `J_rec_abs_po_<s>` into the portal vein.

    The absorption of the inhaled depot (`J_inh_abs_<s>`) is a reaction of
    the lung, which absorbs it into its plasma: a local id of that organ.
    """
    suffix = "_po" if portal else ""
    return f"J_{_DEPOT_TOKENS[kind]}_abs{suffix}_{s}"


def depot_loss_reaction(kind: DepotKind, s: str) -> str:
    """The id of the part of a depot which is not absorbed, into its sink, `J_im_loss_<s>`.

    Of an inhaled dose (`J_inh_loss_<s>`) the part which is neither
    deposited in the lung nor swallowed.
    """
    return f"J_{_DEPOT_TOKENS[kind]}_loss_{s}"


def dissolution(s: str) -> str:
    """The id of the rate of the dissolution of a tablet, `Ka_dis_<s>`."""
    return f"Ka_dis_{s}"


def fraction_absorbed_fasted(s: str) -> str:
    """The id of the fraction absorbed in the fasted state, `fabs_fasted_<s>`."""
    return f"fabs_fasted_{s}"


def fraction_absorbed_fed_factor(s: str) -> str:
    """The id of the factor of the fraction absorbed in the fed state, `f_fabs_fed_<s>`."""
    return f"f_fabs_fed_{s}"


def dissolution_fed_factor(s: str) -> str:
    """The id of the factor of the dissolution rate in the fed state, `f_dis_fed_<s>`."""
    return f"f_dis_fed_{s}"


def dissolution_release_factor(s: str) -> str:
    """The id of the factor of a modified-release formulation, `f_dis_release_<s>`."""
    return f"f_dis_release_{s}"


def dissolution_t50(s: str) -> str:
    """The id of the time of half dissolution of a Weibull dissolution (min), `t50_dis_<s>`."""
    return f"t50_dis_{s}"


def dissolution_shape(s: str) -> str:
    """The id of the shape of a Weibull dissolution, `shape_dis_<s>`."""
    return f"shape_dis_{s}"


def dissolution_lag(s: str) -> str:
    """The id of the lag time of a Weibull dissolution (min), `lag_dis_<s>`."""
    return f"lag_dis_{s}"


def dissolution_dose50(s: str) -> str:
    """The id of the undissolved amount of half the dissolution rate (mg), `D50_dis_<s>`."""
    return f"D50_dis_{s}"


def solution(s: str) -> str:
    """The id of the rate of the application of a solution, `Ka_sol_<s>`."""
    return f"Ka_sol_{s}"


def absorption(s: str) -> str:
    """The id of the rate of the absorption from the intestinal lumen, `ka_<s>`.

    The first order absorption of the single lumen; in the segmented
    intestine the absorption rate constant of the small intestine, which the
    area factor of a segment scales.
    """
    return f"ka_{s}"


def gastric_absorption(s: str) -> str:
    """The id of the rate of the absorption from the stomach, `ka_st_<s>`.

    The stomach of the segmented intestine does not absorb, unless a
    substance is given one (`SegmentedIntestine.ka_stomach`): the gastric
    absorption of a peptide given with a permeation enhancer, the oral
    semaglutide of the SNAC formulation. The area factor of the stomach does
    not scale it, the rate is that of the segment itself.
    """
    return f"ka_st_{s}"


def dose_reaction(kind: str, s: str) -> str:
    """The id of the application of a dose state, `J_iv_<s>`, `J_po_<s>`, `J_sol_<s>`."""
    return f"J_{kind}_{s}"


def absorption_reaction(s: str, seg: str | None = None) -> str:
    """The local id of the absorption from a lumen segment, `J_abs_du_<s>`."""
    return _segment("J_abs", s, seg)


def feces_reaction(s: str, seg: str | None = None) -> str:
    """The local id of the unabsorbed fraction of the absorption into the feces, `J_feces_du_<s>`.

    Of a lumen segment with `fabs_<s>`, `J_feces_<s>` of the single lumen.
    """
    return _segment("J_feces", s, seg)


def bile_reaction(s: str) -> str:
    """The id of the transit of the bile into the intestinal lumen, `J_bile_<s>`.

    Into the feces when the intestine has no lumen (standard organs).
    """
    return f"J_bile_{s}"


def pool_exchange_reaction(pool: Pool, s: str) -> str:
    """The id of the exchange of `s` between plasma and blood cells of a pool, `J_bc_ve_<s>`."""
    return f"J_{Part.BLOOD_CELLS.value}_{pool.value}_{s}"


def arm(s: str) -> str:
    """The id of the plasma concentration at the arm-vein site, `Carm_<s>`."""
    return f"Carm_{s}"


def arm_free(s: str) -> str:
    """The id of the unbound concentration at the arm-vein site, `Carm_free_<s>`."""
    return f"Carm_free_{s}"


def arm_blood(s: str) -> str:
    """The id of the blood concentration at the arm-vein site, `Carm_blood_<s>`."""
    return f"Carm_blood_{s}"


def arm_weight(site: Organ | Pool) -> str:
    """The id of the weight of an organ outflow or a pool in the arm vein, `w_arm_sk`."""
    return f"w_arm_{site.value}"


def free(pool: Pool, s: str) -> str:
    """The id of the unbound concentration in a pool, `Cve_free_<s>`."""
    return f"C{pool.value}_free_{s}"


def blood(pool: Pool, s: str) -> str:
    """The id of the blood concentration in a pool, `Cve_blood_<s>`."""
    return f"C{pool.value}_blood_{s}"


def hepatic_vein(s: str) -> str:
    """The id of the concentration in the hepatic vein, `Chv_<s>`."""
    return f"Chv_{s}"


def hepatic_vein_free(s: str) -> str:
    """The id of the unbound concentration in the hepatic vein, `Chv_free_<s>`."""
    return f"Chv_free_{s}"


def hepatic_vein_blood(s: str) -> str:
    """The id of the blood concentration in the hepatic vein, `Chv_blood_<s>`."""
    return f"Chv_blood_{s}"


def unbound(part: Part, s: str, zone: str | None = None) -> str:
    """The local id of the unbound concentration of `s` in a tissue part, `Cu_ti_<s>`.

    In a zone of a zonated organ `Cu_ti_z1_<s>`.
    """
    return _zoned(f"Cu_{part.value}", zone, s)


def activity(protein: str) -> str:
    """The id of the base activity of a protein in an organ, `f_cyp3a4`.

    A constant of every organ in which a process uses the protein (flat
    `LI__f_cyp3a4`), relative to normal (1): the factor which genotype,
    impairment and the experiments set. Interactions act on top of it, not on
    it: mechanism-based inhibition and induction through the turnover state
    `E_<protein>` of the organ, reversible inhibition through the inhibitor
    terms in the rate of every process of the protein. A process of the
    protein runs with `f_<protein>` (times `E_<protein>`) on its Vmax or
    clearance.
    """
    return f"f_{protein.lower()}"


def enzyme(protein: str) -> str:
    """The id of the turnover state of a protein in an organ, `E_cyp3a4`.

    The amount of the protein relative to its baseline (initially 1), a state
    of the organs with a process of the protein when a substance of the
    definition inactivates (mechanism-based) or induces it.
    """
    return f"E_{protein.lower()}"


def kdeg(protein: str) -> str:
    """The id of the degradation rate of a protein in an organ, `kdeg_cyp3a4`."""
    return f"kdeg_{protein.lower()}"


def ki(protein: str, s: str) -> str:
    """The id of the inhibition constant of `s` on a protein, `Ki_cyp3a4_<s>`.

    The competitive constant of a mixed inhibition, the KI (half-maximal
    inactivation) of a mechanism-based inhibition.
    """
    return f"Ki_{protein.lower()}_{s}"


def kiu(protein: str, s: str) -> str:
    """The id of the uncompetitive constant of a mixed inhibition, `Kiu_cyp3a4_<s>`."""
    return f"Kiu_{protein.lower()}_{s}"


def kinact(protein: str, s: str) -> str:
    """The id of the maximal inactivation rate of `s` on a protein, `kinact_cyp3a4_<s>`."""
    return f"kinact_{protein.lower()}_{s}"


def emax(protein: str, s: str) -> str:
    """The id of the maximal induction of a protein by `s`, `Emax_cyp3a4_<s>`."""
    return f"Emax_{protein.lower()}_{s}"


def ec50(protein: str, s: str) -> str:
    """The id of the half-maximal inducing concentration of `s`, `EC50_cyp3a4_<s>`."""
    return f"EC50_{protein.lower()}_{s}"


def kstab(protein: str, s: str) -> str:
    """The id of the stabilisation constant of `s` on a protein, `Kstab_cyp2e1_<s>`.

    The unbound concentration of the stabiliser which halves the degradation
    of the protein, `kdeg*E/(1 + I/Kstab)`.
    """
    return f"Kstab_{protein.lower()}_{s}"


_PARTS = "|".join(p.value for p in Part)
_POOLS = "|".join(p.value for p in Pool)
_SEGMENTS = "|".join(GUT_SEGMENTS)
_TUBULE = "|".join(TUBULE_SEGMENTS)


def species_of(s: str, ids: Iterable[str]) -> list[str]:
    """The flat species ids of substance `s`, by the id scheme.

    Only species of exactly this substance match: `api` does not match the
    species of `api_m2`, `drg` not those of `xdrg`.

    Args:
        s: the substance id.
        ids: the ids to select from.

    Returns:
        The ids which are an organ species (of a zone as well), a slow
        pool of a tissue, a pool species, a blood cell pool species, a lumen,
        undissolved or mucosa species, a tubule species or the depot of a
        depot route (`Aim_<s>`) of `s`, in the order of `ids`. This includes
        the additional blood reservoirs of the optional dynamic heart.
    """
    depots = "|".join(_DEPOT_TOKENS.values())
    pattern = re.compile(
        rf"(?:C(?:(?:{_PARTS})(?:_z\d+)?|(?:{_POOLS})(?:_{Part.BLOOD_CELLS.value})?"
        r"|slow|pla|fet)"
        rf"|(?:Clumen|Cmu|Asolid)(?:_(?:{_SEGMENTS}))?"
        rf"|Ctub_(?:{_TUBULE})"
        rf"|CV_C_(?:pa|pv|lv|rv)(?:_{Part.BLOOD_CELLS.value})?"
        rf"|A(?:{depots}))_{re.escape(s)}"
    )
    return [i for i in ids if pattern.fullmatch(i.rsplit("__", 1)[-1])]


def _steady(prefix: str, s: str, organ: Organ | None) -> str:
    """An id of the generated steady state: local, of an organ in the top model."""
    return f"{prefix}_{s}" if organ is None else f"{prefix}_{organ.value}_{s}"


def steady_clearance(s: str, organ: Organ | None = None) -> str:
    """The id of a clearance of the generated steady state, `CLss_<s>` [l/min].

    In an organ (`organ` None) the clearance of its plasma at the steady state
    of `s`, the declared clearances of its tissue included
    (`pkpdsim.pbpk.stationary`); with `organ` its output in the top model,
    `CLss_<o>_<s>`. In the top model `CLss_<s>` is the clearance of the
    arterial plasma by the body at the steady state (without the organ of a
    saturable process), of a substance whose baseline the library solves.
    """
    return _steady("CLss", s, organ)


def steady_rate(s: str, organ: Organ | None = None) -> str:
    """The id of a net source of the generated steady state, `Rss_<s>` [mmole/min].

    In an organ the net source into its plasma at the steady state of `s`
    (the declared rates of plasma and tissue), with `organ` its output in
    the top model, `Rss_<o>_<s>`; in the top model `Rss_<s>` is the net
    source of the body at the steady state (without the organ of a saturable
    process), see `steady_clearance`.
    """
    return _steady("Rss", s, organ)


def steady_vmax(s: str, organ: Organ | None = None) -> str:
    """The id of the capacity of a saturable process at the steady state, `Vss_<s>` [mmole/min].

    In an organ, with `organ` its output in the top model `Vss_<o>_<s>`.
    """
    return _steady("Vss", s, organ)


def steady_km(s: str, organ: Organ | None = None) -> str:
    """The id of the Michaelis constant of a saturable process at the steady state, `Kss_<s>` [mM].

    In an organ, with `organ` its output in the top model `Kss_<o>_<s>`.
    """
    return _steady("Kss", s, organ)


def steady_plasma(organ: Organ, s: str) -> str:
    """The id of the plasma of the organ of a saturable process at the steady state, `Css_<o>_<s>` [mM].

    A parameter of the top model, the root of the quadratic of the steady
    state of a substance whose baseline the library solves.
    """
    return f"Css_{organ.value}_{s}"


def delta_base(sid: str) -> str:
    """The id of the base of a delta, `<sid>_0`: the value of an observer at the start.

    The constant which `<sid>_delta` subtracts (`PBPKDefinition.deltas`). It
    is no start of a species (`PBPKDefinition.starts`): the word "start" of
    the library names the initial concentrations of the species only.
    """
    return f"{sid}_0"


def delta(sid: str) -> str:
    """The id of the change of an observer over its base, `<sid>_delta`."""
    return f"{sid}_delta"
