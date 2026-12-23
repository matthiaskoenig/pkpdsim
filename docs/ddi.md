# Coupling models and evaluating drug interactions

An optional protocol field `errors` records measured uncertainty by arm.
For example, `{"control":{"kind":"95% CI","distances":[[0.1,0.2],null]}}`
describes two control observations. The first interval extends 0.1 below
and 0.2 above the observation in the concentration unit. The second lacks
an interval. For SD or SE use the same distance twice. These values appear
in `profiles.tsv` and the report figures. They do not change the simulation
or weight the exposure ratios.

A victim is the drug whose exposure is measured. A perpetrator changes a process determining that exposure. Start with a validated definition of each drug, including its dosing routes, and identify the actual target protein and tissue in the victim. The strength of an interaction needs a source independent of the test observations.

## Build a joint model

The following example uses two **hypothetical** drugs. The only protein-labelled process in the victim is hepatic CYP3A4 metabolism. Each drug has its own absorption and distribution parameters. The doses below illustrate the interface.

```python
from pathlib import Path
from pkpdsim import pbpk as pb
from pkpdsim.ddi import Protocol, couple, evaluate


def drug(sid, ka, protein=None):
    return pb.PBPKDefinition(
        sid + "_body",
        [pb.Substance(sid, sid, 250, distribution=pb.Kp(value=1, ftissue=20))],
        chemistry=[
            pb.Metabolism(
                "MET" + sid.upper(),
                pb.Organ.LIVER,
                sid,
                {},
                pb.FirstOrder(0.1),
                protein=protein,
            )
        ],
        routes=[pb.Route.oral(sid), pb.Route.iv(sid)],
        variants=pb.Variants(
            organs={pb.Organ.SMALL_INTESTINE: pb.SegmentedIntestine(ka=ka)}
        ),
    )


models = {"probe": drug("vic", 1.3, "CYP3A4"), "inhibitor": drug("per", 2.4)}
effect = pb.Inhibition("CYP3A4", "competitive", ki=0.00001)
joint = couple(models, interactions={"per": [effect]})
assert len(joint.routes) == 4
```

Pass `joint` to `pb.build(joint, output_directory)` to export the shared SBML. The keys of `models` must be distinct SBML identifiers. The keys of `interactions` are the acting substance IDs. Composition supports more than two definitions on shared physiology. Oral settings are expanded per substance before merging, including feeds, segment overrides and lumen dosing sites. A conflict in shared physiology raises an error. Specify a common `sex` and, where needed, the model owning shared gastric transit with `gastric_emptying_from`. Set `pk_only=True` to drop downstream PD components without feedback.

Interaction terms act on protein-labelled reactions wherever present, including in the perpetrator. A competitive inhibitor multiplies the apparent Michaelis constant by \(1+I/K_i\) for unbound inhibitor concentration \(I\). Noncompetitive inhibition divides maximal activity by the same factor. Mechanism-based inactivation adds a concentration-dependent loss rate \(k_{inact} I/(K_I+I)\) to protein turnover and includes competitive binding. Induction multiplies synthesis by \(1+E_{max}I/(EC_{50}+I)\). Use `emax` as the increase above baseline. A protein may be both induced and inhibited by one substance. The PBPK builder supplies these equations and enforces a single mechanism of each class per protein and actor.

## Save a paired experiment

A version 1 protocol is a JSON object. The registry maps short model names to the definitions you trust. Files do not contain executable imports or formulas. A protocol retains study and parameter references, optional annotations and the exact clocks of each administration. This example uses a one-hour lead-in for the perpetrator.

```python
study = Protocol.parse(
    {
        "version": 1,
        "id": "probe_study",
        "reference": "Hypothetical experiment",
        "victim": "probe",
        "victim_sid": "vic",
        "perpetrator": "inhibitor",
        "perpetrator_sid": "per",
        "weight_kg": 70,
        "window_min": [0, 480],
        "victim_doses": [{"route": "po", "times_min": [0, 240], "mg": 10}],
        "perpetrator_doses": [
            {"route": "iv", "times_min": [-60, 180], "mg": 80, "duration_min": 30}
        ],
        "effects": [
            {
                "kind": "competitive",
                "protein": "CYP3A4",
                "ki_umol_l": 0.01,
                "source": "Illustrative parameter",
            }
        ],
        "reported": {"auc": 2.0},
        "observations": {"control": [[30, 2.0]], "treatment": [[30, 3.0]]},
        "unit": "ng/ml",
    }
)
study.save(Path("probe.json"))
result = evaluate(Protocol.load(Path("probe.json")), models, Path("results/probe"))
assert result["ratios"][0]["predicted"] > 1
```

The runner composes both arms from the original registry exactly once. By default it uses the same victim input, clock and observable in each arm, with perpetrator dosing disabled in the control. Use one protocol per contrast. Keep paired control and treatment measurements on a common time axis relative to victim dosing.

| Field | Convention |
| --- | --- |
| `victim_doses`, `perpetrator_doses` | Each entry is one fixed mass of active compound in mg at each time in minutes. Routes are `po`, `oral_solution` and `iv`. Positive `duration_min` specifies an IV infusion. |
| `effects` | Each entry needs `protein`, `kind` and `source`. Use an empty array only for a matching interaction already in the perpetrator definition. |
| `competitive`, `noncompetitive`, `uncompetitive`, `stabilisation` | Require `ki_umol_l`. |
| `mixed` | Requires `ki_umol_l` and `kiu_umol_l`. |
| `mechanism` | Requires `ki_umol_l` and `kinact_per_min`. |
| `induction` | Requires `ec50_umol_l` and dimensionless `emax`. |
| `window_min` | Start and end in minutes, e.g. `[60, 1500]`. For a single victim dose use `"inf"` as the end for AUC to infinity. |
| `control_victim_doses` | Optional control schedule for a source reporting raw ratios with a different victim dose. These ratios reflect the combined effects of dose and interaction. No dose normalization is applied. |
| `control_window_min` | Optional control override for sources reporting different end times. Align origins and flag these contrasts separately in analyses. |
| `observable`, `unit` | Default arm vein plasma `Carm_<victim_sid>` in µmol/L. Mass concentration uses the observed drug's molar mass. |
| `reported`, `observations` | Optional treatment/control ratios for `auc` or `cmax`, and `[time_min, concentration]` pairs by arm, respectively. |
| `metadata`, `notes` | Optional source identifiers, model versions, assay matrix, uncertainty, cohort, dosing assumptions and limitations. |

The JSON interface uses **µmol/L** for inhibition and induction concentrations. Native `pb.Inhibition` and `pb.Induction` take **mmol/L**. The loader converts once. A model without the target process cannot support a claim about inhibition at that site. For example, a model with ABCB1 only in the kidney can test a renal effect but cannot establish an effect on intestinal absorption.

## Read the results

Each run writes `protocol.json`, the complete simulated trajectories in `curves.tsv`, paired predictions at observations in `profiles.tsv`, and exposure comparisons in `ratios.tsv`. The `summary.json` includes the pkpdsim version and SHA-256 digest of the simulated SBML. Keep the model definitions and their calibration records with the protocol.

AUC uses trapezoidal integration over the requested interval, including administration times and infusion ends. Cmax is the maximum on the simulation grid. An infinite window uses 90 days and withholds AUC when the last quarter contributes at least 0.01% of the total. Contrasts with different control and treatment intervals have `matched_window=False`. Unequal regimens have `matched_doses=False`. Fold error is the larger of prediction divided by observation and its reciprocal. Missing reported ratios remain unscored. Review curves and endpoints together, particularly for sparse sampling, formulation differences and unresolved metabolites.

For batch work use one `Evaluator(models, cache_dir)` from `pkpdsim.ddi` and call its `evaluate(protocol, destination)` for each contrast. Use a separate result directory per contrast and an empty temporary cache directory for compiled SBML. Reusing the evaluator avoids rebuilding a pair for each dosing schedule.
