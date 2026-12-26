# Predict tissue partition from molecular properties

The tissue to plasma partition coefficient Kp is the ratio of total drug
concentrations in tissue and plasma at equilibrium. The Berezhkovskiy
method predicts this ratio from plasma binding, lipophilicity, ionisation
and tissue composition. Use it to propose initial values and compare
distribution hypotheses against observations.

## A reproducible example

This hypothetical neutral compound has logP 2 and a plasma unbound
fraction of 0.1. The molecular weight is needed by the PBPK model for
unit conversions. It does not enter the Kp equation.

```python
from pkpdsim.pbpk import Binding, KpMethod, Organ, Sex, Substance
from pkpdsim.pbpk.kp import kp_values

drug = Substance(
    "example",
    name="Neutral example",
    mr=300.0,
    binding=Binding(fu=0.1),
    distribution=KpMethod(
        method="berezhkovskiy",
        logp=2.0,
        pka=(),
        compound="neutral",
        ftissue=1.0,
    ),
)
values = kp_values(drug, Sex.MALE)
for organ in (Organ.LIVER, Organ.MUSCLE, Organ.ADIPOSE):
    print(organ.name, round(values[organ].value, 4))
```

```text
LIVER 0.8451
MUSCLE 0.6835
ADIPOSE 0.7331
```

The builder writes the value for each included organ as an initial
assignment multiplied by one fit parameter, `fKp_example` (default 1).
`kp_values` returns the unscaled predictions. Changing the unbound fraction
during simulation leaves the coefficients at their reference values.
Rebuild to test a different reference fraction. A missing `Binding` means
complete absence of binding. Supply measured binding where available.

## Equations and inputs

[Berezhkovskiy (2004)](https://doi.org/10.1002/jps.20073) revised the
Poulin and Theil method to restrict protein binding to the water fraction.
We implement equations 2a and 2b of
[Utsey et al. (2020)](https://doi.org/10.1124/dmd.120.090498).
For tissue or plasma compartment j, define a capacity

```text
capacity(j) = P (neutral_lipid[j] + 0.3 phospholipid[j])
            + 0.7 phospholipid[j] + water[j] / fu[j]
Kp = capacity(tissue) / capacity(plasma)
fu[tissue] = 1 / (1 + 0.5 (1 / fu[plasma] - 1))
```

The three composition inputs are volume fractions. Their sum can be
less than one. The library stores the
[PK-Sim comparison fractions](https://github.com/metrumresearchgroup/PBPK_PC/blob/75a594462625fd9cae29761716c1d282b779e8b9/data/PKSim_tissue_comp_PT_Berez.csv)
from Utsey et al. in `database/tables/berezhkovskiy.toml`. Gonads use
muscle as a surrogate. The tissue binding ratio of 0.5 applies throughout,
including adipose, following the authors'
[calculation](https://github.com/metrumresearchgroup/PBPK_PC/blob/75a594462625fd9cae29761716c1d282b779e8b9/script/CalcKp_Berez.R).
This ratio differs between implementations. The table is fixed across
sexes and species. Predictions for other species require independent
checks.

For tissues other than adipose, P is the octanol to water partition
coefficient of the neutral species, `10^logP`. Supply intrinsic logP.
An apparent logD at a given pH includes ionisation already.

For adipose, use the oil to water distribution coefficient at pH 7.4
in both capacities. With the [Yau et al. (2020)](https://doi.org/10.1208/s12248-020-0418-7)
oil conversion, this is `10^(1.115 logP - 1.35) / Y`, where Y is the
total to neutral concentration ratio. For a monoprotic acid,
`Y = 1 + 10^(pH - pKa)`. For a monoprotic base, reverse the sign of
the exponent. For multiple pKa values, the library includes the
intermediate charge states as in its [Rodgers and Rowland calculation](substances.md#tissue-distribution).
This differs from the end-state approximation in the reference script.

## Ordinary ampholytes

Use `compound="ampholyte"` and `pka=(acidic, basic)` when the acidic
pKa is higher than the basic pKa. The three-state approximation assumes
a cation, a neutral reference species and an anion. For example,
[sildenafil](https://pubmed.ncbi.nlm.nih.gov/18068319/) can be represented
with `pka=(9.12, 6.78)`. Its ionisation factor is
`Y = 1 + 10^(pH - 9.12) + 10^(6.78 - pH)`. The existing
`compound="zwitterion"` option requires the opposite pKa ordering.

The Rodgers and Rowland extension to ordinary ampholytes is exploratory.
Below a basic pKa of 7 it uses the weak-base albumin ratio as a proxy.
At or above 7 it requires blood to plasma partitioning and assumes that
only the cation binds to acidic phospholipids. Check these assumptions
against the compound's actual binding protein and measured tissue or
plasma profiles. In particular, [the sildenafil report](https://www.open-systems-pharmacology.org/OSP-PBPK-Model-Library/Sildenafil/)
describes substantial alpha-1-acid glycoprotein binding. Neither method
determines microscopic ionisation states from a chemical structure.

## Checking a model

Compare predictions against measured concentrations, clearance and
distribution volume. A fitted global factor can mask organ-specific
errors. Keep the unscaled predictions and the data split alongside
the fitted results. Agreement with the published equations tests the
implementation. It gives no guarantee of agreement with another
simulator or with a clinical data set.
