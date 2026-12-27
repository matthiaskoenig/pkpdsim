# Chemistry

The chemistry of a model is a list of processes, each defined once per organ: a metabolism, an active transport or a custom reaction. The organ (the standard organ or its variant) places the process into its parts: the standard organ into the part which holds the substrate, the zonated liver into every zone, the intestine into the mucosa of every segment. A process has no compartments; it names its organ, its substances, its kinetics and its protein.

```python
from pkpdsim.pbpk import (
    MM,
    Binding,
    Direction,
    FirstOrder,
    Hill,
    Induction,
    Inhibition,
    Kp,
    Membrane,
    Metabolism,
    Organ,
    Stabilisation,
    Substance,
    Transport,
)

chemistry = [
    # liver: drg -> drg_m by CYP3A4, Michaelis-Menten on the unbound drug
    Metabolism(
        "DRG2M",
        Organ.LIVER,
        "drg",
        products={"drg_m": 1.0},
        kinetics=MM(vmax=1e-3, km=0.01),
        protein="CYP3A4",
    ),
    # liver: elimination of prf by CYP2C9, first order per litre of liver
    Metabolism(
        "PRFEL",
        Organ.LIVER,
        "prf",
        {},
        FirstOrder(k=0.2),
        protein="CYP2C9",
    ),
    # kidney: elimination of hil with Hill kinetics, no protein
    Metabolism("HILEL", Organ.KIDNEY, "hil", {}, Hill(vmax=1e-3, km=0.01, n=2.0)),
    # liver: elimination of inh by the CYP2D6 it inactivates, induces and
    # stabilises
    Metabolism(
        "INHEL", Organ.LIVER, "inh", {}, MM(vmax=1e-3, km=0.02), protein="CYP2D6"
    ),
    # liver: uptake of prm by OATP1B1 and its excretion into the bile by MRP2
    Transport(
        "PRMIN",
        Organ.LIVER,
        "prm",
        Direction.INFLUX,
        Membrane.BASOLATERAL,
        MM(vmax=1e-2, km=0.05),
        protein="SLCO1B1",
    ),
    Transport(
        "PRMBIL",
        Organ.LIVER,
        "prm",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(k=0.1),
        protein="ABCC2",
    ),
]
inhibitor = Substance(
    "inh",
    name="inhibitor",
    mr=350.0,
    binding=Binding(fu=0.3),
    distribution=Kp(1.0, ftissue=1.0),
    inhibits=(Inhibition("CYP2D6", "mechanism", ki=0.005, kinact=0.05),),
    induces=(Induction("CYP2D6", emax=2.0, ec50=0.1),),
    stabilises=(Stabilisation("CYP2D6", ki=0.05),),
)
print([p.sid for p in chemistry], [i.kind for i in inhibitor.inhibits])
```

```text
['DRG2M', 'PRFEL', 'HILEL', 'INHEL', 'PRMIN', 'PRMBIL'] ['mechanism']
```

The equations on this page are those which these processes generate in the toy model of `tests/docs/test_pbpk_equations.py` (with the substances `drg`, `drg_m`, `prf`, `prm`, `hil`, `inh` of [Standard organ](organ.md)), as local ids of the liver (`LI__DRG2M` in the flat model) and the kidney.

## Processes

| process | acts in | placed |
|---|---|---|
| `Metabolism(sid, organ, substrate, products, kinetics, protein, profile)` | the part which holds the tissue of the substrate: intracellular in the full form, the merged tissue, the whole organ when flow-limited, the plasma without tissue | the products by their fractions into their equivalent part, else into the plasma: numbers (sum 1) as the stoichiometry, values and the remainder `REST` as constants of the organ (see [Product fractions](#product-fractions)); no products is an elimination |
| `Transport(sid, organ, substance, direction, membrane, kinetics, protein, regulation=None)` | basolateral: between interstitium and cell; apical: between cell and the sink of the organ (bile, urine, intestinal lumen) | influx into the cell, efflux out of it, or the net flux of a [reversible carrier](#carriers) (`ReversibleMM`); forces the full form of the substance in the organ; located on the basolateral or apical membrane of its site |
| `CustomReaction(sid, organ, part, equation, formula, parameters=[], species=[], name=None, protein=None, organelle=None, membrane=None)` | the part it names, or an [organelle of the cells](organ.md#subcellular-compartments) | its formula as given (`membrane` locates a transport of the liver which is written as a custom reaction in the membrane of the hepatocytes it crosses, `Membrane.BASOLATERAL` for an uptake from or an efflux into the interstitium, `Membrane.APICAL` for an export into the bile: the reaction then has the compartment `Vbaso` or `Vapical` in place of the compartment of its part, its species and its rate unchanged, and an apical reaction may name the bile `Cbile_<s>` of a substance in its equation, which the liver then reads and writes; `parameters` the constants of the rate law, `ModelParameter`s with values and provenance or sbmlutils `Parameter`s, local ids of the organ, none by default; `name` the name of the reaction in the model, which sbmlutils hints at when it is missing; `protein` the protein which catalyses it, whose activity multiplies the rate law as it does that of a metabolism, the inhibitors excepted, which the rate law states itself), the escape hatch for a mechanism without a class (saturable binding, a deep tissue pool, an enzyme whose product is a species of the organ alone) |

The organs of the chemistry are those of `Organ`; the chemistry of the intestine is defined on `Organ.SMALL_INTESTINE` and the intestine places it into the mucosa of its segments (see [Intestine and routes](intestine.md)). A conversion in the intestinal lumen (chemical, a prodrug, bacterial) is no entry of `chemistry` but an option of the segmented intestine, `SegmentedIntestine(conversions=[LumenConversion(...)])` (see [Conversions in the lumen](intestine.md#conversions-in-the-lumen)). The standard kidney refuses an apical influx from the urine (the urine is cumulative); a tubular reabsorption by a transporter needs the [nephron kidney](variants.md#nephron-kidney).

An active `Transport` reaction is located on the basolateral plasma membrane (`Vbaso`) or the apical plasma membrane (`Vapical`) of its organ. A liver zone, lobe or intestinal segment has its own membrane, for example `LI__Vbaso_z1` or `GU__Vapical_du` in the flat model. Intestinal absorption mediated by a `ka_protein` transporter also uses the apical membrane. These two-dimensional compartments are created on demand, except for the [shared hepatic membranes](organ.md#parts). Their constant reference area of 1 m² identifies the location and does not scale the rate. Substrate and product species remain in their original fluid or cell volumes.

## Kinetics

Every rate acts on the unbound concentration of its part and is an amount per time. The Vmax of a process is per litre of organ, so the whole organ has the capacity `Vmax*V<o>` and follows the organ of the individual. The clearance `k` of a first order process is per litre of organ as well (1/min, `FirstOrder(k)`), so the whole organ has `k*V<o>` and follows the organ of the individual as a Vmax does, as the first order constants of the hand-written models (`k*V<o>`) did; `FirstOrder(k, per_volume=False)` states the clearance of the whole organ (l/min), which does not scale with the organ volume. The activity `f_<protein>` of the protein multiplies the rate, and in the liver the impairment factor `fimp_<protein>` and the functional fraction `f_functional` multiply it as well. In the kidney every metabolism and transport runs with the tubular capacity `1 - f_tubular + f_tubular*f_renal_function`, which follows the renal function: the share `f_tubular` is 1, the intact nephron hypothesis (Bricker 1960, a choice of the library), so a tubular secretion falls with the GFR as the secretion of a fraction of the GFR of the hand-written models did; the filtration `fu*GFR` follows the GFR itself (see [Impairment](impairment.md#chronic-kidney-disease)). A custom reaction states its rate itself and is not scaled.

```equations title="Michaelis-Menten, liver"
DRG2M: Cti_drg -> Cpl_drg_m = f_cyp3a4 * fimp_cyp3a4 * f_functional * DRG2M_Vmax * Vli * (fu_drg / Kp_drg * Cti_drg) / (DRG2M_Km + fu_drg / Kp_drg * Cti_drg)
```

```equations title="Hill, kidney (no protein, the tubular capacity)"
HILEL: Cti_hil -> = (1 - f_tubular + f_tubular * f_renal_function) * HILEL_Vmax * Vki * (fu_hil / Kp_hil * Cti_hil / HILEL_Km)^HILEL_n / (1 + (fu_hil / Kp_hil * Cti_hil / HILEL_Km)^HILEL_n)
```

```equations title="transport, liver (full form of prm)"
PRMIN: Cis_prm -> Cic_prm = f_slco1b1 * fimp_slco1b1 * f_functional * PRMIN_Vmax * Vli * (fu_prm / K_int_pls_prm * Cis_prm) / (PRMIN_Km + fu_prm / K_int_pls_prm * Cis_prm)
PRMBIL: Cic_prm -> Cbile_prm = f_abcc2 * fimp_abcc2 * f_functional * PRMBIL_k * Vli * fu_prm / K_cell_pls_prm * Cic_prm
```

The parameters of a process are constants of its organ with the process id as prefix (`DRG2M_Vmax`, `DRG2M_Km`, `PRFEL_k`, `HILEL_n`), so a fit of a Vmax uses the flat id `LI__DRG2M_Vmax`, as the hand-written models do. The tubular share is the constant `f_tubular` of the kidney (`KI__f_tubular`), with its provenance in the notes; an experiment may set it to test another hypothesis.

## Carriers

A metabolite such as glucose or lactate does not cross the membrane of a cell passively: a carrier moves it along its gradient (facilitated diffusion), in both directions, and it saturates. Three options of the library describe it, each on its own.

`ReversibleMM(vmax, km, keq=1.0, km_product=None)` is the rate law of a reversible carrier, a `kinetics` of a `Transport` next to the one-directional `FirstOrder`, `MM` and `Hill`: the net flux follows the gradient of the unbound concentrations across the membrane, `S` on the side the direction starts from (the interstitium of an influx) and `P` on the other,

```
v = Vmax * V<o> / Km * (S - P / Keq) / (1 + S / Km + P / Km_product)
```

with the equilibrium constant `Keq` (`<p>_Keq`, 1 for facilitated diffusion, where the unbound concentrations are equal at equilibrium) and the Michaelis constant of the other side `Km_product` (`<p>_Km_product`, the `km` of both sides without it). The reaction is reversible in the model, the direction of the transport is the direction of a positive rate. An inhibitor of the protein acts as on a one-directional transport, a competitive one on both Michaelis terms. A reversible carrier of the basolateral membrane is available in every organ, one of the apical membrane where the other side is a compartment with a concentration (the lumen of the intestine, the filtrate of the nephron kidney); the bile and the urine of the standard organs are cumulative sinks, which a reversible carrier cannot read.

`Transport(..., regulation=formula)` scales the capacity of a transport with a state of its organ: a dimensionless formula over the ids of the organ (its species, compartments and parameters, the species and parameters of its custom reactions, constants of the top model) which multiplies the rate. This is the translocation of GLUT4, whose capacity in the muscle follows the fraction of the carrier in the membrane, a state which a custom reaction of the muscle moves with insulin. The species which the formula reads are modifiers of the reaction. The zonated liver reads the ids of each zone; a regulation is not available for a transport of the intestine and cannot read a species of the body (a blood pool), for which the plasma of the organ `Cpl_<s>` stands.

`Kp(..., carriers={Organ.LIVER, Organ.MUSCLE})` names the organs whose cells a substance enters by its transports only ([Substances](substances.md#tissue-distribution)): the substance has the full form there, the passive exchange of the cell membrane is zero (`PS_<s> = 0`, no `ps` and no share of `ftissue`), and each of these organs needs a transport of the substance.

```python
from pkpdsim.pbpk import (
    Direction,
    Kp,
    Membrane,
    Organ,
    ReversibleMM,
    Substance,
    Transport,
    U,
    Value,
)

cells = {Organ.LIVER, Organ.MUSCLE}
glucose = Substance(
    "glc",
    name="glucose",
    mr=180.16,
    distribution=Kp(organs=cells, overrides=dict.fromkeys(cells, 0.8), carriers=cells),
)
glut2 = Transport(
    "GLUT2",
    Organ.LIVER,
    "glc",
    Direction.INFLUX,
    Membrane.BASOLATERAL,
    ReversibleMM(vmax=Value(1.0, U.mmole_per_min_l), km=Value(42.0, U.mM)),
    protein="SLC2A2",
)
glut4 = Transport(
    "GLUT4",
    Organ.MUSCLE,
    "glc",
    Direction.INFLUX,
    Membrane.BASOLATERAL,
    ReversibleMM(vmax=0.5, km=5.0, keq=2.0, km_product=10.0),
    protein="SLC2A4",
    regulation="GLUT4_membrane / GLUT4_total",
)
```

```equations title="a reversible carrier of the liver and a regulated one of the muscle (cells by carriers only)"
GLUT2: Cis_glc -> Cic_glc = f_slc2a2 * f_functional * GLUT2_Vmax * Vli / GLUT2_Km * (fu_glc / K_int_pls_glc * Cis_glc - fu_glc / K_cell_pls_glc * Cic_glc / GLUT2_Keq) / (1 + fu_glc / K_int_pls_glc * Cis_glc / GLUT2_Km + fu_glc / K_cell_pls_glc * Cic_glc / GLUT2_Km)
GLUT4: Cis_glc -> Cic_glc = GLUT4_membrane / GLUT4_total * f_slc2a4 * GLUT4_Vmax * Vmu / GLUT4_Km * (fu_glc / K_int_pls_glc * Cis_glc - fu_glc / K_cell_pls_glc * Cic_glc / GLUT4_Keq) / (1 + fu_glc / K_int_pls_glc * Cis_glc / GLUT4_Km + fu_glc / K_cell_pls_glc * Cic_glc / GLUT4_Km_product)
```

`GLUT4_membrane` and `GLUT4_total` are a species and a parameter of a custom reaction of the muscle (the translocation). At equilibrium the unbound concentrations are in the ratio `Keq`, and the carrier conserves the mass (`tests/pbpk/test_carriers.py`). The passive exchange `J_ic_<s>` of the cell membrane stays in the model with `PS_<s> = 0`, so an experiment can open it.

## Shared capacities

Two processes of an organ may share a capacity: two transporters of one substrate whose capacities have a fixed ratio (the protein abundance times the in vitro Vmax), of which one is fitted. The process takes its constant as a ratio of the same constant of the other process, `RateOf(process, factor)`, for the `vmax` of `MM` and `Hill` and the `k` of `FirstOrder`:

```python
from pkpdsim.pbpk import MM, Direction, Membrane, Organ, RateOf, Transport, U, Value

oatp1b3 = Transport(
    "PRMIN3",
    Organ.LIVER,
    "prm",
    Direction.INFLUX,
    Membrane.BASOLATERAL,
    MM(
        vmax=RateOf(
            "PRMIN",
            Value(0.5, U.dimensionless, notes="abundance times in vitro Vmax"),
        ),
        km=0.02,
    ),
    protein="SLCO1B3",
)
print(oatp1b3.kinetics.vmax)
```

```text
RateOf(process='PRMIN', factor=Value(value=0.5, unit=dimensionless, source=None, notes='abundance times in vitro Vmax', uncertainties=None))
```

The ratio is the constant `<p>_Vmax_ratio` (`<p>_k_ratio`) of the organ with its provenance, the constant of the process its initial assignment, so a change of the other constant before the simulation (a fit of `LI__PRMIN_Vmax`) moves both:

```equations title="a capacity as a ratio of another process, liver"
PRMIN3_Vmax = PRMIN3_Vmax_ratio * PRMIN_Vmax
```

The other process is a metabolism or a transport of the same organ which states the same constant itself: a Vmax for a Vmax, a `k` with the same `per_volume` for a `k` (one unit), not a ratio itself; the factor is positive and dimensionless. `validate` refuses anything else with the process ids. In the variants the ratio is placed once for the organ (every zone and segment reads it), and an organ which does not place the other process refuses the ratio.

## Product fractions

The fractions of a metabolism which form its products are numbers which sum to 1 (the stoichiometry of the one reaction), or values: a `Value` with its provenance or a fitted value (`fitted(FITS.parameter("LI__f_SPL2M_spl_m1", unit=U.dimensionless))`), and then one product is the remainder `REST`, one less the fractions of the others. With a value every fraction is a constant of the organ, `f_<p>_<s>` (`LI__f_SPL2M_spl_m1` in the flat model), the reaction of the metabolism consumes the substrate and one reaction per product forms the product with its fraction of the rate, `<p>_to_<s>`:

```python
from pkpdsim.pbpk import REST, FirstOrder, Metabolism, Organ, U, Value

split = Metabolism(
    "SPL2M",
    Organ.LIVER,
    "spl",
    {"spl_m1": Value(0.4, U.dimensionless), "spl_m2": REST},
    FirstOrder(k=0.3),
)
print(split.products["spl_m2"])
```

```text
Rest.REST
```

```equations title="a metabolism with product fractions, liver"
SPL2M: Cti_spl -> = f_functional * SPL2M_k * Vli * fu_spl / Kp_spl * Cti_spl
SPL2M_to_spl_m1: -> Cpl_spl_m1 = f_SPL2M_spl_m1 * SPL2M
SPL2M_to_spl_m2: -> Cpl_spl_m2 = f_SPL2M_spl_m2 * SPL2M
f_SPL2M_spl_m2 = 1 - f_SPL2M_spl_m1
```

The fractions never sum above 1, so the remainder is never negative and the substrate and its products keep their amount. A `Value` is a constant which a fit, a scan or an experiment may change, so a metabolism with a `Value` needs the remainder, which keeps the sum at 1 for every value (an experiment which sets a fraction before the simulation moves the remainder, an initial assignment); fixed fractions without a remainder are numbers, with their provenance in the notes of the model. `validate` takes the range of a fitted fraction from its value and the support of the distribution of its draws (the uncertainty of the fit, truncated to the bounds of the fit, `sbmlsim.distrib`; `normal` and `lognormal` without bounds are unbounded, `lognormal` positive) and refuses fractions whose upper ends sum above 1, a range below 0, a remainder which is always 0, more than one remainder, a `Value` without a remainder and a `Formula` (which cannot be bounded); numbers sum to 1. The bounds of a fit are checked twice: `run_fit` refuses a fit whose fitted fractions of a remainder can sum above 1 at their upper bounds (with the values of the fractions it does not fit) before it starts (`sbmlsim.fit.project_fits.remainder_problems`), and the build refuses the adopted fit, whose distribution is truncated to the bounds.

The fractions are those of one enzyme: the protein of a metabolism (its activity `f_<protein>`, the hepatic impairment `fimp_<protein>`, its inhibitors and inductions, a genotype which an experiment sets as the activity) multiplies the rate of the metabolism and so every product it forms. Branches of different enzymes (a CYP2C9 branch and a branch of an uncharacterized pathway) stay separate metabolisms, each with its protein and its own constant; where only their ratio is known, `RateOf` ties the constant of one branch to the fitted constant of the other, so a genotype of CYP2C9 scales only the CYP2C9 branch:

```python
from pkpdsim.pbpk import FirstOrder, Metabolism, Organ, RateOf

branches = [
    Metabolism(
        "DRG2M1",
        Organ.LIVER,
        "drg",
        {"drg_m1": 1.0},
        FirstOrder(k=0.4),
        protein="CYP2C9",
    ),
    Metabolism(
        "DRG2M2",
        Organ.LIVER,
        "drg",
        {"drg_m2": 1.0},
        FirstOrder(k=RateOf("DRG2M1", 0.5)),
    ),
]
print([b.protein for b in branches])
```

```text
['CYP2C9', None]
```

## Proteins

A protein is named once in the protein table of the library with its UniProt and NCIT annotation; a process names it by its key. In every organ where a process uses it, the protein has the activity factor `f_<protein>` (1, a constant of the organ, `LI__f_cyp3a4` in the flat model): genotype, interactions of an experiment and other factors act on it, as `f_cyp3a4` and `f_cyp2c9` of the hand-written models. In the liver the impairment multiplies it by `fimp_<protein>` (the input `fimp_li_<protein>` of the body, see [Impairment](impairment.md)).

The table holds no abundances: the capacity of a process is a rate of the model, and the ratio of two enzymes of one pathway is a `RateOf` of the first (see [Shared capacities](#shared-capacities)). The activity of every protein is 1, which means "the normal of the subjects of the model", so a model whose reference subjects do not express a polymorphic protein (`CYP3A5*3/*3`, the frequent non-expressor: CYP3A5 is expressed in 60 % of African American and 33 % of Caucasian livers, Kuehl 2001) writes that genotype into the rate of its definition and keeps `f_<protein>` for the interactions; a bare simulation of the model is then its reference genotype. The abundances which the sources of such a protein give are those of the expressors, and the notes of `database/tables/proteins.toml` carry them with their sources. A protein without an expression profile along the intestine is placed by mucosa volume over the small intestine (only CYP3A4 has one, see [Mucosa](intestine.md#mucosa)), and a protein without a row in `[ckd.proteins]` of the impairment data has no factor of CKD (CYP3A5, UGT1A3, see [Impairment](impairment.md)).

<!-- generated: proteins (scripts/pbpk_tables.py), do not edit -->
*Generated from `database/tables/proteins.toml` by `scripts/pbpk_tables.py`; the notes of every number are in the database.*

| protein | name | UniProt | NCIT |
| --- | --- | --- | --- |
| `CYP1A2` | Cytochrome P450 1A2 | [P05177](https://www.uniprot.org/uniprotkb/P05177) | `C17673` |
| `CYP2C8` | Cytochrome P450 2C8 | [P10632](https://www.uniprot.org/uniprotkb/P10632) | `C46001` |
| `CYP2C9` | Cytochrome P450 2C9 | [P11712](https://www.uniprot.org/uniprotkb/P11712) | `C28750` |
| `CYP2C19` | Cytochrome P450 2C19 | [P33261](https://www.uniprot.org/uniprotkb/P33261) | `C25948` |
| `CYP2D6` | Cytochrome P450 2D6 | [P10635](https://www.uniprot.org/uniprotkb/P10635) | `C17287` |
| `CYP3A4` | Cytochrome P450 3A4 | [P08684](https://www.uniprot.org/uniprotkb/P08684) | `C17573` |
| `CYP3A5` | Cytochrome P450 3A5 | [P20815](https://www.uniprot.org/uniprotkb/P20815) | `C45999` |
| `UGT1A1` | UDP-glucuronosyltransferase 1A1 | [P22309](https://www.uniprot.org/uniprotkb/P22309) | `C28288` |
| `UGT1A6` | UDP-glucuronosyltransferase 1A6 | [P19224](https://www.uniprot.org/uniprotkb/P19224) | `C105574` |
| `UGT1A9` | UDP-glucuronosyltransferase 1A9 | [O60656](https://www.uniprot.org/uniprotkb/O60656) | `C105864` |
| `UGT2B4` | UDP-glucuronosyltransferase 2B4 | [P06133](https://www.uniprot.org/uniprotkb/P06133) |  |
| `UGT2B7` | UDP-glucuronosyltransferase 2B7 | [P16662](https://www.uniprot.org/uniprotkb/P16662) | `C105577` |
| `SULT1A1` | Sulfotransferase 1A1 | [P50225](https://www.uniprot.org/uniprotkb/P50225) | `C107443` |
| `SULT1A3` | Sulfotransferase 1A3 | [P0DMM9](https://www.uniprot.org/uniprotkb/P0DMM9) |  |
| `SLCO1B1` | Solute carrier organic anion transporter family member 1B1 | [Q9Y6L6](https://www.uniprot.org/uniprotkb/Q9Y6L6) | `C106616` |
| `SLCO1B3` | Solute carrier organic anion transporter family member 1B3 | [Q9NPD5](https://www.uniprot.org/uniprotkb/Q9NPD5) | `C106619` |
| `SLCO2B1` | Solute carrier organic anion transporter family member 2B1 | [O94956](https://www.uniprot.org/uniprotkb/O94956) | `C105431` |
| `SLC22A1` | Solute carrier family 22 member 1 (OCT1) | [O15245](https://www.uniprot.org/uniprotkb/O15245) | `C105075` |
| `SLC22A2` | Solute carrier family 22 member 2 (OCT2) | [O15244](https://www.uniprot.org/uniprotkb/O15244) | `C107576` |
| `SLC22A6` | Solute carrier family 22 member 6 (OAT1) | [Q4U2R8](https://www.uniprot.org/uniprotkb/Q4U2R8) |  |
| `SLC22A8` | Solute carrier family 22 member 8 (OAT3) | [Q8TCC7](https://www.uniprot.org/uniprotkb/Q8TCC7) |  |
| `SLC47A1` | Multidrug and toxin extrusion protein 1 (MATE1) | [Q96FL8](https://www.uniprot.org/uniprotkb/Q96FL8) | `C113566` |
| `ABCB1` | ATP-dependent translocase ABCB1 (P-glycoprotein) | [P08183](https://www.uniprot.org/uniprotkb/P08183) | `C17746` |
| `ABCG2` | Broad substrate specificity ATP-binding cassette transporter ABCG2 | [Q9UNQ0](https://www.uniprot.org/uniprotkb/Q9UNQ0) | `C21253` |
| `ABCC2` | ATP-binding cassette sub-family C member 2 (MRP2) | [Q92887](https://www.uniprot.org/uniprotkb/Q92887) | `C103884` |
| `ABCC3` | ATP-binding cassette sub-family C member 3 (MRP3) | [O15438](https://www.uniprot.org/uniprotkb/O15438) | `C106023` |
| `ABCC4` | ATP-binding cassette sub-family C member 4 (MRP4) | [O15439](https://www.uniprot.org/uniprotkb/O15439) | `C103881` |
| `SLC6A8` | Sodium- and chloride-dependent creatine transporter 1 | [P48029](https://www.uniprot.org/uniprotkb/P48029) | `C153432` |
| `SLC2A1` | Solute carrier family 2, facilitated glucose transporter member 1 (GLUT1) | [P11166](https://www.uniprot.org/uniprotkb/P11166) | `C17585` |
| `SLC2A2` | Solute carrier family 2, facilitated glucose transporter member 2 (GLUT2) | [P11168](https://www.uniprot.org/uniprotkb/P11168) | `C119009` |
| `SLC2A4` | Solute carrier family 2, facilitated glucose transporter member 4 (GLUT4) | [P14672](https://www.uniprot.org/uniprotkb/P14672) | `C89053` |
| `SLC16A1` | Monocarboxylate transporter 1 (MCT1) | [P53985](https://www.uniprot.org/uniprotkb/P53985) | `C107462` |
| `SLC5A1` | Sodium/glucose cotransporter 1 (SGLT1) | [P13866](https://www.uniprot.org/uniprotkb/P13866) | `C77168` |
| `SLC5A2` | Sodium/glucose cotransporter 2 (SGLT2) | [P31639](https://www.uniprot.org/uniprotkb/P31639) | `C119006` |
| `CES1` | Liver carboxylesterase 1 | [P23141](https://www.uniprot.org/uniprotkb/P23141) | `C116036` |
| `CYP2E1` | Cytochrome P450 2E1 | [P05181](https://www.uniprot.org/uniprotkb/P05181) | `C16485` |
| `ADH1B` | Alcohol dehydrogenase 1B | [P00325](https://www.uniprot.org/uniprotkb/P00325) |  |
| `UGT2B15` | UDP-glucuronosyltransferase 2B15 | [P54855](https://www.uniprot.org/uniprotkb/P54855) | `C105422` |
| `UGT1A3` | UDP-glucuronosyltransferase 1A3 | [P35503](https://www.uniprot.org/uniprotkb/P35503) |  |

Degradation rate `kdeg_<protein>` of the turnover state (1/hr): li 0.0193, si 0.0301, other 0.0193.

??? note "Sources"

    - `Greenblatt2003`: Greenblatt DJ, von Moltke LL, Harmatz JS, Chen G, Weemhoff JL, Jen C, Kelley CJ, LeDuc BW, Zinny MA. Time course of recovery of cytochrome P450 3A function after single doses of grapefruit juice. Clin Pharmacol Ther 74(2):121-129, 2003. [doi:10.1016/S0009-9236(03)00118-8](https://doi.org/10.1016/S0009-9236(03)00118-8)
    - `ModelChoice`: Choice of a library of pkpdsim (PBPK or machine perfusion), not a value of the literature; the notes of the value give the reasoning.
    - `RowlandYeo2011`: Rowland Yeo K, Walsky RL, Jamei M, Rostami-Hodjegan A, Tucker GT. Prediction of time-dependent CYP3A4 drug-drug interactions by physiologically based pharmacokinetic modelling: impact of inactivation parameters and enzyme turnover. Eur J Pharm Sci 43(3):160-173, 2011. [doi:10.1016/j.ejps.2011.04.008](https://doi.org/10.1016/j.ejps.2011.04.008)
    - `UniProt`: The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. Nucleic Acids Res 51(D1):D523-D531, 2023. [doi:10.1093/nar/gkac1052](https://doi.org/10.1093/nar/gkac1052)
<!-- end generated -->

## Inhibition, induction and stabilisation

An inhibition, an induction or a stabilisation is declared on the substance which acts (`Substance.inhibits`, `Substance.induces`, `Substance.stabilises`), and acts on every process of the protein in every organ, with the unbound concentration of the inhibitor in the compartment from which the process takes its substrate (the part of the substrate of a metabolism, the interstitium of a basolateral influx, the cell of an efflux): `Inhibition(protein, kind, ki, kiu, kinact)` with the kinds `competitive`, `noncompetitive`, `uncompetitive`, `mixed` and `mechanism` (mechanism-based), `Induction(protein, emax, ec50)` and `Stabilisation(protein, ki)`. The constants are parameters of the top model, `Ki_<protein>_<s>`, `Kiu_<protein>_<s>`, `kinact_<protein>_<s>`, `Emax_<protein>_<s>`, `EC50_<protein>_<s>`, `Kstab_<protein>_<s>`. A substance inhibits a protein once, induces it once and stabilises it once.

The rate laws of mutually exclusive inhibitors (Segel 1975), with the competitive sum `c = sum I/Ki` (competitive, mixed with its competitive constant, noncompetitive, and mechanism-based with `Ki = KI`) and the uncompetitive sum `u = sum I/Kiu` (uncompetitive, mixed, noncompetitive), are `Vmax*V*C/(Km*(1 + c) + C*(1 + u))` for Michaelis-Menten, the Hill law with `Vmax_app = Vmax/(1 + u)` and `Km_app = Km*(1 + c)/(1 + u)`, and `k*C/(1 + c)` for first order (`k*V*C/(1 + c)` per volume; the limit `C << Km`, which an uncompetitive inhibitor does not change). The competitive inhibition of CYP2C9 by `drg`:

```equations title="competitive inhibition of a first order process (per volume)"
PRFEL: Cor_prf -> = f_cyp2c9 * fimp_cyp2c9 * f_functional * PRFEL_k * Vli * fu_prf / K_or_prf * Cor_prf / (1 + fu_drg / Kp_drg * Cti_drg / Ki_cyp2c9_drg)
```

A mechanism-based inhibition, an induction or a stabilisation gives the organ the turnover state `E_<protein>`, the amount of the protein relative to its baseline (initially 1), which multiplies the rates of the protein (Mayhew 2000, Almond 2009, Fahmi 2008):

```
dE/dt = kdeg*(1 + sum Emax*I/(EC50 + I)) - kdeg*E/(1 + sum I/Kstab) - sum kinact*I/(KI + I)*E
```

The induction raises the synthesis, the stabilisation slows the degradation (the bound substance protects the protein, ethanol and CYP2E1, Roberts 1995), so that without an inactivation the amount approaches `(1 + sum Emax*I/(EC50 + I))*(1 + sum I/Kstab)`; without a stabilisation the degradation is `kdeg*E`. The degradation rate `kdeg_<protein>` is that of hepatic CYP3A4 (Rowland Yeo 2011) in every organ but the intestine (Greenblatt 2003), a choice of the library for the proteins without their own estimate; a protein with its own estimate gets it in `PBPKDefinition.turnover` (a number or a `Value` in 1/hr with its source, as the table above, or a `Value` in 1/min, a fitted value of `kdeg_<protein>` with its uncertainty), which replaces the value of the organ in every organ where the protein has a turnover state, `turnover={"CYP2C19": Value(0.0267, U.per_hr, source=...)}` gives `LI__kdeg_cyp2c19` 0.0267/60 1/min (a half-life of 26 hr). `inh` inactivates, induces and stabilises the CYP2D6 which metabolises it (`turnover={"CYP2D6": 0.0267}`):

```equations title="turnover of CYP2D6 under mechanism-based inhibition, induction and stabilisation"
d(E_cyp2d6)/dt = kdeg_cyp2d6 * (1 + Emax_cyp2d6_inh * (fu_inh / Kp_inh) * Cti_inh / (EC50_cyp2d6_inh + fu_inh / Kp_inh * Cti_inh)) - kdeg_cyp2d6 * E_cyp2d6 / (1 + fu_inh / Kp_inh * Cti_inh / Kstab_cyp2d6_inh) - kinact_cyp2d6_inh * (fu_inh / Kp_inh) * Cti_inh / (Ki_cyp2d6_inh + fu_inh / Kp_inh * Cti_inh) * E_cyp2d6
INHEL: Cti_inh -> = f_cyp2d6 * fimp_cyp2d6 * E_cyp2d6 * f_functional * INHEL_Vmax * Vli * (fu_inh / Kp_inh * Cti_inh) / (INHEL_Km * (1 + fu_inh / Kp_inh * Cti_inh / Ki_cyp2d6_inh) + fu_inh / Kp_inh * Cti_inh)
```

A substance with a generated steady state (`CustomReaction.stationary`) which inactivates, induces or stabilises a protein is refused: the turnover state starts at 1, not at its steady state at the start of the substance.

Models whose interactions are factors in the experiments (`LI__f_cyp3a4` set by a coadministration) keep them as factors; the declared inhibition is what makes interactions work across packages in a coupled physiology (`PBPKDefinition.combine`).

## How a variant places the chemistry

The chemistry is defined once per organ; the organ variant places it into its parts, scaled by volume, so that the total capacity is that of the standard organ:

- the zonated liver places every metabolism and transport into every zone with the share `w` of the zone, by volume (`f_zone = 1/n`) or by the abundance profile of the protein (`profiles`, `w = p/sum(p)` for zones of equal volume), see [Organ variants](variants.md#zonated-liver);
- the intestine places the processes of `Organ.SMALL_INTESTINE` into the mucosa of its segments by the relative expression of the protein times the mucosa volume (CYP3A4 of the data; any other protein by mucosa volume), see [Intestine and routes](intestine.md#mucosa);
- the nephron kidney places an apical transport between the cells and the lumen of the proximal tubule.

A custom reaction states its rate itself and the variants do not scale it. The zonated liver places it in every zone (`CUSTOM_z1`), with the species, compartments and observers of its zone (`pkpdsim.pbpk.placement.zone_ids`) and the species it brings itself under the id of the zone: a rate which is extensive in the volume of its part (`k*Vtissue_z1*Cti_z1_<s>`) keeps the rate of the whole liver, one stated for the whole organ (`k*Cti_<s>`) is then stated per zone. The constants of its rate law belong to the liver and are defined once. The other variants refuse it with an error which names the process: their parts are not those of the standard organ (the segments of the intestine, the tubule of the nephron kidney).

## Custom reactions

The constants of a custom reaction are its `parameters`: a `ModelParameter(sid, value, unit, name, notes, domain)` with its `domain` (the interval the model accepts for the constant, `NONNEGATIVE` for a rate; `validate` refuses a `ModelParameter` which states none) and a number, a `Value` (a fitted value with the uncertainty of its fit as the `distrib` of the parameter, `fitted(FITS.parameter("MU__k_deep", unit=U.per_min))`, and its provenance in the notes, as every fitted value of the library) or a `Formula` (its initial assignment) over constants of the top model, read through input ports, and the constants of its organ which are no ids of the top model (another parameter of a custom reaction of the organ, `Vtissue`; a derived constant of a mechanism from a fitted local one, `CRIM_Vmax` from `CRIM_Km`; formulas which read each other in a cycle, a species or an unknown id are refused), or a sbmlutils `Parameter` as it is. They are local ids of the organ (`k_deep` in the muscle, `MU__k_deep` in the flat model, without the prefix of a process: the custom reactions of the organ share them), so the fitted constants of a mechanism are named by their organ; an id is defined once in an organ (the other custom reactions of the organ read it) and is no other element of the organ (`Vtissue`, `Kp_<s>`, a constant of a process: the build refuses it), and the same id in two organs is a constant of each. A constant which is no constant of one organ (a production rate which a baseline or a formula of the top model reads as well) stays a [parameter of the definition](substances.md#parameters-of-the-definition). The example is a deep pool of one organ; the slow pool of the tissue of several organs with shared constants is the component `SlowPool` ([Substances](substances.md#slow-tissue-pool)).

```python
from sbmlutils.factory import Species

from pkpdsim.pbpk import CustomReaction, ModelParameter, Organ, Part, U, Value
from pkpdsim.sbml.domains import NONNEGATIVE

deep_pool = CustomReaction(
    "DRGDEEP",
    Organ.MUSCLE,
    Part.TISSUE,
    "Cti_drg <-> Cdeep_drg",
    "k_deep * Vtissue * (Cti_drg - Cdeep_drg)",
    parameters=[
        ModelParameter(
            "k_deep",
            Value(1e-3, U.per_min, source="ModelChoice"),
            U.per_min,
            name="exchange of the deep pool",
            domain=NONNEGATIVE,
        )
    ],
    species=[Species("Cdeep_drg", "Vtissue", initialConcentration=0.0)],
    name="exchange with the deep pool",
)
print([p.sid for p in deep_pool.parameters])
```

```text
['k_deep']
```

The formula of a custom reaction reads the elements of its organ (its species, compartments and parameters such as `Vtissue` and `Cti_<s>`, the parameters of the reaction) and the constant parameters and compartments of the top model, such as a [parameter of the definition](substances.md#parameters-of-the-definition) (`PBPKDefinition.parameters`) or a covariate: the organ reads such an id through an input port under the same id, as for the ids of a `Formula`, so a constant which two processes share (a production rate which the baseline reads as well) is defined once. An element of the organ comes first; the build refuses a parameter of the definition under a local id of an organ, and names every id of a custom reaction which is neither an element of the organ nor a constant of the top model (a species or an observer of the top model is not read by an organ, an unknown id).

## Reactions of the plasma

A substance which reacts in the plasma itself has no organ: it converts
wherever the plasma is, not in a tissue. A prodrug hydrolysed by a plasma
esterase, the thiol-disulfide exchange of a sulfhydryl drug with the small
thiols of the plasma, the decay of a chemically unstable compound - each is a
reaction of the blood, and placing it in one organ would make its rate follow
the volume and the blood flow of that organ.

Such a reaction is a `PlasmaReaction` of the `plasma` of the definition, not
of its `chemistry`:

```text
PBPKDefinition(
    ...,
    plasma=[
        PlasmaReaction("CAP2CAPSS", "cap", {"capss": 1.0}, FirstOrder(k=0.15)),
        PlasmaReaction("CAPSS2CAP", "capss", {"cap": 1.0}, FirstOrder(k=0.004)),
    ],
)
```

The build writes it into the plasma of every blood pool (venous, arterial,
portal) with one rate law and one set of constants of the top model, on the
unbound concentration and per litre of the plasma of the pool,

```text
<sid>_<pool>: C<pool>_<substrate> -> C<pool>_<product>
  = <sid>_k * V<pool>_pl * fu_<s> * C<pool>_<s>                   (FirstOrder)
  = <sid>_Vmax * V<pool>_pl * Cu / (<sid>_Km + Cu)                (MM)
```

so the reaction follows the plasma volume of the individual. An empty
`products` is an elimination (the substrate leaves the model); several
products take their fractions, as a `Metabolism` does; a reversible
conversion is two reactions, one each way.

The scope is the plasma of the blood pools. The vascular plasma inside the
organs is not part of it: a reaction fast against the circulation would
convert there as well, and the constant of such a reaction is the clearance
per litre of the plasma of the pools, not of all the plasma of the body. The
id of a plasma reaction is an id of the top model, so it may not be the id of
a process of the chemistry, whose constants would collide with it.
