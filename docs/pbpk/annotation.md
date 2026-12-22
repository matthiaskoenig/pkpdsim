# Annotation

Every compartment, species, parameter and reaction which the PBPK library creates carries an SBO term and ontology terms (#63). The generators annotate an element when they create it, with `annotate(element, kind, ...)` of `pkpdsim.pbpk.annotation`: the kind names what the element is (an organ volume, the plasma of an organ, a saturable metabolism) and selects one row of the table `KINDS`, which holds the SBO term and the ontology terms of the kind. The place of the element adds the terms of where it is:

- the organ: its UBERON, NCIT, FMA and BTO terms (the compartment terms of `pkpdsim.annotations`) and its PBPKO compartment (`LIVER_COMPARTMENT`);
- the blood pool: arterial or venous blood, the portal vein;
- the lumen segment of the intestine or the segment of the renal tubule;
- the sampling site of an observer (hepatic vein, arm vein);
- the protein of a process or of its parameters: its UniProt and NCIT terms (the protein table `database/tables/proteins.toml`);
- the substance of a species: the annotations of its specification (`Substance.annotations`, ChEBI, PubChem, NCIT).

An input of an organ or of a PD component, which the element of the body replaces in the comp model, takes the annotation of that element, so the comp model and the flat model carry the same terms.

`annotate` also writes the domain of the kind, the interval of values the model accepts for the element, as a `distrib` uncertainty named `domain`, unless the element already carries one; see [Domains](domains.md).

## Ontology and qualifiers

The PBPKO terms are those of the pinned pymetadata (`pymetadata.ontologies.pbpko`). A kind takes the organ-specific PBPKO term where PBPKO has one for the organ (`VOLUME_OF_LIVER`, `BLOOD_FLOW_RATE_TO_KIDNEY`, `LIVER_PLASMA_PARTITION_COEFFICIENT`, `MAXIMUM_RATE_IN_LIVER`); the small and the large intestine take the term of the intestine where PBPKO has none of their own (`MAXIMUM_RATE_IN_INTESTINE`), adipose tissue is `FAT` in PBPKO.

| qualifier | meaning |
|---|---|
| `BQB.IS` | what the element is: its PBPKO term, the terms of its kind, the protein of a process, the substance of a species |
| `BQB.IS_PART_OF` | the place of a compartment |
| `BQB.IS_PROPERTY_OF` | the place of a parameter, the protein of an activity or an inhibition constant |
| `BQB.OCCURS_IN` | the place of a reaction |

The model carries `PHYSIOLOGICALLY_BASED_PHARMACOKINETIC_MODEL` and `WHOLE_BODY_PBPK`, the human taxon, the ODE model of MAMO and pharmacokinetics of NCIT. It is a `PERFUSION_LIMITED_MODEL` when every substance which enters tissue does so flow-limited (`Mode.PERFUSION`), a `PERMEABILITY_LIMITED_PBPK` when one has a finite exchange, and neither when no substance enters tissue.

## Resource format

Every resource of a collection which identifiers.org registers is written as its identifiers.org `collection/term`, the format of `pkpdsim.annotations`: `uberon/UBERON:0002107`, `uniprot/P08684`; sbmlutils writes the identifiers.org url. identifiers.org does not register PBPKO, so a PBPKO term is written as the url which resolves it, the `url` of the term of pymetadata (`PBPKO.LIVER_COMPARTMENT.url`), which is its bioregistry url, `https://bioregistry.io/PBPKO:00558`; sbmlutils writes it as given. A model which annotates with a term of pymetadata directly, `(BQB.IS, PBPKO.MOLECULE)`, gets the same url, since pymetadata 0.9.1 takes a term as its `url`. A build logs no annotation error.

## Terms requested upstream

PBPKO has no term for some of the quantities, compartments and processes of the library. The library annotates such an element with the nearest PBPKO term which is true for it: the superclass (`PHYSIOLOGICAL_PARAMETER`, `BIOCHEMICAL_PARAMETER`, `MISCELLANEOUS_PARAMETER`, `COMPARTMENT`), never a specific term whose definition contradicts the element (a fraction per body weight for a fraction of the blood volume, a flow rate for a fraction of the GFR, a clearance (a volume per time) for a clearance per litre of organ). A more specific PBPKO term which the element is a part or a version of is added with `BQB.IS_PART_OF` or `BQB.IS_VERSION_OF` (the mucosa is part of the `INTESTINAL_TISSUE_COMPARTMENT`, the dissolution part of the `ABSORPTION`). The missing terms are requested from PBPKO:

| missing term | broader term used |
|---|---|
| chemical reaction in the plasma | `LINEAR_ELIMINATION` |
| clearance per volume of plasma of a plasma reaction | `CLEARANCE_RATE` |
| maximal rate per volume of plasma of a plasma reaction | `MAXIMUM_RATE` |
| sublingual exposure | `ROUTE_OF_EXPOSURE` |
| sublingual depot compartment | `COMPARTMENT` |
| swallowed part of a sublingual dose (mass per time) | `OUTPUT_PARAMETER` |
| transdermal exposure | `ROUTE_OF_EXPOSURE` |
| transdermal depot compartment | `COMPARTMENT` |
| vaginal exposure | `ROUTE_OF_EXPOSURE` |
| vaginal depot compartment | `COMPARTMENT` |
| nominal release rate of a drug delivery device | `PARAMETER` |
| plasma-equivalent capacity of the blood (volume times BP) | `COMPARTMENT` |
| tissue compartment (interstitial and intracellular space) | `COMPARTMENT` |
| interstitial compartment | `COMPARTMENT` |
| intracellular space compartment | `COMPARTMENT` |
| subcellular compartment of the cells of an organ | `COMPARTMENT` |
| basolateral membrane compartment | `COMPARTMENT` |
| apical membrane compartment | `COMPARTMENT` |
| intestinal mucosa compartment (enterocytes) | `COMPARTMENT` |
| intestinal tissue compartment without the mucosa | `COMPARTMENT` |
| fat-free mass | `PHYSIOLOGICAL_PARAMETER` |
| covariate scaling factor | `PHYSIOLOGICAL_PARAMETER` |
| mass of organ | `PHYSIOLOGICAL_PARAMETER` |
| fraction of the blood volume in a blood pool | `PHYSIOLOGICAL_PARAMETER` |
| interstitial volume fraction of an organ | `PHYSIOLOGICAL_PARAMETER` |
| volume fraction of a zone of the liver | `PHYSIOLOGICAL_PARAMETER` |
| volume of a lobe of the liver | `VOLUME_OF_COMPARTMENT` |
| volume fraction of a lobe of the liver | `PHYSIOLOGICAL_PARAMETER` |
| fraction of the hepatic blood flow to a lobe of the liver | `FRACTION_OF_BLOOD_FLOW_TO_A_COMPARTMENT` |
| blood flow to a lobe of the liver | `BLOOD_FLOW_RATE_TO_COMPARTMENT` |
| blood flow per volume of a lobe of the liver | `PHYSIOLOGICAL_PARAMETER` |
| rate of change of the volume of a lobe of the liver (positive hypertrophy, negative atrophy) | `PHYSIOLOGICAL_PARAMETER` |
| time constant of the remodelling of a lobe of the liver | `PHYSIOLOGICAL_PARAMETER` |
| patency of a vascular branch of a lobe of the liver (1 open, 0 ligated) | `PHYSIOLOGICAL_PARAMETER` |
| presence of a lobe of the liver (1 in place, 0 resected) | `PHYSIOLOGICAL_PARAMETER` |
| share of the liver which is left after a resection | `PHYSIOLOGICAL_PARAMETER` |
| share of the liver which a resection removed | `PHYSIOLOGICAL_PARAMETER` |
| blood pressure in the sinusoids of a lobe of the liver | `PHYSIOLOGICAL_PARAMETER` |
| vascular resistance of a branch of a lobe of the liver | `PHYSIOLOGICAL_PARAMETER` |
| gain of the hepatic arterial buffer response | `PHYSIOLOGICAL_PARAMETER` |
| compartment of the tissue a liver lobe has lost | `COMPARTMENT` |
| cumulative amount carried away by atrophied tissue | `AMOUNT_OF_COMPOUND_IN_COMPARTMENT` |
| loss of a compound with the tissue a liver lobe has lost | `DISTRIBUTION_PROCESS` |
| hepatic artery blood flow | `BLOOD_FLOW_RATE_TO_COMPARTMENT` |
| glomerular filtration rate at normal renal function | `PHYSIOLOGICAL_PARAMETER` |
| relative organ function | `PHYSIOLOGICAL_PARAMETER` |
| share of the tubular capacity which follows the renal function | `PHYSIOLOGICAL_PARAMETER` |
| portosystemic shunt fraction | `PHYSIOLOGICAL_PARAMETER` |
| severity of hepatic impairment | `PHYSIOLOGICAL_PARAMETER` |
| severity of heart failure | `PHYSIOLOGICAL_PARAMETER` |
| severity of cancer | `PHYSIOLOGICAL_PARAMETER` |
| switch of the hepatic changes of chronic kidney disease | `PHYSIOLOGICAL_PARAMETER` |
| impairment factor | `PHYSIOLOGICAL_PARAMETER` |
| factor of the age on a physiological quantity | `PHYSIOLOGICAL_PARAMETER` |
| factor of the sex on a physiological quantity | `PHYSIOLOGICAL_PARAMETER` |
| clock time of a simulation | `PHYSIOLOGICAL_PARAMETER` |
| circadian rhythm of a physiological quantity | `PHYSIOLOGICAL_PARAMETER` |
| gestational age of a pregnancy | `PHYSIOLOGICAL_PARAMETER` |
| factor of the pregnancy on a physiological quantity | `PHYSIOLOGICAL_PARAMETER` |
| placenta compartment | `COMPARTMENT` |
| fetus compartment | `COMPARTMENT` |
| body composition of an individual | `PHYSIOLOGICAL_PARAMETER` |
| body fat mass | `PHYSIOLOGICAL_PARAMETER` |
| mass of an adipose tissue depot | `PHYSIOLOGICAL_PARAMETER` |
| factor of obesity on a physiological quantity | `PHYSIOLOGICAL_PARAMETER` |
| rate of the change of the body weight | `PHYSIOLOGICAL_PARAMETER` |
| endogenous baseline plasma concentration | `CONCENTRATION_IN_PLASMA` |
| net production rate at the steady state | `BIOCHEMICAL_PARAMETER` |
| factor of the partition coefficients | `BIOCHEMICAL_PARAMETER` |
| exchange rate constant of a slow tissue pool per tissue volume | `BIOCHEMICAL_PARAMETER` |
| ratio of the capacity of a process to another process | `BIOCHEMICAL_PARAMETER` |
| equilibrium constant of a reversible transporter | `BIOCHEMICAL_PARAMETER` |
| fraction of a metabolism which forms a product | `BIOCHEMICAL_PARAMETER` |
| renal threshold of a saturable reabsorption | `BIOCHEMICAL_PARAMETER` |
| sharpness of the renal threshold of a saturable reabsorption | `BIOCHEMICAL_PARAMETER` |
| volume fraction of a subcellular compartment in the cells | `PHYSIOLOGICAL_PARAMETER` |
| tissue composition (water, protein, lipid fractions) | `PHYSIOLOGICAL_PARAMETER` |
| permeability surface area product (exchange flow) | `BIOCHEMICAL_PARAMETER` |
| permeability of a solute through a membrane or a pore (a velocity) | `BIOCHEMICAL_PARAMETER` |
| geometry of the hepatic sinusoid (the radius and the length of the lumen, the lateral area of an interface, the fenestral porosity of the endothelium) | `PHYSIOLOGICAL_PARAMETER` |
| exchange rate constant of plasma and blood cells | `BIOCHEMICAL_PARAMETER` |
| endothelial exchange rate constant per organ volume | `PHYSIOLOGICAL_PARAMETER` |
| relative activity of enzyme or transporter | `BIOCHEMICAL_PARAMETER` |
| relative amount of enzyme or transporter | `BIOCHEMICAL_PARAMETER` |
| maximal inactivation rate constant | `BIOCHEMICAL_PARAMETER` |
| maximal induction | `BIOCHEMICAL_PARAMETER` |
| half-maximal effective concentration | `BIOCHEMICAL_PARAMETER` |
| abundance weight of a protein or process | `MISCELLANEOUS_PARAMETER` |
| Michaelis constant | `BIOCHEMICAL_PARAMETER` |
| intrinsic clearance per organ volume | `BIOCHEMICAL_PARAMETER` |
| transport clearance per organ volume | `BIOCHEMICAL_PARAMETER` |
| dose | `PARAMETER` |
| injection time of an intravenous dose | `PARAMETER` |
| injection rate constant of an intravenous dose | `PARAMETER` |
| infusion rate of an intravenous infusion | `PARAMETER` |
| dissolution of a formulation | `MISCELLANEOUS_PARAMETER` |
| gastric emptying time | `PHYSIOLOGICAL_PARAMETER` |
| prandial state (fed or fasted) | `MISCELLANEOUS_PARAMETER` |
| intestinal mucosa and absorption geometry | `PHYSIOLOGICAL_PARAMETER` |
| absorption factor of the large intestine | `PHYSIOLOGICAL_PARAMETER` |
| relative absorption of a substance in an intestinal segment | `BIOCHEMICAL_PARAMETER` |
| rate constant of a conversion in the intestinal lumen | `BIOCHEMICAL_PARAMETER` |
| blood flow rate to intestinal mucosa | `BLOOD_FLOW_RATE_TO_COMPARTMENT` |
| bile transit rate constant | `PHYSIOLOGICAL_PARAMETER` |
| tubular flow fraction of the glomerular filtration rate | `PHYSIOLOGICAL_PARAMETER` |
| weight of a tissue in the arm vein sampling site | `PHYSIOLOGICAL_PARAMETER` |
| urinary excretion rate (amount of compound per time) | `OUTPUT_PARAMETER` |
| rate of a reaction of an organ (amount of compound per time) | `OUTPUT_PARAMETER` |
| value of a parameter of an organ, read outside of it | `OUTPUT_PARAMETER` |
| amount of the dose given by all routes up to a time | `OUTPUT_PARAMETER` |
| amount of the dose applied from the dose states up to a time | `OUTPUT_PARAMETER` |
| fraction of the dose recovered in urine, feces or breath | `OUTPUT_PARAMETER` |
| volume of a compartment of an organ, read outside of it | `OUTPUT_PARAMETER` |
| amount given by an intravenous infusion up to a time | `OUTPUT_PARAMETER` |
| intestinal absorption rate (amount of compound per time) | `OUTPUT_PARAMETER` |
| intestinal efflux rate into the lumen (amount of compound per time) | `OUTPUT_PARAMETER` |
| fecal excretion rate (amount of compound per time) | `OUTPUT_PARAMETER` |
| amount of compound absorbed from the intestinal lumen | `OUTPUT_PARAMETER` |
| fraction of the oral dose absorbed from the intestinal lumen | `OUTPUT_PARAMETER` |
| amount of the oral dose applied to the intestinal lumen | `OUTPUT_PARAMETER` |
| intramuscular depot compartment | `COMPARTMENT` |
| subcutaneous depot compartment | `COMPARTMENT` |
| rectal depot compartment | `COMPARTMENT` |
| rectal exposure | `ROUTE_OF_EXPOSURE` (`BQB.IS_VERSION_OF`) |
| inhaled depot compartment | `COMPARTMENT` |
| fraction of an inhaled dose which is swallowed | `PHYSIOLOGICAL_PARAMETER` |
| swallowed part of an inhaled dose (mass per time) | `OUTPUT_PARAMETER` |
| loss of an inhaled dose which is neither deposited nor swallowed | none, the terms of other ontologies only |
| application time of a depot dose | `PARAMETER` |
| cumulative amount of a depot dose which is not absorbed | `AMOUNT_OF_COMPOUND_IN_COMPARTMENT` |
| loss of a depot dose at the site of the injection | none, the terms of other ontologies only |
| exhaled air compartment | `EXCRETA_COMPARTMENT` |
| cumulative amount in exhaled air | `AMOUNT_OF_COMPOUND_IN_COMPARTMENT` |
| exhalation rate (amount of compound per time) | `OUTPUT_PARAMETER` (`BQB.IS_VERSION_OF` `EXHALATION`) |
| clearance rate by exhalation | `CLEARANCE_RATE` |
| blood air partition coefficient (blood to air) | `PARTITION_COEFFICIENT` (PBPKO has the inverse, `AIR_BLOOD_PARTITION_COEFFICIENT`) |
| alveolar ventilation rate | `PHYSIOLOGICAL_PARAMETER` |
| carbon dioxide production rate | `PHYSIOLOGICAL_PARAMETER` |
| fraction of the absorbed rectal dose into the portal vein | `PHYSIOLOGICAL_PARAMETER` |
| `CONCENTRATION_IN_HEART` | `CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT` |
| `CONCENTRATION_IN_PANCREAS` | `CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT` |
| `CONCENTRATION_IN_MUSCLE` | `CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT` |
| `CONCENTRATION_IN_BONE` | `CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT` |
| `CONCENTRATION_IN_GONAD` | `CONCENTRATION_OF_COMPOUND_IN_COMPARTMENT` |
| amount of undissolved drug | `AMOUNT_IN_LUMEN` |
| dissolution process | none, the terms of other ontologies only |
| gastrointestinal transit process | none, the terms of other ontologies only |
| conversion in the intestinal lumen | none, the terms of other ontologies only |
| bone compartment | none, the terms of other ontologies only |
| portal vein blood compartment | none, the terms of other ontologies only |

PBPKO is further not registered at identifiers.org, so its terms are written as bioregistry urls.
