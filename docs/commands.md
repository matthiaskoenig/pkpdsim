# Commands

pkpdsim installs nine commands which work with every model package. The model is the first argument of a command, the dotted name of its package; everything after it are the options of the command for that model:

- `run_simulation` creates the models with the factory, runs the simulation experiments and the extra actions of the model.
- `run_fit` fits the parameters of a fit problem, analyses their identifiability, or adopts a finished fit.
- `run_report` writes the report of a fit for stored parameter sets.
- `run_identifiability` analyses the identifiability of a stored parameter set.
- `run_credibility` assesses the contexts of use of a model against its adopted fits.
- `run_sensitivity` runs the sensitivity analyses of a model over the groups of its simulations.
- `run_petab` writes the fit problems of a model as PEtab v2, the training and the validation problem of each, with a README.
- `run_pipeline` runs the pipeline of a model, its commands side by side where they may, timed and logged.
- `pkpd_release` makes the complete release of the repository of a model.

```bash
run_simulation pkdb_models.models.hctz --action simulate --experiments all
run_fit pkdb_models.models.hctz --subset PK --runs 10 --cores 10
run_report pkdb_models.models.hctz --subset PK results/fit/PK_<fit id>/parameters.json
run_identifiability pkdb_models.models.hctz --subset PK results/fit/PK_<fit id>/parameters.json
run_credibility pkdb_models.models.hctz
run_sensitivity pkdb_models.models.hctz
run_petab pkdb_models.models.hctz
run_pipeline pkdb_models.models.hctz
pkpd_release pkdb_models.models.hctz --version 0.8.0 --no-publish
```

A model package registers no commands of its own: the commands are defined once, in pkpdsim, and everything which differs between two models comes from the model object `MODEL` of the package (its actions, fit problems, settings and folders) or from the options of the command line.

## The run layer of sbmlsim

`run_simulation`, `run_fit`, `run_report`, `run_identifiability`, `run_credibility`, `run_sensitivity` and `run_petab` are wrappers of the run layer of sbmlsim, `python -m sbmlsim.run` (see [Analyses, the run layer and simrun](https://matthiaskoenig.github.io/sbmlsim/run/) of sbmlsim, which describes the kinds, the output directory, the records of a run and the exit codes): they keep their options and defaults, translate them into the spec of a kind and run it with `sbmlsim.run.execute` on the model object of the package, the project `<package>:MODEL` (`pkpdsim.cli.project_reference`). A kind runs into an empty output directory and writes the records of the run next to its results: `run.json` (the kind, the versions, the host, the status), `spec.json` (the planned spec), `summary.json` and `progress.jsonl`. A command therefore runs the kind into the folder of its result below the folder it always wrote into. The run writes into a hidden staging directory next to that folder, `.<name>.<id>`, and replaces an earlier result only after it succeeded (the earlier result is renamed aside, the new one renamed into place, the earlier one removed); a run or a plan which fails leaves the earlier result available. Each staged output uses a persistent hidden `.<name>.lock` file next to the result. A concurrent command targeting that result exits with 1 and can be retried after the writer finishes. The next writer restores the sole backup of an interrupted publication if the result is missing and removes abandoned staging directories. A nonempty output must hold a recognizable result of the same kind. An error of the run itself keeps its traceback. A result which is not moved into its place exits with 1 and names the backup if it could not be restored. An output which equals, contains or lies inside an input (the fit records being read, the adopted fits `MODEL.fits_dir`, the factory directory, a build or a dedicated model data directory) is a usage error before anything runs, as is an output which equals or contains the model package. For example, `run_report --name <fit id> -o results/fit results/fit/<fit id>/parameters.json` would write the report to the fit it is reading. A spec which does not plan is a usage error (exit 2), a configuration error of the run itself exits with 1:

| command | kind | output of the run | the spec |
|---------|------|-------------------|----------|
| `run_simulation -a simulate -e misc` | `simulate` | `results/simulation/misc` | `{project, experiments: [misc], figure_formats, uncertainty}` |
| `run_simulation -a factory --rebuild` | `factory` | `results/factory` | `{project}` |
| `run_fit --subset PK` | `fit` | `results/fit/<fit id>` | `{project, subset, opid, repeats, algorithm, seed, studies, timeout, start, record_adopted: true, identifiability, profile, fisher, report: true, mapping_figures}` |
| `run_fit --adopt <fit id>` | `adopt` | a temporary folder, the record copied into `MODEL.fits_dir` | `{project, force}`, the input `fit` the folder of the fit |
| `run_report <parameters.json>` | `report` | `results/report/<name>` | `{project, subset, mapping_figures, group_by}`, the input `fit` the folder of the file |
| `run_report --adopted` | `report` | `results/report/<fit id>` | `{project, subset, adopted: true, mapping_figures}` |
| `run_identifiability <parameters.json>` | `identifiability`, `report` | `results/identifiability/<name>/analysis`, `.../report` | the profile settings, `pids`, `fisher`; the report of the analysis |
| `run_sensitivity` | `sensitivity` | `results/sensitivity` | `{project, analysis, analyses}` |
| `run_petab` | `petab` | `results/petab/<subset>`, once per fit problem | `{project, subset, required_extension, split, unsupported}`, the input `fit` the record of the adopted fit of the subset |
| `run_credibility` | `credibility` | `results/credibility` | `{project, verification, lock, uncertainty, draws, seed, variability, subjects, studies, source_commit}`, the input `record` the file of `--from-json` |

The same run from the command line of sbmlsim, e.g. for a fit:

```bash
python -m sbmlsim.run fit spec.yaml --out results/fit/run --workers 10
```

with `spec.yaml` the spec of the table, `project: pkdb_models.models.hctz:MODEL`, `subset: PK`, `repeats: 10`. The kind `fit` writes the records of the fit into the folder `<fit id>` of its output; `run_fit` moves them up into `results/fit/<fit id>`, so the records, the report and `parameters.json` are where they always were, next to the records of the run. The report of the kind `report` (its folder `report`) and of an adopted fit (`<fit id>`) are moved up the same way; `run_identifiability` writes the report of the analysis into `results/identifiability/<name>` itself, the run of the analysis into `analysis/` and the records of the run of the report into `report/` of it. The kind `credibility` writes its outputs into `credibility/` of its output and the lock of `lock: true` into the output itself; `run_credibility` moves the outputs up into `results/credibility` and the lock into the folder of the model, where the next assessment compares with it.

Three parts use the library of sbmlsim directly instead: `--action factory` builds the models of the package in place (`create_models`), the extra actions write into the results of the model, which are no empty output (they are the `actions` of the project as well, so `python -m sbmlsim.run action` runs them, see [Extra actions](#extra-actions)), and `run_fit --strategy single`, `run_report` of several parameter files and a parameter file without the records of its fit next to it run with `sbmlsim.fit.cli` (`run_fit`, `report_cli`, `identifiability_cli`), which no kind expresses.

## The model argument

The model is given as the dotted name of its package, e.g. `pkdb_models.models.hctz`. The command imports the package and takes its model object `MODEL`, the `PKPDModel` of its `__init__.py` (see [Models and their commands](models.md)). The package has to be importable in the environment the command runs in, i.e. installed, e.g. the checkout of a repository of models with `uv sync` or `pip install -e .`; a console script does not import from the working directory.

The model comes first, since the options of a command depend on the model: the actions of `run_simulation` include the extra actions of the model, and the choices and defaults of the fit commands are its fit problems and its folders. An option before the model is a usage error.

`--help` without a model prints the usage of the command, with a model the options of that model:

```bash
run_fit --help                                  # the usage of the command
run_fit pkdb_models.models.hctz --help          # the options for hctz
```

A model which cannot be resolved stops the command with a usage error and the exit code 2:

| cause | error |
|-------|-------|
| no argument | `the model package is required` |
| an option first | `the model package is the first argument, not '--subset'` |
| not a dotted name, e.g. a path | `'pkdb_models/models/hctz' is no dotted package.` |
| the package or one of its parents is not installed | `The model package 'pkdb_models.models.hctzz' is not found.` |
| no `MODEL` in the package | `The package '...' has no model object MODEL.` |
| `MODEL` is not a `PKPDModel` | `MODEL of the package '...' is no PKPDModel but a ...` |
| `MODEL` of another package, e.g. a module which imports it | `MODEL of the package '...' belongs to the package '...'.` |
| a fit command for a model without fit definitions | `the model 'name' (...) has no fit definitions` |

Any other error of the import of the package, e.g. a module which the model imports and which is not installed, is raised with its traceback, so that a broken model shows where it breaks.

`pkpdsim.cli.resolve_model(package)` is the resolution as a function: it returns the model object or raises `ModelNotFoundError` with the messages of the table.

## run_simulation

`run_simulation` performs one `--action` (`-a`):

- `factory` creates the models with the factory of the model: the SBML, the ODEs and the COMBINE archive, in the package. With `--rebuild` the kind `factory` builds them into `factory` of the results instead and reports the outputs of the factory which differ from the ones of the package; the command then exits with 1.
- `list_experiments` lists the groups and experiments of the registry of the model.
- `simulate` runs the experiments of `--experiments` (required).
- `all` runs the factory, all experiments and every extra action with `in_all`.
- an extra action of the model, see below.

```bash
run_simulation pkdb_models.models.hctz --action factory
run_simulation pkdb_models.models.hctz --action list_experiments
run_simulation pkdb_models.models.hctz --action simulate --experiments "misc,Anderson1961" --open
run_simulation pkdb_models.models.hctz --action all --results-dir /path/to/results --formats svg,png
run_simulation pkdb_models.models.hctz --action simulate --experiments all --workers 4
run_simulation pkdb_models.models.hctz --action simulate --experiments all --uncertainty --draws 100
```

The options:

- `--experiments` (`-e`): comma separated groups and experiments of the registry, e.g. `all`, `misc,Anderson1961`. A single group is written into the folder of the group, any other selection into `custom_selection`, both in the `simulation` folder of the results. A successful run replaces the earlier result. If an experiment fails, the command keeps the earlier report and details the failures in the log. When the folder has no earlier results, the command publishes the failed run's report there. A name which is neither a group nor an experiment is reported and left out, a selection without any experiment exits with 1.
- `--results-dir` (`-r`): the folder of the results, `MODEL.results_dir` by default.
- `--formats` (`-f`): comma separated formats of the figures, the images of the renderer of sbmlsim-core (`svg`, `png`); the formats of the `FigureSettings` of the model by default. The spec of a figure (`json`) is written beside it in any case.
- `--open` (`-o`): opens the report of the simulations in the web browser.
- `--workers` (`-w`): the processes of the run: a number (the kind `simulate` with the experiments in a pool of that many processes, at most one per experiment, every experiment serially in its worker, a single experiment with its scans in the pool), `model` (the default of a model and of the option: the kind with a worker per four experiments, at most one per CPU, serially below, every experiment with its scans serially in its worker) or `auto` (sbmlsim's choice: a worker per four experiments, or the scans in a pool of every CPU when one has 256 points or more; the kind resolves its workers, so `auto` runs the experiments with `Project.run_experiments` of sbmlsim itself, without the records of a run); an extra action gets the number, 1 for `model` (`pkpdsim.model.RUN_WORKERS`) and `None` for `auto`, see [Models and their commands](models.md).
- `--rebuild`: the factory of `factory` and `all` builds into the results and compares, see above.
- `--uncertainty` (`-u`) with `--draws` (100), `--seed` (1234) and `--quantiles` (0.05 0.95): runs the experiments over draws of the fitted parameters of the model and draws the curves of the simulations as bands, into the folder `simulation_uncertainty` of the results, see [Uncertainty of the fitted parameters](uncertainty.md).

A run which fails is not the end of the command. An experiment which cannot be initialized or whose figure fails is reported, the other experiments run, the report and the figures are written, and the command then runs its remaining actions, prints every failure and exits with 1.

A model without experiments (`experiments=None`) offers only `--action factory`, `--action all` (which runs only the factory and the extra actions with `in_all`) and its extra actions, and none of the options of the experiments; `simulate` and `list_experiments` are a usage error for it.

### Extra actions

A model adds actions of its own with `ExtraAction` and their options with `extra_arguments` of the model object (see [Models and their commands](models.md#commands)), e.g. analyses which are not simulation experiments:

```bash
run_simulation pkdb_models.models.glimepiride --action analyze_cyp2c9
```

`run_simulation` calls an extra action as before, with the folder of the results. The extra actions are also the `actions` of the project of the model (`pkpdsim.model.ExtraActionFunction`), which the kind `action` of sbmlsim runs into its output, `python -m sbmlsim.run action spec.yaml --out DIR` with the spec `{project: <package>:MODEL, name: analyze_cyp2c9, arguments: {analyses: pk}}`: the arguments are the options of the action over their defaults, `options.n_workers` the processes of the run and `options.uncertainty` `None`.

An extra action gets the options of the command line, the settings of the simulator of the run as `options.simulator` (the `SimulatorSettings` of the model), the processes of `--workers` as `options.n_workers` and the settings of `--uncertainty` as `options.uncertainty` (`None` without). An action which simulates passes them on, `model.run_experiments(..., simulator=options.simulator, n_workers=options.n_workers)` or `options.simulator.simulator(options.n_workers)` (`sbmlsim.project.SimulatorSettings.simulator`) for a runner of its own, otherwise `--workers` does not reach it. An option of the model named `--simulator` or `--n-workers`, or `--uncertainty` for a model without experiments, is refused with a `ValueError` before the action runs, because it would be replaced.

## run_fit

`run_fit` fits the parameters of a fit problem of the model (`--subset`, the first fit definition by default) and, with `--identifiability`, analyses the identifiability of the fitted parameters: the profile likelihood of every fitted parameter and the Fisher information around the best parameter set, which end up in the identifiability section of the report of the fit. The analysis is the default of a model with `fit_identifiability`, which `--no-identifiability` skips.

```bash
run_fit pkdb_models.models.hctz --subset PK --runs 10 --cores 10 --max-points 30
run_fit pkdb_models.models.hctz --subset PK --method DE --strategy SINGLE
run_fit pkdb_models.models.hctz --adopt PK_<fit id>
run_fit pkdb_models.models.inulin --subset PK --runs 1 --start profile_point.json
```

The options of the fit are those of sbmlsim (`sbmlsim.fit.cli.fit_cli`): `--subset` (`-x`), `--name` (`-n`, the name of the reports of `--strategy SINGLE`; ignored with a warning otherwise, the report of a fit is in the folder of its id), `--runs` (`-r`), `--cores` (`-c`), `--seed` (`-s`), `--method` (`-m`, `LSQ` least squares with latin hypercube starts or `DE` differential evolution), `--strategy` (`-t`, `ALL` the experiments together or `SINGLE` every experiment on its own), `--experiments` (`-e`), `--timeout`, `--start`, `--no-mapping-figures` and `--output_dir` (`-o`, the `fit` folder of the results by default). The options of the identifiability are `--parameter` (`-p`, repeatable), `--alpha` (`-a`), `--df`, `--max-points`, `--no-reoptimize` and `--no-fisher`.

Least squares starts every run from a sample of the bounds of the parameters (log-uniform latin hypercube sampling, `OptimizationProblem.start_values` of sbmlsim); the start value of a parameter (`FitParameter.start_value`) is neither the first start nor the center of the samples, it is used only for a parameter with an infinite bound, which is not sampled. `--start` starts least squares from a given point instead, e.g. a point of a profile likelihood below the cost of the fit: a json file of the values by parameter id in the units of the fit parameters (`{"kslow_inu": 0.002}`), or the id of a fit, an adopted fit of the model (`MODEL.fits_dir`) or else a finished fit in the output folder, whose best parameters are converted into the units of the fit parameters. The point replaces the start values of the parameters it gives (`sbmlsim.fit.project_fits.start_point`, `with_start`, on copies of the parameters), and every run starts from the start values (the sampling `START` of sbmlsim), so a fit with `--start` has one run (`--runs 1`); a parameter which the start does not give starts from its start value, a parameter of the file which is not fitted, a value which is no number or outside of the bounds, `--runs` other than 1 and differential evolution, which draws its population from the bounds, are usage errors.

The fit is the likelihood with the log-normal error model of `default_fit_settings` (`PK_ERROR_MODEL`) unless the fit definition takes least squares (`objective=ObjectiveType.LEAST_SQUARES`): the fit estimates the relative error `s_g` of every observed quantity next to the parameters (`sigma_s__<quantity>`), `--identifiability` profiles them as well (`run_identifiability` of stored parameters as well), and the rows of data <= 0 and the rows before the first dose (at the start of the simulation, where the model is 0 for every value of the parameters, as a drug before its dose; a baseline, a dose into the observed compartment at the start and the trough before the last dose of a multiple dosing are kept) are left out with a log line. An `s_g` starts from the start of the error model, also with `--start`; a start file which gives one is a usage error.

The fit runs the kind `fit` (`--strategy ALL`, the default) into `results/fit/<fit id>`: the repeats in `runs/`, `optimization_result.json`, `parameters.json`, `fits.tsv`, with `--identifiability` `identifiability.json` and `fisher.json`, the report and the records of the run. A fit which fails keeps the records it wrote in its folder, so a later `--start <fit id>` finds them. The plan of the kind refuses a fit whose bounds let a remainder of a model become negative, an invalid start and an unknown study before anything runs, a usage error with the exit code 2. The report of the fit carries the title of the model (`PKPDModel.title`), the description of the fit (`FitDefinition.description`) and of its parameters (`FitParameter.description`), and a note on the adopted fits of the other subsets of the model, whose parameters were fixed at their fitted values. The provenance of the fit records `start` and `fixed_fits` (the ids of the fixed adopted fits), the start values of the parameters and the fixed values, i.e. the values of the parameters of the fixed adopted fits which the fit does not optimize itself; the options of the command are the spec of the run, `spec.json`. A fit of `--strategy SINGLE` records the arguments of the command (`subset`, `runs`, `cores`, `method`, `command`, `start` and `fixed_fits`) as before.

`--cross-validation <fit id>` cross-validates an adopted fit instead of fitting: a refit per training study without it, stored in the record of the fit, see [Cross-validation](credibility.md#cross-validation). `--adopt <fit id>` checks that `<fit id>` is the id of a fit with its `parameters.json` in the output folder, runs the kind `adopt` on it into a temporary folder, which checks the fit and writes its record, and copies the record into the adopted fits of the model (`MODEL.fits_dir`) instead of fitting, `--force` replaces an adopted record of the same id, `--dry-run` stops before the copy, so the fit passed every check of the adoption and nothing is adopted; the id then goes into `fits` of the model object, see [Uncertainty of the fitted parameters](uncertainty.md).

## run_report and run_identifiability

For the combined [model report](reports.md), use `run_report PACKAGE --model`.
This mode combines SBML, experiment records, fits and optional interaction
studies. Run `run_report PACKAGE --model --help` for its inputs.

Both work on the `parameters.json` of an earlier fit, the kinds `report` and `identifiability` with the records of the fit next to it as the input `fit` (several parameter files of `run_report`, or a file of another name, with `sbmlsim.fit.cli.report_cli` and `identifiability_cli`):

```bash
run_report pkdb_models.models.hctz --subset PK results/fit/PK_<fit id>/parameters.json
run_identifiability pkdb_models.models.hctz --subset PK --max-points 30 results/fit/PK_<fit id>/parameters.json
```

`run_report` writes the report of the fit problem for one or more files of parameter sets, `run_identifiability` the profile likelihood and the Fisher information of the first parameter set of a file. `--subset` is the fit problem, `--output_dir` the folder of the reports and `--name` the folder of the report in it, `report` and `identifiability` by default.

The report of `run_report` has the context of the model as the report of `run_fit` has it: the title of the model, the description of the fit and of its parameters and the note on the fixed adopted fits, which are the fits the provenance of the record next to the first file names, not the adopted fits of the model now (a record without provenance names none).

`run_report <package> --adopted` writes the report of every adopted fit of the model (`MODEL.fits`) instead, each from its record in `MODEL.fits_dir`, without a parameters file and without running a fit:

```bash
run_report pkdb_models.models.hctz --adopted
```

Every fit has a report of its own in `MODEL.report_dir/<fit id>` (`--output_dir` replaces `MODEL.report_dir`). It is the report which `run_report <package> --subset <subset> --name <fit id> <record>/parameters.json` writes for the record: the complete report of sbmlsim with the title of the model, the description of the fit and its parameters, the adopted fits whose parameters were fixed as the provenance of the record names them, and the provenance of the record (a record without it states that it was not recorded and names no fixed fits). The subset of a fit is the part of its id before the date, `PK` for `PK_20261016_185018__3efe3`, and must have a fit definition. There is no report which merges the fits of a model.

## run_credibility

Assesses the contexts of use a model declares (`PKPDModel.credibility`, see [Context of use and credibility](credibility.md)) against its adopted fits. The adopted fits are evaluated on the current model and data, the kinds of their mappings are those of their records; the command needs a declaration and at least one adopted fit:

```bash
run_credibility pkdb_models.models.hctz
run_credibility pkdb_models.models.hctz --output_dir results/credibility
run_credibility pkdb_models.models.hctz --no-verification
run_credibility pkdb_models.models.hctz --uncertainty --draws 128
run_credibility pkdb_models.models.hctz --variability --subjects 64
run_credibility pkdb_models.models.hctz --from-json results/credibility/credibility.json
```

It writes `credibility.json` (the assessment), `contexts.tsv`, `evidence.tsv`, `domain.tsv`, `quantities.tsv`, `ratios.tsv`, `temporal.tsv`, `studies.tsv`, `inputs.tsv`, `input_ranges.tsv`, `cross_validation.tsv`, `uncertainty.tsv`, `uncertainty_quantities.tsv`, `uncertainty_sensitivity.tsv`, `variability.tsv`, `variability_quantities.tsv`, `vpc.tsv`, `verification.tsv`, `battery.tsv`, `fates.tsv` and the report `index.html` into `MODEL.credibility_dir` (`results/credibility`), next to the records of the run of the kind `credibility` (see [The run layer of sbmlsim](#the-run-layer-of-sbmlsim)), and prints a table of the contexts of use with their verdicts, the role of the evidence which decided them (decided on: calibration for a description, C1, else validation) and the evaluable points with their minimum (`evaluable/minimum`), and how many of them are verified. The decisive predictions are verified (the fits evaluated again with tightened tolerances and with a second integration method, and the builds checked, see [Verification](https://matthiaskoenig.github.io/sbmlsim/credibility/#verification)) and the builds run the battery of their checks (mass balance, non-negativity, zero dose, steady state, superposition, plausibility and rebuild, the battery of sbmlsim with the PK battery of pkpdsim, see [Battery of the builds](credibility.md#battery-of-the-builds)); `--no-verification` skips both, the factors of the verification are then not assessed. `--uncertainty` propagates the parameter uncertainty of the adopted fits to the decisive predictions: every fit is evaluated at `--draws` draws of its parameters (128 by default, with the seed `--seed`, 1234), which costs as many evaluations of every fit, and the factor model inputs is assessed (see [Parameter uncertainty](https://matthiaskoenig.github.io/sbmlsim/credibility/#parameter-uncertainty)); `--draws` or `--seed` without `--uncertainty` and fewer than two draws are usage errors. `--variability` checks the decisive points with the variability of the subjects the declaration has (`Credibility.variability`): every fit is evaluated for `--subjects` subjects (64 by default) at every parameter vector, the adopted one or the draws of `--uncertainty`, with a variability between the studies in `--studies` studies (16 by default) of `--subjects` subjects each, and the coverage of the bands of the predictive check is recorded (see [Variability and the predictive check](https://matthiaskoenig.github.io/sbmlsim/credibility/#variability-and-the-predictive-check)); `--subjects` or `--studies` without `--variability`, fewer than two subjects, no study and `--variability` with `--from-json` are usage errors, a declaration without a variability is an error. `--output_dir` (`-o`) replaces the directory; the same input and data directory protections as the other staged commands apply. `--from-json` writes the outputs again from a written `credibility.json` without evaluating the fits. `--lock` writes the lock of the evidence (`credibility.lock.json` in the folder of the model) instead of comparing the evidence with it; an evidence which differs from an existing lock is an error (see [Locked splits](https://matthiaskoenig.github.io/sbmlsim/credibility/#locked-splits)). `--source-commit SHA` records the commit of the source repository in the provenance instead of the commit of the working directory, with the dirty state unknown; `pkpd_release` passes it, since it runs the assessment in the release repository. Without it the provenance is the commit of the repository of the model and whether the folder of the model has changes. A directory that holds a `credibility.json` is replaced, so no file of an earlier assessment survives (e.g. of a context of use that was removed); a non-empty directory without one is refused and left as it is. An error of the declaration, of the evidence (a validation on fitted data, an evidence without a point), of the records (a split that differs from the kinds the adopted fits recorded, a record without the kinds of its mappings), of a `credibility.json` that is no assessment or of the directory is printed and ends the command with exit code 1. `--no-verification`, `--lock`, `--uncertainty`, `--variability` or `--source-commit` with `--from-json` is a usage error (exit code 2), and so are settings of the uncertainty or the variability which the kind refuses.

## run_sensitivity

Runs a sensitivity analysis of the model over the groups of its simulations: a `SensitivityRunner` of `sbmlsim.sensitivity.runner` which the model object declares by its name in `sensitivities`, the runner itself or a reference to it (see [Sensitivity analysis](https://matthiaskoenig.github.io/sbmlsim/sensitivity/) of sbmlsim):

```python
# not executed
MODEL = PKPDModel(
    ...,
    sensitivities={"sensitivity": ".sensitivity.sensitivity_analysis:SENSITIVITY"},
)
```

```bash
run_sensitivity pkdb_models.models.hctz                        # the default analyses of the runner
run_sensitivity pkdb_models.models.hctz sampling --workers 8   # one analysis on 8 processes
run_sensitivity pkdb_models.models.hctz --list                 # the analyses and the default ones
```

The analyses are the names of the analyses of the runner (`analyses`), its `default` without one; an analysis the runner does not have is a usage error. `--name` (`-n`) selects the runner of a model which declares several, the only one or the one named `sensitivity` without it. The command runs the kind `sensitivity` of the run layer into `results/<name>` (`--output_dir` replaces it): the table of the parameters (`parameters.tsv`) and a folder per analysis with its tables and figures, next to the records of the run. `--workers` (`-w`) is the number of processes of the pool of the simulations; sbmlsim chooses without, every CPU for a large design.

## run_petab

Writes the fit problems of the model as problems of [PEtab v2](https://petab.readthedocs.io), the exchange format of parameter estimation problems, with the kind `petab` of the run layer (see [PEtab](https://matthiaskoenig.github.io/sbmlsim/petab/) of sbmlsim):

```bash
run_petab pkdb_models.models.hctz                              # every fit problem
run_petab pkdb_models.models.hctz --subset PK                  # one fit problem
run_petab pkdb_models.models.hctz --portable -o /tmp/petab     # for other tools
```

Every fit problem of the model (or those of `--subset`, repeatable) is written into `results/petab/<subset>` (`--output_dir` replaces `results/petab`) as two problems, next to the records of its run:

- `training/problem.yaml`: the training data, the data the fit optimizes, with the parameters to estimate,
- `validation/problem.yaml`: the validation data at the values of the fit, the parameters not estimated (`estimate=false`), the problem the fit is evaluated with. A fit problem without validation data has no validation problem.

The values are the ones of the adopted fit of the subset (`MODEL.fits`, its record in `MODEL.fits_dir` is the input `fit` of the run); a fit problem without an adopted fit is written at the start values of its parameters, which the command prints and the README says. The outliers are in neither problem and the excluded data is no part of the fit.

Each problem has a `README.md`: the fit and the values it starts from, its settings and parameters, the files, the data which is written and the data which is not by name (the other kind in the other problem, the outliers, the excluded data and the mappings PEtab cannot express), every gap between the fit and PEtab v2 with what it means for a tool other than sbmlsim, the measurements at the time of a change and how the problem is read back with `sbmlsim.fit.petab_v2.from_petab`. A fit mapping which PEtab cannot express, e.g. a PK parameter of a simulation or the points of a scan, is left out of the problem and named in its README (`--unsupported skip`, the default), so the fit problems of every model are written; `--unsupported raise` fails instead. `--portable` writes the extension `sbmlsim` as not required, for tools which fit the problem with the objective of PEtab; `--no-split` writes the one problem of every kind of data, `<subset>/problem.yaml`, whose extension says the kind of every mapping.

## run_pipeline

The analysis of a model is a set of these commands: the experiments, their bands over the draws of the fitted parameters, the sensitivity analyses, the credibility, the refits of the adopted fits, the check of the factory. Which of them a model runs, with which options and on how much of the machine differs between models, so a model package declares its pipeline (`pkpdsim.pipeline.Pipeline`, `PIPELINE` in its `pipeline.py`) and its model object references it, `pipeline=".pipeline:PIPELINE"`:

```python
# not executed
from pkpdsim.pipeline import Pipeline, Step

PIPELINE = Pipeline(
    description="The complete analysis of the model from its adopted fits.",
    steps=(
        Step("factory", "run_simulation", ("--action", "factory"), cores=1),
        Step(
            "fit_PK",
            "run_fit",
            ("--subset", "PK", "--cores", "{cores}", "-o", "{results}/fit"),
            after=("factory",),
            cores=10,
            memory_gb=1,
        ),
        Step(
            "simulate",
            "run_simulation",
            ("--action", "simulate", "--experiments", "all", "-r", "{results}"),
            after=("factory",),
            cores=4,
            memory_gb=6,
        ),
        Step(
            "sensitivity",
            "run_sensitivity",
            ("--workers", "{cores}", "-o", "{results}/sensitivity"),
            after=("factory",),
            cores=6,
            memory_gb=1,
        ),
        Step(
            "credibility",
            "run_credibility",
            ("--uncertainty", "-o", "{results}/credibility"),
            after=("factory",),
        ),
    ),
)
```

The factory builds the models of the package, which the other steps read, so they run after it; then the fit, the experiments and the sensitivity analysis run side by side on 20 cores, and the credibility, which declares no cores, runs alone when they ended.

```bash
run_pipeline pkdb_models.models.hctz --list                  # the steps, their command lines and their needs
run_pipeline pkdb_models.models.hctz                         # every step
run_pipeline pkdb_models.models.hctz --cores 12 --skip fit_PK
run_pipeline pkdb_models.models.hctz --jobs 1                # one step at a time, to time the steps alone
run_pipeline pkdb_models.models.hctz --from credibility      # continue a run which failed
run_pipeline pkdb_models.models.hctz -r /scratch/hctz        # the results elsewhere
```

A step is a command of pkpdsim with its arguments after the model package. `{cores}` in an argument is the cores of the step and `{results}` the results (`--results-dir`, `-r`, the results of the model by default); a pipeline whose steps write below `{results}` and run their pools on `{cores}` states where it parallelizes and lets the machine decide how wide. `--steps` and `--skip` (comma separated names) and `--from` select the steps, `--list` prints them with their command lines and their needs.

Every step runs in a process of its own (`python -m pkpdsim.cli <command> <package> ...`), so a step which fails or runs out of memory leaves the runner and the results of the other steps intact. A command parallelizes internally (the runs of a fit and the scans of its profiles, the experiments of a simulation, the points of a sensitivity design), but rarely over the whole machine all the time: it has serial phases, and a pool waits for its longest task. So the runner starts a step as soon as its steps `after` ended and its cores and its memory fit into what the running steps leave of the budget, `--cores` (`-c`, the CPUs available to the process by default) and `--memory` (in GB, the memory available at the start by default, `MemAvailable` on linux):

- `cores` of a step is the cores it is given: `{cores}` of its arguments and the CPUs its processes see (`PYTHON_CPU_COUNT`, so a pool which sizes itself by the CPUs takes these and not the machine), and the running steps are given no more cores than the run has: pools which together ask for more processes than there are CPUs slow the step which takes longest, and with it the run. A step without `cores` is given the whole budget and runs alone, so a pipeline which declares no `cores` runs its steps one after the other in their order. Running steps side by side is a declaration of the pipeline, since only the pipeline knows how much of the machine a step uses: the cores a step used on average in `timings.tsv` tell. A step with more cores than the budget is given the budget, so a pipeline tuned on a large machine runs on a small one, its large steps alone.
- `memory_gb` of a step is its peak memory, an estimate (the peak memory of a step in `timings.tsv`), which the running steps do not exceed together.
- `after` of a step is the steps whose output it reads, declared before it: it starts after they ended and is skipped if one of them failed. A step without `after` reads the output of no other step; a step `after` which does not run (`--skip`, `--from`) counts as ended, its output is the one of an earlier run.

A step whose needs exceed the budget runs when no other step runs, so every pipeline runs on every machine. The steps start in their order, and a step which fits starts before an earlier one which does not, so the longest steps first is the order which packs the machine best. `--jobs` (`-j`) bounds the steps which run at the same time; `--jobs 1` runs one step at a time, each on the cores it is given, which times the steps alone.

After a step failed no other step starts and the running steps end; with `--keep-going` (`-k`) the steps run which do not run after the failed one, and the steps after it are skipped. The command exits with 1 if a step failed. Ctrl-C (or `SIGTERM`, `SIGHUP`) stops the running steps: each step is a process group of its own, which gets the interrupt and, after 10 s, the kill, so the pools of the steps end as well; the command exits with 130. The console shows a table of the steps with their status, time, the cores they used of the cores they were given, their peak memory and the last line of progress of the running steps (a line every 30 s, the steps run with `--progress log`), and the wall clock of the run against the sum of the times of the steps. A run writes into `pipeline/<time>/` of the results (`--output_dir` replaces `pipeline`): the output of every step in `logs/<nn>_<step>.log`, `timings.tsv` (per step in the order of the pipeline the status, the exit code, the start in the run, the wall time, the CPU time of its processes and of every process they started, the CPU time of the jobs of Slurm it submitted (`slurm_cpu_s`, from `sacct`: a pipeline which runs with `SBMLSIM_EXECUTOR=slurm` submits the analyses of its steps as jobs, see [The executor of `execute`](https://matthiaskoenig.github.io/sbmlsim/run/#the-executor-of-execute)), the cores it was given and the cores it used on average, and the peak memory of its processes, sampled every second; the CPU time and the memory are of the processes of the step alone, also beside other steps; Windows has neither `os.wait4` nor `/proc`, so there they are 0) and `pipeline.json` (the command lines and the needs of the steps, the versions of the packages, the machine and the budget, the wall clock of the run and the sum of the times of the steps), written again after every step.

## pkpd_release

`pkpd_release` makes the complete release of the repository of a model (`hctz-model`) from its package with the release of sbmlsim: the build (the kind `release` of the run layer of sbmlsim: export, models, simulations, fit reports, credibility, release notes, docs) into a clone of the release repository in an output, then the publishing (commit, tag, push, Docker image and GitHub release). `--no-publish` stops before the commit, so the build can be reviewed; a later run without the flag publishes the reviewed build:

```bash
pkpd_release pkdb_models.models.hctz --version 0.8.0 --no-publish
pkpd_release pkdb_models.models.hctz --version 0.8.0
pkpd_release pkdb_models.models.hctz --version 0.8.0 --repo ../hctz-model
```

`--repo` is the checkout of the release repository (by default a sibling of the monorepo named like the repository), which the build clones and only reads (the repository on GitHub is cloned when the checkout is missing) and which publishing fast-forwards to the release, `--out` the output of the build (by default `<repo>-release-<version>` next to the checkout, the release repository in its folder `repository`), `--pkpdsim-path` a local pkpdsim for a run with `--no-publish`, `--workers` the workers of the simulations. A refused check or a failed step ends the command with exit code 1 and the reason. The release metadata of a model, the one-time setup and the steps are in [Release of a model repository](release.md).

## The progress of a command

`--progress MODE` anywhere after the model package says how the progress of the runs of a command is shown, where `MODE` is `auto` (the default), `bar`, `log` or `none`:

```bash
run_fit pkdb_models.models.hctz --progress bar --subset PK
run_simulation pkdb_models.models.hctz --progress log --action simulate --experiments all
```

`auto` draws the nested bars of [rich](https://rich.readthedocs.io) at a terminal and writes a line of the log every 30 s otherwise, so a command in a pipe, in a file or in a job says where it is without filling the output; `bar` and `log` choose one of them and `none` shows nothing. The option sets `SBMLSIM_PROGRESS`, which every run of the command and every process it starts reads (`sbmlsim.progress.resolve`), so the setting also reaches the units of a split run.

What reports its progress is the work of sbmlsim (`sbmlsim.progress`): the experiments of a simulation, the points of a scan, the runs of a fit with the points of their jacobians, the points of the jacobian of a Fisher information, the scans of an identifiability and the figures of a report. An sbmlsim without that module ignores the option. Every mode writes a `progress` event into the `progress.jsonl` of the run, with the count, the estimate of the time which is left and the cores, the CPU and the memory the run uses, so a tool outside the command can follow it:

```
experiments 12/70 [00:01:20<00:00:07] cores 16/24 cpu 1480% mem 12.4 GB, machine 18.3/31.0 GB
```

## Running on Slurm

`--slurm` anywhere after the model package submits the command as one job of a Slurm cluster, which runs the command and its analyses on its own CPUs (`sbmlsim.run.slurm.submit_command`, see [Slurm](https://matthiaskoenig.github.io/sbmlsim/run/#slurm)), and a fit as a job of its own size:

```bash
run_fit pkdb_models.models.hctz --slurm --subset PK --runs 48
run_fit pkdb_models.models.hctz --slurm --all-subsets
run_pipeline pkdb_models.models.hctz --slurm
```

The job runs `python -m pkpdsim.cli <command> <package> ...` without `--slurm` and with `SBMLSIM_EXECUTOR=local`, in the directory it was submitted from: the analyses of the command run in its processes, the steps of a pipeline side by side on its CPUs. A short job of a few CPUs starts in the gaps of a cluster whose nodes are taken, which the scheduler keeps free for a later job (backfill), where a job which submits its analyses as array jobs and waits for them would hold its CPUs and wait in the queue at every stage. A command has `command_cpus` CPUs (16 by default) and the time limit of the role `command` of the settings, a fit of `run_fit` the size of the fit (`sbmlsim.run.slurm.fit_job`): a CPU per start or per scan of its profiles (two per profiled parameter), whichever are more, at most `command_cpus` and the CPUs of a node of the partition (`sinfo`), or `--cores` when it is given, and a time limit from the durations of the starts and of the profiles of the newest fit of its problem, its adopted fit (`MODEL.fits`) or a finished fit of the whole problem in the output folder (of the same `--method`, without `--experiments`, `--start` and `--timeout`, its `spec.json`, so a short trial does not shorten the limit), twice the estimate, at least 15 minutes and at most the limit of the partition, so the limit follows the time the fits take on the cluster once one ran there, and for a fit which profiles the newest fit with profiles; a problem without such a fit, a newest fit whose optimizer ran in python (the fits before the engine of sbmlsim-core, which took many times as long) and a fit of `--strategy SINGLE` have the time limit of the role `command`. The job runs the fit with `--subset` and `--cores` of its size and the arguments as they are given, so `run_fit --slurm` takes no abbreviation of an option, which would mean in the job what the arguments do not say. `--cross-validation` of an adopted fit is a job of `command_cpus` CPUs and the time limit `command`. `--all-subsets` fits every problem of the model, each as a fit of its own: with `--slurm` a job per problem, without one after the other, until a fit fails; an option of one problem (`--experiments`, `--parameter`, `--start`, `--name`) does not go with it, and neither does `--adopt`, nor `--adopt` with `--slurm`: a fit is adopted in the checkout of the model.

The command prints the id, the CPUs and the time limit of every job and returns, and names the jobs which were submitted when a later `sbatch` fails (exit 1); `--progress` reaches the job as an argument; the logs are in `slurm/` of the results of the model, `pkpdsim-<command>-<model>[-<subset>|-cv-<subset>]-<job id>.out`, the records of a fit in `results/fit/<fit id>` as on any machine. The checkout, its environment and the results have to be on a file system the nodes share. The partition, the memory per CPU and the default time limits are the settings of the user, `~/.config/sbmlsim/slurm.toml` or `$SBMLSIM_SLURM_CONFIG`. `--slurm` and `--profile` do not go together.

A fit which ran on the cluster is adopted where the model is changed: its records are copied into the output folder of the checkout, `--adopt <fit id> --dry-run` runs every check of the adoption and adopts nothing, and `--adopt <fit id>` adopts it:

```bash
rsync -a cluster:/path/to/checkout/pkdb_models/models/hctz/results/fit/PK_<fit id> pkdb_models/models/hctz/results/fit/
run_fit pkdb_models.models.hctz --adopt PK_<fit id> --dry-run
run_fit pkdb_models.models.hctz --adopt PK_<fit id>
```

## Profiling a command

`--profile` anywhere after the model package runs a command under the statistical sampling profiler of python 3.15 (`profiling.sampling`, [PEP 799](https://peps.python.org/pep-0799/)), which samples the stack of the command from a process of its own, so the command runs at nearly its normal speed:

```bash
run_simulation pkdb_models.models.hctz --profile --action simulate --experiments all
run_fit pkdb_models.models.hctz --profile --subset PK
```

The profiler is the one of sbmlsim (`sbmlsim.run.profiling.run_profiled`, `--profile` of `python -m sbmlsim.run`), which runs `python -m pkpdsim.cli`. The profile is written into `profiling/<command>_<time>/` of the results of the model: `flamegraph.html` (the interactive flame graph), `heatmap/` (the sampled lines of the source code), `profile.pstats` (the statistics of the functions, for `pstats` and its viewers), `summary.txt` (the functions with the most time) and `profile.bin` (the samples; `python -m profiling.sampling replay --diff-flamegraph old/profile.bin new/profile.bin` compares two profiles). The command keeps its exit code. With an older python `--profile` is a usage error and the command does not run. The profiler runs the command as `python -m pkpdsim.cli <command> <package> ...`, which works without the profiler as well. A command which runs its simulations in a pool of processes (`--workers`) is profiled in its main process only.

## The folders of the results

Every command writes into the folders of the model object unless an option names another one; the results are not tracked, the adopted fits are:

- `run_simulation`: `MODEL.simulation_dir` (`results/simulation`), with `--uncertainty` `MODEL.uncertainty_dir` (`results/simulation_uncertainty`), `--rebuild` `results/factory`; `--results-dir` replaces `results`.
- `run_fit`: `MODEL.fit_dir` (`results/fit/<fit id>`), `--output_dir` replaces it.
- `run_fit --adopt`: `MODEL.fits_dir` (`fits` next to the output of the factory).
- `run_report`: `MODEL.report_dir` (`results/report/report`, `--name` names the last folder), `--output_dir` replaces it; with `--adopted` one folder per adopted fit below it.
- `run_identifiability`: `MODEL.identifiability_dir` (`results/identifiability/identifiability`, `--name` names the last folder), `--output_dir` replaces it.
- `run_credibility`: `MODEL.credibility_dir` (`results/credibility`), `--output_dir` replaces it.
- `run_sensitivity`: `results/<name>` (`results/sensitivity`), `--output_dir` replaces it.
- `run_petab`: `results/petab/<subset>`, `--output_dir` replaces `results/petab`.
- `run_pipeline`: `results/pipeline/<time>`, `--output_dir` replaces `results/pipeline`; its steps write where their arguments say.

`results` is `MODEL.results_dir`, the folder `results` of the model package unless the model object sets `results_path`; so every result stays in the folder of its model.

## A model package of its own

Since the commands come from pkpdsim, a model which is packaged on its own needs no `[project.scripts]`: it depends on pkpdsim and defines its model object, and once it is installed the commands run it by the name of its package:

```bash
pip install -e .                                # the package hctz_model with MODEL
run_simulation hctz_model --action simulate --experiments all
run_fit hctz_model --subset PK
```

## From python

The commands are functions of a model object as well, which take the arguments after the model: `run_command(model, args)`, `fit_command` (which returns the folder of every fit by its id), `report_command` and `identifiability_command` of `pkpdsim.cli`. The model is the model object `MODEL` of its package, which the run layer loads by its reference; a copy of it with other fields is a `ValueError`. The console scripts are `run_simulation_main(argv)`, `run_fit_main`, `run_report_main` and `run_identifiability_main`, which take the model package first. In a script or the `__main__` block of an experiment `MODEL.run_experiments` runs experiments directly:

```python
# not executed
from pkdb_models.models.hctz import MODEL
from pkdb_models.models.hctz.experiments.studies import Anderson1961

MODEL.run_experiments(Anderson1961, output_dir=Anderson1961.__name__)
```
