# Model reports and library review

A model report brings the SBML equations, assumptions, interventions, study sources, parameter estimation, evaluation and outstanding questions into a single document. Both the interactive HTML and the printable Typst edition use the same `sbmlsim.report` document and the native figures. Open `index.html` locally. Keep the entire folder together when moving a report.

When collecting `drug_flat.xml`, the report looks for `drug_body.svg` and `drug.svg` beside the SBML file. It opens with the available diagrams in that order. Use the tabs to switch views or open a full-size SVG. To supply different figures, set `evidence.overviews` to a list of `(caption, Path)` pairs before writing. Keep the diagrams and logo files with the Typst source when recompiling.

Simulation figures follow the diagrams. Keep a native `figure/1` JSON specification next to each SVG for offline point readouts, curve selection and legend toggles. The HTML report supports search and enlargement. Fit diagnostics appear separately. Older calibration archives with SVG layers support panel and series selection without inferring data values from coordinates. Use `related` in `write_report` to link companion HTML reports by relative path.

The methods section describes the metrics and records library versions in the report environment. A local source build carries a fingerprint after `+local.`. For archived simulations and fits, check the original run metadata to determine which versions produced the results.

## Report one model

Run these commands in an environment containing the model package. Install `pkpdsim[pdf]` for PDF compilation. With the base package, use `--no-pdf` for HTML and Typst, or pass `pdf=False` to both Python writers.

```bash
run_simulation pkdb_models.models.hctz -a all
run_report pkdb_models.models.hctz --model
```

By default the command reads the package's adopted fits and the completed `all` simulation report if available. A package without a simulation report lists its registered experiments. Use `--simulations DIR` to read another experiment directory. Supply `--fit DIR` once per completed fit to replace the default selection. Use `--ddi DIR` for each [paired result](ddi.md) involving this drug. No fitting or simulation takes place during publication.

The destination defaults to `MODEL.report_dir / "model"`. Set its parent with `-o` and its last component with `--name`. The command stages the result before replacing a previous model report. Use `--no-pdf` to skip compilation and retain the Typst source. To recompile from the report directory, run `typst compile report.typ`.

The downloads include the SBML with its SHA-256 digest in `summary.json`, available parameter and uncertainty records, experiment specifications and tables. Large protocols use gzip. Only load trusted local study and figure files. Check study permissions and the contents of source records before sharing.

## Compare models

The following example illustrates how to add a custom evaluation, with fictional numbers. For real model packages, start with `evidence = collect(MODEL)` from `pkpdsim.report` and add domain-specific sections before writing. Each table needs a distinct label.

```python
from pathlib import Path
from sbmlsim.report.document import p
from pkpdsim.report import Evidence, Score, Task, write_index, write_report

root = Path("review")
evidence = Evidence("example", "Example model", "Exploratory")
evidence.section("Protocol", p("Illustration of the reporting interface."))
evidence.scores.append(Score("analysis-1", "test", 20, 1.4, 0.9))
evidence.todos.append(Task("Review sampling windows.", "Study review", "P1"))
folder = write_report(evidence, root / evidence.name, library=True)
write_index(root, [folder])
```

Pass a list of immediate child report folders to `write_index`. It reads their versioned `summary.json` records. The library provides HTML, Typst, PDF, `library.json` and `todos.tsv`. An optional `appendix` of document sections can add cross-model tables, and `downloads` maps titles to files in the library root.

Search for a model, study or task, filter by family, evidence or priority, and expand a review count to see the matching tasks and flags. Open a model for all fit splits and individual figures. The source of each unchecked task is retained, including the line of `TODO.md`.

Set `atlas=path` in `write_index` to use a trusted SVG in the library root as the interactive entry point. The writer embeds this SVG directly in HTML, so use only a file you control. The landing page includes the sortable comparison below the diagram at `#models`. Use `comparison.html` to open the table on its own. Bars show coverage and reliability fractions. Rank and PD badges include text labels. If present, `atlas-print.svg` provides the landscape front page of the printable library. Without an atlas the comparison remains the entry point.

The overview pairs training and test results for each fit. List pharmacodynamic fit identifiers under `evidence.quality["pd_fits"]` to separate PK and PD columns. Each domain selects the largest available GMFE among nonempty `validation`, `test`, `held_out` and `evaluation` splits with finite scores. The training column uses the same fit when a test exists. Other candidates and related arms remain visible in individual reports. Select a local rank to review the individual diagnostics. Local rank and profile likelihood intervals measure different properties of a fit.

An optional `evidence.sensitivity` record with `inputs`, `outputs` and `effects` supplies offline exploration next to the figure labeled `sensitivity-map`. The output selector displays the first-order and total variance contributions and the change in the mean response as an input moves between its 10th and 90th percentiles. Include only outputs passing the stated approximation check. Keep diagnostics for every attempted output in the model report. Software versions are recorded separately for each model.
