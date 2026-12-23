# Model reports and library review

A model report brings the SBML equations, assumptions, interventions, study sources,
parameter estimation, evaluation and outstanding questions into a single document.
Both the interactive HTML and the printable Typst edition use the same
`sbmlsim.report` document and the native figures. Open `index.html` locally.
Keep the entire folder together when moving a report.

## Report one model

Run these commands in an environment containing the model package.
Install `pkpdsim[pdf]` for PDF compilation. With the base package, use
`--no-pdf` for HTML and Typst, or pass `pdf=False` to both Python writers.

```bash
run_simulation pkdb_models.models.hctz -a all
run_report pkdb_models.models.hctz --model
```

By default the command reads the package's adopted fits and the completed
`all` simulation report if available. A package without a simulation report
lists its registered experiments. Use `--simulations DIR` to read another
experiment directory. Supply `--fit DIR` once per completed fit to replace
the default selection. Use `--ddi DIR` for each [paired result](ddi.md)
involving this drug. No fitting or simulation takes place during publication.

The destination defaults to `MODEL.report_dir / "model"`. Set its parent
with `-o` and its last component with `--name`. The command stages the
result before replacing a previous model report. Use `--no-pdf` to skip
compilation and retain the Typst source. To recompile from the report
directory, run `typst compile report.typ`.

The downloads include the SBML with its SHA-256 digest in `summary.json`,
available parameter and uncertainty records, experiment specifications
and tables. Large protocols use gzip. Only load trusted local study and figure
files. Check study permissions and the contents of source records before sharing.

## Compare models

The following example illustrates how to add a custom evaluation, with
fictional numbers. For real model packages, start with
`evidence = collect(MODEL)` from `pkpdsim.report` and add domain-specific
sections before writing. Each table needs a distinct label.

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

Pass a list of immediate child report folders to `write_index`. It reads
their versioned `summary.json` records. The library provides HTML, Typst,
PDF, `library.json` and `todos.tsv`. An optional `appendix` of document
sections can add cross-model tables, and `downloads` maps titles to files
in the library root.

Search for a model, study or task, filter by family, evidence or priority,
and expand a review count to see the matching tasks and flags. Open a
model for all fit splits and individual figures. The source of each
unchecked task is retained, including the line of `TODO.md`.

The overview selects the largest available GMFE among nonempty
`validation`, `test`, `held_out` and `evaluation` splits for each model.
It displays the number of observations and twofold fraction for the same
split. A value of one indicates perfect agreement. The twofold threshold
is a review aid. Endpoints, species, related samples and reuse of training
studies limit comparisons. A missing test score stays unscored.
