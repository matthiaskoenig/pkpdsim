"""The commands of the models, wrappers of the run layer of sbmlsim.

pkpdsim installs eight console scripts which take the dotted name of a model
package first and the options of the command for that model after it
(`main`, `resolve_model`):

```bash
run_simulation pkdb_models.models.hctz --action factory
run_simulation pkdb_models.models.hctz --action list_experiments
run_simulation pkdb_models.models.hctz --action simulate --experiments "misc,Anderson1961" --open
run_simulation pkdb_models.models.hctz --action all --results-dir /path/to/results
run_simulation pkdb_models.models.hctz --action simulate --experiments all --uncertainty --draws 100
run_fit pkdb_models.models.hctz --subset PK --identifiability
run_fit pkdb_models.models.hctz --adopt PK_<fit id>
run_report pkdb_models.models.hctz --subset PK results/fit/PK_<fit id>/parameters.json
run_report pkdb_models.models.hctz --adopted
run_identifiability pkdb_models.models.hctz --subset PK results/fit/PK_<fit id>/parameters.json
run_credibility pkdb_models.models.hctz
run_credibility pkdb_models.models.hctz --from-json results/credibility/credibility.json -o /tmp/credibility
run_sensitivity pkdb_models.models.hctz
run_sensitivity pkdb_models.models.hctz sampling --workers 8
run_petab pkdb_models.models.hctz
run_petab pkdb_models.models.hctz --subset PK --portable -o /tmp/petab
run_pipeline pkdb_models.models.hctz --list
run_pipeline pkdb_models.models.hctz --cores 12
run_pipeline pkdb_models.models.hctz --jobs 1
```

The package is imported and its model object `MODEL` gives everything which
differs between two models; a model package registers no commands of its own.

The commands `run_simulation`, `run_fit`, `run_report` and
`run_identifiability` keep their options and defaults and translate them into
the spec of a kind of the run layer of sbmlsim (`python -m sbmlsim.run`, see
`sbmlsim.run`), which they run with `sbmlsim.run.execute` on the model object
of the package (the project `<package>:MODEL`, `project_reference`). A kind
runs into an empty output directory and writes the records of the run into it
(`run.json`, `spec.json`, `summary.json`, `progress.jsonl`), so a command runs
it into the folder of its result below the directory the command wrote into
before. The run writes into a staging directory next to the folder, and an
earlier result is replaced only after the run succeeded, a failed run or plan
leaves it untouched (`_staged`); an output which is an input of the command
(the records of a fit, the adopted fits, the factory, a build), contains one
or lies inside one is refused before anything happens (`_check_out`):

- `run_simulation --action simulate` (`run_command`) runs the kind `simulate`
  into the folder of the group (`simulation/<group>` of the results), any
  other selection into `simulation/custom_selection`; the figures are
  collected into `_figures` of it (`sbmlsim.project.collect_figure_files`).
  `--uncertainty` runs the experiments over draws of the fitted parameters of
  the model (the field `uncertainty` of the spec) into
  `simulation_uncertainty/<group>`.
- `run_fit` (`fit_command`) runs the kind `fit` into `<output_dir>/<fit id>`,
  with the report of the fit, the identifiability of its parameters with
  `--identifiability` (the default of a model with `fit_identifiability`) and
  the adopted fits of the other subsets recorded (`record_adopted`); the
  records of the fit, which the kind writes into its folder `<fit id>`, are
  moved into the output of the run, so they are where they were.
  A fit which fails keeps the records it wrote in `<output_dir>/<fit id>`.
  `run_fit <package> --adopt <fit id>` checks the id, runs the kind `adopt`
  into a temporary output and copies the record into the adopted fits of the
  model (`sbmlsim.fit.records.adopt_fit`); nothing is written into the fit.
- `run_report` (`report_command`) runs the kind `report` on the records next
  to a `parameters.json` into `<output_dir>/<name>` (`report` by default);
  `run_report <package> --adopted` runs it with `adopted` for every adopted fit
  into `<output_dir>/<fit id>`.
- `run_identifiability` (`identifiability_command`) runs the kind
  `identifiability` into `analysis/` of `<output_dir>/<name>`
  (`identifiability` by default) and the kind `report` of the analysis into
  it, the report in the folder itself and the records of its run in `report/`.

Three parts call the library of sbmlsim directly instead: `--action factory`
builds the models of the package in place with `create_models`, as before;
`--action factory --rebuild` runs the kind `factory`, which builds them into
`factory/` of the results and reports the outputs which differ. The extra
actions of a model write into the results of the model, which are no empty
output; they are the `actions` of the project as well
(`pkpdsim.model.ExtraActionFunction`), which the kind `action` runs. `run_fit
--strategy single` fits every experiment on its own, which no kind does, and
`run_report` and `run_identifiability` of several parameter files or of a file
without the records of its fit next to it use `sbmlsim.fit.cli.report_cli` and
`identifiability_cli`.

`run_credibility` (`credibility_command`) runs the kind `credibility`, which
assesses the contexts of use of the model against its adopted fits
(`sbmlsim.credibility.assess`, with the evidence extensions and the PK battery
of `pkpdsim.credibility`) and writes the record, the tables and the report
(`sbmlsim.credibility.report`) into `credibility/` of its output; the command
moves them up into its `--output_dir`, `--from-json` is the input `record`
(the outputs written again from a written record) and the lock of `--lock`,
which the kind writes into its output, is moved into the folder of the model,
where the assessment compares the evidence with it. All write into the
results of the model unless `--output_dir` is given.

`run_sensitivity` (`sensitivity_command`) runs the kind `sensitivity` on a
sensitivity analysis of the model over the groups of its simulations
(`sensitivities` of the model object, a `SensitivityRunner` of
`sbmlsim.sensitivity.runner` or a reference to one) into the folder of its
name in the results (`sensitivity/`), the table of its parameters and a folder
per analysis next to the records of the run.

`run_petab` (`petab_command`) runs the kind `petab` for every fit problem of
the model (or those of `--subset`) into `petab/<subset>` of the results: the
training problem `training/` and the validation problem `validation/`, each
with its README (`sbmlsim.fit.petab_v2.to_petab_problems`), at the values of
the adopted fit of the subset (its record is the input `fit`) or at the start
values of a subset without one. A fit mapping PEtab cannot express is left
out and named in the README (`--unsupported skip`, the default of the kind),
so every model is written.

`run_pipeline` (`pipeline_command`) runs the pipeline of the model
(`pipeline` of the model object, see `pkpdsim.pipeline`): the commands of its
steps, each in a process of its own and side by side as far as their steps
`after`, their cores and their memory allow, with the times, the cores and the
memory of every step and the output of its process in a folder of the run
below `pipeline/` of the results.

`--profile` anywhere after the model package runs a command under the
sampling profiler of python 3.15 and writes its flame graph and statistics
into `profiling/<command>_<time>/` of the results of the model, see
`sbmlsim.run.profiling`; the commands also run as
`python -m pkpdsim.cli <command> <package> ...`.

`--progress MODE` anywhere after the model package says how the progress of
the runs of a command is shown: `auto` (the default: the bars of a terminal,
a line of the log every 30 s otherwise), `bar`, `log` or `none`, see
`sbmlsim.progress`. The option sets `SBMLSIM_PROGRESS`, so every run of the
command and every process it starts reads it, and the events of the progress
are written into the `progress.jsonl` of a run whatever is chosen: the
experiments of a simulation, the points of a scan, the runs of a fit, the
scans of an identifiability and the figures of a report then say where they
are, how long they still take and what they use of the machine.
"""

from __future__ import annotations

import argparse
import dataclasses
import datetime
import errno
import importlib
import json
import logging
import math
import os
import re
import shutil
import sys
import tempfile
import uuid
import webbrowser
from collections.abc import Callable, Generator, Mapping, Sequence
from contextlib import contextmanager
from enum import StrEnum
from pathlib import Path
from typing import TYPE_CHECKING, Any, NoReturn

from sbmlsim import display, log
from sbmlsim.atomic import write_text_atomic
from sbmlsim.cgroup import available_cpus
from sbmlsim.experiment import ExperimentRunError
from sbmlsim.experiment.draws import UncertaintySettings
from sbmlsim.experiment.runner import EXPERIMENTS_PER_WORKER
from sbmlsim.project import Project, collect_figure_files, load_project, resolve
from sbmlsim.run import ConfigurationError, execute, list_analyses, plan
from sbmlsim.run.context import RUN_FILE, SPEC_FILE
from sbmlsim.run.profiling import (
    PROFILE_DIR,
    PROFILE_OPTION,
    profiler_available,
    record_exit_code,
    run_profiled,
)
from sbmlsim.utils import paths_text
from sbmlutils.console import console

from pkpdsim.model import RUN_WORKERS, PKPDModel

if TYPE_CHECKING:
    from sbmlsim.experiment import SimulationExperiment
    from sbmlsim.fit.cli import FitDefinition, FitRun
    from sbmlsim.fit.fisher import FisherInformation
    from sbmlsim.fit.identifiability import IdentifiabilityResult
    from sbmlsim.run.slurm import JobSize
    from sbmlsim.run.slurm_settings import SlurmSettings


logger = logging.getLogger(__name__)


class Action(StrEnum):
    """The actions of the `run` command, `pkpdsim.model.RUN_ACTIONS`."""

    SIMULATE = "simulate"
    LIST_EXPERIMENTS = "list_experiments"
    FACTORY = "factory"
    ALL = "all"


#: the option of the progress of the runs of a command, which `main` takes out
#: of the arguments and sets as `SBMLSIM_PROGRESS`, as `--profile` of
#: `sbmlsim.run.profiling` is taken out of them
PROGRESS_OPTION = "--progress"
#: the option which submits a command as a job of Slurm, see `main`
SLURM_OPTION = "--slurm"
#: the option of `run_fit` which fits every problem of a model
ALL_SUBSETS_OPTION = "--all-subsets"
#: the option of `run_fit --adopt` which checks the adoption and adopts nothing
DRY_RUN_OPTION = "--dry-run"

#: the renderings of the progress and the variable they are set in, the `NAMES`
#: and the `ENV_NAME` of `sbmlsim.progress`; named here, so that a command runs
#: on an sbmlsim without that module, where the option has no effect
#: (`test_the_progress_names_are_the_ones_of_sbmlsim` holds them together)
PROGRESS_NAMES = ("auto", "bar", "log", "none")
PROGRESS_ENV = "SBMLSIM_PROGRESS"

#: the attribute of the model object in its package
MODEL_ATTRIBUTE = "MODEL"

#: the folder of the results of `--action factory --rebuild`
FACTORY_DIR = "factory"

#: the folder of the run of the kind `identifiability` in the folder of an
#: identifiability analysis, next to its report
ANALYSIS_DIR = "analysis"

#: the folder of the run of the kind `report` in the folder of an
#: identifiability analysis, whose report is moved into the folder
REPORT_RUN_DIR = "report"

#: the folder of the report in the output of the kind `report`
#: (`sbmlsim.run.fit_kinds.REPORT_NAME`)
REPORT_NAME = "report"

#: the folder of the adopted fit in the output of the kind `adopt`
#: (`sbmlsim.run.fit_kinds.FITS_DIR`)
FITS_DIR = "fits"

#: the file of the best parameters of a fit, which the records of a fit have
PARAMETERS_FILE = "parameters.json"


#: the folder of the outputs of the kind `credibility` in its output
CREDIBILITY_DIR = "credibility"

#: the record of an assessment, which marks a directory of its outputs
CREDIBILITY_RECORD = "credibility.json"


def parse_formats(text: str) -> list[str]:
    """Get the figure formats of a comma separated list.

    Args:
        text: the formats, e.g. `"svg, PNG"`.

    Returns:
        The formats in lower case, without blanks and empty entries.
    """
    return [part.strip().lower() for part in text.split(",") if part.strip()]


def parse_workers(text: str) -> int | None:
    """Get the processes of the option `--workers` which an extra action gets.

    Args:
        text: `model` for the default of a model (`pkpdsim.model.RUN_WORKERS`),
            `auto` for the choice of sbmlsim (`None`, see
            `sbmlsim.project.Project.run_experiments`), or a positive number.

    Returns:
        The number of processes, `None` for the choice of sbmlsim.

    Raises:
        ValueError: for any other text.
    """
    if text == "model":
        return RUN_WORKERS
    if text == "auto":
        return None
    try:
        number = int(text)
    except ValueError:
        number = 0
    if number < 1:
        raise ValueError(
            f"--workers is a positive number, 'auto' or 'model', not '{text}'"
        )
    return number


def run_workers(text: str, n_experiments: int) -> int | None:
    """Get the workers of a run of experiments from `--workers`.

    Args:
        text: the option, see `parse_workers`.
        n_experiments: the number of experiments of the run.

    Returns:
        The processes of the kind `simulate`: for `model`, the default of a
        model, a worker per four experiments, at most one per CPU, serially
        below (the rule of `sbmlsim.experiment.ExperimentRunner`), every
        experiment with its scans serially in its worker; the number as given;
        `None` for `auto`, the choice of sbmlsim, which the kind cannot take
        (it resolves its workers), so the experiments run with
        `Project.run_experiments` itself.

    Raises:
        ValueError: for an invalid option, see `parse_workers`.
    """
    number = parse_workers(text)
    if text == "model":
        return max(
            1, min(available_cpus(), math.ceil(n_experiments / EXPERIMENTS_PER_WORKER))
        )
    return number


def resolve_experiments(
    registry: Mapping[str, Sequence[type[SimulationExperiment]]],
    names: Sequence[str],
) -> tuple[list[type[SimulationExperiment]], list[str]]:
    """Resolve the names of groups and experiments to the experiment classes.

    Args:
        registry: the groups of experiments of a model.
        names: names of groups or of experiment classes.

    Returns:
        The experiment classes, every class once in the order of the names, and
        the names which are neither a group nor an experiment.
    """
    experiments = {
        experiment.__name__: experiment
        for group in registry.values()
        for experiment in group
    }
    classes: dict[str, type[SimulationExperiment]] = {}
    not_found: list[str] = []
    for name in names:
        if name in registry:
            classes.update({e.__name__: e for e in registry[name]})
        elif name in experiments:
            classes[name] = experiments[name]
        else:
            not_found.append(name)
    return list(classes.values()), not_found


# ----------------------------------------------------------------------------
# the run layer
# ----------------------------------------------------------------------------
def project_reference(model: PKPDModel) -> str:
    """Get the reference of a model as the project of the run layer.

    The kinds of `sbmlsim.run` load their project by its reference, so a
    command runs the model object of the package, `<package>:MODEL`.

    Args:
        model: the model.

    Returns:
        The reference `<package>:MODEL`.

    Raises:
        ValueError: if the reference does not give the model, e.g. for a copy
            of the model object with other fields.
    """
    reference = f"{model.package}:{MODEL_ATTRIBUTE}"
    try:
        project = load_project(reference)
    except (ImportError, ValueError) as err:
        raise ValueError(
            f"The model '{model.name}' is not loaded by its reference "
            f"'{reference}': {err}"
        ) from err
    if project is not model and project != model:
        raise ValueError(
            f"The commands run the model object of the package, '{reference}', "
            f"which the run layer of sbmlsim loads by its reference; the model "
            f"'{model.name}' is another one, e.g. a copy with other fields."
        )
    return reference


def _same(a: Path, b: Path) -> bool:
    """Check whether two resolved paths are one, also on a case-insensitive file system."""
    if a == b:
        return True
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def _overlaps(out: Path, path: Path) -> bool:
    """Check whether an output is a path, contains it or lies inside it."""
    target, other = out.resolve(), path.resolve()
    return (
        _same(target, other)
        or any(_same(target, parent) for parent in other.parents)
        or any(_same(other, parent) for parent in target.parents)
        # Replacing the output can also remove an input's link to a file elsewhere.
        or any(
            _same(target, parent.resolve())
            for parent in Path(os.path.abspath(path)).parents
        )
    )


def _check_out(
    parser: argparse.ArgumentParser,
    model: PKPDModel,
    out: Path,
    inputs: Sequence[Path] = (),
) -> None:
    """Refuse an output which would replace an input of a command.

    A command replaces its output, so the output must not be an input of the
    command (the records of a fit), the adopted fits, the factory or a build
    or dedicated data directory of the model, contain one of them or lie
    inside one, nor contain the package.

    Raises:
        SystemExit: a usage error naming the input.
    """
    root = model.root.resolve()
    data = [path for path in model.data_paths if not _same(path.resolve(), root)]
    for path in [
        *inputs,
        model.fits_dir,
        model.factory_dir,
        *model.variants.values(),
        *data,
    ]:
        if _overlaps(out, path):
            parser.error(
                f"The output '{out}' is or contains the input '{path}' of the "
                "command, or lies inside it, which the output would replace: "
                "give another output."
            )
    target = out.resolve()
    if _same(target, root) or any(_same(target, p) for p in root.parents):
        parser.error(
            f"The output '{out}' contains the input '{model.root}' of the command, "
            "which the output would replace: give another output."
        )


@contextmanager
def _lock_result(target: Path) -> Generator[None]:
    """Hold the OS lock on a persistent sidecar until the writer closes it."""
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        lock = target.with_name(f".{target.name}.lock").open("a+b")
    except OSError as err:
        _failed(f"The result '{target}' cannot be locked: {err}")
    with lock:
        try:
            if sys.platform == "win32":
                import msvcrt

                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as err:
            if err.errno in {errno.EACCES, errno.EAGAIN, errno.EWOULDBLOCK}:
                _failed(
                    f"The result '{target}' is in use by another run. Try again later."
                )
            _failed(f"The result '{target}' cannot be locked: {err}")
        yield


def _check_result(target: Path, kind: str) -> None:
    """Refuse to replace a nonempty directory which is unfamiliar to the command."""
    if target.is_symlink() or (target.exists() and not target.is_dir()):
        _failed(f"The output '{target}' must be a directory: give another output.")
    if not target.exists() or not any(target.iterdir()):
        return
    if kind == "credibility":
        if (target / CREDIBILITY_RECORD).is_file():
            return
        _failed(
            f"The output directory '{target}' is not empty and holds no "
            f"{CREDIBILITY_RECORD}; it is not replaced."
        )
    records = target / ANALYSIS_DIR if kind == "identifiability" else target
    try:
        record = json.loads((records / RUN_FILE).read_text(encoding="utf-8"))
    except OSError, UnicodeError, ValueError:
        record = None
    if isinstance(record, dict):
        recognized = record.get("kind") == kind
    elif kind == "simulate":
        # The library route (--workers auto) and older simulations have only a report.
        recognized = _is_simulation_report(target)
    elif kind in {"report", "identifiability"} and not (target / RUN_FILE).exists():
        # Reports made directly by sbmlsim predate the run records.
        files = ["index.html", PARAMETERS_FILE, "metrics_mappings.tsv", "report.typ"]
        if kind == "identifiability":
            files.append("identifiability.json")
        recognized = all((target / filename).is_file() for filename in files)
    elif kind == "sensitivity" and not (target / RUN_FILE).exists():
        # The runs of a sensitivity script (`SensitivityRunner.main`) predate
        # the run records, their table of the parameters marks them.
        recognized = (target / "parameters.tsv").is_file()
    else:
        recognized = False
    if not recognized:
        _failed(
            f"The output directory '{target}' holds no recognized {kind} result: "
            "give another output."
        )


def _is_simulation_report(target: Path) -> bool:
    """Recognize the generated index and figures of a simulation without run records."""
    if not (target / "_figures").is_dir():
        return False
    try:
        with (target / "index.html").open(encoding="utf-8") as report:
            return "<title>Simulation experiments | sbmlsim</title>" in report.read(
                4096
            )
    except OSError, UnicodeError:
        return False


def _staged[T](
    target: Path,
    run: Callable[[Path], T],
    *,
    kind: str,
    inner: str | None = None,
    after_publish: Callable[[], None] | None = None,
) -> T:
    """Run into a staging directory and replace the result only when the run succeeded.

    The run writes into `.<name>.<uuid>` next to the target, a kind of the
    run layer into an empty output; the result folder `inner` of the kind
    (e.g. the records of a fit in `<fit id>`) is moved up into the staging
    directory, then an earlier result is renamed aside, the staging directory
    renamed into its place and the earlier result removed (the pattern of
    `sbmlsim.fit.records.adopt_fit`). A failed run, also a failed plan,
    removes the staging directory and leaves the earlier result untouched.
    A per-target interprocess lock covers recovery, the run and publication.

    Args:
        target: the folder of the result.
        run: runs into the staging directory, which it creates.
        kind: the kind of result the command may replace.
        inner: the folder of the result in the staging directory, relative.
        after_publish: an optional action that uses the published result while
            its lock is still held.

    Returns:
        What the run returns.

    Raises:
        SystemExit: exit 1 if the result is not moved into its place.
    """
    target = target.parent.resolve() / target.name
    with _lock_result(target):
        _recover_result(target, kind)
        result = _swap_result(target, run, inner=inner)
        if after_publish is not None:
            after_publish()
        return result


def _swap_result[T](target: Path, run: Callable[[Path], T], *, inner: str | None) -> T:
    """Run and publish a result with its lock already held."""
    token = uuid.uuid4().hex
    staging = target.parent / f".{target.name}.{token}"
    # the links the run prints name the folders the result ends up in, the
    # result folder `inner` is moved up into the staging folder (sbmlsim#669)
    moves: dict[Path | str, Path | str] = {staging: target}
    if inner is not None:
        moves[staging / inner] = target
    try:
        with display.relocated(moves):
            result = run(staging)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    try:
        if inner is not None:
            _moved_up(staging / inner, staging)
    except OSError as err:
        shutil.rmtree(staging, ignore_errors=True)
        _failed(f"The result '{target}' is not written: {err}")
    earlier = target.parent / f".{target.name}.old.{token}"
    if target.exists():
        console.print(f"The earlier results in '{target}' are replaced.", markup=False)
        try:
            target.rename(earlier)
        except OSError as err:
            shutil.rmtree(staging, ignore_errors=True)
            _failed(f"The result '{target}' is not written: {err}")
    try:
        staging.rename(target)
    except OSError as err:
        shutil.rmtree(staging, ignore_errors=True)
        if earlier.exists():
            try:
                earlier.rename(target)
            except OSError as restore:
                _failed(
                    f"The result '{target}' is not written ({err}) and the earlier "
                    f"result is not restored ({restore}), it is in '{earlier}'."
                )
        _failed(f"The result '{target}' is not written: {err}")
    shutil.rmtree(earlier, ignore_errors=True)
    return result


def _recover_result(target: Path, kind: str) -> None:
    """Restore the only backup when needed and remove abandoned directories."""
    name = re.escape(os.path.normcase(target.name))
    pattern = re.compile(rf"^\.{name}\.(old\.)?[0-9a-f]{{32}}$")
    abandoned: list[Path] = []
    backups: list[Path] = []
    for entry in sorted(target.parent.iterdir()):
        match = pattern.fullmatch(os.path.normcase(entry.name))
        if match and not entry.is_symlink() and entry.is_dir():
            (backups if match[1] else abandoned).append(entry)
    if backups and not target.exists() and not target.is_symlink():
        if len(backups) != 1:
            names = ", ".join(str(path) for path in backups)
            _failed(
                f"The result '{target}' has multiple backups: {names}. Restore one first."
            )
        backup = backups.pop()
        try:
            backup.rename(target)
        except OSError as err:
            _failed(f"The result '{target}' cannot be restored from '{backup}': {err}")
        logger.warning("A run which was killed left '%s', it is restored.", backup)
    _check_result(target, kind)
    for entry in [*abandoned, *backups]:
        logger.warning("A run which was killed left '%s', it is removed.", entry)
        shutil.rmtree(entry, ignore_errors=True)


def _relocated_input(spec_file: Path, staged: Path, final: Path) -> None:
    """Name an input of a run where it is after the staged swap, see `_staged`.

    The spec of a run records the absolute paths of its inputs; an input in
    the staging directory is renamed with it.

    Args:
        spec_file: the planned spec of the run, `spec.json`.
        staged: the input in the staging directory.
        final: the input after the swap.
    """
    spec = json.loads(spec_file.read_text(encoding="utf-8"))
    old = str(staged.resolve())
    changed = {
        key: str(final.resolve())
        for key, value in spec.items()
        if isinstance(value, str) and value == old
    }
    if changed:
        spec.update(changed)
        write_text_atomic(spec_file, json.dumps(spec, indent=2) + "\n")


def _plain_name(parser: argparse.ArgumentParser, name: str, option: str) -> str:
    """Check that a name of a folder of the results is one plain name.

    Raises:
        SystemExit: a usage error for a name with a separator, `.` or `..`.
    """
    if not name or Path(name).name != name or name in (".", ".."):
        parser.error(f"{option} is the name of a folder, not '{name}'")
    return name


def _moved_up(source: Path, target: Path) -> None:
    """Move the entries of a directory into another one and remove it.

    The output of a kind has its result in a folder of its own, e.g. the
    records of a fit in `<fit id>` of the output; a command moves them up into
    the folder of its result, where they were before.

    Args:
        source: the folder of the result.
        target: the folder the entries are moved into.

    Raises:
        FileExistsError: if an entry exists in the target.
    """
    entries = sorted(source.iterdir())
    clashes = [entry.name for entry in entries if (target / entry.name).exists()]
    if clashes:
        raise FileExistsError(
            f"The results of '{source}' are not moved into '{target}', which "
            f"has {clashes}."
        )
    for entry in entries:
        entry.rename(target / entry.name)
    source.rmdir()


def _execute(
    parser: argparse.ArgumentParser,
    kind: str,
    spec: dict[str, Any],
    out: Path,
    *,
    workers: int | None = None,
    inputs: Mapping[str, Path] | None = None,
) -> dict[str, Any]:
    """Run a kind of the run layer, see `sbmlsim.run.execute`.

    The spec is planned first: a spec which does not plan, e.g. an unknown
    experiment, an invalid start of a fit or a remainder of the model which
    can become negative, is a usage error (exit 2); a configuration error of
    the run itself, e.g. a fit adopted already, exits with 1.

    Returns:
        The summary of the run.

    Raises:
        SystemExit: for a spec which does not plan or a run which is
            configured wrongly (`ConfigurationError`).
    """
    given = {
        **spec,
        **{name: str(Path(path).resolve()) for name, path in (inputs or {}).items()},
    }
    try:
        plan(kind, given)
    except ConfigurationError as err:
        parser.error(str(err))
    try:
        return execute(kind, spec, out, workers=workers, inputs=inputs)
    except ConfigurationError as err:
        _failed(str(err))


def _failed(message: str) -> NoReturn:
    """Print an error of a command and exit with 1."""
    console.print(message, style="error")
    sys.exit(1)


# ----------------------------------------------------------------------------
# run_simulation
# ----------------------------------------------------------------------------
def run_parser(model: PKPDModel) -> argparse.ArgumentParser:
    """Get the parser of the `run` command of a model."""
    with_experiments = model.experiments is not None
    if with_experiments:
        actions = [action.value for action in Action]
    else:
        actions = [Action.FACTORY.value, Action.ALL.value]
    actions += [extra.name for extra in model.extra_actions]
    action_help = "the action to perform" + "".join(
        f"; {extra.name}: {extra.help}" for extra in model.extra_actions
    )
    if with_experiments:
        description = f"Run the model factory and the simulation experiments of the {model.title}."
    else:
        extras_text = " and its extra actions" if model.extra_actions else ""
        description = f"Run the model factory of the {model.title}{extras_text}."
    p = argparse.ArgumentParser(
        prog=f"run_simulation {model.package}", description=description
    )
    p.add_argument("-a", "--action", required=True, choices=actions, help=action_help)
    p.add_argument(
        "-r",
        "--results-dir",
        type=Path,
        default=model.results_dir,
        help="directory of the results, the simulations are written to its "
        "`simulation` folder (default: the results of the model)",
    )
    p.add_argument(
        "--rebuild",
        action="store_true",
        help="with the factory (--action factory or all): build the models "
        "into the `factory` folder of the results instead of the package and "
        "report the outputs of the factory which differ from the ones of the "
        "package (the kind `factory` of `python -m sbmlsim.run`); the command "
        "exits with 1 if one differs",
    )
    if with_experiments:
        p.add_argument(
            "-e",
            "--experiments",
            help="comma separated groups and experiments to simulate, see "
            "`--action list_experiments`",
        )
        p.add_argument(
            "-o",
            "--open",
            action="store_true",
            help="open the report of the simulations in the web browser",
        )
        p.add_argument(
            "-f",
            "--formats",
            default=",".join(model.figures.formats),
            help="comma separated formats of the figures: images drawn by the "
            "renderer of sbmlsim-core ('svg', 'png'); the spec of a figure "
            "('json') is written beside them in any case "
            "(default: %(default)s)",
        )
        p.add_argument(
            "-u",
            "--uncertainty",
            action="store_true",
            help="run the experiments over draws of the fitted parameters of the "
            "model and draw the simulations as bands, into the "
            "`simulation_uncertainty` folder of the results; an extra action gets "
            "the settings as `options.uncertainty`",
        )
        p.add_argument(
            "--draws",
            type=int,
            default=UncertaintySettings.draws,
            help="the number of draws of --uncertainty (default: %(default)s)",
        )
        p.add_argument(
            "--seed",
            type=int,
            default=UncertaintySettings.seed,
            help="the seed of the draws of --uncertainty (default: %(default)s)",
        )
        p.add_argument(
            "--quantiles",
            type=float,
            nargs=2,
            default=UncertaintySettings.quantiles,
            metavar=("LOWER", "UPPER"),
            help="the quantiles of the bands of --uncertainty (default: %(default)s)",
        )
        p.add_argument(
            "-w",
            "--workers",
            default="model",
            help="the processes of the run: a number (the experiments in a pool, "
            "every experiment serially in its worker, a single experiment with "
            "its scans in the pool), 'model' for the default of a model (a "
            "worker per four experiments, at most one per CPU, serially below, "
            "the scans of every experiment serially in its worker) or 'auto' "
            "for the choice of sbmlsim (a worker per four experiments, the "
            "scans in a pool of every CPU when one has 256 points or more) "
            "(default: %(default)s); an extra action gets the settings of the "
            "simulator as `options.simulator` and the processes as "
            "`options.n_workers`: the number, 1 for 'model' and None for 'auto'",
        )
    if model.extra_arguments is not None:
        resolve(model.extra_arguments, model.package)(p)
    return p


def _run_factory(
    model: PKPDModel,
    parser: argparse.ArgumentParser,
    results_dir: Path,
    *,
    rebuild: bool,
) -> list[str]:
    """Create the SBML models, the ODEs and the COMBINE archive.

    Without `rebuild` the factory builds the models of the package in place,
    with it the kind `factory` builds them into the results and compares them
    with the ones of the package.

    Returns:
        The outputs of a rebuild which differ from the ones of the package.
    """
    display.section("Model factory", icon=":factory:")
    if not rebuild:
        model.create_models()
        display.link("models", model.factory_dir)
        if model.archive_path is not None:
            display.link("archive", model.archive_path)
        return []
    out = results_dir / FACTORY_DIR
    _check_out(parser, model, out)
    spec = {"project": project_reference(model)}
    summary = _staged(
        out, lambda staging: _execute(parser, "factory", spec, staging), kind="factory"
    )
    changed: list[str] = list(summary["changed"])
    display.key_values({"compared": summary["outputs"], "changed": len(changed)})
    display.link("models", out / summary["directory"])
    return changed


def _list_experiments(model: PKPDModel) -> None:
    """Print the groups and the experiments which can be simulated."""
    entries = list_analyses(project_reference(model), experiments=True)
    display.section("Simulation experiments", icon=":test_tube:")
    display.key_values(
        {
            entry["name"]: entry["description"]
            for entry in entries
            if entry["kind"] == "simulate"
        }
    )


def _simulate(
    model: PKPDModel,
    parser: argparse.ArgumentParser,
    names: Sequence[str],
    simulation_dir: Path,
    *,
    show_report: bool,
    figure_formats: Sequence[str],
    workers: str,
    uncertainty: UncertaintySettings | None = None,
) -> list[str]:
    """Simulate the given groups and experiments with the kind `simulate`.

    A name which is neither a group nor an experiment is reported and left
    out, the run of no experiment exits with 1. A failed experiment keeps an
    earlier result if present. The report of a first run is published even when
    an experiment fails. `--workers auto` runs the experiments with
    `Project.run_experiments` and the choice of sbmlsim, without the records
    of a run, see `run_workers`.

    Args:
        model: the model.
        parser: the parser of the command, for the errors of the spec.
        names: names of groups or experiments.
        simulation_dir: directory the results of the simulations are written to.
        show_report: open the report in a web browser.
        figure_formats: the formats of the figures.
        workers: the option `--workers`, see `run_workers`.
        uncertainty: run over draws of the fitted parameters, `None` for once.

    Returns:
        The failures of the run, one line each.
    """
    reference = project_reference(model)
    registry = model.load_experiments()
    classes, not_found = resolve_experiments(registry, names)
    if not_found:
        console.print(f"Not found: {', '.join(not_found)}", style="warning")
    if not classes:
        _failed("No experiments to simulate.")

    single_group = len(names) == 1 and names[0] in registry
    group = (
        _plain_name(parser, names[0], "an experiment group")
        if single_group
        else "custom_selection"
    )
    output_dir = simulation_dir / group
    display.section("Simulations", icon=":chart_increasing:")
    display.key_values({"experiments": len(classes)})
    display.link("output", output_dir)
    _check_out(parser, model, output_dir)
    n_workers = run_workers(workers, len(classes))
    if n_workers is not None and (model.save_results or not model.reduced_selections):
        console.print(
            "The kind `simulate` runs the experiments with the selections they "
            "use and without their results; `save_results` and "
            "`reduced_selections` of the model apply to `run_experiments`.",
            style="warning",
        )
    spec: dict[str, Any] = {
        "project": reference,
        "experiments": [name for name in names if name not in not_found],
        "figure_formats": list(figure_formats),
    }
    if uncertainty is not None:
        spec["uncertainty"] = {
            "draws": uncertainty.draws,
            "seed": uncertainty.seed,
            "quantiles": list(uncertainty.quantiles),
        }

    def run(staging: Path) -> list[str]:
        try:
            if n_workers is None:
                Project.run_experiments(
                    model,
                    classes,
                    staging,
                    n_workers=None,
                    figure_formats=figure_formats,
                    save_results=model.save_results,
                    reduced_selections=model.reduced_selections,
                    uncertainty=uncertainty,
                )
            else:
                _execute(parser, "simulate", spec, staging, workers=n_workers)
        except ExperimentRunError as err:
            if output_dir.is_dir() and any(output_dir.iterdir()):
                raise
            collect_figure_files(staging)
            return list(err.failures)
        collect_figure_files(staging)
        return []

    try:
        failures = _staged(output_dir, run, kind="simulate")
    except ExperimentRunError as err:
        display.link("earlier results kept", output_dir / "index.html")
        return list(err.failures)
    display.link("results", output_dir / "index.html")
    if show_report:
        webbrowser.open((output_dir / "index.html").resolve().as_uri())
    return failures


def run_command(model: PKPDModel, args: Sequence[str] | None = None) -> None:
    """Run the action of the command line of `run_simulation`.

    Args:
        model: the model, the model object of its package.
        args: the command line arguments, `sys.argv[1:]` by default.

    A failure of the simulations or a rebuild which differs from the models of
    the package does not stop the command: the remaining actions run, then the
    failures are printed and the command exits with 1. An extra action gets
    the settings of the simulator of the model as `options.simulator`, the
    processes of `--workers` as `options.n_workers` (`parse_workers`), and the
    settings of `--uncertainty` as `options.uncertainty` (`None` without).
    """
    p = run_parser(model)
    options = p.parse_args(args)
    formats: list[str] = []
    names: list[str] = []
    simulator = model.simulator
    n_workers: int | None = RUN_WORKERS
    uncertainty: UncertaintySettings | None = None
    if model.experiments is not None:
        if options.uncertainty:
            try:
                uncertainty = UncertaintySettings(
                    draws=options.draws,
                    seed=options.seed,
                    quantiles=tuple(options.quantiles),
                )
            except ValueError as err:
                p.error(str(err))
        formats = parse_formats(options.formats)
        if not formats:
            p.error("'--formats' requires at least one format")
        try:
            n_workers = parse_workers(options.workers)
        except ValueError as err:
            p.error(str(err))
        names = [
            name.strip()
            for name in (options.experiments or "").split(",")
            if name.strip()
        ]
        if options.action == Action.SIMULATE and not names:
            p.error("'--action simulate' requires '--experiments'")

    # an extra action runs its simulations with the settings of the run and the
    # processes of `--workers`; an extra option of these names would be replaced
    if hasattr(options, "simulator"):
        msg = (
            f"the extra option '--simulator' of {model.name} clashes with "
            "`options.simulator`, the settings of the simulator of the run"
        )
        raise ValueError(msg)
    if hasattr(options, "n_workers"):
        msg = (
            f"the extra option '--n-workers' of {model.name} clashes with "
            "`options.n_workers`, the processes of the run"
        )
        raise ValueError(msg)
    if model.experiments is None and hasattr(options, "uncertainty"):
        msg = (
            f"the extra option '--uncertainty' of {model.name} clashes with "
            "`options.uncertainty`, the settings of the draws of the run"
        )
        raise ValueError(msg)
    options.simulator = simulator
    options.n_workers = n_workers
    options.uncertainty = uncertainty
    log.enable_rich_logging()
    display.section(model.title, icon=":pill:")
    display.key_values({"action": options.action})
    display.link("results", options.results_dir)
    results_dir = options.results_dir.resolve()
    simulation_dir = results_dir / (
        "simulation" if uncertainty is None else "simulation_uncertainty"
    )
    extras = {extra.name: extra for extra in model.extra_actions}
    failures: list[str] = []
    changed: list[str] = []

    def simulate(selection: Sequence[str]) -> list[str]:
        return _simulate(
            model,
            p,
            selection,
            simulation_dir,
            show_report=options.open,
            figure_formats=formats,
            workers=options.workers,
            uncertainty=uncertainty,
        )

    if options.action == Action.FACTORY:
        changed = _run_factory(model, p, results_dir, rebuild=options.rebuild)
    elif options.action == Action.LIST_EXPERIMENTS:
        _list_experiments(model)
    elif options.action == Action.SIMULATE:
        failures = simulate(names)
    elif options.action == Action.ALL:
        changed = _run_factory(model, p, results_dir, rebuild=options.rebuild)
        if model.experiments is not None:
            failures = simulate(["all"])
        for extra in model.extra_actions:
            if extra.in_all:
                resolve(extra.function, model.package)(model, options, results_dir)
    else:
        extra = extras[options.action]
        resolve(extra.function, model.package)(model, options, results_dir)

    if changed:
        console.print(
            f"{len(changed)} outputs of the factory differ from the ones of the "
            "package:",
            style="error",
        )
        for path in changed:
            console.print(f"  {path}", style="error", markup=False)
    if failures:
        console.print(
            f"{len(failures)} failures of the simulation experiments, their "
            "tracebacks are in the log above:",
            style="error",
        )
        for line in failures:
            console.print(f"  {line}", style="error", markup=False)
    if changed or failures:
        sys.exit(1)


# ----------------------------------------------------------------------------
# run_fit
# ----------------------------------------------------------------------------
def with_output_dir(args: Sequence[str], output_dir: Path) -> list[str]:
    """Add the output directory of the model to command line arguments.

    The commands of `sbmlsim.fit.cli` write into the working directory by
    default, a model writes into its results instead.

    Args:
        args: command line arguments without the program name.
        output_dir: output directory used if the arguments do not name one.

    Returns:
        The arguments with the output directory in front of them. argparse keeps
        the last value of an option, so an output directory in the arguments,
        also an abbreviation like `--out`, wins.
    """
    return ["--output_dir", str(output_dir), *args]


def _positive_int(text: str) -> int:
    """Read a positive integer of an option, e.g. the cores of a fit."""
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' is no integer") from None
    if value < 1:
        raise argparse.ArgumentTypeError(f"{value} is not positive")
    return value


def fit_parser(
    model: PKPDModel, definitions: Mapping[str, FitDefinition]
) -> argparse.ArgumentParser:
    """Get the parser of the `fit` command of a model.

    The fit arguments are those of `sbmlsim.fit.cli.fit_cli`, the
    identifiability arguments are the settings of the profile likelihood which
    follows the fit.
    """
    from sbmlsim.fit.cli import ALGORITHMS
    from sbmlsim.fit.identifiability import ProfileSettings
    from sbmlsim.fit.options import OptimizationStrategy

    keys = list(definitions)
    if not keys:
        raise ValueError(
            f"The model '{model.name}' has no fit definitions: "
            "at least one FitDefinition is required."
        )
    defaults = ProfileSettings()
    identifiability_text = (
        "The identifiability of the fitted parameters is analysed after the fit, "
        "--no-identifiability skips it."
        if model.fit_identifiability
        else "--identifiability analyses the identifiability of the fitted "
        "parameters after the fit."
    )
    p = argparse.ArgumentParser(
        prog=f"run_fit {model.package}",
        description=f"Parameter fitting of the {model.title}. {identifiability_text}",
    )
    fit = p.add_argument_group("fit")
    problems = fit.add_mutually_exclusive_group()
    problems.add_argument(
        "-x", "--subset", choices=keys, default=keys[0], help="fit problem to run"
    )
    problems.add_argument(
        ALL_SUBSETS_OPTION,
        action="store_true",
        help="fit every problem of the model, each as a fit of its own: one "
        f"after the other, or with {SLURM_OPTION} each as a job of its own",
    )
    fit.add_argument(
        "-n",
        "--name",
        default=None,
        help="name of the reports of --strategy single, the fit id by default; "
        "ignored otherwise, the report of a fit is in the folder of its id",
    )
    fit.add_argument(
        "--no-mapping-figures",
        action="store_true",
        help="leave the two figures of every fit mapping out of the report. "
        "They are almost the whole cost of it, so a report which is read for "
        "its tables and its overview figures is created much faster",
    )
    fit.add_argument(
        "-c",
        "--cores",
        type=_positive_int,
        default=1,
        help="number of cores for the fitting and the profile scans",
    )
    fit.add_argument(
        "-r", "--runs", type=int, default=4, help="number of optimization runs"
    )
    fit.add_argument(
        "-s", "--seed", type=int, default=1234, help="seed of the optimization"
    )
    fit.add_argument(
        "-m",
        "--method",
        choices=list(ALGORITHMS),
        default="LSQ",
        help="optimization algorithm",
    )
    fit.add_argument(
        "-t",
        "--strategy",
        type=OptimizationStrategy,
        choices=list(OptimizationStrategy),
        default=OptimizationStrategy.ALL,
        help="fit the experiments together or every experiment on its own",
    )
    fit.add_argument(
        "-e",
        "--experiments",
        nargs="+",
        default=None,
        help="experiments to fit, all experiments of the problem by default",
    )
    fit.add_argument(
        "--timeout",
        type=float,
        default=None,
        help="seconds a single optimization may run, no limit by default",
    )
    fit.add_argument(
        "--start",
        metavar="JSON_OR_FIT_ID",
        default=None,
        help="start least squares from these parameters instead of samples of "
        "the bounds: a json file of the values by parameter id in the units of "
        "the fit parameters, or the id of a fit (adopted, or finished in the "
        "output directory) whose best parameters are taken; every run starts "
        "from the point, so the fit has one run (--runs 1); a parameter the "
        "start does not give starts from its start value",
    )
    fit.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.fit_dir,
        help="directory for the results of the fit",
    )

    adopt = p.add_argument_group("adopt")
    adopt.add_argument(
        "--adopt",
        metavar="FIT_ID",
        default=None,
        help="copy the record of the finished fit FIT_ID from the output "
        "directory into the adopted fits of the model "
        f"({model.fits_dir}) instead of fitting; add its id to `fits` of the "
        "model object",
    )
    adopt.add_argument(
        "--force",
        action="store_true",
        help="replace the record of an adopted fit of the same id",
    )
    adopt.add_argument(
        DRY_RUN_OPTION,
        action="store_true",
        help="with --adopt: check the fit as the adoption does, e.g. one copied "
        "back from a cluster, and adopt nothing",
    )
    adopt.add_argument(
        "--cross-validation",
        metavar="FIT_ID",
        default=None,
        help="cross-validate the adopted fit FIT_ID instead of fitting: refit "
        "its problem once per training study without the study, from the "
        "adopted parameters, and store the predictions of the held-out studies "
        "in its record (cross_validation.json); --experiments limits the "
        "studies, --cores and --seed are those of the refits",
    )

    identifiability = p.add_argument_group("identifiability")
    identifiability.add_argument(
        "--identifiability",
        action=argparse.BooleanOptionalAction,
        default=model.fit_identifiability,
        help="analyse the identifiability of the fitted parameters after the fit "
        "(default: %(default)s)",
    )
    identifiability.add_argument(
        "-p",
        "--parameter",
        action="append",
        default=None,
        help="parameter to profile, all fitted parameters by default; repeatable",
    )
    identifiability.add_argument(
        "-a",
        "--alpha",
        type=float,
        default=defaults.alpha,
        help="confidence level of the intervals",
    )
    identifiability.add_argument(
        "--df",
        type=int,
        default=defaults.degrees_of_freedom,
        help="degrees of freedom of the threshold, 1 for pointwise intervals",
    )
    identifiability.add_argument(
        "--max-points",
        type=int,
        default=defaults.max_points,
        help="largest number of points of a profile in one direction",
    )
    identifiability.add_argument(
        "--no-reoptimize",
        action="store_true",
        help="keep the other parameters at the optimum, i.e., scan the cost "
        "instead of computing the profile likelihood",
    )
    identifiability.add_argument(
        "--no-fisher",
        action="store_true",
        help="skip the Fisher information, i.e., report the profiles alone",
    )
    return p


def analyse_identifiability(
    run: FitRun, options: argparse.Namespace
) -> tuple[IdentifiabilityResult | None, FisherInformation | None]:
    """Analyse the identifiability of the parameters of a finished fit.

    The profile likelihood is the exact answer and the Fisher information the
    cheap local one next to it; both are computed around the best parameter set
    of the fit and end up in the identifiability section of its report.

    Args:
        run: finished fit whose best parameter set is analysed.
        options: command line arguments of `fit_parser`.

    Returns:
        The profiles and the Fisher information, `None` for what was skipped.
    """
    from sbmlsim.fit import display as fit_display
    from sbmlsim.fit.identifiability import ProfileSettings

    identifiability = run.identifiability(
        profile_settings=ProfileSettings(
            alpha=options.alpha,
            degrees_of_freedom=options.df,
            max_points=options.max_points,
            reoptimize=not options.no_reoptimize,
        ),
        pids=options.parameter,
        n_cores=options.cores,
    )
    if options.no_fisher:
        return identifiability, None

    fisher = run.fisher(alpha=options.alpha)
    fit_display.section("Fisher information", icon=fit_display.ICON_IDENTIFIABILITY)
    fit_display.key_values(
        {
            "rank": f"{fisher.rank} of {fisher.k}",
            "condition number": f"{fisher.condition_number:.4g}",
        }
    )
    return identifiability, fisher


def _adopt(
    model: PKPDModel,
    parser: argparse.ArgumentParser,
    output_dir: Path,
    fit_id: str,
    *,
    force: bool,
    dry_run: bool = False,
) -> Path:
    """Adopt a finished fit and print what the model object needs.

    The argument is checked first: the id of a fit, whose records are in the
    output directory. The kind `adopt` checks the fit and writes its record
    into a temporary output, which is copied into the adopted fits of the
    model (`adopt_fit`); nothing is written into the fit. A dry run stops
    before the copy: the fit passed every check of the adoption.

    Returns:
        The record of the adopted fit, the one it would be for a dry run.

    Raises:
        SystemExit: a usage error for an argument which is no id of a fit,
            exit 1 if the fit is not found or cannot be adopted.
    """
    from sbmlsim.fit import display as fit_display
    from sbmlsim.fit.records import NotConvergedError, adopt_fit
    from sbmlsim.fit.result import FIT_ID

    fit_display.section("Adopt fit", icon=fit_display.ICON_FIT)
    if Path(fit_id).name != fit_id or FIT_ID.match(fit_id) is None:
        parser.error(
            f"--adopt is the id of a fit, <subset>_<date>_<time>__<hash>, "
            f"not '{fit_id}'"
        )
    fit_dir = output_dir / fit_id
    if not (fit_dir / PARAMETERS_FILE).is_file():
        _failed(f"The fit '{fit_dir}' does not exist, it has no {PARAMETERS_FILE}.")
    reference = project_reference(model)
    with tempfile.TemporaryDirectory(prefix="pkpdsim-adopt-") as tmp:
        out = Path(tmp) / "adopt"
        summary = _execute(
            parser,
            "adopt",
            {"project": reference, "force": force},
            out,
            inputs={"fit": fit_dir},
        )
        if dry_run:
            record = model.fits_dir / summary["opid"]
            fit_display.key_values({"fit": fit_id, "record": record})
            console.print(
                f"The fit '{fit_id}' would be adopted into '{record}' "
                f"({DRY_RUN_OPTION}, nothing was adopted).",
                markup=False,
            )
            if record.name not in model.adopted_ids:
                console.print(
                    f"Once adopted, add '{record.name}' to `fits` of the model object.",
                    style="warning",
                )
            return record
        try:
            record = adopt_fit(
                out / FITS_DIR / summary["opid"], model.fits_dir, force=force
            )
        except (FileNotFoundError, FileExistsError, NotConvergedError) as err:
            _failed(str(err))
    fit_display.key_values({"fit": record.name, "record": record})
    if record.name not in model.adopted_ids:
        console.print(
            f"Add '{record.name}' to `fits` of the model object, the factory takes "
            f"the fitted values and their uncertainty from the record "
            f"(`AdoptedRecords.parameter`).",
            style="warning",
        )
    return record


def _start(model: PKPDModel, start: str | None, output_dir: Path) -> str | None:
    """Get the start of the spec of a fit from `--start`.

    The id of a fit is an adopted fit of the model, which the plan of the fit
    finds by its id, else a finished fit in the output directory, whose
    records are given by their path; any other start is a path.

    Returns:
        The start of the spec, `None` without.
    """
    from sbmlsim.fit.result import FIT_ID

    if start is None:
        return None
    path = Path(start)
    if len(path.parts) == 1 and FIT_ID.match(start) is not None:
        if (model.fits_dir / start / PARAMETERS_FILE).is_file():
            return start
        if (output_dir / start / PARAMETERS_FILE).is_file():
            return str((output_dir / start).resolve())
    return str(path.resolve()) if path.exists() else start


def _show_fit(
    options: argparse.Namespace, opid: str, definition: FitDefinition, output: Path
) -> None:
    """Show the settings of a fit before it runs."""
    from sbmlsim.fit import display as fit_display
    from sbmlsim.fit.cli import ALGORITHMS, STRATEGY_INFO

    algorithm = ALGORITHMS[options.method]
    fit_display.section("Fit", icon=fit_display.ICON_FIT)
    fit_display.key_values(
        {
            "fit": opid,
            "problem": options.subset,
            "strategy": f"{options.strategy.value} ({STRATEGY_INFO[options.strategy]})",
            "algorithm": f"{options.method} ({algorithm.name})",
            "experiments": options.experiments or "all of the problem",
            "runs": f"{options.runs} on {options.cores} core(s)",
            "seed": options.seed,
            "timeout": (f"{options.timeout} s per run" if options.timeout else "none"),
            "start": options.start or "samples of the bounds",
            "identifiability": (
                "profile likelihood"
                + ("" if options.no_fisher else " and Fisher information")
                if options.identifiability
                else "none"
            ),
            "base path": paths_text(definition.base_path),
            "data path": paths_text(definition.data_path),
            "output": output,
        }
    )
    # the parameters are printed per problem by `run_fit`, with their coverage
    fit_display.print_settings(definition.settings)


def _fit(
    model: PKPDModel,
    parser: argparse.ArgumentParser,
    options: argparse.Namespace,
    definition: FitDefinition,
) -> dict[str, Path]:
    """Fit the experiments of a problem together with the kind `fit`.

    Returns:
        The records of the fit by its id.
    """
    from sbmlsim.fit.result import fit_id

    reference = project_reference(model)
    if options.name is not None:
        console.print(
            "--name is ignored: the report of a fit is in the folder of its id.",
            style="warning",
        )
    opid = fit_id(options.subset)
    out = options.output_dir / opid
    _check_out(parser, model, out)
    _show_fit(options, opid, definition, out)
    spec: dict[str, Any] = {
        "project": reference,
        "subset": options.subset,
        "opid": opid,
        "repeats": options.runs,
        "algorithm": options.method,
        "seed": options.seed,
        "studies": options.experiments,
        "timeout": options.timeout,
        "start": _start(model, options.start, options.output_dir),
        "record_adopted": True,
        "identifiability": options.identifiability,
        "profile": {
            "alpha": options.alpha,
            "degrees_of_freedom": options.df,
            "max_points": options.max_points,
            "reoptimize": not options.no_reoptimize,
            "pids": options.parameter,
        },
        "fisher": not options.no_fisher,
        "report": True,
        "mapping_figures": not options.no_mapping_figures,
    }
    try:
        # the links of the run name the folder the records are moved up into
        # (sbmlsim#669)
        with display.relocated({out / opid: out}):
            _execute(parser, "fit", spec, out, workers=options.cores)
    finally:
        # the records of the fit where they were, in the folder of the fit id,
        # also of a fit which failed, so `--start <fit id>` finds them
        if (out / opid).is_dir():
            try:
                _moved_up(out / opid, out)
            except OSError as err:
                console.print(
                    f"The records of the fit stay in '{out / opid}': {err}",
                    style="error",
                    markup=False,
                )
    return {opid: out}


def _fit_each(
    model: PKPDModel,
    parser: argparse.ArgumentParser,
    options: argparse.Namespace,
    definition: FitDefinition,
) -> dict[str, Path]:
    """Fit every experiment of a problem on its own, `--strategy single`.

    No kind fits the experiments one at a time, so the fit runs with
    `sbmlsim.fit.cli.run_fit`, as the command did before.

    Returns:
        The records of the fits by their ids.
    """
    from sbmlsim.fit.cli import ALGORITHMS, report_context, run_fit
    from sbmlsim.fit.options import OptimizationAlgorithmType, SamplingType
    from sbmlsim.fit.project_fits import (
        FIXED_FITS,
        fixed_values,
        remainder_problems,
        start_point,
        with_start,
    )
    from sbmlsim.fit.result import fit_id

    algorithm = ALGORITHMS[options.method]
    # the start of least squares: every run starts from the point (the sampling
    # START of sbmlsim), the global optimizer draws its population itself
    # keyword arguments of `run_fit`, whose other keywords have other types
    sampling: dict[str, Any] = {}
    if options.start is not None:
        if algorithm != OptimizationAlgorithmType.LEAST_SQUARE:
            parser.error(
                "--start is the start of least squares; differential evolution "
                "draws its population from the bounds."
            )
        if options.runs != 1:
            parser.error(
                "--start starts every run from the point, the runs would be "
                "identical: give --runs 1."
            )
        try:
            point = start_point(model, definition, options.start, options.output_dir)
        except ValueError as err:
            parser.error(str(err))
        definition = with_start(definition, point)
        sampling["sampling"] = SamplingType.START
    # the id of the fit, created before it starts, so that the problem, its
    # result and the directory of its report carry the same key
    opid = fit_id(options.subset)

    _show_fit(options, opid, definition, options.output_dir)

    # the adopted fits of the other subsets and the values of their parameters,
    # in the units of the model, which this fit does not optimize itself
    fixed_fits, fixed = fixed_values(model, options.subset, definition)
    # every build which the experiments of the fit run has the remainders
    remainders = list(
        dict.fromkeys(
            problem
            for path in model.model_paths.values()
            for problem in remainder_problems(path, definition.parameters, fixed)
        )
    )
    if remainders:
        parser.error("; ".join(remainders))
    context = report_context(model, options.subset, definition, fixed_fits=fixed_fits)

    runs = run_fit(
        definition=definition,
        opid=opid,
        strategy=options.strategy,
        algorithm=algorithm,
        size=options.runs,
        n_cores=options.cores,
        seed=options.seed,
        study_ids=options.experiments,
        timeout=options.timeout,
        output_dir=options.output_dir,
        arguments={
            "subset": options.subset,
            "runs": options.runs,
            "cores": options.cores,
            "method": options.method,
            "command": f"run_fit {model.package}",
            "start": options.start,
            FIXED_FITS: fixed_fits,
        },
        fixed_values=fixed,
        **sampling,
    )

    # the fit only optimizes, the report is created from its parameters and
    # carries the identifiability of the parameters it reports
    for run in runs.values():
        identifiability, fisher = (
            analyse_identifiability(run, options)
            if options.identifiability
            else (None, None)
        )
        run.report(
            output_dir=options.output_dir,
            name=options.name,
            identifiability=identifiability,
            fisher=fisher,
            show_titles=False,
            mapping_figures=not options.no_mapping_figures,
            context=context,
        )
    return {key: options.output_dir / key for key in runs}


def fit_command(model: PKPDModel, args: Sequence[str] | None = None) -> dict[str, Path]:
    """Run a fit of a model and analyse the identifiability of its parameters.

    The experiments of the problem are fitted together with the kind `fit`
    of the run layer into `<output_dir>/<fit id>`, every experiment on its own
    (`--strategy single`) with `sbmlsim.fit.cli.run_fit`; `--adopt` adopts a
    finished fit with the kind `adopt`.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The records of the finished fits by their ids, none for `--adopt` and
        `--cross-validation`.
    """
    from sbmlsim.fit.options import OptimizationStrategy

    definitions = model.load_fit_definitions()
    parser = fit_parser(model, definitions)
    options = parser.parse_args(args)
    _check_fit_options(parser, options)
    log.enable_rich_logging()
    if options.adopt is not None:
        _adopt(
            model,
            parser,
            options.output_dir,
            options.adopt,
            force=options.force,
            dry_run=options.dry_run,
        )
        return {}
    if options.cross_validation is not None:
        _cross_validate(model, options)
        return {}
    subsets = list(definitions) if options.all_subsets else [options.subset]
    runs: dict[str, Path] = {}
    for subset in subsets:
        problem = argparse.Namespace(**{**vars(options), "subset": subset})
        # the problems of the fit load the models at the level of the model, in
        # the process and in every worker of a pool
        # (`PKPDModel.load_fit_definitions`)
        definition = definitions[subset]
        if options.strategy == OptimizationStrategy.ALL:
            runs |= _fit(model, parser, problem, definition)
        else:
            runs |= _fit_each(model, parser, problem, definition)
    return runs


def _check_fit_options(
    parser: argparse.ArgumentParser, options: argparse.Namespace
) -> None:
    """Refuse the options of `run_fit` which do not go together.

    Raises:
        SystemExit: a usage error for a dry run without an adoption and for
            `--all-subsets` with an option of one problem.
    """
    if options.dry_run and options.adopt is None:
        parser.error(f"{DRY_RUN_OPTION} checks an adoption, it goes with --adopt")
    if not options.all_subsets:
        return
    for option, value in (
        ("--name", options.name),
        ("--experiments", options.experiments),
        ("--parameter", options.parameter),
        ("--start", options.start),
        ("--adopt", options.adopt),
        ("--cross-validation", options.cross_validation),
    ):
        if value is not None:
            parser.error(
                f"{ALL_SUBSETS_OPTION} fits every problem of the model, {option} "
                "is an option of one problem"
            )


def fit_slurm_jobs(
    model: PKPDModel, args: Sequence[str], settings: SlurmSettings
) -> list[SlurmJob]:
    """Get the jobs of `run_fit` with `--slurm`: a job per fit.

    A fit is one job which runs its starts and its profiles on its own CPUs,
    sized by `sbmlsim.run.slurm.fit_job`: a CPU per start or per scan of its
    profiles, at most `command_cpus`, `--cores` instead when it is given, and
    a time limit estimated from the newest fit of its problem
    (`_newest_fit`). The job runs the fit with `--subset` and `--cores` of its
    size; `--all-subsets` is a job per problem. The arguments are parsed
    without abbreviations, so the job runs the arguments which were checked.

    Raises:
        SystemExit: a usage error for invalid arguments, for `--adopt`, which
            adopts in the checkout of the model, not in a job, and for the
            cross-validation of a fit which is not adopted.
    """
    from sbmlsim.fit.options import OptimizationStrategy
    from sbmlsim.fit.result import fit_subset
    from sbmlsim.run.slurm import JobSize, fit_job

    definitions = model.load_fit_definitions()
    parser = fit_parser(model, definitions)
    # an abbreviation, e.g. `--all` of `--all-subsets`, would reach the job as
    # it is given, where it means what the arguments of the job do not say
    parser.allow_abbrev = False
    # the cores of the fit size the job, the ones of the size without
    parser.set_defaults(cores=None)
    options = parser.parse_args(args)
    _check_fit_options(parser, options)
    if options.adopt is not None:
        parser.error(
            f"--adopt adopts a fit in the checkout of the model, without {SLURM_OPTION}"
        )
    rest = [arg for arg in args if arg != ALL_SUBSETS_OPTION]
    try:
        adopted = model.adopted_fits()
    except ValueError as err:
        parser.error(str(err))
    if options.cross_validation is not None:
        if options.cross_validation not in adopted.values():
            parser.error(
                f"--cross-validation: '{options.cross_validation}' is no adopted "
                f"fit of the model ({', '.join(adopted.values()) or 'none'})"
            )
        size = JobSize(
            cpus=options.cores or settings.command_cpus,
            time=settings.time_of("command"),
        )
        return [
            SlurmJob(
                label=f"cv-{fit_subset(options.cross_validation)}",
                args=[*rest, "--cores", str(size.cpus)],
                size=size,
            )
        ]
    jobs = []
    for subset in list(definitions) if options.all_subsets else [options.subset]:
        profiles = (
            len(options.parameter or definitions[subset].parameters)
            if options.identifiability
            else 0
        )
        # a fit of every experiment on its own has no estimate in the record of
        # a fit of the experiments together
        records = (
            _newest_fit(model, subset, adopted, options, profiles=profiles)
            if options.strategy == OptimizationStrategy.ALL
            else None
        )
        size = fit_job(
            settings,
            starts=options.runs,
            profiles=profiles,
            records=records,
            cpus=options.cores,
        )
        jobs.append(
            SlurmJob(
                label=subset,
                args=[*rest, "--subset", subset, "--cores", str(size.cpus)],
                size=size,
                basis=(
                    f"the fit {records.name}"
                    if records is not None and size.seconds is not None
                    else ""
                ),
            )
        )
    return jobs


def _newest_fit(
    model: PKPDModel,
    subset: str,
    adopted: Mapping[str, str],
    options: argparse.Namespace,
    *,
    profiles: int,
) -> Path | None:
    """Get the records of the newest fit of a problem, which size its next job.

    The fits are the adopted fit of the problem and the finished fits of the
    output directory of the options, the newest by the time of its id, so the
    time of a job follows the time the fits take now, e.g. the fits of the
    cluster. A fit of the output directory counts only as a fit of the whole
    problem like the adopted one: of the algorithm of the options, of every
    study, without a start and without a timeout (its `spec.json`), so a
    short trial does not shorten the limit of a fit. A fit whose optimizer ran
    in python, before the engine of sbmlsim-core, and a fit without profiles
    for a fit which profiles do not count.

    Returns:
        The records, `None` without a fit of the problem.
    """
    from sbmlsim.fit.result import FIT_ID, fit_subset
    from sbmlsim.run.fit_kinds import IDENTIFIABILITY_FILE, RESULT_FILE

    candidates = [model.fits_dir / adopted[subset]] if subset in adopted else []
    if options.output_dir.is_dir():
        candidates += [
            path
            for path in options.output_dir.iterdir()
            if FIT_ID.match(path.name) is not None
            and fit_subset(path.name) == subset
            and _whole_fit(path, options.method)
        ]
    candidates = [
        path
        for path in candidates
        if _in_the_engine(path / RESULT_FILE, "optimizer_of")
        and (not profiles or _in_the_engine(path / IDENTIFIABILITY_FILE, "profiles_of"))
    ]
    # the date and the time of an id, `<subset>_<date>_<time>__<hash>`, sort
    return max(candidates, key=lambda path: path.name[len(subset) + 1 :], default=None)


def _whole_fit(path: Path, method: str) -> bool:
    """Say whether the records of a finished fit are of a fit of the whole problem."""
    try:
        spec = json.loads((path / SPEC_FILE).read_text(encoding="utf-8"))
    except OSError, ValueError:
        return False
    return (
        isinstance(spec, dict)
        and spec.get("algorithm") == method
        and spec.get("studies") is None
        and spec.get("start") is None
        and spec.get("timeout") is None
    )


def _in_the_engine(path: Path, key: str) -> bool:
    """Say whether a record of a fit was computed in the engine of sbmlsim-core."""
    from sbmlsim.fit.options import RUN_IN_THE_ENGINE

    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except OSError, ValueError:
        return False
    return isinstance(record, dict) and record.get(key) == RUN_IN_THE_ENGINE


def _cross_validate(model: PKPDModel, options: argparse.Namespace) -> None:
    """Cross-validate an adopted fit and store the result in its record."""
    from sbmlsim.credibility.cross_validation import (
        CROSS_VALIDATION_FILE,
        cross_validate,
    )
    from sbmlsim.fit import display as fit_display

    try:
        result = cross_validate(
            model,
            options.cross_validation,
            options.experiments,
            output_dir=options.output_dir / "cross_validation",
            seed=options.seed if options.seed is not None else 1234,
            n_cores=options.cores,
        )
    except (ValueError, KeyError, FileNotFoundError) as err:
        console.print(str(err), style="error")
        sys.exit(1)
    # stored in the record of its adopted fit, which the assessment reads
    # (`sbmlsim.credibility.read_cross_validations`)
    path = model.adopted_record(result.fit) / CROSS_VALIDATION_FILE
    write_text_atomic(path, json.dumps(result.to_dict(), indent=2) + "\n")
    fit_display.section("Cross-validation", icon=fit_display.ICON_FIT)
    for study in result.studies:
        console.print(
            f"{study.study}: GMFE {study.gmfe_held_out:.3g} held out, "
            f"{study.gmfe_fitted:.3g} fitted ({study.n_points} points)"
        )
    console.print(result.statement())
    display.key_values({"cross-validation": path})


# ----------------------------------------------------------------------------
# run_report and run_identifiability
# ----------------------------------------------------------------------------
def _add_report_arguments(
    parser: argparse.ArgumentParser, definitions: Mapping[str, FitDefinition]
) -> None:
    """Add the options of a report, those of `sbmlsim.fit.cli`."""
    keys = list(definitions)
    parser.add_argument(
        "-x", "--subset", choices=keys, default=keys[0], help="fit problem to run"
    )
    parser.add_argument(
        "-n", "--name", default=None, help="name of the report, the fit id by default"
    )
    parser.add_argument(
        "--no-mapping-figures",
        action="store_true",
        help="leave the figure of every fit mapping out of the report. "
        "They are almost the whole cost of it, so a report which is read for "
        "its tables and its overview figures is created much faster",
    )
    parser.add_argument(
        "--group-by",
        action="append",
        default=None,
        metavar="COLUMNS",
        help="evaluate the report by the values of columns of its data points, "
        "a comma separated list per grouping, e.g. tissue or tissue,route; "
        "repeatable, replaces the groupings of the definition",
    )


def _group_by(options: argparse.Namespace) -> list[list[str]] | None:
    """Get the groupings of a report spec from `--group-by`."""
    if not options.group_by:
        return None
    return [
        [column.strip() for column in value.split(",")] for value in options.group_by
    ]


def report_parser(
    model: PKPDModel, definitions: Mapping[str, FitDefinition]
) -> argparse.ArgumentParser:
    """Get the parser of the `report` command of a model, of parameter files."""
    p = argparse.ArgumentParser(
        prog=f"run_report {model.package}",
        description=(
            "Report of a fit for stored parameters. `--adopted` instead "
            "writes the report of every adopted fit of the model, without "
            "a parameters file. Use --model for a combined model report."
        ),
    )
    p.add_argument(
        "parameters",
        type=Path,
        nargs="+",
        help="JSON files with the parameter sets to report",
    )
    _add_report_arguments(p, definitions)
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.report_dir,
        help="directory for the report",
    )
    return p


def _has_records(parameters: Path) -> bool:
    """Check whether a parameter file is the `parameters.json` of the records of a fit."""
    return parameters.name == PARAMETERS_FILE and parameters.is_file()


def _adopted_reports(model: PKPDModel, args: Sequence[str]) -> Path:
    """Write the report of every adopted fit of a model, `run_report --adopted`.

    No fit is run: the kind `report` with `adopted` writes the report of an
    adopted fit from its record into `<output_dir>/<fit id>`, with the
    problem of its subset, the settings the fit ran with and the context of
    the model.

    Returns:
        The directory of the reports.
    """
    from sbmlsim.fit.result import fit_subset

    p = argparse.ArgumentParser(
        prog=f"run_report {model.package}",
        description="Report of every adopted fit of the model, from its record.",
    )
    p.add_argument("--adopted", action="store_true", required=True)
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.report_dir,
        help="directory of the reports, one folder per fit",
    )
    p.add_argument("--no-mapping-figures", action="store_true")
    options = p.parse_args(args)
    log.enable_rich_logging()
    if not model.adopted_ids:
        _failed(f"The model '{model.name}' has no adopted fits.")
    reference = project_reference(model)
    directories = [options.output_dir / adopted_id for adopted_id in model.adopted_ids]
    for out in directories:
        _check_out(p, model, out)
    for adopted_id, out in zip(model.adopted_ids, directories, strict=True):
        spec = {
            "project": reference,
            "subset": fit_subset(adopted_id),
            "adopted": True,
            "mapping_figures": not options.no_mapping_figures,
        }
        _staged(
            out,
            lambda staging, spec=spec: _execute(p, "report", spec, staging),
            kind="report",
            inner=adopted_id,
        )
    for directory in directories:
        display.link(directory.name, directory / "index.html")
    return options.output_dir


def _model_report(model: PKPDModel, arguments: Sequence[str]) -> Path:
    """Build the combined study and fit report in a staged directory."""
    from tempfile import TemporaryDirectory

    from pkpdsim.report import collect, interactions, write_report

    parser = argparse.ArgumentParser(
        prog=f"run_report {model.package} --model",
        description="Combine the model, simulations, fit records and paired interactions.",
    )
    parser.add_argument("--model", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("-o", "--output_dir", type=Path, default=model.report_dir)
    parser.add_argument("--name", default="model")
    parser.add_argument(
        "--simulations", type=Path, help="Directory of a completed simulation report"
    )
    parser.add_argument(
        "--fit",
        type=Path,
        action="append",
        help="Completed fit record, repeatable. Defaults to adopted fits.",
    )
    parser.add_argument(
        "--ddi",
        type=Path,
        action="append",
        default=[],
        help="Paired interaction result directory, repeatable",
    )
    parser.add_argument(
        "--no-pdf",
        action="store_true",
        help="Write Typst and HTML without compiling PDF",
    )
    options = parser.parse_args(arguments)
    out = options.output_dir / _plain_name(parser, options.name, "--name")
    inputs = [
        options.simulations or model.simulation_dir,
        *(options.fit or []),
        *options.ddi,
    ]
    _check_out(parser, model, out, inputs)

    def build(target: Path) -> None:
        with TemporaryDirectory() as charts:
            evidence = collect(
                model, options.simulations, options.fit, diagnostic_dir=Path(charts)
            )
            interactions(evidence, options.ddi, Path(charts))
            write_report(evidence, target, pdf=not options.no_pdf)

    _staged(out, build, kind="model-report")
    return out


def report_command(model: PKPDModel, args: Sequence[str] | None = None) -> Path:
    """Report stored parameter sets of a model.

    The kind `report` writes the report of the records next to a
    `parameters.json` into `<output_dir>/<name>`, `report` by default, with
    the context of the model, which names the fixed adopted fits of the record
    (`sbmlsim.fit.cli.records_context`). Several parameter files, or a file
    which is no `parameters.json` of the records of a fit, are reported with
    `sbmlsim.fit.cli.report_cli`. With `--adopted` the report of every
    adopted fit of the model is written from its record, see
    `_adopted_reports`.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The directory of the report, with `--adopted` the directory of the
        reports.
    """
    from sbmlsim.fit.cli import records_context, report_cli

    arguments = sys.argv[1:] if args is None else list(args)
    if "--model" in arguments:
        return _model_report(model, arguments)
    if "--adopted" in arguments:
        return _adopted_reports(model, arguments)
    definitions = model.load_fit_definitions()
    p = report_parser(model, definitions)
    options = p.parse_args(arguments)
    name = _plain_name(p, options.name or REPORT_NAME, "--name")
    out = options.output_dir / name
    if len(options.parameters) > 1 or not _has_records(options.parameters[0]):
        _check_out(p, model, out, options.parameters)
        return report_cli(
            definitions,
            args=with_output_dir(arguments, model.report_dir),
            prog=f"run_report {model.package}",
            description=p.description or "",
            context=records_context(model),
        )
    log.enable_rich_logging()
    reference = project_reference(model)
    (parameters,) = options.parameters
    spec = {
        "project": reference,
        "subset": options.subset,
        "mapping_figures": not options.no_mapping_figures,
        "group_by": _group_by(options),
    }
    _check_out(p, model, out, [parameters.parent])
    inputs = {"fit": parameters.parent}
    _staged(
        out,
        lambda staging: _execute(p, "report", spec, staging, inputs=inputs),
        kind="report",
        inner=REPORT_NAME,
    )
    return out


def identifiability_parser(
    model: PKPDModel, definitions: Mapping[str, FitDefinition]
) -> argparse.ArgumentParser:
    """Get the parser of the `identifiability` command of a model.

    The options of `sbmlsim.fit.cli.identifiability_cli`.
    """
    from sbmlsim.fit.identifiability import ProfileSettings

    defaults = ProfileSettings()
    p = argparse.ArgumentParser(
        prog=f"run_identifiability {model.package}",
        description="Identifiability of stored parameters by profile likelihood.",
    )
    p.add_argument(
        "parameters",
        type=Path,
        help="JSON file with the parameter set to analyse, the first set is used",
    )
    _add_report_arguments(p, definitions)
    p.add_argument(
        "-c", "--cores", type=int, default=1, help="number of cores for the scans"
    )
    p.add_argument(
        "-p",
        "--parameter",
        action="append",
        default=None,
        help=(
            "parameter to profile, all parameters which are no elements of a "
            "network by default; repeatable"
        ),
    )
    p.add_argument(
        "-a",
        "--alpha",
        type=float,
        default=defaults.alpha,
        help="confidence level of the intervals",
    )
    p.add_argument(
        "--df",
        type=int,
        default=defaults.degrees_of_freedom,
        help="degrees of freedom of the threshold, 1 for pointwise intervals",
    )
    p.add_argument(
        "--max-points",
        type=int,
        default=defaults.max_points,
        help="largest number of points of a profile in one direction",
    )
    p.add_argument(
        "--initial-step",
        type=float,
        default=defaults.initial_step,
        help="first step of a scan in decades of the parameter",
    )
    p.add_argument(
        "--min-step",
        type=float,
        default=defaults.min_step,
        help="smallest step of a scan in decades",
    )
    p.add_argument(
        "--max-step",
        type=float,
        default=defaults.max_step,
        help="largest step of a scan in decades",
    )
    p.add_argument(
        "--no-reoptimize",
        action="store_true",
        help="keep the other parameters at the optimum, i.e., scan the cost "
        "instead of computing the profile likelihood",
    )
    p.add_argument(
        "--no-fisher",
        action="store_true",
        help="skip the Fisher information, i.e., report the profiles alone",
    )
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.identifiability_dir,
        help="directory for the report",
    )
    return p


def identifiability_command(
    model: PKPDModel, args: Sequence[str] | None = None
) -> Path:
    """Analyse the identifiability of stored parameters of a model.

    The kind `identifiability` profiles the parameters of the records next to
    a `parameters.json` into `analysis/` of `<output_dir>/<name>`
    (`identifiability` by default), with the Fisher information unless
    `--no-fisher` is given, and the kind `report` writes the report of the
    analysis into the folder, the records of its run in `report/`. A file
    which is no `parameters.json` of the records of a fit is analysed with
    `sbmlsim.fit.cli.identifiability_cli`.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The directory of the report.
    """
    from sbmlsim.fit.cli import identifiability_cli

    arguments = sys.argv[1:] if args is None else list(args)
    definitions = model.load_fit_definitions()
    p = identifiability_parser(model, definitions)
    options = p.parse_args(arguments)
    name = _plain_name(p, options.name or "identifiability", "--name")
    out = options.output_dir / name
    if not _has_records(options.parameters):
        _check_out(p, model, out, [options.parameters])
        return identifiability_cli(
            definitions,
            args=with_output_dir(arguments, model.identifiability_dir),
            prog=f"run_identifiability {model.package}",
        )
    log.enable_rich_logging()
    reference = project_reference(model)
    _check_out(p, model, out, [options.parameters.parent])
    spec = {
        "project": reference,
        "subset": options.subset,
        "alpha": options.alpha,
        "degrees_of_freedom": options.df,
        "max_points": options.max_points,
        "initial_step": options.initial_step,
        "min_step": options.min_step,
        "max_step": options.max_step,
        "reoptimize": not options.no_reoptimize,
        "pids": options.parameter,
        "fisher": not options.no_fisher,
    }
    report_spec = {
        "project": reference,
        "subset": options.subset,
        "mapping_figures": not options.no_mapping_figures,
        "group_by": _group_by(options),
    }

    def run(staging: Path) -> None:
        analysis = staging / ANALYSIS_DIR
        _execute(
            p,
            "identifiability",
            spec,
            analysis,
            workers=options.cores,
            inputs={"fit": options.parameters.parent},
        )
        report_run = staging / REPORT_RUN_DIR
        _execute(p, "report", report_spec, report_run, inputs={"fit": analysis})
        # The report read the analysis in staging. Its published spec names
        # the final location of that input.
        _relocated_input(report_run / SPEC_FILE, analysis, out / ANALYSIS_DIR)

    _staged(out, run, kind="identifiability", inner=f"{REPORT_RUN_DIR}/{REPORT_NAME}")
    return out


def credibility_command(model: PKPDModel, args: Sequence[str] | None = None) -> Path:
    """Assess the contexts of use of a model against its adopted fits.

    Runs the kind `credibility` of `sbmlsim.run` (`sbmlsim.credibility.assess`
    with the evidence extensions and the PK battery of the model, see
    `pkpdsim.model.CREDIBILITY_SETTINGS`) into the output directory through a
    staged swap: the outputs of the kind (`credibility/` of its output) are
    moved up into the directory, next to the records of the run. The adopted
    fits are evaluated on the current model and data, `--from-json` instead
    reads a written record (the input `record`) without evaluating a fit. The
    decisive predictions are verified (`sbmlsim.credibility.verification`)
    unless `--no-verification` is given. `--lock` writes the lock of the
    evidence, which the kind writes into its output, into the folder of the
    model. `--source-commit` records the commit of the source repository in
    the provenance, which a release passes, since it assesses the model in its
    release repository. The outputs replace an earlier assessment in the
    directory, a directory with other files is refused; an error of the
    declaration, the evidence, the records or the directory is printed and
    exits with 1.

    Args:
        model: the model.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The directory of the outputs.
    """
    p = argparse.ArgumentParser(
        prog=f"run_credibility {model.package}",
        description=(
            f"Assess the contexts of use of the {model.title} against its "
            "adopted fits, with the verification of the decisive predictions: "
            "the record credibility.json, the tables contexts.tsv, evidence.tsv, "
            "domain.tsv and verification.tsv and the report index.html."
        ),
    )
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.credibility_dir,
        help="directory of the outputs, replaced if it holds an earlier "
        "assessment (default: %(default)s)",
    )
    p.add_argument(
        "--from-json",
        type=Path,
        metavar="PATH",
        help="write the outputs again from a written credibility.json, without "
        "evaluating the fits",
    )
    p.add_argument(
        "--no-verification",
        action="store_true",
        help="do not verify the decisive predictions with tightened tolerances, "
        "a second integration method and the checks of the builds; the factors "
        "of the verification are then not assessed",
    )
    p.add_argument(
        "--lock",
        action="store_true",
        help="write the lock of the evidence, credibility.lock.json in the folder "
        "of the model, instead of comparing the evidence with it: the splits "
        "fixed for review",
    )
    p.add_argument(
        "--uncertainty",
        action="store_true",
        help="propagate the parameter uncertainty of the adopted fits to the "
        "decisive predictions: every fit is evaluated at the draws of its "
        "parameters, the factor model inputs is then assessed",
    )
    p.add_argument(
        "--draws",
        type=int,
        default=None,
        metavar="N",
        help="the draws of every fit of --uncertainty (default 128)",
    )
    p.add_argument(
        "--seed",
        type=int,
        default=None,
        metavar="SEED",
        help="the seed of the draws of --uncertainty (default 1234)",
    )
    p.add_argument(
        "--variability",
        action="store_true",
        help="check the decisive points with the variability of the subjects the "
        "declaration has (Credibility.variability): the visual predictive check, "
        "a mean of a group against the means of virtual groups of its size, "
        "nested in the draws of --uncertainty",
    )
    p.add_argument(
        "--subjects",
        type=int,
        default=None,
        metavar="N",
        help="the subjects of every study of --variability (default 64)",
    )
    p.add_argument(
        "--studies",
        type=int,
        default=None,
        metavar="N",
        help="the studies of every parameter vector of --variability with a "
        "variability between the studies (default 16)",
    )
    p.add_argument(
        "--source-commit",
        metavar="SHA",
        help="the commit of the source repository of the model, recorded in the "
        "provenance instead of the commit of the working directory (whether its "
        "tree was clean is not known); a release passes it",
    )
    options = p.parse_args(sys.argv[1:] if args is None else list(args))
    if options.from_json is not None and options.source_commit is not None:
        p.error("--source-commit is the provenance of an assessment, not of a record")
    if options.from_json is not None and options.no_verification:
        p.error("--no-verification is an option of an assessment, not of a record")
    if options.from_json is not None and options.lock:
        p.error("--lock is an option of an assessment, not of a record")
    if options.from_json is not None and options.uncertainty:
        p.error("--uncertainty is an option of an assessment, not of a record")
    if options.from_json is not None and options.variability:
        p.error("--variability is an option of an assessment, not of a record")
    if not options.variability and (
        options.subjects is not None or options.studies is not None
    ):
        p.error("--subjects and --studies are options of --variability")
    if not options.uncertainty and (
        options.draws is not None or options.seed is not None
    ):
        p.error("--draws and --seed are options of --uncertainty")
    out = options.output_dir
    record = options.from_json
    direct_record = out / CREDIBILITY_RECORD
    in_place = (
        record is not None
        and os.path.normcase(os.path.abspath(record))
        == os.path.normcase(os.path.abspath(direct_record))
        # Resolve only the expected directory so a link at the record itself
        # cannot make a separate input eligible for in-place regeneration.
        and record.resolve() == out.resolve() / CREDIBILITY_RECORD
    )
    _check_out(p, model, out, [] if record is None or in_place else [record])
    spec: dict[str, Any] = {
        "project": project_reference(model),
        "verification": not options.no_verification,
        "lock": options.lock,
        "uncertainty": options.uncertainty,
        "draws": options.draws,
        "seed": options.seed,
        "variability": options.variability,
        "subjects": options.subjects,
        "studies": options.studies,
        "source_commit": options.source_commit,
    }
    inputs = None if record is None else {"record": record}

    def publish_lock() -> None:
        from sbmlsim.credibility import lock as locks

        # the lock of the package, which the next assessment compares with
        lock = locks.lock_path(model)
        try:
            shutil.move(out / locks.LOCK_FILE, lock)
        except OSError as err:
            _failed(
                f"The lock '{lock}' is not written ({err}); the assessment is in "
                f"'{out}'."
            )
        display.key_values({"lock": lock})

    try:
        _staged(
            out,
            lambda staging: _execute(p, "credibility", spec, staging, inputs=inputs),
            kind="credibility",
            inner=CREDIBILITY_DIR,
            after_publish=publish_lock if options.lock else None,
        )
    except (LookupError, ValueError, TypeError, OSError) as err:
        # the errors of the declaration, the evidence, the records and the
        # lock, e.g. `DeclarationError`, `SelectionError`, `KindMismatchError`
        _failed(str(err))
    display.key_values({"report": out / "index.html"})
    return out


# ----------------------------------------------------------------------------
# run_sensitivity
# ----------------------------------------------------------------------------
#: the sensitivity analysis a command runs without `--name`, when a model has
#: several (`Project.sensitivities`)
SENSITIVITY_NAME = "sensitivity"


def _names(text: str) -> list[str]:
    """Get the names of a comma separated list."""
    return [name.strip() for name in text.split(",") if name.strip()]


def _default_sensitivity(model: PKPDModel) -> str | None:
    """Get the sensitivity analysis of a model which runs without `--name`.

    The only one of the model, else the one named `SENSITIVITY_NAME`, else none.
    """
    names = list(model.sensitivities)
    if len(names) == 1:
        return names[0]
    return SENSITIVITY_NAME if SENSITIVITY_NAME in names else None


def sensitivity_parser(model: PKPDModel) -> argparse.ArgumentParser:
    """Get the parser of the `sensitivity` command of a model."""
    names = sorted(model.sensitivities)
    default = _default_sensitivity(model)
    p = argparse.ArgumentParser(
        prog=f"run_sensitivity {model.package}",
        description=(
            "Run the sensitivity analyses of the model over the groups of its "
            "simulations (`sensitivities` of the model object, a "
            "`sbmlsim.sensitivity.runner.SensitivityRunner`) with the kind "
            "`sensitivity` of the run layer, into the results of the model."
        ),
    )
    p.add_argument(
        "analyses",
        nargs="*",
        metavar="ANALYSIS",
        help="the analyses of the runner, e.g. sampling or chaos (see --list); "
        "the default analyses of the runner without one",
    )
    p.add_argument(
        "-n",
        "--name",
        choices=names,
        default=default,
        required=default is None,
        help=f"the sensitivity analysis of the model, of {', '.join(names)} "
        f"(default: {default})",
    )
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=None,
        help="directory of the results, replaced if it holds an earlier run "
        "(default: the folder of the name of the analysis in the results of the "
        f"model, {model.results_dir / (default or '<name>')})",
    )
    p.add_argument(
        "-w",
        "--workers",
        type=int,
        default=None,
        help="the processes of the pool of the simulations, at least 1; sbmlsim "
        "chooses without (every CPU for a large design)",
    )
    p.add_argument(
        "-s",
        "--subfolders",
        type=_names,
        default=[],
        help="comma separated simulations of a model whose analysis runs several "
        "(the runners by their subfolder), every one by default",
    )
    p.add_argument(
        "--list",
        action="store_true",
        help="list the analyses of the runner and its default ones instead",
    )
    return p


def sensitivity_command(model: PKPDModel, args: Sequence[str] | None = None) -> Path:
    """Run the sensitivity analyses of a model.

    Runs the kind `sensitivity` of `sbmlsim.run` on the sensitivity analysis of
    the model object (`Project.sensitivities`, by `--name`) into the output
    directory through a staged swap: the table of the parameters and a folder
    per analysis, next to the records of the run.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The directory of the results.
    """
    arguments = sys.argv[1:] if args is None else list(args)
    p = sensitivity_parser(model)
    if not model.sensitivities and not {"-h", "--help"} & set(arguments):
        p.error(
            f"the model '{model.name}' ({model.package}) declares no sensitivity "
            "analysis (`sensitivities` of its model object)"
        )
    options = p.parse_args(arguments)
    try:
        runner = model.sensitivity(options.name)
    except (ImportError, AttributeError, TypeError, ValueError) as err:
        _failed(f"The sensitivity analysis '{options.name}' is not resolved: {err}")
    # a runner, or the runners of the simulations of a model by their subfolder
    runners: dict[str, Any] = (
        dict(runner) if isinstance(runner, Mapping) else {"": runner}
    )
    available = list(
        dict.fromkeys(
            name for one in runners.values() for name in getattr(one, "analyses", {})
        )
    )
    default = list(getattr(next(iter(runners.values())), "default", ()))
    subfolders = [name for name in runners if name]
    if options.list:
        display.section("Sensitivity analyses", icon=":bar_chart:")
        display.key_values(
            {
                "name": options.name,
                "analyses": ", ".join(available),
                "default": ", ".join(default),
                **({"subfolders": ", ".join(subfolders)} if subfolders else {}),
            }
        )
        return model.results_dir / options.name
    unknown = [name for name in options.analyses if name not in available]
    if available and unknown:
        p.error(
            f"{', '.join(unknown)} is no analysis of '{options.name}', the analyses "
            f"are {', '.join(available)}"
        )
    unknown = [name for name in options.subfolders if name not in subfolders]
    if unknown:
        p.error(
            f"{', '.join(unknown)} is no simulation of '{options.name}', the "
            f"simulations are {', '.join(subfolders) or 'none'}"
        )
    if options.workers is not None and options.workers < 1:
        p.error("--workers is at least 1")
    out = options.output_dir or model.results_dir / options.name
    _check_out(p, model, out)
    log.enable_rich_logging()
    display.section(model.title, icon=":pill:")
    display.key_values(
        {
            "sensitivity": options.name,
            "analyses": ", ".join(options.analyses or default),
            "workers": options.workers or "sbmlsim",
        }
    )
    spec: dict[str, Any] = {
        "project": project_reference(model),
        "analysis": options.name,
    }
    if options.analyses:
        spec["analyses"] = list(options.analyses)
    if options.subfolders:
        spec["subfolders"] = list(options.subfolders)
    _staged(
        out,
        lambda staging: _execute(
            p, "sensitivity", spec, staging, workers=options.workers
        ),
        kind="sensitivity",
    )
    display.link("results", out)
    return out


# ----------------------------------------------------------------------------
# run_petab
# ----------------------------------------------------------------------------
#: the folder of the PEtab problems in the results of a model
PETAB_NAME = "petab"

#: the folder of the problems in the output of the kind `petab`
PETAB_RUN_DIR = "petab"


def petab_parser(
    model: PKPDModel, definitions: Mapping[str, FitDefinition]
) -> argparse.ArgumentParser:
    """Get the parser of the `petab` command of a model."""
    keys = list(definitions)
    p = argparse.ArgumentParser(
        prog=f"run_petab {model.package}",
        description=(
            "Write the fit problems of the model as PEtab v2 with the kind "
            "`petab` of the run layer: per fit problem the training problem "
            "and the validation problem at the values of its adopted fit, the "
            "start values of a fit problem without one, each with a README of "
            "what it holds and what PEtab does not express."
        ),
    )
    p.add_argument(
        "-x",
        "--subset",
        action="append",
        choices=keys,
        default=None,
        help="the fit problem to write, repeatable; every fit problem of the "
        f"model by default ({', '.join(keys)})",
    )
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=model.results_dir / PETAB_NAME,
        help="directory of the problems, a folder per fit problem, replaced if "
        "it holds an earlier run (default: %(default)s)",
    )
    p.add_argument(
        "--portable",
        action="store_true",
        help="write the extension `sbmlsim` as not required, i.e. problems "
        "which other tools fit with the objective of PEtab",
    )
    p.add_argument(
        "--no-split",
        action="store_true",
        help="write the one problem of every kind of data of a fit problem "
        "instead of its training and its validation problem",
    )
    p.add_argument(
        "--unsupported",
        choices=("skip", "raise"),
        default="skip",
        help="what the export does about a fit mapping PEtab v2 cannot "
        "express, e.g. a PK parameter: skip (the default) writes the problem "
        "without it and names it in the README, raise fails the command",
    )
    return p


def petab_command(model: PKPDModel, args: Sequence[str] | None = None) -> Path:
    """Write the fit problems of a model as PEtab v2 problems.

    Runs the kind `petab` of `sbmlsim.run` for every fit problem of the model
    (or those of `--subset`) into `<output_dir>/<subset>` through a staged
    swap: the training problem in `training/` and the validation problem in
    `validation/` (`sbmlsim.fit.petab_v2.to_petab_problems`), each a
    `problem.yaml` with its tables, its model and its `README.md`, next to the
    records of the run. A fit problem with an adopted fit (`fits` of the
    model object) is written at the values of its record, one without at the
    start values of its parameters, which its README says.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The directory of the problems.
    """
    arguments = sys.argv[1:] if args is None else list(args)
    definitions = model.load_fit_definitions()
    p = petab_parser(model, definitions)
    options = p.parse_args(arguments)
    subsets = list(dict.fromkeys(options.subset or definitions))
    try:
        adopted = model.adopted_fits()
    except ValueError as err:
        _failed(f"The adopted fits of '{model.name}' are not read: {err}")
    records: dict[str, Path] = {}
    for subset in subsets:
        if subset not in adopted:
            continue
        try:
            records[subset] = model.adopted_record(adopted[subset])
        except (ValueError, FileNotFoundError) as err:
            _failed(f"The adopted fit '{adopted[subset]}' is not read: {err}")
    out = options.output_dir
    directories = {subset: out / subset for subset in subsets}
    for subset, directory in directories.items():
        _check_out(p, model, directory, [records[subset]] if subset in records else [])
    log.enable_rich_logging()
    display.section(model.title, icon=":package:")
    display.key_values(
        {
            subset: f"the adopted fit {adopted[subset]}"
            if subset in records
            else "the start values, no adopted fit"
            for subset in subsets
        }
    )
    reference = project_reference(model)
    for subset, directory in directories.items():
        spec: dict[str, Any] = {
            "project": reference,
            "subset": subset,
            "required_extension": not options.portable,
            "split": not options.no_split,
            "unsupported": options.unsupported,
        }
        inputs = {"fit": records[subset]} if subset in records else None
        _staged(
            directory,
            lambda staging, spec=spec, inputs=inputs: _execute(
                p, "petab", spec, staging, inputs=inputs
            ),
            kind="petab",
            inner=PETAB_RUN_DIR,
        )
    for directory in directories.values():
        for readme in sorted(directory.glob("**/README.md")):
            name = readme.parent.relative_to(out).as_posix()
            display.link(name, readme)
    return out


# ----------------------------------------------------------------------------
# run_pipeline
# ----------------------------------------------------------------------------
#: the folder of the runs of the pipeline in the results of a model
PIPELINE_DIR = "pipeline"


def pipeline_parser(model: PKPDModel, steps: Sequence[str]) -> argparse.ArgumentParser:
    """Get the parser of the `pipeline` command of a model."""
    p = argparse.ArgumentParser(
        prog=f"run_pipeline {model.package}",
        description=(
            "Run the pipeline of the model (`pipeline` of the model object, a "
            "`pkpdsim.pipeline.Pipeline`): its steps, commands of pkpdsim, each "
            "in a process of its own and side by side as far as their steps "
            "`after`, their cores and their memory allow, with the progress on "
            "the console and the output, the times and the machine in a folder "
            f"of the run below `{PIPELINE_DIR}/` of the results. The steps are "
            f"{', '.join(steps) or 'none'}."
        ),
    )
    p.add_argument(
        "-c",
        "--cores",
        type=int,
        default=available_cpus(),
        help="the cores the running steps share by their `cores`, `{cores}` of "
        "the arguments of a step without `cores` (default: the CPUs available "
        "to the process, %(default)s)",
    )
    p.add_argument(
        "--memory",
        type=float,
        default=None,
        help="the memory in GB the running steps share by their `memory_gb` "
        "(default: the memory available at the start, `MemAvailable` on linux)",
    )
    p.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=None,
        help="the most steps which run at the same time; 1 runs them one after "
        "the other, each on the cores it is given, to time them alone (default: "
        "as many as the cores and the memory allow)",
    )
    p.add_argument(
        "--steps",
        type=_names,
        default=[],
        help="comma separated steps which run, every step by default",
    )
    p.add_argument(
        "--skip",
        type=_names,
        default=[],
        help="comma separated steps which do not run",
    )
    p.add_argument(
        "--from",
        dest="start",
        default=None,
        help="the first step which runs, e.g. to continue a run which failed",
    )
    p.add_argument(
        "-k",
        "--keep-going",
        action="store_true",
        help="after a step failed, run the steps which are not `after` it; "
        "without, every step which did not start is skipped",
    )
    p.add_argument(
        "-r",
        "--results-dir",
        type=Path,
        default=model.results_dir,
        help="the results, `{results}` of the arguments of a step, so a pipeline "
        "whose steps write below it writes there (default: the results of the "
        "model, %(default)s)",
    )
    p.add_argument(
        "-o",
        "--output_dir",
        type=Path,
        default=None,
        help="directory of the runs of the pipeline, a run in a folder of its "
        f"time (default: `{PIPELINE_DIR}` of the results)",
    )
    p.add_argument(
        "--list",
        action="store_true",
        help="list the steps with their command lines instead of running them",
    )
    return p


def pipeline_command(model: PKPDModel, args: Sequence[str] | None = None) -> Path:
    """Run the pipeline of a model, see `pkpdsim.pipeline`.

    Args:
        model: the model, the model object of its package.
        args: command line arguments, `sys.argv[1:]` by default.

    Returns:
        The folder of the run.

    Raises:
        SystemExit: with 1 if a step failed, with 130 on an interrupt.
    """
    from pkpdsim.pipeline import available_memory_gb, run_pipeline

    arguments = sys.argv[1:] if args is None else list(args)
    try:
        pipeline = model.load_pipeline()
    except (ValueError, TypeError) as err:
        p = pipeline_parser(model, [])
        if {"-h", "--help"} & set(arguments):
            p.parse_args(arguments)
        p.error(str(err))
    p = pipeline_parser(model, pipeline.names)
    options = p.parse_args(arguments)
    if options.cores < 1:
        p.error("--cores is at least 1")
    if options.jobs is not None and options.jobs < 1:
        p.error("--jobs is at least 1")
    if options.memory is not None and not options.memory > 0:
        p.error("--memory is more than 0")
    commands = [name for name in COMMANDS if name != "run_pipeline"]
    for step in pipeline.steps:
        if step.command not in commands:
            _failed(
                f"The step '{step.name}' of the pipeline of '{model.name}' runs "
                f"'{step.command}', which is no command of a pipeline: one of "
                f"{', '.join(commands)}."
            )
    try:
        steps = pipeline.select(options.steps, options.skip, options.start)
    except ValueError as err:
        p.error(str(err))
    if not steps:
        p.error("no step runs")
    results_dir = options.results_dir.resolve()
    if options.list:
        display.section("Pipeline", icon=":gear:")
        for step in pipeline.steps:
            mark = "" if step in steps else "  (skipped)"
            given = step.given_cores(options.cores)
            values = {"cores": given, "results": results_dir}
            console.print(
                f"[bold]{step.name}[/bold]{mark}: {step.command} {model.package} "
                f"{' '.join(step.arguments(values))}",
                soft_wrap=True,
            )
            needs = [
                "every core"
                if step.cores is None
                else f"{given} core{'' if given == 1 else 's'}",
                *([f"{step.memory_gb:g} GB"] if step.memory_gb else []),
                *([f"after {', '.join(step.after)}"] if step.after else []),
            ]
            console.print(
                f"    {', '.join(needs)}"
                + (f": {step.description}" if step.description else ""),
                style="dim",
                highlight=False,
            )
        return results_dir / PIPELINE_DIR
    memory = available_memory_gb() if options.memory is None else options.memory
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out = (options.output_dir or results_dir / PIPELINE_DIR) / stamp
    display.section(model.title, icon=":pill:")
    display.key_values(
        {
            "pipeline": pipeline.description or model.package,
            "steps": ", ".join(step.name for step in steps),
            "cores": options.cores,
            "memory": f"{memory:.1f} GB" if math.isfinite(memory) else "no bound",
            "jobs": options.jobs or "no bound",
        }
    )
    display.link("run", out)
    try:
        results = run_pipeline(
            model.package,
            "Pipeline",
            steps,
            results_dir,
            out,
            cores=options.cores,
            memory_gb=memory,
            jobs=options.jobs,
            keep_going=options.keep_going,
        )
    except KeyboardInterrupt:
        console.print(
            f"The pipeline was interrupted, see the logs in {out / 'logs'}.",
            style="error",
        )
        sys.exit(130)
    display.link("timings", out / "timings.tsv")
    failed = [result.step.name for result in results if result.status == "failed"]
    if failed:
        _failed(
            f"The steps {', '.join(failed)} failed, see their logs in {out / 'logs'}."
        )
    return out


DOTTED_PACKAGE = re.compile(r"^[A-Za-z_]\w*(\.[A-Za-z_]\w*)*$")
"""The form of a dotted package, e.g. `pkdb_models.models.hctz`."""


class ModelNotFoundError(LookupError):
    """A package which is not found or is no model package."""


def resolve_model(package: str) -> PKPDModel:
    """Get the model object `MODEL` of a model package.

    Args:
        package: the dotted name of the model package, e.g.
            `pkdb_models.models.hctz`.

    Returns:
        The model object of the package.

    Raises:
        ModelNotFoundError: if the name is no dotted package, the package is not
            found, it has no `MODEL`, its `MODEL` is no `PKPDModel` or belongs
            to another package. Any other error of the import of the package,
            e.g. a missing module which the package imports, is raised as it is,
            with its traceback.
    """
    if not DOTTED_PACKAGE.match(package):
        raise ModelNotFoundError(f"'{package}' is no dotted package.")
    try:
        module = importlib.import_module(package)
    except ModuleNotFoundError as err:
        # only the package itself or one of its parents is not found
        if err.name is not None and (
            package == err.name or package.startswith(f"{err.name}.")
        ):
            raise ModelNotFoundError(
                f"The model package '{package}' is not found."
            ) from err
        raise
    model = getattr(module, "MODEL", None)
    if model is None:
        raise ModelNotFoundError(f"The package '{package}' has no model object MODEL.")
    if not isinstance(model, PKPDModel):
        raise ModelNotFoundError(
            f"MODEL of the package '{package}' is no PKPDModel but a "
            f"{type(model).__name__}."
        )
    if model.package != package:
        raise ModelNotFoundError(
            f"MODEL of the package '{package}' belongs to the package "
            f"'{model.package}'."
        )
    return model


@dataclasses.dataclass(frozen=True)
class SlurmJob:
    """A job of Slurm of a command, see `main`.

    Attributes:
        label: what the job runs of the command, e.g. the problem of a fit, a
            part of the name of the job; empty for the whole command.
        args: the arguments of the command in the job, after the package.
        size: the CPUs and the time limit of the job.
        basis: what its size is estimated from, empty for the settings.
    """

    label: str
    args: list[str]
    size: JobSize
    basis: str = ""


@dataclasses.dataclass(frozen=True)
class Command:
    """A command of the models, a console script of pkpdsim.

    Attributes:
        name: the name of the console script.
        description: what the command does, the description of its help.
        function: the command as a function of the model and the arguments
            after the model package.
        fits: the command needs the fit definitions of the model.
        slurm_jobs: the jobs of the command with `--slurm` by the model, the
            arguments and the settings of the jobs; one job of `command_cpus`
            CPUs and the time limit of the role `command` without.
    """

    name: str
    description: str
    function: Callable[[PKPDModel, Sequence[str]], object]
    fits: bool
    slurm_jobs: (
        Callable[[PKPDModel, Sequence[str], SlurmSettings], list[SlurmJob]] | None
    ) = None


COMMANDS: dict[str, Command] = {
    command.name: command
    for command in (
        Command(
            name="run_simulation",
            description="Run the model factory, the simulation experiments and "
            "the extra actions of a model.",
            function=run_command,
            fits=False,
        ),
        Command(
            name="run_fit",
            description="Fit the parameters of a model and analyse their "
            "identifiability, or adopt a finished fit.",
            function=fit_command,
            fits=True,
            slurm_jobs=fit_slurm_jobs,
        ),
        Command(
            name="run_report",
            description="Report stored parameters of a model.",
            function=report_command,
            fits=True,
        ),
        Command(
            name="run_identifiability",
            description="Analyse the identifiability of stored parameters of a model.",
            function=identifiability_command,
            fits=True,
        ),
        Command(
            name="run_credibility",
            description="Assess the contexts of use of a model against its "
            "adopted fits.",
            function=credibility_command,
            fits=True,
        ),
        Command(
            name="run_sensitivity",
            description="Run the sensitivity analyses of a model over the "
            "groups of its simulations.",
            function=sensitivity_command,
            fits=False,
        ),
        Command(
            name="run_petab",
            description="Write the fit problems of a model as PEtab v2, its "
            "training and its validation problems, each with a README.",
            function=petab_command,
            fits=True,
        ),
        Command(
            name="run_pipeline",
            description="Run the pipeline of a model: its commands, side by "
            "side where they may, timed and logged.",
            function=pipeline_command,
            fits=False,
        ),
    )
}
"""The commands by the names of their console scripts."""


def profile_dir(model: PKPDModel, command: str) -> Path:
    """Get a new folder of the profile of a command in the results of a model.

    Args:
        model: the model.
        command: the name of the command, a key of `COMMANDS`.

    Returns:
        `profiling/<command>_<time>` of the results of the model, not created.
    """
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    return model.results_dir / PROFILE_DIR / f"{command}_{stamp}"


def command_parser(command: Command) -> argparse.ArgumentParser:
    """Get the parser of a command before its model is known.

    The options of a command depend on the model, so this parser only prints
    the general usage and the errors of the model package.
    """
    p = argparse.ArgumentParser(
        prog=command.name,
        usage=(
            f"{command.name} PACKAGE [{PROFILE_OPTION}] [{SLURM_OPTION}] "
            f"[{PROGRESS_OPTION} MODE] [options]"
        ),
        description=command.description,
        epilog=f"`{command.name} PACKAGE --help` shows the options of the model.",
    )
    p.add_argument(
        "package",
        metavar="PACKAGE",
        help="the dotted name of the model package, which defines the model "
        "object MODEL, e.g. pkdb_models.models.hctz",
    )
    p.add_argument(
        PROFILE_OPTION,
        action="store_true",
        help="run the command under the sampling profiler of python 3.15 and "
        "write its flame graph and statistics into profiling/ of the results "
        "of the model (`sbmlsim.run.profiling`)",
    )
    p.add_argument(
        SLURM_OPTION,
        action="store_true",
        help="submit the command as one job of Slurm which runs its analyses "
        "on its own CPUs, a fit as a job of a CPU per start and the time "
        "estimated from its newest fit, every problem of run_fit --all-subsets as a job of "
        "its own (`sbmlsim.run.slurm`, the settings of "
        "~/.config/sbmlsim/slurm.toml or $SBMLSIM_SLURM_CONFIG); the logs are "
        "in slurm/ of the results of the model",
    )
    p.add_argument(
        PROGRESS_OPTION,
        metavar="MODE",
        choices=PROGRESS_NAMES,
        help="how the progress of the runs of the command is shown: auto (the "
        "bars of a terminal, a line of the log otherwise), bar, log or none; "
        "the events of the progress are written whatever is chosen "
        "(`sbmlsim.progress`)",
    )
    return p


def _progress_setting(args: Sequence[str]) -> list[str]:
    """Take the progress out of the arguments of a command and set it.

    `--progress MODE` and `--progress=MODE` anywhere after the model package
    set the environment variable `SBMLSIM_PROGRESS`, which every run of the
    command and every process it starts reads, see `sbmlsim.progress.resolve`.
    The option is taken out of the arguments, so the parser of the command
    does not see it, as `--profile` is.

    Args:
        args: the arguments after the model package.

    Returns:
        The arguments without the option.

    Raises:
        ValueError: for a mode which is no rendering of the progress and for
            the option without one.
    """
    rest: list[str] = []
    args = list(args)
    index = 0
    while index < len(args):
        argument = args[index]
        if argument == PROGRESS_OPTION:
            if index + 1 == len(args):
                raise ValueError(f"{PROGRESS_OPTION} needs one of {PROGRESS_NAMES}")
            value, index = args[index + 1], index + 2
        elif argument.startswith(f"{PROGRESS_OPTION}="):
            value, index = argument.split("=", 1)[1], index + 1
        else:
            rest.append(argument)
            index += 1
            continue
        if value.strip().lower() not in PROGRESS_NAMES:
            raise ValueError(
                f"the progress '{value}' is none of {PROGRESS_NAMES} "
                f"({PROGRESS_OPTION})"
            )
        os.environ[PROGRESS_ENV] = value.strip().lower()
    return rest


def _submit_to_slurm(
    p: argparse.ArgumentParser,
    command: Command,
    model: PKPDModel,
    package: str,
    rest: list[str],
) -> None:
    """Submit a command as one job of Slurm, or as its jobs, see `main`.

    A job runs the command on its own CPUs (`sbmlsim.run.slurm.submit_command`),
    its analyses in its processes. Its size is the one of the command
    (`Command.slurm_jobs`), e.g. a fit has a CPU per start and the time its
    adopted fit took, else `command_cpus` and the time limit of the role
    `command` of the settings. The logs are in `slurm/` of the results of the
    model.
    """
    from sbmlsim.run.slurm import JobSize, submit_command
    from sbmlsim.run.slurm_settings import load_slurm_settings

    try:
        settings = load_slurm_settings()
    except ConfigurationError as err:
        p.error(str(err))
    jobs = (
        command.slurm_jobs(model, rest, settings)
        if command.slurm_jobs is not None
        else [
            SlurmJob(
                label="",
                args=rest,
                size=JobSize(
                    cpus=settings.command_cpus, time=settings.time_of("command")
                ),
            )
        ]
    )
    log_dir = model.results_dir / "slurm"
    # the progress of the command, which `main` took out of its arguments
    progress = os.environ.get(PROGRESS_ENV)
    shown = [PROGRESS_OPTION, progress] if progress in PROGRESS_NAMES else []
    submitted: list[str] = []
    for job in jobs:
        argv = [
            *(sys.executable, "-m", "pkpdsim.cli", command.name, package),
            *shown,
            *job.args,
        ]
        what = " ".join(part for part in (command.name, job.label) if part)
        try:
            job_id = submit_command(
                argv,
                settings,
                name="-".join(
                    part
                    for part in ("pkpdsim", command.name, model.name, job.label)
                    if part
                ),
                log_dir=log_dir,
                cpus=job.size.cpus,
                time=job.size.time,
            )
        except ConfigurationError as err:
            if not submitted:
                p.error(str(err))
            _failed(
                f"{what} of {model.name} was not submitted: {err}; the jobs "
                f"{', '.join(submitted)} were submitted, the jobs after it not."
            )
        submitted.append(job_id)
        estimate = (
            f", {job.size.seconds / 60:.0f} min estimated from {job.basis}"
            if job.basis and job.size.seconds is not None
            else ""
        )
        sys.stdout.write(
            f"submitted {what} of {model.name} as the job {job_id} of Slurm: "
            f"{job.size.cpus} CPUs, time limit {job.size.time}{estimate}; its log "
            f"in {log_dir}\n"
        )


def main(name: str, argv: Sequence[str] | None = None) -> None:
    """Run a command with the model package as the first argument.

    The model is resolved first, since the options of the command depend on it;
    the arguments after the package are the arguments of the command.

    Args:
        name: the name of the command, a key of `COMMANDS`.
        argv: the command line arguments, `sys.argv[1:]` by default.
    """
    command = COMMANDS[name]
    args = list(sys.argv[1:] if argv is None else argv)
    p = command_parser(command)
    if not args:
        p.error("the model package is required")
    if args[0] in ("-h", "--help"):
        p.print_help()
        p.exit()
    if args[0].startswith("-"):
        p.error(f"the model package is the first argument, not '{args[0]}'")
    package, *rest = args
    try:
        rest = _progress_setting(rest)
    except ValueError as err:
        p.error(str(err))
    try:
        model = resolve_model(package)
    except ModelNotFoundError as err:
        p.error(str(err))
    if command.fits and not model.fits:
        p.error(f"the model '{model.name}' ({package}) has no fit definitions")
    if SLURM_OPTION in rest:
        if PROFILE_OPTION in rest:
            p.error(
                f"{SLURM_OPTION} and {PROFILE_OPTION} do not go together: profile "
                "the command on one machine"
            )
        rest = [arg for arg in rest if arg != SLURM_OPTION]
        _submit_to_slurm(p, command, model, package, rest)
        return
    if PROFILE_OPTION in rest:
        rest = [arg for arg in rest if arg != PROFILE_OPTION]
        if not profiler_available():
            p.error(
                f"{PROFILE_OPTION} needs the sampling profiler of python 3.15, "
                f"this is python {sys.version.split()[0]}"
            )
        code = run_profiled(
            [name, package, *rest], profile_dir(model, name), module="pkpdsim.cli"
        )
        if code:
            sys.exit(code)
        return
    command.function(model, rest)


def run_simulation_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_simulation`, see `run_command`."""
    main("run_simulation", argv)


def run_fit_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_fit`, see `fit_command`.

    Returns nothing: a console script exits with the return value of the
    function it calls, and 1 for anything which is not `None` or an int.
    """
    main("run_fit", argv)


def run_report_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_report`, see `report_command`."""
    main("run_report", argv)


def run_identifiability_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_identifiability`, see `identifiability_command`."""
    main("run_identifiability", argv)


def run_credibility_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_credibility`, see `credibility_command`."""
    main("run_credibility", argv)


def run_sensitivity_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_sensitivity`, see `sensitivity_command`."""
    main("run_sensitivity", argv)


def run_petab_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_petab`, see `petab_command`."""
    main("run_petab", argv)


def run_pipeline_main(argv: Sequence[str] | None = None) -> None:
    """The console script `run_pipeline`, see `pipeline_command`."""
    main("run_pipeline", argv)


if __name__ == "__main__":
    # `python -m pkpdsim.cli <command> <package> ...`, which the profiler runs;
    # its exit code goes to the profiler through a file (`record_exit_code`)
    try:
        main(sys.argv[1], sys.argv[2:])
    except SystemExit as stop:
        record_exit_code(stop.code)
        raise
    except BaseException:
        record_exit_code(1)
        raise
    record_exit_code(0)
