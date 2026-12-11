"""`--slurm`: a command submitted as one job of Slurm, a fit as a job of its size."""

import json
import os
import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import pytest
from sbmlsim.run.slurm import fit_job
from sbmlsim.run.slurm_settings import SlurmSettings

from pkpdsim.cli import fit_command, main
from pkpdsim.model import PKPDModel
from pkpdsim_toy import MODEL

type AsModel = Callable[[PKPDModel], PKPDModel]

#: the default settings of the jobs, the tests have no file of settings
SETTINGS = SlurmSettings()


@pytest.fixture
def sbatch(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Put an `sbatch` on the path which keeps its arguments and its script."""
    if sys.platform == "win32":
        pytest.skip("Slurm runs on posix, the fake sbatch is a script of bash")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    record = tmp_path / "sbatch"
    script = bin_dir / "sbatch"
    script.write_text(
        "#!/bin/bash\n"
        # the arithmetic drops the padding of the count of BSD wc (macOS)
        f'n=$(($(ls "{record}".*.args 2>/dev/null | wc -l)))\n'
        f'printf "%s\\n" "$@" > "{record}.$n.args"\n'
        f'cat > "{record}.$n.script"\n'
        'echo "424$n"\n',
        encoding="utf-8",
    )
    script.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("SBMLSIM_SLURM_CONFIG", raising=False)
    return record


def _jobs(record: Path) -> list[tuple[list[str], str]]:
    """Get the arguments and the script of every job the fake sbatch took."""
    jobs = []
    for n in range(len(list(record.parent.glob(f"{record.name}.*.args")))):
        args = Path(f"{record}.{n}.args").read_text(encoding="utf-8").splitlines()
        script = Path(f"{record}.{n}.script").read_text(encoding="utf-8")
        jobs.append((args, script))
    return jobs


def _option(args: list[str], name: str) -> str | None:
    """Get the value of an option of sbatch, `--name=value`."""
    values = [a.split("=", 1)[1] for a in args if a.startswith(f"--{name}=")]
    return values[-1] if values else None


def _command(script: str) -> str:
    """Get the command line of the script of a job, its last line."""
    return script.strip().splitlines()[-1]


def test_slurm_submits_the_command_as_one_job(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    main("run_simulation", ["pkpdsim_toy", "--action", "simulate", "--slurm"])

    ((args, script),) = _jobs(sbatch)
    # the analyses of the command run in the job, not as jobs of their own
    assert "export SBMLSIM_EXECUTOR=local" in script
    command = _command(script)
    assert command.endswith(
        "-m pkpdsim.cli run_simulation pkpdsim_toy --action simulate"
    )
    assert "--slurm" not in command
    assert _option(args, "job-name") == f"pkpdsim-run_simulation-{MODEL.name}"
    assert _option(args, "cpus-per-task") == str(SETTINGS.command_cpus)
    assert _option(args, "time") == SETTINGS.time_of("command")
    log = MODEL.results_dir / "slurm"
    assert (_option(args, "output") or "").startswith(str(log))
    out = capsys.readouterr().out
    assert "4240" in out
    assert str(log) in out


def test_a_fit_is_one_job_of_a_cpu_per_start(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    main("run_fit", ["pkpdsim_toy", "--slurm", "--runs", "3", "--no-identifiability"])

    ((args, script),) = _jobs(sbatch)
    assert "export SBMLSIM_EXECUTOR=local" in script
    assert _command(script).endswith(
        "-m pkpdsim.cli run_fit pkpdsim_toy --runs 3 --no-identifiability "
        "--subset DECAY --cores 3"
    )
    assert _option(args, "job-name") == f"pkpdsim-run_fit-{MODEL.name}-DECAY"
    assert _option(args, "cpus-per-task") == "3"
    # without an adopted fit of the problem nothing estimates its time
    assert _option(args, "time") == SETTINGS.time_of("command")
    out = capsys.readouterr().out
    assert "DECAY" in out
    assert "3 CPUs" in out


def test_the_profiles_of_a_fit_ask_for_a_cpu_per_scan(sbatch: Path) -> None:
    main("run_fit", ["pkpdsim_toy", "--slurm", "--runs", "1", "--identifiability"])

    ((args, script),) = _jobs(sbatch)
    # one parameter, a scan of its profile in each direction
    assert _option(args, "cpus-per-task") == "2"
    assert _command(script).endswith("--subset DECAY --cores 2")


def test_the_cores_of_a_fit_are_the_cpus_of_its_job(sbatch: Path) -> None:
    main("run_fit", ["pkpdsim_toy", "--slurm", "--runs", "40", "--cores", "5"])

    ((args, script),) = _jobs(sbatch)
    assert _option(args, "cpus-per-task") == "5"
    assert _command(script).endswith("--cores 5 --subset DECAY --cores 5")


def test_the_time_of_a_fit_comes_from_its_adopted_fit(
    sbatch: Path, fits_dir: Path, as_model: AsModel, tmp_path: Path
) -> None:
    (record,) = fits_dir.iterdir()
    as_model(MODEL.replace(fits_dir=fits_dir, adopted_ids=(record.name,)))
    main(
        "run_fit",
        [
            *("pkpdsim_toy", "--slurm", "--runs", "8", "--identifiability"),
            *("--output_dir", str(tmp_path)),
        ],
    )

    ((args, _),) = _jobs(sbatch)
    size = fit_job(SETTINGS, starts=8, profiles=1, records=record)
    assert size.seconds is not None
    assert _option(args, "cpus-per-task") == "8"
    assert _option(args, "time") == size.time


def test_the_newest_fit_of_a_problem_sizes_its_job(
    sbatch: Path, fits_dir: Path, as_model: AsModel, tmp_path: Path
) -> None:
    (record,) = fits_dir.iterdir()
    as_model(MODEL.replace(fits_dir=fits_dir, adopted_ids=(record.name,)))
    # a later fit of the problem, e.g. on the cluster, whose starts took longer
    newer = tmp_path / "fit" / "DECAY_29990101_000000__abcde"
    shutil.copytree(record, newer)
    result = json.loads(
        (newer / "optimization_result.json").read_text(encoding="utf-8")
    )
    for run in result["fits"]:
        run["duration"] = 3600.0
    (newer / "optimization_result.json").write_text(
        json.dumps(result), encoding="utf-8"
    )
    spec = {"algorithm": "LSQ", "studies": None, "start": None, "timeout": None}
    (newer / "spec.json").write_text(json.dumps(spec), encoding="utf-8")
    # one of another problem and a short trial of the problem size nothing
    shutil.copytree(newer, tmp_path / "fit" / "OTHER_29991231_000000__abcde")
    trial = tmp_path / "fit" / "DECAY_29991231_000000__abcde"
    shutil.copytree(newer, trial)
    (trial / "spec.json").write_text(
        json.dumps({**spec, "studies": ["ToyDecay"]}), encoding="utf-8"
    )
    main(
        "run_fit",
        [
            *("pkpdsim_toy", "--slurm", "--runs", "8", "--no-identifiability"),
            *("--output_dir", str(tmp_path / "fit")),
        ],
    )

    ((args, _),) = _jobs(sbatch)
    assert _option(args, "time") == fit_job(SETTINGS, starts=8, records=newer).time
    assert _option(args, "time") != fit_job(SETTINGS, starts=8, records=record).time


def test_every_fit_of_a_model_is_a_job_of_its_own(
    sbatch: Path, as_model: AsModel, capsys: pytest.CaptureFixture[str]
) -> None:
    as_model(MODEL.replace(fits=".fitting:TWO_PROBLEMS"))
    main("run_fit", ["pkpdsim_toy", "--slurm", "--all-subsets", "--runs", "2"])

    jobs = _jobs(sbatch)
    assert [_option(args, "job-name") for args, _ in jobs] == [
        f"pkpdsim-run_fit-{MODEL.name}-DECAY",
        f"pkpdsim-run_fit-{MODEL.name}-SLOW",
    ]
    for (_, script), subset in zip(jobs, ("DECAY", "SLOW"), strict=True):
        command = _command(script)
        assert "--all-subsets" not in command
        assert command.endswith(f"--runs 2 --subset {subset} --cores 2")
    out = capsys.readouterr().out
    assert "4240" in out
    assert "4241" in out


def test_an_adoption_is_not_submitted(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(
            "run_fit",
            ["pkpdsim_toy", "--slurm", "--adopt", "DECAY_20260101_000000__abcde"],
        )
    assert exit_info.value.code == 2
    assert "--adopt" in capsys.readouterr().err
    assert _jobs(sbatch) == []


def test_every_fit_of_a_model_runs_here_one_after_the_other(
    tmp_path: Path, as_model: AsModel
) -> None:
    model = as_model(MODEL.replace(fits=".fitting:TWO_PROBLEMS"))
    runs = fit_command(
        model,
        [
            "--all-subsets",
            "--runs",
            "1",
            "--no-identifiability",
            "--no-mapping-figures",
            "--output_dir",
            str(tmp_path),
        ],
    )
    assert sorted(key.split("_")[0] for key in runs) == ["DECAY", "SLOW"]
    for path in runs.values():
        assert (path / "parameters.json").is_file()


@pytest.mark.parametrize(
    "options",
    [
        ["--subset", "DECAY"],
        ["--experiments", "ToyDecay"],
        ["--parameter", "k"],
        ["--start", "start.json"],
        ["--name", "report"],
    ],
)
def test_every_fit_refuses_the_options_of_one_problem(
    options: list[str], capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as exit_info:
        fit_command(MODEL, ["--all-subsets", *options])
    assert exit_info.value.code == 2
    assert "--all-subsets" in capsys.readouterr().err


def test_slurm_and_profile_are_refused_together(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main("run_simulation", ["pkpdsim_toy", "--slurm", "--profile"])
    assert exit_info.value.code == 2
    assert "--slurm" in capsys.readouterr().err
    assert _jobs(sbatch) == []


@pytest.mark.parametrize(
    "options",
    [
        ["--all"],
        ["--cores", "0"],
        ["--cross-validation", "DECAY_20260101_000000__abcde"],
        ["--cross-validation", "nofit"],
    ],
)
def test_a_fit_job_of_invalid_options_is_not_submitted(
    sbatch: Path, options: list[str], capsys: pytest.CaptureFixture[str]
) -> None:
    # an abbreviation would reach the job as it is given, so none is taken
    with pytest.raises(SystemExit) as exit_info:
        main("run_fit", ["pkpdsim_toy", "--slurm", *options])
    assert exit_info.value.code == 2
    assert _jobs(sbatch) == []


def test_the_cross_validation_of_an_adopted_fit_is_a_job(
    sbatch: Path, fits_dir: Path, as_model: AsModel
) -> None:
    (record,) = fits_dir.iterdir()
    as_model(MODEL.replace(fits_dir=fits_dir, adopted_ids=(record.name,)))
    main("run_fit", ["pkpdsim_toy", "--slurm", "--cross-validation", record.name])

    ((args, script),) = _jobs(sbatch)
    assert _option(args, "job-name") == f"pkpdsim-run_fit-{MODEL.name}-cv-DECAY"
    assert _option(args, "cpus-per-task") == str(SETTINGS.command_cpus)
    assert _command(script).endswith(
        f"--cross-validation {record.name} --cores {SETTINGS.command_cpus}"
    )


def test_a_fit_of_every_experiment_on_its_own_has_the_time_of_a_command(
    sbatch: Path, fits_dir: Path, as_model: AsModel
) -> None:
    (record,) = fits_dir.iterdir()
    as_model(MODEL.replace(fits_dir=fits_dir, adopted_ids=(record.name,)))
    main("run_fit", ["pkpdsim_toy", "--slurm", "--strategy", "SINGLE"])

    ((args, _),) = _jobs(sbatch)
    assert _option(args, "time") == SETTINGS.time_of("command")


def test_the_progress_of_the_command_reaches_its_job(
    sbatch: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # restored after the test, `main` sets the variable of the option
    monkeypatch.setenv("SBMLSIM_PROGRESS", "none")
    main("run_fit", ["pkpdsim_toy", "--slurm", "--progress", "log", "--runs", "2"])

    ((_, script),) = _jobs(sbatch)
    assert "run_fit pkpdsim_toy --progress log --runs 2" in _command(script)
