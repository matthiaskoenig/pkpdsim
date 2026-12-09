"""`--slurm`: a command submitted as a job whose analyses run on Slurm."""

import os
import sys
from pathlib import Path

import pytest

from pkpdsim.cli import main
from pkpdsim_toy import MODEL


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
        f'printf "%s\\n" "$@" > "{record}.args"\n'
        f'cat > "{record}.script"\n'
        "echo 4242\n",
        encoding="utf-8",
    )
    script.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("SBMLSIM_SLURM_CONFIG", raising=False)
    return record


def test_slurm_submits_the_command_as_a_driver_job(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    main("run_simulation", ["pkpdsim_toy", "--action", "simulate", "--slurm"])

    script = Path(f"{sbatch}.script").read_text(encoding="utf-8")
    args = Path(f"{sbatch}.args").read_text(encoding="utf-8").splitlines()
    assert "export SBMLSIM_EXECUTOR=slurm" in script
    command = script.strip().splitlines()[-1]
    assert command.endswith(
        "-m pkpdsim.cli run_simulation pkpdsim_toy --action simulate"
    )
    assert "--slurm" not in command
    assert f"--job-name=pkpdsim-run_simulation-{MODEL.name}" in args
    log = MODEL.results_dir / "slurm"
    assert any(arg.startswith(f"--output={log}") for arg in args)
    out = capsys.readouterr().out
    assert "4242" in out
    assert str(log) in out


def test_slurm_and_profile_are_refused_together(
    sbatch: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main("run_simulation", ["pkpdsim_toy", "--slurm", "--profile"])
    assert exit_info.value.code == 2
    assert "--slurm" in capsys.readouterr().err
    assert not Path(f"{sbatch}.args").exists()
