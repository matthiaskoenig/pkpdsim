"""Recover numerical charts for fits distributed as static vector images."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pkpdsim.model import PKPDModel


def _original(path: Path, archives: list[Path]) -> Path | None:
    """Only reuse a sidecar from a matching export of this exact figure."""
    if path.with_suffix(".json").is_file():
        return path
    for archive in archives:
        svg = archive / path.parent.parent.name / "plots" / path.name
        if (
            svg.with_suffix(".json").is_file()
            and svg.is_file()
            and svg.read_bytes() == path.read_bytes()
        ):
            return svg
    return None


def diagnostic_plots(
    model: PKPDModel,
    figures: list[tuple[str, Path]],
    destination: Path,
    archive: Path | None = None,
) -> list[tuple[str, Path]]:
    """Use saved chart data first, then rebuild missing diagnostics of adopted fits.

    Never fit or change the records. Profile likelihood and optimization curves
    use the archived results. Paired observations require simulations with the
    current problem, so tag them separately from the historical scores.
    """
    if not figures:
        return []
    archives = [model.fit_dir]
    if archive is not None:
        archives.append(archive)
    groups = {fid: key for key, fid in model.adopted_fits().items()}
    output = []
    definitions = None
    reports = {}
    for caption, path in figures:
        original = _original(path, archives)
        if original is not None:
            output.append((caption, original))
            continue
        folder = path.parent.parent
        fid = folder.name
        label = path.stem
        paired = label in {"bland_altman", "goodness_of_fit"}
        profiles = label == "profiles" or label.startswith("profiles_")
        if fid not in groups or not (
            profiles or paired or label in {"traces", "waterfall"}
        ):
            output.append((caption, path))
            continue
        from sbmlsim.fit.cli import report_from_records
        from sbmlsim.fit.identifiability import plot_profiles

        if definitions is None:
            definitions = model.load_fit_definitions()
        if fid not in reports:
            reports[fid] = report_from_records(
                definitions[groups[fid]], folder, opid=fid, mapping_figures=False
            )
        report = reports[fid]
        target = destination / fid / path.name
        target.parent.mkdir(parents=True, exist_ok=True)
        if profiles:
            if report.identifiability is None:
                raise ValueError(f"No profile likelihood record for {fid}")
            page = int(label.split("_")[1]) if "_" in label else 1
            plot_profiles(report.identifiability, target, page=page)
        else:
            if paired:
                # New observation groups can require extra residual error scales.
                # They enter the objective, never the deterministic predictions.
                # Only supply defaults on this local report, never a model parameter.
                defaults = set()
                for parameter_set in report.parameter_sets:
                    for noise in report.problem.noise_parameters:
                        if noise.pid not in parameter_set.values:
                            if noise.start_value is None:
                                raise ValueError(
                                    f"Missing residual error scale for {noise.pid} in {fid}"
                                )
                            parameter_set.values[noise.pid] = noise.start_value
                            parameter_set.units[noise.pid] = noise.unit
                            defaults.add(noise.pid)
                caption += " · Current model and study mappings at the archived parameter values. Scores in Assessment refer to the original fit."
                if defaults:
                    caption += (
                        " New observation groups use default residual error scales."
                    )
            getattr(report, f"plot_{label}")(target)
        if not target.with_suffix(".json").is_file():
            raise ValueError(f"Missing numerical diagnostic for {fid}/{label}")
        output.append((caption, target))
    return output
