"""Translate paired DDI evaluations into model report blocks."""

import json
from collections.abc import Callable
from pathlib import Path

from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.report.document import p
from sbmlsim.report.figures import save_figure

from pkpdsim.report.evidence import Evidence, number, read_rows, table


def _regimen(doses: list[dict]) -> str:
    """Distinguish a single dose from repeated or changing regimens."""
    parts = []
    for dose in doses:
        count = len(dose["times_min"])
        repeat = f"{count} × " if count > 1 else ""
        parts.append(f"{repeat}{dose['mg']:g} mg {dose['route'].upper()}")
    return " + ".join(parts)


def interactions(
    evidence: Evidence,
    results: list[Path],
    charts: Path,
    *,
    study_id: Callable[[str], str] = str,
    effect_reference: Callable[[str], str] | None = None,
) -> None:
    """Attach DDI records, including interventions, constants and endpoint ratios.

    Plots are on the victim clock. Restrict infinite windows to the last
    measured time for display only. All untruncated values remain downloadable.
    Optional display conventions apply to tables and captions. The linked
    protocol retains its original identifiers and full source records.
    """
    if not results:
        return
    charts.mkdir(parents=True, exist_ok=True)
    protocols = []
    measurements = []
    actions = []
    sources = []
    seen = set()
    for folder in results:
        protocol = json.loads((folder / "protocol.json").read_text(encoding="utf-8"))
        key = study_id(protocol["id"])
        if not key or Path(key).name != key or key in {".", ".."} or "\\" in key:
            raise ValueError(f"Invalid study identifier {key!r}")
        if key in seen:
            raise ValueError(f"Duplicate interaction {key}")
        seen.add(key)
        victim = protocol["victim"]
        perpetrator = protocol["perpetrator"]
        if evidence.name not in (victim, perpetrator):
            raise ValueError(f"Interaction {key} has no participant {evidence.name}")
        roles = [("victim", victim), ("perpetrator", perpetrator)]
        if "control_victim_doses" in protocol:
            roles.append(("control_victim", victim))
        for role, model in roles:
            for dose in protocol[role + "_doses"]:
                protocols.append(
                    (
                        key,
                        role,
                        model,
                        dose["route"],
                        dose["mg"],
                        ", ".join(str(t) for t in dose["times_min"]),
                    )
                )
        for effect in protocol["effects"]:
            constants = ", ".join(
                f"{k} = {v}"
                for k, v in effect.items()
                if k not in ("source", "kind", "protein")
            )
            actions.append((key, effect["protein"], effect["kind"], constants))
            reference = effect.get("source")
            if reference and effect_reference:
                reference = effect_reference(reference)
            sources.append((key, effect["protein"], reference))
        sources.append((key, "Study", protocol.get("reference")))
        for file in (
            "protocol.json",
            "summary.json",
            "curves.tsv",
            "profiles.tsv",
            "ratios.tsv",
        ):
            if (folder / file).is_file():
                evidence.files[f"ddi/{key}/{file}"] = folder / file
        for row in read_rows(folder / "ratios.tsv"):
            window = f"{row.get('start_min', '')} to {row.get('control_end_min', '')} / {row.get('treatment_end_min', '')}"
            measurements.append(
                (
                    key,
                    row["endpoint"],
                    window,
                    number(row["reported"]),
                    number(row["predicted"]),
                    number(row["fold_error"]),
                    " · ".join(
                        [
                            row.get("status", ""),
                            *(
                                ["unequal dose"]
                                if row.get("matched_doses") == "False"
                                else []
                            ),
                            *(
                                ["unequal window"]
                                if row.get("matched_window") == "False"
                                else []
                            ),
                        ]
                    ),
                )
            )
        observed = read_rows(folder / "profiles.tsv")
        curves = read_rows(folder / "curves.tsv")
        if not curves or not observed:
            continue
        start, end = protocol["window_min"]
        stop = float(end)
        if end == "inf" and observed:
            stop = max(float(r["time_min"]) for r in observed)
        if not any(start <= float(r["time_min"]) <= stop for r in observed):
            continue
        metadata = protocol.get("metadata") or {}
        title = metadata.get("study") or key
        n = metadata.get("n")
        if type(n) is int and n > 0:
            title += f" · n={n}"
        alone = _regimen(protocol["victim_doses"])
        added = _regimen(protocol["perpetrator_doses"])
        study = title
        title += f" · {alone} + {perpetrator} {added}"
        if key != study:
            title += f" · {key}"
        chart = Chart(
            max(670.0, 36 + 10 * len(title)), 410.0, title=title, thinning=None
        )
        plot = chart.plot(
            x=ChartAxis(label="Time from analysis start", unit="h"),
            y=ChartAxis(label=victim.capitalize(), unit=curves[0]["unit"]),
            legend_size=11,
        )
        for arm, color in [("control", "#1d2024"), ("treatment", "#d2462a")]:
            for data, label in [(curves, "Model"), (observed, "Data")]:
                points = [
                    r
                    for r in data
                    if r["arm"] == arm and start <= float(r["time_min"]) <= stop
                ]
                if not points:
                    continue
                column = "observed" if data is observed else "predicted"
                kinds = sorted({r["error_kind"] for r in points if r.get("error_kind")})
                suffix = " (" + ", ".join(kinds) + ")" if kinds else ""
                distances = None
                if kinds:
                    distances = {
                        side: [
                            float(r["error_" + side])
                            if r.get("error_" + side)
                            else float("nan")
                            for r in points
                        ]
                        for side in ("low", "high")
                    }
                plot.curve(
                    [(float(r["time_min"]) - start) / 60 for r in points],
                    [float(r[column]) for r in points],
                    color=color,
                    label=f"{arm.capitalize()} {label.lower()}{suffix}",
                    yerr=distances,
                    error_cap=3 if distances else 0,
                    marker="circle" if data is observed else "none",
                    line="none" if data is observed else "solid",
                )
        path = charts / f"interaction-{len(seen)}.svg"
        save_figure(chart, path)
        first = min(t for d in protocol["perpetrator_doses"] for t in d["times_min"])
        offset = (start - first) / 60
        timing = f"Analysis starts {abs(offset):g} h {'after' if offset >= 0 else 'before'} the first {perpetrator} dose."
        control = _regimen(
            protocol.get("control_victim_doses", protocol["victim_doses"])
        )
        evidence.figures.append(
            (
                f"{study} · {key} · Control received {victim} {control}. Treatment combined {victim} {alone} with {perpetrator} {added}. {timing}",
                path,
            )
        )
    evidence.ddi += len(seen)
    evidence.section(
        "Drug interactions",
        p(
            "Treatment over control for victim AUC and maximum concentration. Times are minutes. Window ends are shown for control and treatment separately. Different intervals can bias the ratio. Fold error is the larger of prediction over observation and its reciprocal. Comparisons may share controls."
        ),
        table(
            "Paired exposure ratios",
            (
                "Study",
                "Endpoint",
                "Window",
                "Observed",
                "Predicted",
                "Fold error",
                "Status",
            ),
            measurements,
            "ddi-ratios",
            "lllrrrl",
        ),
        table(
            "Interventions in the paired protocols",
            ("Study", "Role", "Model", "Route", "mg", "Dose times"),
            protocols,
            "ddi-doses",
        ),
        table(
            "Effects on shared proteins in the combined model",
            ("Study", "Protein", "Mechanism", "Constants"),
            actions,
            "ddi-effects",
        ),
        table(
            "Sources of exposure and interaction parameters",
            ("Study", "Evidence", "Reference"),
            sources,
            "ddi-sources",
        ),
    )
