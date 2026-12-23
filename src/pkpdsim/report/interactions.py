"""Translate paired DDI evaluations into model report blocks."""

import json
from pathlib import Path

from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.report.document import p
from sbmlsim.report.figures import save_figure

from pkpdsim.report.evidence import Evidence, number, read_rows, table


def interactions(evidence: Evidence, results: list[Path], charts: Path) -> None:
    """Attach DDI records, including interventions, constants and endpoint ratios.

    Plots are on the victim clock. Restrict infinite windows to the last
    measured time for display only. All untruncated values remain downloadable.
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
        key = protocol["id"]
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
            sources.append((key, effect["protein"], effect.get("source")))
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
        if not curves:
            continue
        start, end = protocol["window_min"]
        stop = float(end)
        if end == "inf" and observed:
            stop = max(float(r["time_min"]) for r in observed)
        chart = Chart(670.0, 410.0)
        plot = chart.plot(
            x=ChartAxis(label="Time from analysis start", unit="h"),
            y=ChartAxis(label=victim.capitalize(), unit=curves[0]["unit"]),
            legend_size=11,
        )
        for arm, color in [("control", "#116461"), ("treatment", "#ad491c")]:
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
        evidence.figures.append(
            (f"{key} · {victim} with and without {perpetrator}", path)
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
