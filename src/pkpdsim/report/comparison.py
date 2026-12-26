"""Pair performance by fit and describe the evidence behind library comparisons."""

from collections.abc import Sequence
from dataclasses import dataclass
from html import escape as esc

from pkpdsim.report.evidence import Score, text

TRAINING = {"train", "training"}
TEST = {"validation", "held_out", "test", "evaluation"}


@dataclass(frozen=True)
class Pair:
    """Select a single fit so training and validation are directly comparable."""

    training: Score | None
    validation: Score | None

    @classmethod
    def select(cls, scores: Sequence[Score]) -> Pair:
        """Match training to the largest recorded test GMFE in this domain."""
        tests = [
            s for s in scores if s.split.lower() in TEST and s.n and s.gmfe is not None
        ]
        validation = max(tests, key=lambda s: s.gmfe or 0, default=None)
        training = next(
            (
                s
                for s in scores
                if s.split.lower() in TRAINING
                and s.n
                and (not validation or s.fit == validation.fit)
            ),
            None,
        )
        return cls(training, validation)


def pairs(item: dict) -> tuple[Pair, Pair]:
    """The model declares which of its recorded fits describe drug effects."""
    pd_fits = set(item.get("quality", {}).get("pd_fits", []))
    scores = [Score(**r) for r in item["scores"]]
    return (
        Pair.select([s for s in scores if s.fit not in pd_fits]),
        Pair.select([s for s in scores if s.fit in pd_fits]),
    )


def metric(score: Score | None) -> str:
    """Print the error and sample count together, including missing estimates."""
    if score is None:
        return "n/a"
    return f"{text(round(score.gmfe, 2) if score.gmfe else None)} ({score.n})"


def cell(score: Score | None) -> str:
    """Keep the original split label and fit identifier in the table."""
    if score is None:
        return '<td class="na">n/a</td>'
    gmfe = score.gmfe
    style = "missing" if gmfe is None else "alert" if gmfe > 2 else "ok"
    label = score.split.replace("_", " ")
    return f'<td data-sort="{gmfe or ""}" title="{esc(score.fit)}"><span class="{style}">{text(round(gmfe, 2) if gmfe else None)}</span><small>{esc(label)} · {score.n}</small></td>'


def bar(label: str, fraction: float | None) -> str:
    """Keep the text useful for screen readers, sorting and missing values."""
    if fraction is None or not 0 <= fraction <= 1:
        return label
    return f'{label}<span aria-hidden="true" class="track"><span style="width:{fraction:.2%}"></span></span>'


def quality_cells(item: dict, url: str) -> tuple[str, str]:
    """Provide model-level evidence and a direct link to sensitivity diagnostics."""
    q = item.get("quality", {})
    rank = esc(q.get("identifiability", "Not assessed"))
    profiles = esc(q.get("profiles", "Not assessed"))
    details = q.get("details", [])
    assessed = sum(d.get("profiles_assessed", 0) for d in details)
    if assessed:
        profiles = bar(
            profiles, sum(d.get("profiles") or 0 for d in details) / assessed
        )
    count = text(q.get("parameters"))
    sensitivity = q.get("sensitivity")
    link = (
        f'<a href="{url}/index.html#sensitivity">{sensitivity["reliable"]} / {sensitivity["outputs"]}</a>'
        if sensitivity
        else "n/a"
    )
    endpoint = esc(q.get("pd") or "n/a")
    status = esc(q.get("pd_status", ""))
    if sensitivity and sensitivity["outputs"]:
        link = bar(link, sensitivity["reliable"] / sensitivity["outputs"])
    if status and status != "n/a" and status != endpoint:
        color = "fitted" if status == "Fitted" else "modeled"
        endpoint += f'<small><span class="badge {color}">{status}</span></small>'
    fractions = [
        d["rank"] / d["parameters"]
        for d in details
        if d.get("rank") is not None and d["parameters"]
    ]
    sort_rank = min(fractions, default="")
    if fractions:
        rank = f'<a href="{url}/index.html#identifiability">{rank}</a>'
        if min(fractions) < 1:
            rank += '<small><span class="badge deficit">Rank deficit</span></small>'
        elif len(fractions) == len(details):
            rank += '<small><span class="badge full">Full rank</span></small>'
    return (
        f'<td>{esc(count)}</td><td class="rank" data-sort="{sort_rank}">{rank}</td><td>{profiles}</td><td>{link}</td>',
        f'<td class="endpoints">{endpoint}</td>',
    )
