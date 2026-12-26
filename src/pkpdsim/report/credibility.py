"""Present PK verification and context-specific credibility results in model reports."""

from pathlib import Path

from sbmlsim.report.document import Section, p

from pkpdsim.report.evidence import Evidence, Task, table


def credibility(
    evidence: Evidence, verification: dict, contexts: dict | None = None
) -> None:
    """Distinguish model verification from support for a particular prediction."""
    results = verification["battery"]["results"]
    if not results or len({r["check"] for r in results}) != len(results):
        raise ValueError("Missing or repeated verification check")
    if any(r["status"] not in {"passed", "failed", "not_applicable"} for r in results):
        raise ValueError("Unknown verification outcome")
    failed = [r for r in results if r["status"] == "failed"]
    passed = sum(r["status"] == "passed" for r in results)
    applicable = passed + len(failed)
    declared = contexts["contexts"] if contexts else []
    if contexts and contexts["provenance"]["model"] != evidence.name:
        raise ValueError("Credibility record belongs to a different model")
    supported = sum(c["verdict"] == "supported" for c in declared)
    summary = {
        "passed": passed,
        "applicable": applicable,
        "failed": len(failed),
        "contexts": len(declared),
        "supported": supported,
    }
    evidence.quality["credibility"] = summary
    blocks = [
        p(
            f"{passed} of {applicable} applicable verification checks passed. Verification tests the implementation. Credibility depends on the prediction, population and conditions of use. These results do not authorize an individual dosing decision."
        )
    ]
    if contexts and declared:
        blocks.extend(
            [
                p(
                    f"{supported} of {len(declared)} declared contexts are supported. Each verdict applies only to its stated question. A held-out publication can still have informed model development."
                ),
                table(
                    "Context of use and strength of evidence",
                    ("Question", "Level", "Risk", "Evaluable points", "Verdict"),
                    [
                        (
                            c["question"],
                            c["level"],
                            c["risk"],
                            f"{c['n_evaluable']} / {c['n_decisive']}",
                            c["verdict"].replace("_", " "),
                        )
                        for c in declared
                    ],
                    "contexts",
                ),
            ]
        )
        criteria = [
            (c["title"], a["name"], a["value"], a["limit"], "Yes" if a["met"] else "No")
            for c in declared
            for a in c["acceptance"]
        ]
        if criteria:
            blocks.append(
                table(
                    "Acceptance criteria by context. Twofold coverage uses percent.",
                    ("Context", "Measure", "Value", "Criterion", "Met"),
                    criteria,
                    "criteria",
                )
            )
        numerical = [
            (
                c["title"],
                r["check"],
                r["n_points"],
                r["max_difference"],
                "Yes" if r["acceptance_changed"] else "No",
                "Pass" if r["passed"] else "Review",
            )
            for c in declared
            for r in c["verification"]
        ]
        if numerical:
            blocks.append(
                table(
                    "Sensitivity of predictions to numerical settings",
                    (
                        "Context",
                        "Check",
                        "Points",
                        "Max. difference",
                        "Decision changed",
                        "Result",
                    ),
                    numerical,
                    "numerical-checks",
                )
            )
        for c in declared:
            if c["verdict"] != "supported":
                evidence.todos.append(
                    Task(
                        f"Review {c['title']} ({c['verdict'].replace('_', ' ')}). Check acceptance criteria and verification results before use.",
                        "Credibility",
                        "P1",
                    )
                )
        limits = [
            row["description"]
            for row in contexts.get("limitations", [])
            if row.get("description")
        ]
        if limits:
            blocks.append(
                table(
                    "Limits on use",
                    ("Limitation",),
                    [(s,) for s in dict.fromkeys(limits)],
                    "use-limits",
                )
            )
    else:
        test = [
            s
            for s in evidence.scores
            if s.split.lower() in {"validation", "held_out", "test", "evaluation"}
            and s.gmfe is not None
            and s.n
        ]
        scope = (
            "Recorded validation observations are available. Their independence and applicability require study-level review."
            if test
            else "No validation GMFE is available for this parameter set."
        )
        blocks.append(
            p(
                "The current assessment covers implementation checks and observed study agreement. No context-specific verdict is available. "
                + scope
            )
        )
        evidence.todos.append(
            Task(
                "Define a prediction, population and acceptance criterion and assess the context against held-out evidence.",
                "Credibility",
                "P2",
            )
        )
    issues = []
    for r in failed:
        problems = r["problems"]
        # The complete test output is downloadable. Keep deep paths out of the report.
        first = " ".join(problems[0].split()) if problems else r["statement"]
        if r["check"] == "rebuild":
            types = sorted(
                {
                    Path(s.split("'")[1]).suffix
                    for s in problems
                    if s.startswith("'") and "'" in s[1:]
                }
            )
            if types:
                first = (
                    "Differences in rebuilt files ("
                    + ", ".join(t for t in types if t)
                    + "). Check model equations and metadata before reproducing results."
                )
        issues.append((r["label"], len(problems), first))
    blocks.append(
        table(
            "Verification across model variants. Inapplicable checks are excluded from the count.",
            ("Check", "Cases", "Status", "What was tested"),
            [
                (r["label"], r["cases"], r["status"].replace("_", " "), r["statement"])
                for r in results
            ],
            "verification",
        )
    )
    if issues:
        blocks.append(
            table(
                "First finding for each failed check. The verification record contains every finding.",
                ("Check", "Findings", "Example"),
                issues,
                "verification-findings",
            )
        )
        evidence.todos.append(
            Task(
                "Investigate failed checks for "
                + ", ".join(r["label"] for r in failed)
                + ".",
                "Verification",
                "P1",
            )
        )
    evidence.sections.insert(
        0, Section("Credibility assessment", tuple(blocks), label="credibility")
    )
