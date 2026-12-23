"""Versioned JSON for paired drug interaction protocols.

The file contains data only. Model names are looked up in an explicit registry
supplied by the caller. No module names, executable expressions or paths from
the file are evaluated.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

from pkpdsim.ddi.coupling import Interaction
from pkpdsim.pbpk import PROTEINS, Induction, Inhibition, Sex, Stabilisation

ARMS = ("control", "treatment")
ENDPOINTS = ("auc", "cmax")
ROUTES = {
    "po": ("oral", "PODOSE"),
    "iv": ("iv", "IVDOSE"),
    "oral_solution": ("oral_solution", "SOLDOSE"),
}


def _number(value: object, field: str, *, positive: bool = True) -> float:
    """Reject ambiguous strings, booleans and nonfinite numbers."""
    if (
        isinstance(value, bool)
        or not isinstance(value, int | float)
        or not math.isfinite(value)
        or (positive and value <= 0)
    ):
        raise ValueError(
            f"{field} must be a finite {'positive ' if positive else ''}number."
        )
    return float(value)


def _keys(d: dict, required: set[str], optional: set[str], field: str) -> None:
    """Guard against both missing fields and misspelled options."""
    if not isinstance(d, dict):
        raise ValueError(f"{field} must be an object.")
    if missing := required - d.keys():
        raise ValueError(f"Missing {field} fields: {sorted(missing)}")
    if extra := d.keys() - required - optional:
        raise ValueError(f"Unknown {field} fields: {sorted(extra)}")


def _text(d: dict, key: str) -> str:
    """Return a required nonempty string."""
    value = d[key]
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Expected nonempty {key}.")
    return value


def _effect(d: dict) -> Interaction:
    """Translate a sourced mechanism into the native protein model."""
    common = {"kind", "protein", "source"}
    kinds = {
        "competitive": {"ki_umol_l"},
        "noncompetitive": {"ki_umol_l"},
        "uncompetitive": {"ki_umol_l"},
        "mixed": {"ki_umol_l", "kiu_umol_l"},
        "mechanism": {"ki_umol_l", "kinact_per_min"},
        "induction": {"emax", "ec50_umol_l"},
        "stabilisation": {"ki_umol_l"},
    }
    if (
        not isinstance(d, dict)
        or not isinstance(d.get("kind"), str)
        or d["kind"] not in kinds
    ):
        raise ValueError(f"Expected a known interaction kind from {sorted(kinds)}.")
    kind = d["kind"]
    _keys(d, common | kinds[kind], set(), "effect")
    _text(d, "source")
    protein = _text(d, "protein")
    if protein not in PROTEINS:
        raise ValueError(f"Unknown protein {protein!r}.")
    values = {name: _number(d[name], name) for name in kinds[kind]}
    if kind == "induction":
        return Induction(protein, values["emax"], values["ec50_umol_l"] * 1e-3)
    ki = values["ki_umol_l"] * 1e-3
    if kind == "stabilisation":
        return Stabilisation(protein, ki)
    return Inhibition(
        protein,
        kind,
        ki,
        kiu=values["kiu_umol_l"] * 1e-3 if kind == "mixed" else None,
        kinact=values.get("kinact_per_min"),
    )


@dataclass(frozen=True)
class Dose:
    """One administration on a shared study time axis."""

    sid: str
    route: str
    mg: float
    time: float
    duration: float


def _doses(regimen: list, sid: str) -> tuple[Dose, ...]:
    """Expand repeated doses. Refuse ambiguous duplicates and overlapping infusions."""
    if not isinstance(regimen, list) or not regimen:
        raise ValueError(f"Missing doses of {sid}.")
    doses = []
    for d in regimen:
        _keys(d, {"route", "mg", "times_min"}, {"duration_min"}, "dose")
        route = _text(d, "route")
        if route not in ROUTES:
            raise ValueError(f"Unsupported route {route!r}.")
        amount = _number(d["mg"], "mg")
        duration = _number(d.get("duration_min", 0), "duration_min", positive=False)
        if duration < 0 or (duration and route != "iv"):
            raise ValueError("Only IV doses may have a positive duration_min.")
        if not isinstance(d["times_min"], list) or not d["times_min"]:
            raise ValueError("times_min must have at least one administration time.")
        for t in d["times_min"]:
            doses.append(
                Dose(
                    sid,
                    route,
                    amount,
                    _number(t, "times_min", positive=False),
                    duration,
                )
            )
    doses.sort(key=lambda d: d.time)
    seen = set()
    end = -math.inf
    for dose in doses:
        key = (dose.time, dose.route)
        if key in seen:
            raise ValueError(f"Duplicate {sid} dose at {dose.time} min.")
        seen.add(key)
        if dose.duration:
            if dose.time < end:
                raise ValueError(f"Overlapping infusions of {sid}.")
            end = dose.time + dose.duration
    return tuple(doses)


@dataclass(frozen=True)
class Protocol:
    """A checked version 1 protocol with derived quantities in minutes and mM."""

    data: dict
    victim: tuple[Dose, ...]
    perpetrator: tuple[Dose, ...]
    effects: tuple[Interaction, ...]
    start: float
    stop: float
    infinite: bool
    control_stop: float
    control_infinite: bool
    control_victim: tuple[Dose, ...]

    @classmethod
    def load(cls, path: Path) -> Protocol:
        """Read a protocol from UTF-8 JSON."""
        return cls.parse(json.loads(path.read_text(encoding="utf-8")))

    @classmethod
    def parse(cls, protocol: dict) -> Protocol:
        """Validate a protocol and preserve a private copy for reproducible output."""
        d = json.loads(json.dumps(protocol, allow_nan=False))
        required = {
            "version",
            "id",
            "reference",
            "victim",
            "victim_sid",
            "perpetrator",
            "perpetrator_sid",
            "weight_kg",
            "window_min",
            "victim_doses",
            "perpetrator_doses",
            "effects",
        }
        optional = {
            "control_window_min",
            "control_victim_doses",
            "reported",
            "observations",
            "errors",
            "unit",
            "notes",
            "metadata",
            "observable",
            "gastric_emptying_from",
            "sex",
            "pk_only",
        }
        _keys(d, required, optional, "protocol")
        if type(d["version"]) is not int or d["version"] != 1:
            raise ValueError("Expected protocol version 1.")
        for field in (
            "id",
            "reference",
            "victim",
            "victim_sid",
            "perpetrator",
            "perpetrator_sid",
        ):
            _text(d, field)
        if d["victim"] == d["perpetrator"] or d["victim_sid"] == d["perpetrator_sid"]:
            raise ValueError("Victim and perpetrator must be distinct.")
        if "sex" in d:
            Sex(d["sex"])
        if not isinstance(d.get("pk_only", False), bool):
            raise ValueError("pk_only must be a boolean.")
        for field in ("unit", "observable", "gastric_emptying_from", "notes"):
            if field in d:
                _text(d, field)
        _number(d["weight_kg"], "weight_kg")
        window = d["window_min"]
        if not isinstance(window, list) or len(window) != 2:
            raise ValueError("window_min must specify two times.")
        start = _number(window[0], "window_min", positive=False)
        infinite = window[1] == "inf"
        stop = (
            start + 90 * 1440
            if infinite
            else _number(window[1], "window_min", positive=False)
        )
        control = d.get("control_window_min", window)
        if (
            not isinstance(control, list)
            or len(control) != 2
            or _number(control[0], "control_window_min", positive=False) != start
        ):
            raise ValueError(
                "Align control_window_min and window_min on the same origin."
            )
        control_infinite = control[1] == "inf"
        control_stop = (
            start + 90 * 1440
            if control_infinite
            else _number(control[1], "control_window_min", positive=False)
        )
        victim = _doses(d["victim_doses"], d["victim_sid"])
        control_victim = _doses(
            d.get("control_victim_doses", d["victim_doses"]), d["victim_sid"]
        )
        perpetrator = _doses(d["perpetrator_doses"], d["perpetrator_sid"])
        if (
            max(start, victim[0].time) >= stop
            or max(start, control_victim[0].time) >= control_stop
            or perpetrator[0].time >= stop
        ):
            raise ValueError(
                "window_min must increase and include post-dose time for both drugs."
            )
        if (infinite and (len(victim) != 1 or start > victim[0].time)) or (
            control_infinite
            and (len(control_victim) != 1 or start > control_victim[0].time)
        ):
            raise ValueError(
                "AUC to infinity requires a single victim dose starting at or after the window origin."
            )
        if not isinstance(d["effects"], list):
            raise ValueError("effects must be an array.")
        effects = tuple(_effect(effect) for effect in d["effects"])
        reported = d.get("reported", {})
        _keys(reported, set(), set(ENDPOINTS), "reported")
        for endpoint, value in reported.items():
            if value is not None:
                _number(value, endpoint)
        observations = d.get("observations", {})
        _keys(observations, set(), set(ARMS), "observations")
        errors = d.get("errors", {})
        _keys(errors, set(), set(observations), "errors")
        for arm, points in observations.items():
            if not isinstance(points, list):
                raise ValueError(f"Expected observations array for {arm}.")
            for point in points:
                if not isinstance(point, list) or len(point) != 2:
                    raise ValueError("Expected [time_min, concentration] observations.")
                _number(point[0], "time_min", positive=False)
                if _number(point[1], "concentration", positive=False) < 0:
                    raise ValueError("Negative concentration.")
            if arm in errors:
                record = errors[arm]
                _keys(record, {"kind", "distances"}, set(), "errors")
                _text(record, "kind")
                distances = record["distances"]
                if not isinstance(distances, list) or len(distances) != len(points):
                    raise ValueError(
                        f"Expected one uncertainty entry per observation for {arm}."
                    )
                for interval in distances:
                    if interval is None:
                        continue
                    if not isinstance(interval, list) or len(interval) != 2:
                        raise ValueError("Expected error distances [lower, upper].")
                    for side in interval:
                        if _number(side, "error distance", positive=False) < 0:
                            raise ValueError("Negative error distance.")
        return cls(
            d,
            victim,
            perpetrator,
            effects,
            start,
            stop,
            infinite,
            control_stop,
            control_infinite,
            control_victim,
        )

    def save(self, path: Path) -> None:
        """Write the complete source protocol, including references and metadata."""
        path.write_text(
            json.dumps(self.data, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
