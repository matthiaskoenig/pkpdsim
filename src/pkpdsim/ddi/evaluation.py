"""Evaluate the paired control and treatment arms of a DDI protocol."""

import json
from collections import defaultdict
from collections.abc import Mapping
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.model import SBMLModel
from sbmlsim.simulation import Change, Simulation
from sbmlsim.simulator import Simulator

from pkpdsim import __version__
from pkpdsim.ddi.coupling import couple
from pkpdsim.ddi.protocol import ARMS, ENDPOINTS, ROUTES, Protocol
from pkpdsim.pbpk import PBPKDefinition, Sex, build
from pkpdsim.sbml.values import number


def _check_routes(p: Protocol, models: Mapping[str, PBPKDefinition]) -> None:
    """Catch incorrect model assignments and inoperative interactions."""
    for role, regimen in (
        ("victim", p.victim + p.control_victim),
        ("perpetrator", p.perpetrator),
    ):
        name = p.data[role]
        if name not in models:
            raise ValueError(f"Unknown model {name!r}.")
        available = {(r.kind, r.substance) for r in models[name].routes}
        for dose in regimen:
            if (ROUTES[dose.route][0], dose.sid) not in available:
                raise ValueError(
                    f"Model {name} has no {dose.route} route for {dose.sid}."
                )
    victim = models[p.data["victim"]]
    proteins = {getattr(r, "protein", None) for r in victim.chemistry}
    for gut in victim.variants.organs.values():
        proteins.update((getattr(gut, "ka_protein", None) or {}).values())
    for effect in p.effects:
        if effect.protein not in proteins:
            raise ValueError(f"No process for {effect.protein} in victim model.")
    if not p.effects:
        actor = next(
            s
            for s in models[p.data["perpetrator"]].substances
            if s.sid == p.data["perpetrator_sid"]
        )
        if not any(
            e.protein in proteins
            for e in (*actor.inhibits, *actor.induces, *actor.stabilises)
        ):
            raise ValueError("No matching intrinsic or configured interaction.")


def _grid(p: Protocol) -> np.ndarray:
    """Include every observation and rate discontinuity in a common paired grid."""
    times = {0.0, p.start, p.stop, p.control_stop}
    for points in p.data.get("observations", {}).values():
        times.update(t for t, _ in points)
    for dose in p.victim + p.control_victim + p.perpetrator:
        times.update((dose.time, dose.time + dose.duration))
    for stop, infinite in {(p.stop, p.infinite), (p.control_stop, p.control_infinite)}:
        if infinite:
            times.update(p.start + np.geomspace(1e-4, stop - p.start, 3000))
        else:
            times.update(np.linspace(p.start, stop, 1441))
    stop = max(p.stop, p.control_stop)
    # Resolve short IV peaks even for long windows and loading regimens.
    for dose in p.victim + p.control_victim:
        if dose.time < stop:
            times.update(
                dose.time + np.geomspace(1e-5, min(120, stop - dose.time), 100)
            )
    return np.array(sorted(times), dtype=float)


def _simulation(p: Protocol, arm: str, grid: np.ndarray) -> Simulation:
    """Shift all clock times equally, preserving control lead-in and residual drug."""
    start = grid[0]
    initial = {"BW": Q(p.data["weight_kg"], "kg")}
    changes: dict[float, dict] = defaultdict(dict)
    victim = p.victim if arm == "treatment" else p.control_victim
    for dose in victim + p.perpetrator:
        drug = dose.sid
        enabled = arm == "treatment" or drug == p.data["victim_sid"]
        key = ROUTES[dose.route][1] + "_" + drug
        initial.setdefault(key, Q(0, "mg"))
        if dose.duration:
            key = "Ri_" + drug
            initial.setdefault(key, Q(0, "mg/min"))
        if not enabled:
            continue
        tx = dose.time - start
        if dose.duration:
            rate = Q(dose.mg / dose.duration, "mg/min")
            if tx == 0:
                initial[key] = rate
            else:
                changes[tx][key] = rate
            changes[dose.time + dose.duration - start][key] = Q(0, "mg/min")
        elif tx == 0:
            initial[key] = Q(dose.mg, "mg")
        else:
            changes[tx][key] = f"{key} + {dose.mg}"
    return Simulation(
        end=float(grid[-1] - start),
        time_unit="min",
        times=tuple((grid - start).tolist()),
        preinit_changes=initial,
        changes=[Change(float(t), values) for t, values in sorted(changes.items())],
    )


def _factor(unit: str, requested: str, mr: float | None) -> float:
    """Convert model concentration to requested concentration in a checked unit."""
    concentration = Q(1, unit).to("mmol/l")
    if concentration.is_compatible_with(requested):
        return float(concentration.m_as(requested))
    if mr is None:
        raise ValueError("Mass concentration requires a numeric molar mass.")
    return float((concentration * Q(mr, "g/mol")).m_as(requested))


def _summary(
    p: Protocol, grid: np.ndarray, curves: dict[str, np.ndarray], unit: str
) -> list[dict]:
    """Estimate treatment over control ratios on the specified windows."""
    outcomes = {}
    resolved = True
    for arm, curve in curves.items():
        stop, infinite = (
            (p.stop, p.infinite)
            if arm == "treatment"
            else (p.control_stop, p.control_infinite)
        )
        mask = (grid >= p.start) & (grid <= stop)
        t = grid[mask]
        y = curve[mask]
        area = float(np.trapezoid(y, t))
        if area <= 0:
            raise ValueError(f"No exposure for {arm} in the requested interval.")
        if infinite:
            tail = t >= p.start + 0.75 * (stop - p.start)
            if np.trapezoid(y[tail], t[tail]) >= 1e-4 * area:
                resolved = False
        outcomes[arm] = {"auc": area, "cmax": float(y.max())}
    rows = []
    for endpoint in ENDPOINTS:
        reported = p.data.get("reported", {}).get(endpoint)
        ok = endpoint != "auc" or resolved
        values = {arm: outcomes[arm][endpoint] if ok else None for arm in ARMS}
        ratio = (
            outcomes["treatment"][endpoint] / outcomes["control"][endpoint]
            if ok
            else None
        )
        rows.append(
            {
                "id": p.data["id"],
                "endpoint": endpoint,
                "start_min": p.start,
                "control_end_min": "inf" if p.control_infinite else p.control_stop,
                "treatment_end_min": "inf" if p.infinite else p.stop,
                "matched_doses": p.victim == p.control_victim,
                "matched_window": (p.control_stop, p.control_infinite)
                == (p.stop, p.infinite),
                **values,
                "predicted": ratio,
                "reported": reported,
                "fold_error": max(ratio / reported, reported / ratio)
                if ratio and reported
                else None,
                "status": "unresolved terminal tail"
                if not ok
                else "compared"
                if reported
                else "prediction only",
                "arm_unit": unit + "*min" if endpoint == "auc" else unit,
            }
        )
    return rows


class Evaluator:
    """Compile each model combination once for a batch of studies.

    The cache is scoped to this instance and an explicit model registry. A
    separate build directory per variant avoids reusing stale SBML from
    prior runs. Supply an empty scratch directory and remove it when done.
    """

    def __init__(self, models: Mapping[str, PBPKDefinition], cache_dir: Path) -> None:
        """Create a local cache for a fixed set of model definitions."""
        self.models = dict(models)
        self.directory = cache_dir
        self.directory.mkdir(exist_ok=True, parents=True)
        self.cache: dict[tuple, tuple[SBMLModel, str]] = {}
        self.simulator = Simulator(
            n_workers=1, absolute_tolerance=1e-13, relative_tolerance=1e-8
        )

    def _model(self, p: Protocol) -> tuple[SBMLModel, str]:
        """Compile the union of both models with the same effects in both arms."""
        _check_routes(p, self.models)
        data = p.data
        names = data["victim"], data["perpetrator"]
        sex = Sex(data["sex"]) if "sex" in data else None
        pk_only = data.get("pk_only", False)
        owner = data.get("gastric_emptying_from")
        sid = data["perpetrator_sid"]
        key = (names, sex, owner, pk_only, sid, p.effects)
        if key not in self.cache:
            model = couple(
                {n: self.models[n] for n in names},
                sex=sex,
                gastric_emptying_from=owner,
                pk_only=pk_only,
                interactions={sid: p.effects},
            )
            folder = Path(mkdtemp(dir=self.directory, prefix="pair-"))
            file = build(model, folder).flat_path
            self.cache[key] = SBMLModel(file), sha256(file.read_bytes()).hexdigest()
        return self.cache[key]

    def evaluate(self, protocol: dict | Protocol, destination: Path) -> dict:
        """Run paired control and treatment arms and write the evaluation."""
        p = protocol if isinstance(protocol, Protocol) else Protocol.parse(protocol)
        d = p.data
        model, digest = self._model(p)
        key = d.get("observable", "Carm_" + d["victim_sid"])
        unit = d.get("unit", "µmol/l")
        mr = number(
            next(
                s.mr
                for s in self.models[d["victim"]].substances
                if s.sid == d["victim_sid"]
            )
        )
        grid = _grid(p)
        curves = {}
        points = []
        frames = []
        for arm in ARMS:
            result = self.simulator.run(model, _simulation(p, arm, grid), keep=[key])
            times = result["time"].values
            values = result[key].values * _factor(result.units[key], unit, mr)
            if not np.all(np.isfinite(values)):
                raise ValueError(f"Nonfinite {arm} prediction.")
            curve = np.maximum(np.interp(grid - grid[0], times, values), 0)
            curves[arm] = curve
            frames.append(
                pd.DataFrame(
                    {
                        "id": d["id"],
                        "arm": arm,
                        "time_min": grid,
                        "predicted": curve,
                        "unit": unit,
                    }
                )
            )
            errors = d.get("errors", {}).get(arm)
            for i, (t, y) in enumerate(d.get("observations", {}).get(arm, [])):
                interval = errors["distances"][i] if errors else None
                points.append(
                    {
                        "id": d["id"],
                        "arm": arm,
                        "time_min": t,
                        "observed": y,
                        "error_kind": errors["kind"] if interval else None,
                        "error_low": interval[0] if interval else None,
                        "error_high": interval[1] if interval else None,
                        "predicted": float(np.interp(t, grid, curve)),
                        "unit": unit,
                    }
                )
        ratios = _summary(p, grid, curves, unit)
        summary = {
            "id": d["id"],
            "victim": d["victim"],
            "perpetrator": d["perpetrator"],
            "reference": d["reference"],
            "window_min": d["window_min"],
            "control_window_min": d.get("control_window_min", d["window_min"]),
            "observable": key,
            "pkpdsim": __version__,
            "sbml_sha256": digest,
            "ratios": ratios,
            "n_points": len(points),
        }
        destination.mkdir(parents=True, exist_ok=True)
        p.save(destination / "protocol.json")
        pd.concat(frames).to_csv(destination / "curves.tsv", sep="\t", index=False)
        pd.DataFrame(
            points,
            columns=[
                "id",
                "arm",
                "time_min",
                "observed",
                "predicted",
                "unit",
                "error_kind",
                "error_low",
                "error_high",
            ],
        ).to_csv(destination / "profiles.tsv", sep="\t", index=False)
        pd.DataFrame(ratios).to_csv(destination / "ratios.tsv", sep="\t", index=False)
        (destination / "summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        return summary


def evaluate(
    protocol: dict | Protocol, models: Mapping[str, PBPKDefinition], destination: Path
) -> dict:
    """Evaluate one paired protocol, cleaning up transient SBML files."""
    with TemporaryDirectory() as directory:
        return Evaluator(models, Path(directory)).evaluate(protocol, destination)
