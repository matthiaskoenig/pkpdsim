"""The simulated individual and the validity of the kidney outflow.

The plasma leaving the kidney lacks the net filtrate, so the outflow of the
kidney is valid while the filtered plasma water is below the plasma flow of
the kidney, `GFR < Qki*(1 - HCT)` (the glomeruli filter the water of the
plasma which flows through them, independent of the substances), and the net
filtered plasma flow of every substance is below the flow which carries it,
`fu*GFR*(1 - f_reabsorbed) < Qki*(1 - HCT)` (`Qki*BP` with erythrocytes in
equilibrium, `fu*GFR` with a threshold reabsorption, whose fraction falls to
0 at a high concentration). The water bounds the renal function of every
model which filters a substance (a PD component which filters the water at
the GFR, the fluid of hctz, as well); with `fu <= 1` and `BP >= 1 - HCT` it is
the tighter bound of the two. A model without a filtered substance is not
simulated and has no bound. GFR, flow,
hematocrit and fu are initial assignments of the parameters of the
individual, so `kidney_outflow` reads them for an individual, the changes of
a simulation before its initialization, from its initialized state
(`individual_values`, which `healthy_gfr` reads the GFR with as well), and
`simulated_individuals` gives the individuals a simulation or a scan of an
experiment simulates. `PBPKSimulationExperiment`
(`pkpdsim.pbpk.experiment`) checks them all when it is initialized.

What makes an individual is the changes of the ids which the flows depend on
through initial assignments and assignment rules of the flat model, so a dose
makes no individual. The values are cached per model file, its modification
time and the individual, the model is parsed once per process (`flat_model`
of `pkpdsim.pbpk.flat_model`, shared with the equilibration) and its start
values are read from the model in the engine core (`reference_model`), whose
compile is the one of the runner of the experiments, so the check compiles
no model and costs the evaluation of the initial assignments of every
individual (milliseconds). The check
reads the start of a simulation: its changes before the initialization (of
its presimulation as well) and the values of the dimensions of a scan without
a time. It does not check a change during a simulation (`Simulation.changes`,
also at its start, of an id the definition names `dynamic`), a dimension with
a time (`at`), a scan over models and the draws of the fitted parameters of a
run over them (`sbmlsim.experiment.draws`).

The module imports sbmlsim; `pkpdsim.pbpk` exports its names
lazily, so `import pkpdsim.pbpk` (a factory) imports no simulator.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from sbmlsim import Q
from sbmlsim.distrib import UNCERTAINTY_DIMENSION
from sbmlsim.simulation import Scan, Simulation, sampling
from sbmlsim.simulation.definition import Value as Change
from sbmlsim.simulation.sampling.references import references
from sbmlsim.simulation.scan import Dimension, DimensionKind
from sbmlsim.units import Quantity

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.flat_model import FlatModel, flat_model, reference_model
from pkpdsim.pbpk.organs import Organ

__all__ = [
    "IndividualValues",
    "KidneyOutflow",
    "changes_text",
    "covariate_changes",
    "individual_values",
    "kidney_outflow",
    "simulated_individuals",
]


def covariate_changes(
    bw: float | None,
    height: float | None,
    hf_severity: float,
    cp_severity: float,
    renal_function: float | None = None,
    age: float | None = None,
) -> dict[str, Change]:
    """Get the changes before the initialization of an individual by its covariates.

    Args:
        bw: the body weight [kg], `None` for that of the model.
        height: the height [cm], `None` for that of the model.
        hf_severity: the severity of heart failure `HF_severity` (0 to 4).
        cp_severity: the severity of cirrhosis `CP_severity` (0 to 3).
        renal_function: the renal function `f_renal_function`, `None` for
            that of the model.
        age: the age [yr], `None` for that of the model.

    Returns:
        The changes, quantities.
    """
    changes: dict[str, Change] = {
        ids.HF_SEVERITY: Q(float(hf_severity), "dimensionless"),
        ids.CP_SEVERITY: Q(float(cp_severity), "dimensionless"),
    }
    if bw is not None:
        changes[ids.BW] = Q(bw, "kg")
    if height is not None:
        changes[ids.HEIGHT] = Q(height, "cm")
    if age is not None:
        changes[ids.AGE] = Q(age, "yr")
    if renal_function is not None:
        changes[ids.F_RENAL_FUNCTION] = Q(float(renal_function), "dimensionless")
    return changes


@dataclass(frozen=True)
class KidneyOutflow:
    """The net filtered plasma flow of a substance or the plasma water, and the plasma flow of the kidney.

    The outflow of the kidney is valid while the net filtered plasma flow is
    below the plasma flow which carries the substance through the kidney;
    the filtered plasma water (`substance` `None`, the `formula` `GFR`) is
    valid while the GFR is below the plasma flow of the kidney.

    Attributes:
        substance: the substance, filtered into the urine; `None` for the
            water of the plasma, which the glomeruli filter at the GFR.
        gfr: the GFR of the individual [ml/min].
        filtered: the net filtered plasma flow [ml/min], see `formula`.
        plasma_flow: the flow which carries the substance through the kidney,
            `Qki*(1 - HCT)`, `Qki*BP` with erythrocytes in equilibrium
            [ml/min].
        formula: the formula of the net filtered plasma flow:
            `fu*GFR*(1 - f_reabsorbed)`, `fu*GFR` with a threshold
            reabsorption (its fraction falls to 0 at a high concentration),
            `GFR` of the water.
    """

    substance: str | None
    gfr: float
    filtered: float
    plasma_flow: float
    formula: str = "fu*GFR*(1 - f_reabsorbed)"

    @property
    def valid(self) -> bool:
        """Whether the net filtered plasma flow is below the plasma flow."""
        return self.filtered < self.plasma_flow

    def text(self) -> str:
        """Describe the flows, for a message."""
        if self.substance is None:
            return (
                f"the filtered plasma water {self.formula} {self.filtered:.4g} "
                f"ml/min against the plasma flow of the kidney "
                f"{self.plasma_flow:.4g} ml/min (Qki*(1 - HCT))"
            )
        return (
            f"the net filtered plasma flow of '{self.substance}' {self.formula} "
            f"{self.filtered:.4g} ml/min at the GFR {self.gfr:.4g} ml/min against "
            f"the plasma flow of the kidney {self.plasma_flow:.4g} ml/min "
            "(Qki*(1 - HCT), Qki*BP with erythrocytes in equilibrium)"
        )


def kidney_outflow(
    model_path: Path, changes: Mapping[str, Change] | None = None
) -> tuple[KidneyOutflow, ...]:
    """Get the net filtered plasma flows and the plasma flow of the kidney of an individual.

    The filtered plasma water first (`substance` `None`, `GFR` against
    `Qki*(1 - HCT)`), then one `KidneyOutflow` for every substance which the
    kidney filters (its filtration reaction is in the model), read from the
    start values of the individual (`individual_values`). A model without a
    filtered substance has no outflow of its kidney to check and is not
    simulated (its GFR is no flow of the library), nor is a model without the
    GFR, the flow of the kidney and the hematocrit (no model of the library).

    Args:
        model_path: the flat SBML model of the library.
        changes: the changes of the individual before the initialization
            (`Simulation.preinit_changes`), numbers in the units of the model
            or quantities.

    Returns:
        The flows of the water and of every filtered substance, in the order
        of the model.
    """
    path = Path(model_path)
    model = flat_model(path)
    if not model.water or not model.filtered:
        return ()
    return _outflows(model, individual_values(path, changes or {}))


def _outflows(model: FlatModel, values: IndividualValues) -> tuple[KidneyOutflow, ...]:
    flow = values.ml_per_min(ids.organ_flow(Organ.KIDNEY))
    hct = values.number(ids.HCT)
    gfr = values.ml_per_min(ids.GFR)
    outflows = [KidneyOutflow(None, gfr, gfr, flow * (1.0 - hct), formula="GFR")]
    for f in model.filtered:
        carrier = 1.0 - hct if f.kinetic else values.number(ids.bp(f.sid))
        fu_gfr = values.number(ids.fu(f.sid)) * gfr
        if f.threshold:
            filtered, formula = fu_gfr, "fu*GFR (threshold reabsorption)"
        else:
            reabsorbed = values.number(ids.fraction_reabsorbed(f.sid))
            filtered, formula = fu_gfr * (1.0 - reabsorbed), KidneyOutflow.formula
        outflows.append(
            KidneyOutflow(f.sid, gfr, filtered, flow * carrier, formula=formula)
        )
    return tuple(outflows)


@dataclass(frozen=True)
class IndividualValues:
    """The start values of an individual, in the units of the model.

    Attributes:
        numbers: id -> the value at the start.
        units: id -> its unit.
    """

    numbers: Mapping[str, float]
    units: Mapping[str, str]

    def number(self, sid: str) -> float:
        """Get the value of an id in the unit of the model."""
        return self.numbers[sid]

    def ml_per_min(self, sid: str) -> float:
        """Get the value of a flow in ml/min."""
        return float(Q(self.numbers[sid], self.units[sid]).to("ml/min").magnitude)


def individual_values(
    model_path: Path, changes: Mapping[str, Change]
) -> IndividualValues:
    """Get the start values of the flows of the kidney outflow and `GFR_base` of an individual.

    The values are read after initializing the model with the individual's
    changes, which evaluates the initial assignments again. Only changes to the
    ids these values depend on identify the individual (`simulated_individuals`).
    Recent values are cached per model file, modification time and individual.

    Args:
        model_path: the flat SBML model of the library.
        changes: the changes of the individual before the initialization.

    Returns:
        The values of `GFR`, `GFR_base`, `Qki`, `HCT` and of the filtered
        substances `fu_<s>`, `BP_<s>` and `f_reabsorbed_<s>`.
    """
    path = Path(model_path)
    mtime = path.stat().st_mtime_ns
    inputs = flat_model(path).inputs
    relevant = {k: v for k, v in _plain(changes).items() if k in inputs}
    key = _frozen(relevant)
    slot = _individual_values(path, mtime, key)
    return _resolve(path, key, slot)


def simulated_individuals(
    simulation: Simulation | Scan, model_path: Path
) -> list[dict[str, Change]]:
    """Get the individuals a simulation or a scan simulates on a model, each once.

    An individual is the changes before the initialization of the ids which
    the flows of the validity depend on, at the start of the simulation: of
    its presimulation and of itself, of every simulation of a dimension of
    simulations and of every point of the dimensions of values without a time
    (`Simulation.with_values`). A dimension with a time, the draws of the
    fitted parameters (`sbmlsim.experiment.draws`) and the changes during a
    simulation are not read, and a scan over models has no individual of this
    model.

    Args:
        simulation: a simulation or a scan of an experiment.
        model_path: the flat SBML model the simulation runs.

    Returns:
        The changes of every individual.
    """
    return [_thawed(key) for key in _individual_keys(simulation, model_path)]


def _individual_keys(
    simulation: Simulation | Scan, model_path: Path
) -> list[tuple[_Frozen, ...]]:
    """Project the scan onto the inputs of the initial assignments before expansion."""
    scan = Scan.of(simulation)
    if scan.dimension(DimensionKind.MODELS) is not None:
        return []
    inputs = flat_model(Path(model_path)).inputs
    dimensions = [
        d
        for d in scan.dimensions
        if d.kind is DimensionKind.VALUES
        and d.at is None
        and d.id != UNCERTAINTY_DIMENSION
        and not inputs.isdisjoint(d.values)
    ]
    # More than one simulation can produce the same individual. Preserve the
    # order of first occurrence across simulations as well as within a scan.
    return list(
        dict.fromkeys(
            key
            for sim in scan.simulations()
            for key in _initial_states(sim, dimensions, inputs)
        )
    )


def _initial_states(
    sim: Simulation, dimensions: Sequence[Dimension], inputs: frozenset[str]
) -> Iterator[tuple[_Frozen, ...]]:
    """Apply the initial-state part of Simulation.with_values without copying the simulation."""
    baseline = {}
    if sim.presimulation is not None:
        baseline.update(_plain(sim.presimulation.preinit_changes))
    baseline.update(_plain(sim.preinit_changes))
    # A target that occurs only in a timed change never enters preinit.
    timed = {name for change in sim.changes for name in change.values}
    active = inputs.difference(timed.difference(baseline))
    base = {name: v for name, v in baseline.items() if name in inputs}
    targets = sorted(
        set(base).union(name for d in dimensions for name in d.values if name in active)
    )
    positions = {name: i for i, name in enumerate(targets)}
    slots: list[_Frozen] = [(name, 0.0) for name in targets]
    for entry in _frozen(base):
        slots[positions[entry[0]]] = entry
    axes = [_project_dimension(d, active, positions) for d in dimensions]
    for point in itertools.product(*axes):
        for overrides in point:
            for index, entry in overrides:
                slots[index] = entry
        yield tuple(slots)


def _project_dimension(
    dimension: Dimension, active: frozenset[str], positions: dict[str, int]
) -> list[list[tuple[int, _Frozen]]]:
    """Read unit metadata once per column and retain the first row of each distinct projection."""
    columns = []
    fields = []
    for name, values in dimension.values.items():
        if name not in active:
            continue
        if isinstance(values, Quantity):
            unit = str(values.units)
            values = values.magnitude
        else:
            unit = None
        fields.append((positions[name], name, unit))
        columns.append(values)
    if not columns:
        return [[]]
    # The source columns already contain float64 magnitudes. Only a few of
    # the rows of a local sensitivity design differ in the selected columns.
    matrix = np.column_stack(columns)
    _, first = np.unique(matrix, axis=0, return_index=True)
    return [
        [
            (index, (name, value if unit is None else (value, unit)))
            for (index, name, unit), value in zip(fields, row, strict=True)
        ]
        for row in matrix[np.sort(first)].tolist()
    ]


def changes_text(changes: Mapping[str, Change]) -> str:
    """Describe the changes of an individual, for a message."""
    if not changes:
        return "none"
    return ", ".join(f"{k} = {v}" for k, v in sorted(changes.items()))


def _plain(changes: Mapping[str, object]) -> dict[str, Change]:
    """The plain values of changes: numbers, quantities and formulas.

    sbmlsim keeps an uncertain value apart from the plain ones of a
    simulation, but the type of the changes of a presimulation admits it; it
    is a draw, not a value of the individual.
    """
    return {
        k: v for k, v in changes.items() if isinstance(v, float | int | str | Quantity)
    }


#: a change of an individual, hashable: the target and its value, a number, a
#: formula or the magnitude and the unit of a quantity
_Frozen = tuple[str, float | str | tuple[float, str]]


def _frozen(changes: Mapping[str, Change]) -> tuple[_Frozen, ...]:
    """The changes as a key of the cache, sorted by target."""
    frozen: list[_Frozen] = []
    for target, v in sorted(changes.items()):
        if isinstance(v, str):
            frozen.append((target, v))
        elif isinstance(v, Quantity):
            frozen.append((target, (float(v.magnitude), str(v.units))))
        else:
            frozen.append((target, float(v)))
    return tuple(frozen)


def _thawed(changes: tuple[_Frozen, ...]) -> dict[str, Change]:
    """The changes of a key of the cache."""
    return {
        target: Q(v[0], v[1]) if isinstance(v, tuple) else v for target, v in changes
    }


@dataclass(slots=True)
class _InitialState:
    """One entry in the existing LRU, populated by a scalar or batched evaluation."""

    values: IndividualValues | None = None


@lru_cache(maxsize=4096)
def _individual_values(
    model_path: Path, mtime_ns: int, changes: tuple[_Frozen, ...]
) -> _InitialState:
    """Reserve a slot before evaluation so only misses go to the engine."""
    return _InitialState()


def _start(key: tuple[_Frozen, ...]) -> Simulation:
    return Simulation(end=1, time_unit="min", preinit_changes=_thawed(key))


def _resolve(
    model_path: Path, changes: tuple[_Frozen, ...], slot: _InitialState
) -> IndividualValues:
    if slot.values is not None:
        return slot.values
    quantities = flat_model(model_path).quantities
    model = reference_model(model_path)
    values = references(model, quantities, _start(changes))
    numbers = {
        sid: float(value.magnitude) if isinstance(value, Quantity) else value
        for sid, value in values.items()
    }
    slot.values = IndividualValues(
        numbers, {sid: model.uinfo.get(sid, "") or "" for sid in quantities}
    )
    return slot.values


def scan_outflows(
    simulation: Simulation | Scan, path: Path
) -> Iterator[tuple[tuple[_Frozen, ...], tuple[KidneyOutflow, ...]]]:
    """Check distinct starts in order, batching only uncached initial states."""
    model = flat_model(path)
    if not model.water or not model.filtered:
        return
    mtime = path.stat().st_mtime_ns
    keys = _individual_keys(simulation, path)
    # Bound the temporary request and result matrices for large populations.
    for block in itertools.batched(keys, 256, strict=False):
        yield from _outflow_block(model, path, mtime, block)


def _outflow_block(
    model: FlatModel, path: Path, mtime: int, keys: tuple[tuple[_Frozen, ...], ...]
) -> Iterator[tuple[tuple[_Frozen, ...], tuple[KidneyOutflow, ...]]]:
    slots = [_individual_values(path, mtime, key) for key in keys]
    pending = [
        (key, slot)
        for key, slot in zip(keys, slots, strict=True)
        if slot.values is None
    ]
    evaluate = getattr(sampling, "reference_matrix", None)
    if evaluate is not None and len(pending) > 1:
        loaded = reference_model(path)
        columns = model.quantities
        units = {sid: loaded.uinfo.get(sid, "") or "" for sid in columns}
        try:
            rows = evaluate(loaded, columns, [_start(key) for key, _ in pending])
        except Exception:
            # Replay in order: an earlier invalid outflow must be reported
            # before a later point which the engine cannot initialize.
            for key, slot in zip(keys, slots, strict=True):
                yield key, _outflows(model, _resolve(path, key, slot))
            raise
        for (_, slot), row in zip(pending, rows, strict=True):
            slot.values = IndividualValues(
                dict(zip(columns, row.tolist(), strict=True)), units
            )
    for key, slot in zip(keys, slots, strict=True):
        yield key, _outflows(model, _resolve(path, key, slot))


def invalid_outflow(
    simulation: Simulation | Scan, path: Path
) -> tuple[dict[str, Change], KidneyOutflow] | None:
    """Get the first violation in simulation order, expanding only its diagnostic."""
    for individual, flows in scan_outflows(simulation, path):
        for flow in flows:
            if not flow.valid:
                return _thawed(individual), flow
    return None
