"""What the library reads from a flat model file, parsed and compiled once.

The equilibration of a condition (`pkpdsim.pbpk.equilibration`) and the
validity of the kidney outflow (`pkpdsim.pbpk.kidney_validity`) read the
same built model: its species and parameters, the states which nothing
drains, the reactions, the filtered substances and the ids the flows of the
kidney depend on. `flat_model` parses the file once per process (by its path
and modification time, so a file which is built again is read again) and
gives all of it as a `FlatModel`; `loaded_model` loads the model once in the
engine core of sbmlsim for the equilibration, which simulates it. The validity of the kidney outflow
simulates nothing: it reads the start values of its individuals, which the
engine core computes whatever the engine of a model
(`sbmlsim.simulation.sampling.references`), from `reference_model`, the model
loaded once in the engine core. Its compile is the one of the engine core
which the runner of the experiments loads the model with
(`sbmlsim.model.model_core.compiled_model`, shared by every model of the same
SBML in a process), so the check compiles no model of its own. `preload`
parses the model of the equilibration in the forkserver of a pool, whose
workers inherit it. `math_names` is the one walker of the names a formula of the
model reads.

The module imports sbmlsim and sbmlutils; it is internal to the library.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

from sbmlsim.model import AbstractModel, SBMLModel
from sbmlutils.native import inspect_sbml

from pkpdsim.pbpk import ids
from pkpdsim.pbpk.organs import Organ, Part
from pkpdsim.sbml.formula import math_names as math_names


def accumulating(model: dict[str, Any]) -> tuple[str, ...]:
    """Get the states of a parsed model which nothing drains, sorted.

    See `pkpdsim.pbpk.equilibration.accumulating_states`.
    """
    assigned: dict[str, set[str]] = {}
    rated: dict[str, set[str]] = {}
    for rule in model["rules"]:
        if rule["kind"] == "assignment":
            assigned[rule["variable"]] = math_names(rule["math"])
        elif rule["kind"] == "rate":
            rated[rule["variable"]] = math_names(rule["math"])
    read = set().union(*rated.values())
    consumed: set[str] = set()
    changed: set[str] = set()
    for reaction in model["reactions"]:
        local = {p["id"] for p in reaction.get("local_parameters", ())}
        read |= math_names(reaction.get("math")) - local
        consumed |= {r["species"] for r in reaction["reactants"]}
        changed |= {r["species"] for r in reaction["products"]}
    # what the rates read through the assignment rules, and the compartments of
    # the species they read
    compartments = {s["id"]: s["compartment"] for s in model["species"]}
    stack = list(read)
    while stack:
        sid = stack.pop()
        for further in (assigned.get(sid, set()) | {compartments.get(sid, "")}) - read:
            if further:
                read.add(further)
                stack.append(further)
    states = set(rated) | (changed - consumed)
    return tuple(sorted(states - read - consumed))


@dataclass(frozen=True)
class FilteredSubstance:
    """A filtered substance of a flat model.

    Attributes:
        sid: the substance.
        kinetic: its erythrocytes are kinetic: the plasma carries it, else
            `BP` does, which is `1 - HCT` without erythrocytes.
        threshold: it has a threshold reabsorption (`reab_threshold_<s>`),
            no `f_reabsorbed_<s>`.
    """

    sid: str
    kinetic: bool
    threshold: bool


@dataclass(frozen=True)
class FlatModel:
    """What the library reads from a flat model file.

    Attributes:
        species: the ids of the species.
        parameters: the ids of the parameters.
        accumulating: the states which nothing drains (`accumulating`).
        candidates: the species of the substances without a baseline which
            start at 0 (no initial assignment, no rule, not constant), see
            `pkpdsim.pbpk.equilibration.drug_free_zeros`.
        started: the species with a start: an initial value other than 0,
            an initial assignment or a rule.
        concentrations: the species whose id means their concentration
            (`hasOnlySubstanceUnits` false): a change sets them as `[sid]`.
        reactions: (reactants, products, reversible, the names its rate
            reads) of every reaction.
        filtered: the filtered substances of the kidney.
        water: the model has the GFR, the flow of the kidney and the
            hematocrit, whose filtered plasma water is bounded.
        quantities: the ids of the flows of the validity of the kidney
            outflow and `GFR_base` which the model has.
        inputs: the ids which the quantities depend on, through initial
            assignments, assignment rules and algebraic constraints: the
            changes of an individual.
        algebraic: whether the model requires a DAE solver.
    """

    species: frozenset[str]
    parameters: frozenset[str]
    accumulating: tuple[str, ...]
    candidates: frozenset[str]
    started: frozenset[str]
    concentrations: frozenset[str]
    reactions: tuple[tuple[frozenset[str], frozenset[str], bool, frozenset[str]], ...]
    filtered: tuple[FilteredSubstance, ...]
    water: bool
    quantities: tuple[str, ...]
    inputs: frozenset[str]
    algebraic: bool

    @property
    def selections(self) -> tuple[str, ...]:
        """The selections of the loaded model: the time, the states and the flows."""
        return ("time", *dict.fromkeys((*self.accumulating, *self.quantities)))


def flat_model(model_path: Path) -> FlatModel:
    """Get what the library reads from a flat model file, parsed once per process.

    Args:
        model_path: the flat SBML model.

    Returns:
        The parsed model, cached by the path and the modification time.
    """
    path = Path(model_path)
    return _read(path, path.stat().st_mtime_ns)


def loaded_model(model_path: Path) -> SBMLModel:
    """Get a flat model file loaded once per process in the engine core.

    The selections are those of the equilibration and of the flows of the
    kidney (`FlatModel.selections`); the four models used last stay loaded.
    The validity of the kidney outflow does not read it, see
    `reference_model`.

    Args:
        model_path: the flat SBML model.

    Returns:
        The loaded model, cached by the path and the modification time.
    """
    path = Path(model_path)
    return _loaded(path, path.stat().st_mtime_ns)


def reference_model(model_path: Path) -> SBMLModel:
    """Get a flat model file loaded in the engine core once per process, for the start values of its individuals.

    The validity of the kidney outflow reads the start values of an
    individual with `sbmlsim.simulation.sampling.references`, which the engine
    core computes whatever the engine of the model. The model is loaded with
    the compile options of the engine core of sbmlsim, those of the runner of
    the experiments, so it shares the compiled model of the runner
    (`sbmlsim.model.model_core.compiled_model`) and its load reads only the
    SBML and its units. It carries no changes: the individual is the changes
    of the simulation, on the model of the file.

    Args:
        model_path: the flat SBML model.

    Returns:
        The model in the engine core, cached by the path and the modification
        time; the four models used last stay loaded.
    """
    path = Path(model_path)
    return _reference(path, path.stat().st_mtime_ns)


def preload(model_path: Path) -> None:
    """Load a flat model file into the caches of the process, for its child processes.

    The forkserver of a pool parses the model once and the workers it forks
    inherit `flat_model` of it, see
    `pkpdsim.pbpk.experiment.PBPKSimulationExperiment.preload_in_forkserver`.
    The model is not loaded (`loaded_model`, `reference_model`): the engine
    core starts threads when it loads a model, and a fork of a process which
    runs threads may deadlock. A worker loads the model itself, from the
    compiled model of the engine core of its process.

    Args:
        model_path: the flat SBML model.
    """
    flat_model(model_path)


def _load(source: AbstractModel | Path) -> SBMLModel:
    """Load a model in the engine core."""
    from sbmlsim.simulator import Simulator

    return Simulator(n_workers=1).load(source)


@lru_cache(maxsize=4)
def _loaded(model_path: Path, mtime_ns: int) -> SBMLModel:
    """Load a model with the selections of the equilibration, `mtime_ns` a key of the cache."""
    description = _read(model_path, mtime_ns)
    return _load(
        AbstractModel(source=model_path, selections=list(description.selections))
    )


@lru_cache(maxsize=4)
def _reference(model_path: Path, mtime_ns: int) -> SBMLModel:
    """Load a model in the engine core, `mtime_ns` a key of the cache."""
    return _load(model_path)


@lru_cache(maxsize=8)
def _read(model_path: Path, mtime_ns: int) -> FlatModel:
    """Parse a flat model file, `mtime_ns` a key of the cache."""
    model = inspect_sbml(model_path)
    parameters = {p["id"] for p in model["parameters"]}
    species = model["species"]
    all_ids = [sp["id"] for sp in species]
    candidates, started = _starts(model, parameters, species, all_ids)
    reactions = []
    for reaction in model["reactions"]:
        reactions.append(
            (
                frozenset(r["species"] for r in reaction["reactants"]),
                frozenset(r["species"] for r in reaction["products"]),
                reaction["reversible"],
                frozenset(math_names(reaction.get("math"))),
            )
        )
    filtered, water, quantities = _kidney(model, set(all_ids), parameters)
    return FlatModel(
        species=frozenset(all_ids),
        parameters=frozenset(parameters),
        accumulating=accumulating(model),
        candidates=frozenset(candidates),
        started=frozenset(started),
        concentrations=frozenset(
            sp["id"] for sp in species if not sp["has_only_substance_units"]
        ),
        reactions=tuple(reactions),
        filtered=filtered,
        water=water,
        quantities=quantities,
        inputs=_dependencies(model, quantities),
        algebraic=any(rule["kind"] == "algebraic" for rule in model["rules"]),
    )


def _starts(
    model: dict[str, Any],
    parameters: set[str],
    species: list[dict[str, Any]],
    all_ids: list[str],
) -> tuple[set[str], set[str]]:
    """The species of the drugs which start at 0, and the species with a start."""
    substances = {
        pid.removeprefix(ids.mr("")) for pid in parameters if pid.startswith(ids.mr(""))
    }
    exogenous = {s for s in substances if ids.baseline(s) not in parameters}
    assigned = {a["symbol"] for a in model["assignments"]}
    ruled = {r["variable"] for r in model["rules"]}
    of_exogenous = {sid for s in exogenous for sid in ids.species_of(s, all_ids)}
    candidates, started = set(), set()
    for sp in species:
        sid = sp["id"]
        value = sp["initial_concentration"]
        if value is None:
            value = sp["initial_amount"]
        if sid in assigned or sid in ruled or value != 0.0:
            started.add(sid)
        elif (
            sid in of_exogenous and not sp["constant"] and not sp["boundary_condition"]
        ):
            candidates.add(sid)
    return candidates, started


def _kidney(
    model: dict[str, Any], species: set[str], parameters: set[str]
) -> tuple[tuple[FilteredSubstance, ...], bool, tuple[str, ...]]:
    """The filtered substances, the water and the flows of the kidney of a model."""
    prefix = ids.flat(Organ.KIDNEY, ids.filtration_reaction(""))
    filtered = tuple(
        FilteredSubstance(
            s,
            ids.flat(Organ.KIDNEY, ids.species(Part.BLOOD_CELLS, s)) in species,
            ids.reabsorption_threshold(s) in parameters,
        )
        for s in (
            reaction["id"].removeprefix(prefix)
            for reaction in model["reactions"]
            if reaction["id"].startswith(prefix)
        )
    )
    quantities = [ids.GFR, ids.GFR_BASE, ids.organ_flow(Organ.KIDNEY), ids.HCT]
    for f in filtered:
        quantities += [ids.fu(f.sid), ids.bp(f.sid), ids.fraction_reabsorbed(f.sid)]
    present = tuple(q for q in quantities if q in parameters)
    water = {ids.GFR, ids.organ_flow(Organ.KIDNEY), ids.HCT} <= set(present)
    return filtered, water, present


def _dependencies(model: dict[str, Any], roots: Iterable[str]) -> frozenset[str]:
    """The ids the roots depend on through explicit and implicit equations."""
    reads: dict[str, set[str]] = {}
    for assignment in model["assignments"]:
        reads.setdefault(assignment["symbol"], set()).update(
            math_names(assignment["math"])
        )
    for rule in model["rules"]:
        if rule["kind"] == "assignment":
            reads.setdefault(rule["variable"], set()).update(math_names(rule["math"]))
        elif rule["kind"] == "algebraic":
            names = math_names(rule["math"])
            for sid in names:
                reads.setdefault(sid, set()).update(names - {sid})
    seen: set[str] = set()
    stack = list(roots)
    while stack:
        sid = stack.pop()
        if sid not in seen:
            seen.add(sid)
            stack.extend(reads.get(sid, ()))
    return frozenset(seen)
