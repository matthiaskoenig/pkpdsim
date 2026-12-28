"""A model instance of the tests on the engine core, with the state of a running model.

The tests of the library read and set the values of a loaded model and
simulate it in steps: they set a dose, simulate a while, read a species,
reset the model and simulate again. `CoreRunner` gives the tests that
instance on the engine core of sbmlsim, which is stateless: it keeps the state
of the model itself and simulates every step with `sbmlsim.simulator.Simulator`.

- The values before the initialization (`init(<id>)`, the changes of an
  individual) are the pre-initialization changes of every simulation, so the
  initial assignments which read them follow.
- After a simulation the instance holds the state of the model at its end:
  every value of the model which no assignment rule computes (the amount of
  every species, the parameters and the compartments), which the next
  simulation starts from as its values before the initialization, so no
  initial assignment is evaluated again.
- A value set between two simulations is a change at the start of the next
  simulation (`sbmlsim.simulation.Change`), applied to the state the
  instance holds; it reads the values of that state, a concentration `[S]`
  the size of its compartment.
- A value read is the value of the model at its time, a simulation of no
  duration from the state with the changes set since.
- `reset` and `resetAll` take the state and the changes back: the next
  simulation starts from the initialization with the values before it.

The state is the values of the model and not the state of its events (which
triggers were true, the pending delayed events), which a simulation from the
values would evaluate anew: an event whose trigger is still true at the start
of the next step would fire again, a pending delayed event would be lost. A
model with events is therefore simulated or read only from its
initialization: a simulation or a read after a simulation raises
`NotImplementedError` (`reset` first, or simulate the whole timecourse at
once).

The selections are those of sbmlsim: `S` the amount of a species, `[S]` its
concentration, a parameter, a compartment, a reaction its rate and `time`. A
simulation gives a `NamedArray`, the values with the names of their columns
(`colnames`), indexed by the name of a column as well.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

import libsbml
import numpy as np
from sbmlsim.model import AbstractModel, SBMLModel
from sbmlsim.simulation import Change, Simulation
from sbmlsim.simulator import Simulator
from sbmlutils.native import decode_document

from pkpdsim.timecourse import START_END

#: the most values of the state a simulation selects next to its selections at
#: every output time, above which the state at its end is simulated apart
STATE_VALUES = 2_000_000


class NamedArray(np.ndarray):
    """The values of a simulation with the names of their columns.

    Attributes:
        colnames: the names of the columns, the selections.
    """

    colnames: list[str]

    def __new__(cls, values: object, colnames: Sequence[str]) -> NamedArray:
        """Create the array of the values and the names of their columns."""
        array = np.asarray(values, dtype=float).view(cls)
        array.colnames = list(colnames)
        return array

    def __array_finalize__(self, obj: object) -> None:
        """Keep the names of the columns of a view."""
        self.colnames = list(getattr(obj, "colnames", []))

    def __array_wrap__(
        self, array: object, context: object = None, return_scalar: bool = False
    ) -> Any:  # noqa: ANN401
        """Give the result of a function of numpy as a plain array."""
        plain = np.asarray(array)
        return plain[()] if return_scalar else plain

    def __getitem__(self, key: Any) -> Any:  # noqa: ANN401
        """Get a column by its name, else index the values as numpy does."""
        if isinstance(key, str):
            return np.asarray(self)[:, self.colnames.index(key)]
        return np.asarray(self)[key]


class Integrator:
    """The settings of the integrator of a `CoreRunner`, by the names of sbmlsim."""

    def __init__(self, runner: CoreRunner) -> None:
        """Get the settings of the integrator of an instance."""
        object.__setattr__(self, "_runner", runner)

    def __getattr__(self, name: str) -> Any:  # noqa: ANN401
        """Get a setting which was set."""
        settings = object.__getattribute__(self, "_runner")._settings
        if name in settings:
            return settings[name]
        raise AttributeError(f"The integrator has no setting '{name}' set.")

    def __setattr__(self, name: str, value: object) -> None:
        """Set a setting, e.g. `absolute_tolerance`."""
        self.setValue(name, value)

    def setValue(self, name: str, value: object) -> None:
        """Set a setting by its name."""
        runner = object.__getattribute__(self, "_runner")
        runner._settings[name] = value
        runner._simulator = Simulator(n_workers=1, **runner._settings)
        runner._row = None

    def getValue(self, name: str) -> object:
        """Get a setting by its name."""
        return getattr(self, name)


class ModelIds:
    """The ids of the elements of the model of a `CoreRunner`, in document order."""

    def __init__(self, runner: CoreRunner) -> None:
        """Get the ids of the model of an instance."""
        self._runner = runner
        document = runner.document
        species = document["species"]
        self._floating = [s["id"] for s in species if not s.get("boundary_condition")]
        self._boundary = [s["id"] for s in species if s.get("boundary_condition")]
        self._parameters = [p["id"] for p in document["parameters"]]
        self._compartments = [c["id"] for c in document["compartments"]]
        self._reactions = [r["id"] for r in document["reactions"]]

    def getFloatingSpeciesIds(self) -> list[str]:
        """The species which are no boundary species."""
        return list(self._floating)

    def getBoundarySpeciesIds(self) -> list[str]:
        """The boundary species."""
        return list(self._boundary)

    def getGlobalParameterIds(self) -> list[str]:
        """The parameters."""
        return list(self._parameters)

    def getCompartmentIds(self) -> list[str]:
        """The compartments."""
        return list(self._compartments)

    def getReactionIds(self) -> list[str]:
        """The reactions."""
        return list(self._reactions)

    def getReactionRates(self) -> np.ndarray:
        """The rates of the reactions at the time of the model."""
        return np.array([self._runner[r] for r in self._reactions], dtype=float)

    def getTime(self) -> float:
        """The time of the model."""
        return self._runner._time

    def __getitem__(self, selection: str) -> float:
        """Get the value of a selection at the time of the model."""
        return self._runner[selection]

    def __setitem__(self, selection: str, value: float) -> None:
        """Set the value of a selection at the time of the model."""
        self._runner[selection] = value


class CoreRunner:
    """A loaded model with a state, simulated on the engine core, see the module.

    Attributes:
        sbml_model: the loaded model of sbmlsim.
        document: the elements of the model by their kind, as sbmlutils
            decodes them (`sbmlutils.native.decode_document`).
        model: the ids of the elements of the model and its values.
        integrator: the settings of the integrator.
        timeCourseSelections: the columns of a simulation without selections.
    """

    def __init__(
        self,
        source: Path | str | SBMLModel,
        **changes: float,
    ) -> None:
        """Load a model, with values before its initialization.

        Args:
            source: the SBML file or text, or a loaded model to share.
            **changes: the values before the initialization by id, e.g.
                `BW=100.0`.
        """
        self._simulator = Simulator(n_workers=1)
        if isinstance(source, SBMLModel):
            self.sbml_model = source
        else:
            text = str(source)
            given: Path | str = (
                Path(text) if not text.lstrip().startswith("<") else text
            )
            self.sbml_model = self._simulator.load(AbstractModel(source=given))
        self.document: dict[str, Any] = decode_document(self.sbml_model.sbml)
        self._settings: dict[str, object] = {}
        self.integrator = Integrator(self)
        self.model = ModelIds(self)
        self.timeCourseSelections: list[str] = [
            "time",
            *(f"[{s}]" for s in self.model.getFloatingSpeciesIds()),
        ]
        self._state_ids = _state_ids(self.document)
        self._rated: SBMLModel | None = None
        self._events = bool(self.document["events"])
        self._all: list[str] | None = None
        self.initialize(**changes)

    @property
    def simulator(self) -> Simulator:
        """The simulator of the instance, with the settings of its integrator."""
        return self._simulator

    def initialize(self, **changes: float) -> CoreRunner:
        """Start the model again from its initialization with values before it.

        Args:
            **changes: the values before the initialization by id.

        Returns:
            The instance.
        """
        self._init: dict[str, float] = {k: float(v) for k, v in changes.items()}
        self.resetAll()
        return self

    # --- the values -----------------------------------------------------------

    def __getitem__(self, selection: str) -> float:
        """Get the value of a selection at the time of the model, see `getValue`."""
        return self.getValue(selection)

    def __setitem__(self, selection: str, value: float) -> None:
        """Set the value of a selection, see `setValue`."""
        self.setValue(selection, value)

    def getValue(self, selection: str) -> float:
        """Get the value of a selection at the time of the model.

        `init(<id>)` is the value of an id at the initialization.
        """
        if selection.startswith("init(") and selection.endswith(")"):
            sid = selection[5:-1]
            if sid in self._init:
                return self._init[sid]
            return self._initial_value(sid)
        if selection == "time":
            return self._time
        row = self._current_row()
        if selection not in row:
            if selection.endswith("'"):
                row[selection] = self._rate(selection[:-1])
            else:
                row.update(self._read([selection]))
        return row[selection]

    def _rate(self, sid: str) -> float:
        """Get the rate of change of the variable of a rate rule, `<id>'`.

        The rate is the math of the rate rule, the value of an assignment rule
        of a copy of the model, which has the state of the model.
        """
        if self._rated is None:
            document = libsbml.readSBMLFromString(self.sbml_model.sbml)
            model = document.getModel()
            for rule in list(model.getListOfRules()):
                if rule.isRate():
                    parameter = model.createParameter()
                    parameter.setId(f"{rule.getVariable()}__rate")
                    parameter.setConstant(False)
                    copy = model.createAssignmentRule()
                    copy.setVariable(parameter.getId())
                    copy.setMath(rule.getMath())
            self._rated = self._simulator.load(
                AbstractModel(source=libsbml.writeSBMLToString(document))
            )
        rated = self._rated
        rated.set_selections(["time", f"{sid}__rate"])
        result = self._simulator.simulate(rated, self._instant())
        return float(result.values[0, 1])

    def setValue(self, selection: str, value: float) -> None:
        """Set the value of a selection at the time of the model.

        `init(<id>)` sets the value of an id before the initialization, which
        the next `reset` starts from.
        """
        if selection.startswith("init(") and selection.endswith(")"):
            self._init[selection[5:-1]] = float(value)
            self._initial = None
            self._row = None
            return
        self._pending[selection] = float(value)
        self._row = None

    def reset(self, *args: object) -> None:
        """Start the model again from its initialization, see `resetAll`."""
        self.resetAll()

    def resetAll(self) -> None:
        """Start the model again from its initialization with the values before it."""
        self._state: dict[str, float] | None = None
        self._pending: dict[str, float] = {}
        self._time = 0.0
        self._end: Simulation | None = None
        self._row: dict[str, float] | None = None
        self._initial: dict[str, float] | None = None

    def getCurrentSBML(self) -> str:
        """The SBML of the model."""
        return self.sbml_model.sbml

    # --- the simulations ------------------------------------------------------

    def simulate(
        self,
        start: float | None = None,
        end: float | None = None,
        points: int | None = None,
        selections: Sequence[str] | None = None,
        *,
        steps: int | None = None,
        times: Iterable[float] | None = None,
    ) -> NamedArray:
        """Simulate the model from its state and hold the state at the end.

        Args:
            start: the start, 0 without.
            end: the end, 5 time units after the start without.
            points: the output times from the start to the end, 51 without.
            selections: the columns, `timeCourseSelections` without.
            steps: the intervals between the output times instead of `points`.
            times: the output times instead, the first the start.

        Returns:
            The values of the selections at the output times.
        """
        if times is not None:
            grid = np.asarray(list(times), dtype=float)
            start, end = float(grid[0]), float(grid[-1])
        else:
            start = 0.0 if start is None else float(start)
            end = start + 5.0 if end is None else float(end)
            count = steps + 1 if steps is not None else (points or 51)
            grid = np.linspace(start, end, int(count))
        columns = list(selections) if selections is not None else None
        columns = columns or list(self.timeCourseSelections)
        simulation = self._simulation(start, end, list(grid))
        together = len(self._state_ids) * len(grid) <= STATE_VALUES
        selected = list(
            dict.fromkeys(["time", *columns, *(self._state_ids if together else [])])
        )
        values = self._values(simulation, selected)
        self._state = (
            {sid: float(values[sid][-1]) for sid in self._state_ids}
            if together
            else None
        )
        self._end = None if together else simulation
        self._pending = {}
        self._time = end
        self._row = None
        return NamedArray(np.column_stack([values[c] for c in columns]), columns)

    def _simulation(self, start: float, end: float, times: list[float]) -> Simulation:
        """The simulation from the state with the changes set since.

        Raises:
            NotImplementedError: for a model with events after a simulation,
                whose events have a state the instance does not carry.
        """
        if self._events and (self._state is not None or self._end is not None):
            raise NotImplementedError(
                "The model has events, whose state (the triggers which are "
                "true, the pending delayed events) a CoreRunner does not carry "
                "from one simulation to the next: reset it, or simulate the "
                "whole timecourse at once."
            )
        self._settle()
        state = self._state or {}
        # the state holds the amount of a species which an initial value set
        # as its concentration, `[S]`, set before
        initial = {k: v for k, v in self._init.items() if k.strip("[]") not in state}
        preinit = {**initial, **state}
        changes = (
            [Change(times=start, values=dict(self._pending))] if self._pending else []
        )
        return Simulation(
            start=start,
            end=end,
            times=times,
            preinit_changes=preinit,
            changes=changes,
        )

    def _settle(self) -> None:
        """Get the state at the end of a simulation which did not select it."""
        if self._end is not None:
            end = self._end
            self._end = None
            values = self._values(
                Simulation(
                    start=end.start,
                    end=end.end,
                    times=[end.end],
                    preinit_changes=end.preinit_changes,
                    changes=end.changes,
                ),
                self._state_ids,
            )
            self._state = {sid: float(values[sid][-1]) for sid in self._state_ids}

    def _values(
        self, simulation: Simulation, selections: Sequence[str]
    ) -> dict[str, np.ndarray]:
        """Simulate the model and get the values of selections by their names."""
        self.sbml_model.set_selections(list(dict.fromkeys(["time", *selections])))
        result = self._simulator.simulate(self.sbml_model, simulation)
        return {c: result.values[:, k] for k, c in enumerate(result.columns)}

    def _instant(self) -> Simulation:
        """The simulation of no duration at the time of the model."""
        t = self._time
        return self._simulation(t, t + max(START_END, abs(t) * 1e-12), [t])

    def _read(self, selections: Sequence[str]) -> dict[str, float]:
        """Get values at the time of the model."""
        values = self._values(self._instant(), selections)
        return {c: float(v[0]) for c, v in values.items()}

    def _current_row(self) -> dict[str, float]:
        """The values of every selection of the model at its time, kept until a change."""
        if self._row is None:
            self._row = self._read(self._selections())
        return self._row

    def _initial_value(self, sid: str) -> float:
        """The value of an id at the initialization."""
        if self._initial is None:
            simulation = Simulation(
                end=START_END, times=[0.0], preinit_changes=dict(self._init)
            )
            values = self._values(simulation, self._state_ids)
            self._initial = {c: float(v[0]) for c, v in values.items()}
        if sid not in self._initial:
            simulation = Simulation(
                end=START_END, times=[0.0], preinit_changes=dict(self._init)
            )
            self._initial[sid] = float(self._values(simulation, [sid])[sid][0])
        return self._initial[sid]

    def _selections(self) -> list[str]:
        """Every selection of the model: the time, the values and the rates."""
        ids = self.model
        species = ids.getFloatingSpeciesIds() + ids.getBoundarySpeciesIds()
        if self._all is None:
            candidates = dict.fromkeys(
                [
                    "time",
                    *species,
                    *(f"[{s}]" for s in species),
                    *ids.getCompartmentIds(),
                    *ids.getGlobalParameterIds(),
                    *ids.getReactionIds(),
                ]
            )
            self._all = [c for c in candidates if self.sbml_model.has_selection(c)]
        return self._all


def _state_ids(document: dict[str, Any]) -> list[str]:
    """The values of a model which no assignment rule computes: its state.

    The amounts of the species, the parameters and the compartments, without
    the variables of the assignment rules.
    """
    ruled = {r.get("variable") for r in document["rules"] if r["kind"] == "assignment"}
    ids = [
        e["id"]
        for kind in ("species", "parameters", "compartments")
        for e in document[kind]
    ]
    return [sid for sid in ids if sid not in ruled]
