"""The timecourse of a model which is simulated in parts.

A model of a tissue (the tissue and perfusion models of pkdb_models, a
zonated liver) is often simulated in parts: a part sets values of the model at
its start (a perfusion, a substrate, a switch) and runs for its duration, the
next part continues from the state in which the part before ends. A
`Simulation` is the list of its parts, `run_simulation` runs them one after the
other and returns one timecourse whose time continues over the parts.

The parts are one simulation of sbmlsim on the engine core, without the
experiments of sbmlsim: a part is a change at its start, so the time and the
events of the model continue over the parts. The script which runs it loads
the model with its selections and gives the simulator its tolerances.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from sbmlsim.model import SBMLModel
    from sbmlsim.simulator import Simulator

logger = logging.getLogger(__name__)

#: the end of a simulation which reads the values of a model at its start, an
#: output at the time 0 only (`Simulation(end=START_END, times=[0.0])`): sbmlsim
#: needs an end after the start, which this end is without integrating more
START_END = 1e-9


@dataclass
class SimPart:
    """A part of a simulation.

    Attributes:
        tend: the duration of the part, in the time unit of the model.
        changes: the values the part sets at its start, by the selection of
            sbmlsim (`"[S_ext]"` for a concentration, `"S_ext"` for an amount
            or a parameter).
        steps: the number of steps of the timecourse of the part; the
            timecourse has `steps + 1` points, its start and its end included.
    """

    tend: float
    changes: dict[str, float]
    steps: int


@dataclass
class Simulation:
    """A simulation of parts which run one after the other.

    Attributes:
        sid: the id of the simulation, e.g. the key of its results.
        title: the title of the simulation, e.g. of its figures.
        parts: the parts, in the order in which they run.
    """

    sid: str
    title: str
    parts: list[SimPart]


def simulator_of(model: SBMLModel) -> Simulator:
    """Get a simulator of one thread with the integrator settings of a loaded model.

    `sbmlsim.simulator.Simulator.simulate` gives a model the settings of its
    simulator, so a function which simulates a model of its caller without a
    simulator of the caller takes this one, which keeps the settings of the
    model (e.g. the tolerances of `pkpdsim.model.PKPDModel.load_model`).

    Args:
        model: the loaded model.

    Returns:
        The simulator.
    """
    from sbmlsim.simulator import Simulator

    return Simulator(n_workers=1, **dict(model.integrator_state()[1]))


def run_simulation(
    model: SBMLModel, sim: Simulation, simulator: Simulator | None = None
) -> pd.DataFrame:
    """Run the parts of a simulation and concatenate their timecourses.

    The parts are one simulation of sbmlsim from the initialization of the
    model, so a simulation does not depend on the simulations before it: a
    part sets its changes at its start (a `sbmlsim.simulation.Change`) and
    continues from the state in which the part before ends, the time of the
    model and its events continue over the parts. The last point of a part
    and the first point of the next part have the same time, the state
    before and after its changes. The columns are the selections of the
    model.

    Args:
        model: the loaded model, with its selections.
        sim: the simulation.
        simulator: the simulator, whose integrator settings the model gets;
            one thread with the settings of the model without one
            (`simulator_of`), so the model keeps its settings.

    Returns:
        The timecourse of the simulation, the timecourses of its parts one
        after the other (the index of each part starts at 0).
    """
    from sbmlsim.simulation import Change
    from sbmlsim.simulation import Simulation as SbmlsimSimulation

    start = time.perf_counter()
    simulator = simulator or simulator_of(model)
    grids: list[np.ndarray] = []
    changes: list[Change] = []
    t_offset: float = 0.0
    for part in sim.parts:
        if part.changes:
            changes.append(Change(times=t_offset, values=dict(part.changes)))
        t_end = t_offset + part.tend
        grids.append(np.linspace(t_offset, t_end, part.steps + 1))
        t_offset = t_end
    times = sorted({float(t) for grid in grids for t in grid})
    result = simulator.simulate(
        model, SbmlsimSimulation(end=t_offset, times=times, changes=changes)
    )
    frame = pd.DataFrame(result.values, columns=list(result.columns))
    column = list(result.columns).index("time")
    dfs = _parts(frame, frame.iloc[:, column].to_numpy(), grids, sim.parts)
    df = pd.concat(dfs)
    logger.info(
        "simulation '%s': %d parts in %.3f s",
        sim.sid,
        len(sim.parts),
        time.perf_counter() - start,
    )
    return df


def _parts(
    frame: pd.DataFrame,
    times: np.ndarray,
    grids: list[np.ndarray],
    parts: list[SimPart],
) -> list[pd.DataFrame]:
    """Cut the rows of the simulation into the timecourses of the parts.

    A part has a row at every time of its grid; the time of a change has two
    rows, the state before the change ends the part before and the state
    after it starts the part, a time without a change one row, which both
    take. The output time of a time of a grid is the nearest one, which lies
    within the resolution of the time of sbmlsim (`time_tolerance`).

    Raises:
        ValueError: if a time of a grid has no output time.
    """
    from sbmlsim.simulator.plan import time_tolerance

    rows_at: dict[float, list[int]] = {}
    for row, t in enumerate(times):
        rows_at.setdefault(float(t), []).append(row)
    known = np.array(sorted(rows_at))
    tolerance = time_tolerance(float(known[0]), float(known[-1]))
    dfs: list[pd.DataFrame] = []
    for k, (grid, part) in enumerate(zip(grids, parts, strict=True)):
        if len(known) == 1:
            nearest = np.zeros(len(grid), dtype=int)
        else:
            right = np.clip(np.searchsorted(known, grid), 1, len(known) - 1)
            left = right - 1
            closer = np.abs(known[left] - grid) <= np.abs(known[right] - grid)
            nearest = np.where(closer, left, right)
        missed = np.abs(known[nearest] - grid) > tolerance
        if missed.any():
            raise ValueError(
                f"The times {grid[missed].tolist()} of the part {k} have no output "
                "time of the simulation."
            )
        rows = []
        for j, index in enumerate(nearest):
            found = rows_at[float(known[index])]
            after = k > 0 and j == 0 and bool(part.changes)
            rows.append(found[-1] if after else found[0])
        dfs.append(frame.iloc[rows].reset_index(drop=True))
    return dfs
