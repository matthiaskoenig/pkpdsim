"""The model instance of the tests on the engine core, `tests/core_runner.py`."""

import libsbml
import numpy as np
import pytest
from core_runner import CoreRunner


def _model(*, events: bool, initial: bool = False) -> str:
    """`x` grows at rate 1 and decays at `k*y`; with events `time > 1: y = y + 1`."""
    document = libsbml.SBMLDocument(3, 2)
    model = document.createModel()
    model.setId("stepped")
    for sid, value in (("x", 0.0), ("y", 1.0)):
        parameter = model.createParameter()
        parameter.setId(sid)
        parameter.setValue(value)
        parameter.setConstant(False)
    rule = model.createRateRule()
    rule.setVariable("x")
    rule.setMath(libsbml.parseL3Formula("1 - 0.5 * x * y"))
    if events:
        event = model.createEvent()
        event.setUseValuesFromTriggerTime(True)
        trigger = event.createTrigger()
        trigger.setInitialValue(initial)
        trigger.setPersistent(True)
        trigger.setMath(libsbml.parseL3Formula("time > 1"))
        assignment = event.createEventAssignment()
        assignment.setVariable("y")
        assignment.setMath(libsbml.parseL3Formula("y + 1"))
    return libsbml.writeSBMLToString(document)


def test_a_model_without_events_continues_from_its_state() -> None:
    """Two steps are the one simulation of the whole timecourse."""
    stepped = CoreRunner(_model(events=False))
    stepped.simulate(0, 2, 3, ["time", "x"])
    second = stepped.simulate(2, 4, 3, ["time", "x"])
    whole = CoreRunner(_model(events=False)).simulate(0, 4, 5, ["time", "x"])
    np.testing.assert_allclose(second["x"], whole["x"][2:], rtol=1e-8)
    assert stepped["time"] == 4.0


@pytest.mark.parametrize(
    "initial", [False, True], ids=["initial-false", "initial-true"]
)
def test_a_model_with_events_is_not_stepped(initial: bool) -> None:
    """The state of the events is not carried, a step after a simulation raises."""
    r = CoreRunner(_model(events=True, initial=initial))
    whole = r.simulate(0, 4, 5, ["time", "y"])
    assert whole["y"][-1] == 2.0
    with pytest.raises(NotImplementedError, match="has events"):
        r.simulate(4, 6, 3, ["time", "y"])
    with pytest.raises(NotImplementedError, match="has events"):
        r["y"]
    # from the initialization again
    r.reset()
    assert r["y"] == 1.0
    assert r.simulate(0, 4, 5, ["time", "y"])["y"][-1] == 2.0
