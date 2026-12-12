"""The app of a rebuild of a model is the app of its build in place.

A rebuild into another root (`create_models(out)`, sbmlsim) writes the app of
the models it built; the adopted fits of a model are its `adopted_ids`, with
no file of the adopted fits, whose records stay in the package. The panels of
the app of a rebuild carry the fitted noise of the error models of the
adopted fits as the app of the build in place does (sbmlsim#943).
"""

import json
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from sbmlsim.fit.error_model import ErrorGroup
from sbmlsim.fit.objects import FitParameter, NoiseFitParameter
from sbmlsim.fit.records import AdoptedRecords
from sbmlsim.panel import Panel, PanelCurve, PanelSimulation, PanelUncertainty
from sbmlsim.project import ADOPTED_FILE
from sbmlutils.factory import Parameter, create_model

from pkpdsim.model import PKPDModel
from pkpdsim_toy import MODEL
from pkpdsim_toy.factory import U, toy_model

pytest.importorskip("sbmlsim_core")

#: the adopted fit of the decay whose error model estimated the log noise of A
NOISE_FIT = "DECAY_20261212_120000__5e1f0"
#: the fitted SD of the logarithm of the observations of A
NOISE_S = 0.25
#: the panel of the decay of A with a band of the draws of the fitted rate
NOISE_PANEL = Panel(
    id="decay",
    title="Decay of A",
    curves=(PanelCurve(id="[A]", label="A"),),
    simulation=PanelSimulation(
        end=10.0, uncertainty=PanelUncertainty(draws=2, max_draws=4, seed=0)
    ),
)


def _write_noise_fit(record: Path) -> None:
    """Write the record of an adopted fit of the likelihood with an error model.

    The record has what an adopted fit with the log error model of the
    observations of A gives: the parameters, the problem with its error group
    and the profiles.
    """
    record.mkdir(parents=True)
    parameters = [
        FitParameter(
            pid="k", start_value=0.5, lower_bound=0.01, upper_bound=1.0, unit="1/min"
        ),
        NoiseFitParameter(
            group="A",
            role="s",
            start_value=0.1,
            lower_bound=0.01,
            upper_bound=1.0,
            unit="dimensionless",
        ),
    ]
    group = ErrorGroup(
        group="A", name="A", kind="log", observables=(("ToyDecay", "[A]"),)
    )
    profile = {"identifiability": "identifiable"}
    files: dict[str, Any] = {
        "parameters.json": {
            "sets": [
                {
                    "values": {"k": 0.2, "sigma_s__A": NOISE_S},
                    "units": {"k": "1/min", "sigma_s__A": "dimensionless"},
                    "cost": 1.0,
                }
            ]
        },
        "optimization_result.json": {
            "parameters": [p.to_dict() for p in parameters],
            "settings": {"parameter_scale": "LOG10"},
            "error_groups": [group.to_dict()],
        },
        "identifiability.json": {
            "profiles": {
                "k": {"ci_lower": 0.15, "ci_upper": 0.25, **profile},
                "sigma_s__A": {"ci_lower": 0.2, "ci_upper": 0.3, **profile},
            },
            "settings": {"alpha": 0.95, "degrees_of_freedom": 1},
        },
    }
    for name, content in files.items():
        (record / name).write_text(json.dumps(content), encoding="utf-8")


def _factory(fits_dir: Path) -> Callable[[Path], Path]:
    """Get the factory of the toy model whose rate is the one of the adopted fit.

    The rate is the value of the adopted fit with its uncertainty, as the
    factory of a model package takes it from the records of the package.
    """

    def create(directory: Path) -> Path:
        model = toy_model()
        records = AdoptedRecords(fits_dir, [NOISE_FIT])
        kwargs = records.parameter("k", unit=U.per_min)
        model.parameters = [Parameter("k", **kwargs, name="rate of the decay")]
        directory.mkdir(parents=True, exist_ok=True)
        result = create_model(
            model=model,
            filepath=directory / "toy.xml",
            sbml_level=3,
            sbml_version=2,
            validate=False,
            create_markdown=False,
            create_antimony=False,
        )
        return result.sbml_path

    return create


@pytest.fixture
def adopting(tmp_path: Path) -> PKPDModel:
    """Get the toy model in a copy of its package with an adopted fit of the noise.

    The adopted fit is the one of `adopted_ids`, the archive of the release
    lies in the package, which the model checks against its root.
    """
    package = tmp_path / "package" / "pkpdsim_toy"
    shutil.copytree(
        MODEL.path,
        package,
        ignore=shutil.ignore_patterns("__pycache__", "models", "results"),
    )
    _write_noise_fit(package / "fits" / NOISE_FIT)
    model = PKPDModel(
        **{
            **dict(MODEL),
            "root": package,
            "variants": {"male": package / "models" / "toy.xml"},
            "factory_dir": None,
            "fits_dir": None,
            "factory": _factory(package / "fits"),
            "adopted_ids": (NOISE_FIT,),
            "archive_path": Path("toy.omex"),
            "panels": {NOISE_PANEL.id: NOISE_PANEL},
        }
    )
    assert model.fits_dir == package / "fits"
    assert not (model.fits_dir / ADOPTED_FILE).exists()
    assert model.adopted_fits() == {"DECAY": NOISE_FIT}
    return model


def _noise(app: Path) -> dict[str, Any]:
    """Get the fitted noise of the panel of the decay in an app."""
    text = app.read_text(encoding="utf-8")
    start = text.index('id="sbmlsim-bundle">') + len('id="sbmlsim-bundle">')
    bundle = json.loads(text[start : text.index("</script>", start)])
    answers = bundle["answers"][bundle["variant"]]
    noise: dict[str, Any] = answers["panels"][NOISE_PANEL.id]["run"]["uncertainty"][
        "noise"
    ]
    return noise


def test_a_rebuild_writes_the_app_of_the_build_in_place(
    adopting: PKPDModel, tmp_path: Path
) -> None:
    """The app of a rebuild has the fitted noise of the adopted fits of the model."""
    built = adopting.create_models()
    out = tmp_path / "rebuild"
    rebuilt = adopting.create_models(out)
    assert rebuilt == out / adopting.factory_dir.relative_to(adopting.root)
    for directory in (built, rebuilt):
        noise = _noise(directory / f"{adopting.name}_app.html")
        assert list(noise) == ["[A]"], directory
        assert (noise["[A]"]["kind"], noise["[A]"]["s"]) == ("log", NOISE_S)
    # the check of a package that its tracked app is what the factory writes
    assert adopting.changed_outputs(out) == []
