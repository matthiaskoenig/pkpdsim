"""Test session configuration.

sbmlutils resolves the annotations of a model with the registry of
identifiers.org, which pymetadata downloads into its cache on first use. The
tests run in parallel, so on a machine without the cache every worker which
builds an annotated model, and every snippet of the documentation which does,
would download the registry and replace the cache file at the same time; on
Windows a replace of a file which another process reads fails
(matthiaskoenig/pymetadata#102). The registry is therefore loaded once in the
controller of the session, before the workers start, and the workers only read
the cache.

The SBML models of the toy model packages (`tests/pkpdsim_toy`, its copy in
`tests/pkpdsim_credibility` and the toy model per sex `tests/pkpdsim_sexes`) are
created in the controller of the session as well, before the workers start; the
tests only read them.

A short fit of the toy model with its identifiability, adopted into a folder of
fits, is shared by the tests of the records (`toy_fit`, `fits_dir`); it is made
once per module which uses it.

PBPK builds use the production cache of validated composed and flat models.
The session shares one cache directory across workers (`flat_model_cache`),
so repeated models exercise the same reuse as a model factory; with
`PKPDSIM_TEST_BUILD_CACHE` the cache outlives the session (continuous
integration, tox). A test which checks validation or flattening is marked
`uncached_build` and disables the cache for its duration.

The tests of the release share git repositories (`git_env`, `source_repo_model`,
`remote_and_clone`, `release_settings`, see `release_git`).
"""

import importlib
import inspect
import os
import shutil
from contextlib import suppress
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
from pkpdsim_credibility import MODEL as CREDIBILITY_MODEL
from pkpdsim_credibility import MODEL_BASE_PATH as CREDIBILITY_BASE_PATH
from pymetadata.webservices.registry import get_registry
from pymetadata.webservices.webservice import WebserviceError
from release_git import GIT_ENV, git, init_repo
from sbmlsim.fit.records import adopt_fit
from sbmlsim.release import source as source_module
from sbmlsim.release.settings import ReleaseSettings

from pkpdsim.cli import fit_command
from pkpdsim.model import PKPDModel
from pkpdsim.pbpk import builder
from pkpdsim.sbml import cache as sbml_cache
from pkpdsim.sbml import flatten
from pkpdsim_sexes import MODEL_BASE_PATH as SEXES_BASE_PATH
from pkpdsim_sexes.factory import create_sexes_models
from pkpdsim_toy import MODEL, MODEL_BASE_PATH
from pkpdsim_toy.factory import create_toy_models

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator

RELEASE_DATA = Path(__file__).parent / "data" / "release"


def pytest_configure(config: pytest.Config) -> None:
    """Load the registry of identifiers.org, create the toy models, prune the cache."""
    if hasattr(config, "workerinput"):
        # a worker of pytest-xdist, the controller has prepared the session
        return
    # offline without a cache the tests which resolve annotations fail with
    # this error themselves, the others still run
    with suppress(WebserviceError):
        get_registry()
    create_toy_models(MODEL_BASE_PATH)
    create_toy_models(CREDIBILITY_BASE_PATH)
    create_sexes_models(SEXES_BASE_PATH)
    prune_build_cache()


#: the scopes of a fixture which the tests of one module share
SHARED_SCOPES = frozenset({"module", "class", "package"})


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    """Keep the tests of a module which share a fixture on one worker.

    A fixture of the module (e.g. the builds of `test_equilibration.py`) is
    made once per worker of pytest-xdist which runs one of its tests; spread
    over the workers, the same models were built and simulated by each of
    them. The tests which use such a fixture are a group of `--dist loadgroup`
    (`addopts` of pyproject.toml) by their module, every other test is
    distributed on its own. It runs before pytest-xdist, which appends the
    group to the id of a test (`<id>@<module>`, the key of `.test_durations`
    as well).
    """
    for item in items:
        info = getattr(item, "_fixtureinfo", None)
        module = getattr(item, "module", None)
        if info is None or module is None or item.get_closest_marker("xdist_group"):
            continue
        if any(
            definitions[-1].scope in SHARED_SCOPES
            for definitions in info.name2fixturedefs.values()
            if definitions
        ):
            item.add_marker(pytest.mark.xdist_group(module.__name__))


def prune_build_cache() -> None:
    """Remove the entries of a lasting build cache made by other flattening code."""
    configured = os.environ.get("PKPDSIM_TEST_BUILD_CACHE")
    if not configured or not (root := Path(configured).expanduser()).is_dir():
        return
    current = flattening_fingerprint()
    for folder in root.iterdir():
        if folder.name != current:
            shutil.rmtree(folder, ignore_errors=True)


#: the modules which turn a composed model into its flat model; the key of an
#: entry of the build cache covers the composed model, the versions and the
#: options of the validation, not this code of the working tree
FLATTENING_MODULES = (builder, flatten, sbml_cache)


def flattening_fingerprint() -> str:
    """Fingerprint the code of the flattening, the folder of a lasting cache."""
    digest = sha256()
    for module in FLATTENING_MODULES:
        digest.update(Path(inspect.getfile(module)).read_bytes())
    return digest.hexdigest()[:16]


@pytest.fixture(scope="session", autouse=True)
def flat_model_cache(
    pytestconfig: pytest.Config, tmp_path_factory: pytest.TempPathFactory
) -> Iterator[Path]:
    """Share the production build cache across the workers of this session.

    `PKPDSIM_TEST_BUILD_CACHE` names a folder which outlives the session: the
    one continuous integration restores from a run before, the one of tox (see
    docs/development.md). Its entries are kept in a folder per fingerprint of
    the flattening code (`flattening_fingerprint`), since the key of an entry
    does not cover a change of that code between two runs; the controller of
    the session removes the folders of other fingerprints (`pytest_configure`).
    Without it the cache starts empty in the temporary folder of the session.
    """
    configured = os.environ.get("PKPDSIM_TEST_BUILD_CACHE")
    if configured:
        folder = Path(configured).expanduser() / flattening_fingerprint()
    else:
        base = tmp_path_factory.getbasetemp()
        if hasattr(pytestconfig, "workerinput"):
            # the folder of a worker of pytest-xdist lies in the one of the session
            base = base.parent
        folder = base / "flat_models"
    folder.mkdir(parents=True, exist_ok=True)
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("PKPDSIM_BUILD_CACHE", str(folder))
        yield folder


@pytest.fixture(autouse=True)
def uncached_build(
    request: pytest.FixtureRequest,
    monkeypatch: pytest.MonkeyPatch,
    flat_model_cache: Path,
) -> None:
    """Validate and flatten every build of a test marked `uncached_build`."""
    if request.node.get_closest_marker("uncached_build"):
        monkeypatch.setenv("PKPDSIM_BUILD_CACHE", "off")


@pytest.fixture
def as_model(monkeypatch: pytest.MonkeyPatch) -> Callable[[PKPDModel], PKPDModel]:
    """Make a model the model object `MODEL` of its package for a test.

    The commands run the model object of a package, which the run layer of
    sbmlsim loads by its reference (`pkpdsim.cli.project_reference`), so a
    copy of a model with other fields is the model object while the test runs.
    """

    def use(model: PKPDModel) -> PKPDModel:
        monkeypatch.setattr(importlib.import_module(model.package), "MODEL", model)
        return model

    return use


@pytest.fixture(scope="module")
def toy_fit(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Fit the toy model with its profile likelihood and Fisher information.

    Two runs, so that the report of the fit has the waterfall of the runs.
    """
    output = tmp_path_factory.mktemp("fit")
    runs = fit_command(
        MODEL,
        [
            "--runs",
            "2",
            "--identifiability",
            "--max-points",
            "5",
            "--no-mapping-figures",
            "--output_dir",
            str(output),
        ],
    )
    (records,) = runs.values()
    return records


@pytest.fixture(scope="module")
def fits_dir(toy_fit: Path, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Get a folder of fits with the adopted toy fit."""
    directory = tmp_path_factory.mktemp("fits")
    adopt_fit(toy_fit, directory)
    return directory


@pytest.fixture(scope="session")
def credibility_model(tmp_path_factory: pytest.TempPathFactory) -> PKPDModel:
    """Get the credibility test model with its adopted fit of every kind of evidence.

    Session-scoped: a process, every worker of pytest-xdist, fits it once.
    """
    base = tmp_path_factory.mktemp("credibility")
    runs = fit_command(
        CREDIBILITY_MODEL,
        [
            "--runs",
            "1",
            "--identifiability",
            "--max-points",
            "5",
            "--no-fisher",
            "--no-mapping-figures",
            "--output_dir",
            str(base / "fit"),
        ],
    )
    ((opid, records),) = runs.items()
    adopt_fit(records, base / "fits")
    return CREDIBILITY_MODEL.replace(
        adopted_ids=[opid],
        fits_dir=base / "fits",
        results_path=base / "results",
    )


@pytest.fixture
def git_env(monkeypatch: pytest.MonkeyPatch) -> None:
    """Run git without the configuration of the user, see `release_git.GIT_ENV`."""
    for key, value in GIT_ENV.items():
        monkeypatch.setenv(key, value)


@pytest.fixture
def source_repo_model(tmp_path: Path, git_env: None) -> PKPDModel:
    """Get the toy model in a committed copy of its package in a monorepo."""
    root = tmp_path / "monorepo"
    init_repo(root)
    (root / "pyproject.toml").write_text(
        '[project]\nname = "toy"\nrequires-python = ">=3.14"\n', encoding="utf-8"
    )
    shutil.copy(RELEASE_DATA / "uv.lock", root / "uv.lock")
    package = root / "pkg" / "pkpdsim_toy"
    shutil.copytree(
        MODEL.path,
        package,
        ignore=shutil.ignore_patterns("__pycache__", "models", "results"),
    )
    (package / "TODO.md").write_text("todo\n", encoding="utf-8")
    (package / "literature").mkdir()
    (package / "literature" / "x.txt").write_text("x\n", encoding="utf-8")
    git(root, "add", "-A")
    git(root, "commit", "-m", "init")
    return MODEL.replace(
        root=package,
        variants={"male": package / "models" / "toy.xml"},
    )


@pytest.fixture
def remote_and_clone(tmp_path: Path, git_env: None) -> tuple[Path, Path]:
    """Get a bare remote and a clone of the release repository, released 0.1.0."""
    remote = tmp_path / "remote.git"
    remote.mkdir()
    git(remote, "init", "--bare", "-b", "main")
    clone = tmp_path / "toy-model"
    git(tmp_path, "clone", f"file://{remote}", str(clone))
    git(clone, "checkout", "-B", "main")
    (clone / "README.md").write_text("readme\n", encoding="utf-8")
    git(clone, "add", "-A")
    git(clone, "commit", "-m", "initial")
    git(clone, "tag", "0.1.0")
    git(clone, "push", "origin", "main", "--tags")
    return remote, clone


@pytest.fixture
def release_settings(
    monkeypatch: pytest.MonkeyPatch, remote_and_clone: tuple[Path, Path]
) -> ReleaseSettings:
    """Get the release settings of the toy model, its repository is the remote."""
    remote, _ = remote_and_clone
    monkeypatch.setattr(
        source_module, "clone_url", lambda repository: f"file://{remote}"
    )
    assert MODEL.release is not None
    return MODEL.release
