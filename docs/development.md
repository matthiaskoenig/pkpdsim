# Development

Contributions are welcome. The repository is [matthiaskoenig/pkpdsim](https://github.com/matthiaskoenig/pkpdsim); development happens against the `develop` branch via pull requests.

## Branch model

Two branches are permanent:

- **`develop`** is the default branch and the branch everything is integrated into. The documentation on [matthiaskoenig.github.io/pkpdsim](https://matthiaskoenig.github.io/pkpdsim) is published from it.
- **`main`** tracks the latest published release. It is fast-forwarded to the released commit by the `sync-main` job of the `CI-CD` workflow after the package went to pypi, so `main` and the newest version on pypi always agree. Nothing is developed on `main` and nothing is merged into it by hand.

Work happens on short lived branches off `develop`, which GitHub deletes after the merge. Releases are tagged on `develop`, see [Release](#release).

## Pull requests

Neither branch accepts a direct push, every change goes through a pull request against `develop`. This includes the maintainer, there is no bypass.

A pull request can only be merged once the four required checks are green:

| check   | workflow      | content                                                              |
| ------- | ------------- | -------------------------------------------------------------------- |
| `tests` | `ci-cd.yml`   | the test matrix, python 3.14 on linux and windows, one share on macos |
| `ruff`  | `ruff.yml`    | `ruff check` and `ruff format --check`                                |
| `ty`    | `ty.yml`      | `tox r -e ty`                                                         |
| `docs`  | `docs.yml`    | the zensical build including the api reference and the agent files    |

`tests` aggregates the test matrix into a single job, so the name of the required check stays the same when the matrix changes.

Further rules of a pull request:

- conversations have to be resolved before the merge
- an approval is dismissed when new commits are pushed
- the history stays linear, i.e., a pull request is merged with squash or rebase; merge commits are disabled
- the maintainer is the code owner of the repository (`.github/CODEOWNERS`) and is requested for review on every pull request. A pull request of a contributor is therefore reviewed and merged by the maintainer, who has the only write access. The rulesets themselves do not require an approval: on a personal repository a ruleset cannot ask for an approval only from somebody else, and requiring one would block the pull requests of the maintainer, who cannot approve their own. Once a second person has write access, a ruleset requiring an approving review of a code owner can be added

[Auto-merge](https://docs.github.com/pull-requests/collaborating-with-pull-requests/incorporating-changes-from-a-pull-request/automatically-merging-a-pull-request) is enabled for the repository, so a pull request can be queued and is merged as soon as the checks pass and the required approval is there.

### Continuous integration { #continuous-integration }

Continuous integration is kept small and fast. The workflows run for a pull request against `develop` and for a push to `develop`, not for `main`, which is only fast-forwarded to a released commit of `develop`. The test matrix of `ci-cd.yml` tests only python 3.14; python 3.15 is tested locally, see [Testing](#testing), before a pull request is opened. Every job of a run takes less than 5 minutes, a run about 6 (it took up to 16 before 2026-12):

- every platform runs the suite in shares, `--splits N --group i` of [pytest-split](https://github.com/jerry-git/pytest-split), each share in parallel on the cores of its runner: linux 6 shares, windows, whose runners are about twice as slow, 8, and macos 4. A share is a contiguous chunk of the suite (`--splitting-algorithm duration_based_chunks`), so the tests of a module stay in one share, and the shares are balanced by the durations of the tests in `.test_durations`, see [Testing](#testing). Together the shares of a platform run every test which is not marked `slow`; the workflow `slow.yml` runs those every night (see [Testing](#testing)).
- the jobs keep the validated builds of the PBPK models between runs (`PKPDSIM_TEST_BUILD_CACHE`, see [Testing](#testing)): every share restores the build cache of its platform and share from the newest run on `develop`, which saves an entry per share (about 20 MB) when the share built a model its cache did not have. A share is a chunk of the suite, so its entry holds the builds of its tests: when `.test_durations` is written again or many tests are added, the chunks move and the next run builds again what moved. Validation and flattening were most of the time of a build; a change of the flattening code (`pkpdsim/pbpk/builder.py`, `pkpdsim/sbml/flatten.py`, `pkpdsim/sbml/cache.py`) starts the cache over, and that run takes the 6 to 8 minutes of a job without it.
- a pull request runs one job on macos, the first of 8 shares, an eighth of the suite: the runners of macos are few for all repositories of the account and a job waits up to half an hour for one. The push to `develop` of the merge runs all 4 shares of macos, and a release waits for that run.
- a newer commit of a pull request cancels the running build of the pull request; a push to `develop` is never cancelled, every merged commit is tested on every platform, which is what a release relies on (the `documentation` workflow is the exception, a newer push deploys the site).
- the jobs install the versions of `uv.lock` with `uv sync --locked --extra dev --no-editable`, the package as a wheel, so the tests run against what is published. uv caches the packages and the interpreters, one entry per platform which only a push to `develop` saves and a pull request restores: the cache of a repository holds 10 GB, an entry of a pull request would evict the ones of `develop`.

Every action of a workflow is pinned by the commit it was reviewed at, with its version in the comment next to it (`actions/checkout@3d3c42e...  # v7.0.1`), since a tag and a branch of an action move: the release job carries the identity of the trusted publisher of pypi (`id-token: write`) and may create a release (`contents: write`), which a tag moved under it would hand to whoever moved it. Dependabot updates the pins and their comments with the other actions once a month.

### Repository policies { #repository-policies }

The protection is implemented with [repository rulesets](https://docs.github.com/repositories/configuring-branches-and-merges-in-your-repository/managing-rulesets/about-rulesets). They are part of the repository in `.github/rulesets/` instead of only living in the web interface, so a change to a policy is reviewed like any other change:

| ruleset                 | applies to | rules                                                                                                                                       |
| ----------------------- | ---------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| `develop.json`          | `develop`  | pull request required, the four checks above, resolved conversations, linear history, no force push, no deletion. **No bypass, for anybody.** |
| `main.json`             | `main`     | no force push, no deletion, no bypass. The fast-forward of the release workflow needs none, only a force push would be rejected |
| `tags.json`             | all tags   | a tag cannot be deleted or moved, so a release tag keeps pointing at what was released                                                       |

Changing a policy means changing the json and applying it:

```bash
.github/rulesets/apply.sh
```

The script is idempotent: it updates the rulesets which exist and creates the missing ones. It also sets the merge settings of the repository, i.e., auto-merge, delete branch on merge, and squash and rebase as the only merge methods. It needs the [github cli](https://cli.github.com) authenticated as a user with admin permission on the repository.

## Setup development environment

Development needs [uv](https://docs.astral.sh/uv/), [Rust](https://rustup.rs/) and a checkout of the repository.

```bash
git clone https://github.com/matthiaskoenig/pkpdsim.git
cd pkpdsim
```

A single sync creates the virtual environment in `.venv`, installs `pkpdsim` into it in editable mode and adds the complete tooling:

```bash
uv sync --extra dev
```

Local development, documentation, CI and tox use the committed `uv.lock`. CI runs `uv sync --locked --extra dev --no-editable`. The tox environments use the `uv-venv-lock-runner` from tox-uv with the same extra. Both test the installed wheel. Users installing from PyPI get versions that satisfy the bounds in `pyproject.toml`.

After changing a dependency in `pyproject.toml`, run `uv lock` and commit both files. To update one package, run `uv lock --upgrade-package sbmlsim` with the package name you need. Use `uv lock --upgrade` to update all packages. Dependabot opens a monthly pull request for locked versions only. Raise the lower bounds in `pyproject.toml` when you adopt a new library release.

The `dev` extra contains everything used below, i.e., pytest, ruff, ty, tox, pre-commit, zensical and bump-my-version, so nothing has to be installed separately. The python version is taken from `.python-version` (currently 3.14); to work against the newest supported version instead use `uv sync --extra dev --python 3.15`, which replaces the environment.

The tools are then run either with `uv run <command>`, which uses the environment without activating it, or from the activated environment:

```bash
source .venv/bin/activate        # Linux and macOS
.venv\Scripts\activate           # Windows
```

The commands in this document are written without the `uv run` prefix; prepend it if the environment is not activated.

The last step installs the git hook:

```bash
uv run pre-commit install          # install the hook, once per checkout
uv run pre-commit run --all-files  # check the current state of the repository
```

From now on every commit is checked with ruff (lint and format) and ty, i.e., the same checks that run in continuous integration. On a commit only the changed files are looked at, `--all-files` checks the whole repository and is what a newly added hook should be tried with.

### Interpreters

tox takes the interpreters of uv only (`uv_python_preference = only-managed` in `tox.ini`, as continuous integration does with `UV_PYTHON_PREFERENCE`), so a run is on the same interpreters everywhere. `uv python upgrade` moves the installed interpreters to their latest patch release, `tox run-parallel -r` recreates the environments on them.

## Native model construction

The Cargo workspace contains the portable kernel in `crates/core`, the PyO3 module in `crates/python` and the import-free browser module in `crates/wasm`. Maturin builds the PyO3 extension `pkpdsim_core` as the separate `pkpdsim-core` distribution. The local uv source builds it from this checkout. The release workflow publishes the native wheels and their source archive before the dependent `pkpdsim` wheel. When changing the core, bump the Cargo workspace version and the Python dependency floor, then regenerate both locks. A source build needs the Rust toolchain from `rust-toolchain.toml`.

```bash
uv sync --locked --extra dev
export PYO3_PYTHON="$(uv python find 3.14)"
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo test --locked --workspace
uv build crates/python
uv build
node js/build.mjs
node --test js/test/*.test.mjs
```

Use `uv sync --extra dev --reinstall-package pkpdsim-core` for a forced rebuild. To try the checkout in a pkdb_models environment before a release, install both local wheels together in an isolated environment.

The Rust `PBPKDefinition` owns the 28 fields of a definition. The Python declaration supplies the field types, documentation and dataclass metadata so that `dataclasses.replace` and existing pkdb_models factories keep their interface. The bindings preserve the original nested objects, including custom organs and fitted uncertainties. Rust handles construction, coupling, parameter lookup, and definition checks. It calls the specialist Python modules for checks that need the database, organ implementations or symbol resolution.

The builder still constructs composed SBML in Python and validates and formats the archive. Rust flattens self-contained compositions and merges units. A [browser worker](https://github.com/matthiaskoenig/pkpdsim/blob/develop/js/README.md) can use the composed XML directly. In Python the following example builds a composition and reuses a native template for three body weights.

```python
from pathlib import Path
from pkpdsim.pbpk import PBPKDefinition, Route, Substance, build
from pkpdsim_core import ModelTemplate

definition = PBPKDefinition(
    sid="example",
    substances=[Substance("drug", "Example substance", 300.0)],
    routes=[Route.iv("drug")],
)
result = build(definition, Path("models"))
model = ModelTemplate(result.comp_path.read_text(encoding="utf-8"))
for weight in (60, 75, 90):
    xml = model.render({"BW": weight})
    Path(f"example_{weight}.xml").write_text(xml, encoding="utf-8")
```

Keep numerical algorithms and definition rules in the kernel. Use the bindings for host values and errors. The test suite compares the archive writer's output against stored PBPK references, including element order and annotations.

## Testing

The tests are written with pytest, tox runs them against every supported python version.

The tox environments are named after the interpreter (`py3.14` and `py3.15`, see `envlist` in `tox.ini`), a single one is run with

```bash
tox r -e py3.14
```

and the complete matrix, including the `ty` environment, in parallel with

```bash
tox run-parallel
```

This needs the interpreters to be available, which uv installs with `uv python install 3.14 3.15`. The tox environments build the wheel and install it, so the tests run against the package as it is published. It is the complete test, the tests marked `slow` included, and is run before a pull request is opened and before a release. Both environments and their runs share the cache of the PBPK builds in the folder of tox (`PKPDSIM_TEST_BUILD_CACHE`, see below), so a run after the first validates and flattens only the models which changed: on a developer machine of 20 cores the run took about 12 minutes with an empty cache and about 8 with the cache of a run before (about 20 minutes before 2026-12). Continuous integration runs only python 3.14, on linux, windows and macos, without tox, in shares of the suite (see [Continuous integration](#continuous-integration)): in one job the suite took 30 minutes on the hosted ubuntu runner and 55 on windows. A job runs

```bash
pytest -m "not slow" --durations=15 --splits N --group i --splitting-algorithm duration_based_chunks
```

which lists the 15 slowest tests of its share at the end of the log. The shares are balanced by the durations of the tests in `.test_durations` at the root of the repository; a test without a recorded duration counts with the mean of the others. The durations are the ones of windows, whose shares are the critical path: every share of windows stores the durations of its tests and uploads them as the artifact `test-durations-<share>` of its run. The file is written again from the shares of a recent run on `develop` when tests were added or became much faster or slower, i.e. when the shares of windows drift apart:

```bash
gh run download <run id> -R matthiaskoenig/pkpdsim --pattern 'test-durations-*' --dir "$TMPDIR/durations"
jq -S --indent 4 -s add "$TMPDIR"/durations/*/test_durations.json > .test_durations
```

`pytest --store-durations --clean-durations` writes it from a local run, whose durations balance the shares of windows less well.

To run the tests directly against the development environment use

```bash
pytest                                       # the full suite
pytest -n 0                                  # in one process, e.g. for --pdb
pytest tests/test_package.py                 # a single module
pytest tests/test_package.py::test_version   # a single test
```

The tests run in parallel, `addopts = "-n auto --dist loadgroup"` in `pyproject.toml` gives pytest-xdist one worker per core; `-n 0` on the command line runs everything in one process, which the debugger needs. A fixture of a module (e.g. the builds of `tests/pbpk/test_equilibration.py`) is made once per worker which runs one of its tests, so the tests which use one are a group of `--dist loadgroup` by their module (`pytest_itemcollected` of `tests/conftest.py`) and run on one worker; every other test is distributed on its own.

Tests of more than a minute which sweep the whole library are marked `slow` (`@pytest.mark.slow`): `test_every_kind_with_a_domain_is_reached` (it builds every shape of `tests/pbpk/test_domains_build.py`, whose values are checked against their domains in every run) and `test_every_equation_is_generated` (the equations of every page of the documentation against the generated models), about two minutes each on windows. Continuous integration leaves them out (`-m "not slow"`); the workflow `slow.yml` runs them every night on `develop` on every platform and on demand (`gh-axi workflow run slow.yml --ref <branch>`), and tox runs them with the rest of the suite. Only

```bash
pytest -m slow
```

runs them. A test is marked `slow` only when what it checks is checked on a smaller scale in every run, or is a regression of the whole library which a night may wait for.

PBPK builds use the production cache of validated composed and flat models (`pkpdsim.sbml.cache`). The tests share one cache folder among the workers of a session, an empty one in the temporary folder of the session unless `PKPDSIM_TEST_BUILD_CACHE` names a folder which outlives it: tox sets it to `pbpk-builds` in its folder and continuous integration to the folder it restores from the run before. An entry is keyed by its composed model, the versions of pkpdsim, sbmlutils, sbmlsim-core and python-libsbml, and the validation options; the cache keeps its entries in a folder per fingerprint of the flattening code (`flattening_fingerprint` of `tests/conftest.py`), which the key does not cover, and the session removes the folders of other fingerprints. A test of the validation or the flattening is marked `uncached_build` and builds without the cache.

The tests simulate on the engine core of sbmlsim. A test which reads, sets and simulates a model in steps loads it as a `CoreRunner` (`tests/core_runner.py`, through the helpers `load`, `compiled` and `individual` of `tests/pbpk/conftest.py`): the model of sbmlsim with the state of a running model, every step a simulation of the `Simulator` of sbmlsim, the values set before the initialization (`init(<id>)`, the changes of an individual) its pre-initialization changes and the state after a simulation the start of the next one. A test which needs several individuals of one model takes them from `individuals(path)`, one loaded model which is initialized for one individual after the other, instead of loading the model for each.

The load-time guard of the PBPK library, `tests/pbpk/test_builder.py::test_load_time` (the load of a simple model under 10 s CPU), measures CPU time, which inflates among the parallel workers: it skips itself inside a pytest-xdist worker and runs serially. tox runs it as the second command of `py3.14` and `py3.15`, after the suite, and continuous integration in a step of its own after the first share of every platform, so it is measured serially on linux, windows and macos; directly it is

```bash
pytest -n 0 tests/pbpk/test_builder.py::test_load_time
```

The second command of tox runs also when the arguments after `--` select other tests: tox has no conditional commands, so the measurement cannot be skipped whenever arguments are given; it costs a few seconds.

## Linting and formatting

Linting and formatting use [ruff](https://docs.astral.sh/ruff/):

```bash
ruff check     # lint
ruff format    # format
```

The `ruff` workflow installs the ruff version locked in `uv.lock`, so continuous integration and `uv run ruff` agree.

The docstring rules (`D`) are enforced for the package, not for `tests/` and `scripts/`, see `.ruff.toml`; the annotation rules (`ANN`) hold everywhere.

## Type checking

Type checking is performed with [ty](https://docs.astral.sh/ty/):

```bash
tox r -e ty
```

Or directly in the working tree:

```bash
uv run ty check
```

The configuration lives in `[tool.ty]` in `pyproject.toml`. Warnings are treated as errors, so the codebase is kept free of diagnostics. Suppress an unavoidable diagnostic with a rule specific `# ty: ignore[rule-name]` rather than a blanket comment.

## Documentation

The documentation is built with [Zensical](https://zensical.org/), the static site generator of the Material for MkDocs authors. The sources are markdown files in `docs/`, the site is configured in `zensical.toml` in the repository root. Nothing rendered is committed: the site is built by the `documentation` workflow on every push and published to [matthiaskoenig.github.io/pkpdsim](https://matthiaskoenig.github.io/pkpdsim) from the `develop` branch.

Build the site into `site/`:

```bash
uv run zensical build --clean --strict
```

The build is strict: a broken link or a missing page fails it, in continuous integration as well.

For writing, the preview rebuilds on save:

```bash
uv run zensical serve
```

The API reference is rendered from the docstrings by [mkdocstrings](https://mkdocstrings.github.io/); a page in `docs/api/` only contains the module directive:

```markdown
# pkpdsim

::: pkpdsim
```

Docstrings are therefore the place to document functions and classes, the markdown files provide the narrative around them. Adding a module to the reference means adding such a page, an entry to `nav` in `zensical.toml` and a row to `docs/api/index.md`.

### Snippets of the documentation

Every ` ```python ` block of the pages follows two rules:

- **It runs.** The first block of a page is self-contained (its imports, its data, the call and the output it prints) and runs from the root of the repository with warnings as errors. A later block of the same page may be a fragment, but then it names in a comment or in the sentence before it where every object it uses comes from. The output a snippet prints is shown below it as a `text` block and is pasted from a run, never written by hand.

    `tests/docs/test_snippets.py` keeps this honest: it runs the blocks of every page in the order they appear and in one namespace per page, in a temporary working directory, in a subprocess with `-W error`. A fragment which needs what a page cannot provide (a checkout of pkdb_data, a model of a reader) carries the comment `# not executed` as its first line and is skipped; every other block has to run.

- **It is formatted.** `ruff format` formats the code blocks of the markdown files as well, so `ruff format --check` covers the documentation and a snippet is written the way ruff would write it.

### Files for agents { #files-for-agents }

Agents and language models read markdown, not rendered html. `scripts/llms_txt.py` writes the files of the [llms.txt convention](https://llmstxt.org/) into the built site, i.e., [llms.txt](https://matthiaskoenig.github.io/pkpdsim/llms.txt) as an annotated index of all pages, [llms-full.txt](https://matthiaskoenig.github.io/pkpdsim/llms-full.txt) with the complete documentation in a single file, and the markdown of every page next to its html (`/installation.md` for `/installation/`). The markdown of the API reference is generated from the docstrings with `inspect`, since the pages themselves only contain the mkdocstrings directive.

```bash
uv run zensical build --clean --strict
uv run python scripts/llms_txt.py
```

The `documentation` workflow runs both steps, so the files are regenerated with every push. `docs/robots.txt` points crawlers at the sitemap and at these files. Zensical will provide agent context files itself at some point, then this script can go.

## Release

A release is made from `develop`. Since `develop` only accepts pull requests, the release is prepared on a branch and tagged once that pull request is merged:

1. branch off `develop`: `git switch -c release/x.y.z develop`
2. write the release notes for the version in `release-notes/x.y.z.md`
3. make sure everything passes: `tox run-parallel` (the whole suite on python 3.14 and 3.15, the tests marked `slow` included, and `ty`; about 8 minutes on 20 cores with the build cache of an earlier run of tox, see [Testing](#testing)), `ruff check`
4. check the version bump: `uvx bump-my-version bump [dev|major|minor|patch] --dry-run -vv`. A development version (`x.y.z.devN`) is finalized with `uvx bump-my-version bump dev`, which drops the `.devN` suffix (`0.2.0.dev0` becomes `0.2.0`); `major`, `minor` and `patch` start the next development cycle instead (`0.2.0.dev0` becomes `1.0.0.dev0`, `0.3.0.dev0`, `0.2.1.dev0`). `develop` stays at the version of the last release, so the release of the next version is usually one bump to it, `uvx bump-my-version bump --new-version x.y.z` (`0.65.0` becomes `0.66.0`), instead of `minor` and then `dev`
5. bump the version: `uvx bump-my-version bump --new-version x.y.z` (or `bump [dev|major|minor|patch]`), which updates `src/pkpdsim/__init__.py`, `pyproject.toml`, `CITATION.cff`, `tests/test_package.py` and `.bumpversion.toml` (its own `current_version`) and commits. Run `uv lock` and commit the updated lock. Use `--new-version x.y.z` to release from a released version, `dev` to release the current development version and `major|minor|patch` to open the next one. It does not create the tag; a squash or rebase merge would rewrite the commit and leave the tag behind on a commit which is not part of `develop`
6. push the branch, open the pull request against `develop` and merge it once the checks are green
7. wait until the `CI-CD` run of the push of the merge to `develop` is green (it runs the full matrix, all shares of macos included, every job under 5 minutes), then tag the merged commit on `develop` and push the tag:

    ```bash
    git switch develop
    git pull
    git tag x.y.z
    git push origin x.y.z
    ```

    This starts the `CI-CD` workflow, which does not run the test matrix again: the job `tested on develop` checks that the tagged commit is on `develop` and that the `CI-CD` run of its push to `develop` succeeded (it waits while that run is in progress and fails if it failed or is missing; once it passes, re-run the failed jobs of the release). Then `build` checks that the tag is the version of the package and has its release notes and builds the distributions, `release` publishes them to [pypi](https://pypi.org/project/pkpdsim/) through the trusted publisher of the GitHub environment `pypi` and creates the GitHub release from `release-notes/x.y.z.md`, and `sync-main` fast-forwards `main` to the tagged commit; a release takes about two minutes after the run on `develop`. Zenodo archives the GitHub release. Check the version before pushing, a tag cannot be moved or deleted afterwards.

    The path of a release without a tag and without the upload, a dry run, is started on `develop` from the Actions tab or with `gh workflow run ci-cd.yml -R matthiaskoenig/pkpdsim --ref develop -f dry_run=true`: it runs `tested on develop` and `build` for the newest commit of `develop` (the release notes of the version of the package) and publishes nothing.

8. test the installation from pypi in a fresh environment:

    ```bash
    uv venv --python 3.14
    uv pip install "pkpdsim==x.y.z"
    ```

    Then import the package and the feature of the release, which is what a plain install of the wheel cannot show: `python -c "import pkpdsim; print(pkpdsim.__version__)"`.

9. once Zenodo has archived the release, update the citation information, i.e., `date-released` and `doi` in `CITATION.cff` and the version, date and DOI of the release in the citation of `README.md` and `docs/index.md`. `bump-my-version` updates the version and `date-released`, the day of the bump, not the DOI, which is only known after the release. These changes go in through a pull request like everything else
