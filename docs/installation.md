# Installation

`pkpdsim` requires python >= 3.14 and is available from [pypi](https://pypi.org/project/pkpdsim/). It is tested on Linux, macOS and Windows with python 3.14 and on Linux with python 3.15. It simulates with the engine core of sbmlsim (sbmlsim-core, installed with sbmlsim) and imports no other simulator; every dependency installs from PyPI:

```bash
pip install pkpdsim
```

## With uv

[uv](https://docs.astral.sh/uv/) is the recommended way to install the package, in a project

```bash
uv add pkpdsim
```

or into an existing virtual environment through the pip interface of uv:

```bash
uv venv --python 3.14
uv pip install pkpdsim
```

## Saving results

Install the I/O extra to save simulation results as netCDF files with
`save_results=True`.

```bash
uv add "pkpdsim[io]"
```

## PDF reports

The base installation supports SVG figures and HTML reports. To export PDF
figures and fit reports, install the PDF extra.

```bash
uv add "pkpdsim[pdf]"
```

## Building composed models

Install the build extra to generate PBPK models or flatten composed SBML files.
The sbmlutils reference writer preserves unbounded domain ranges and RDF links
when flattening submodels. Running an existing flat model uses sbmlsim-core.

```bash
uv add "pkpdsim[build]"
```

## PK-DB study collection

Install the PK-DB extra to convert format 2 studies or compare a checkout with the server.
The default installation can run models with collected data and copy existing format 1 TSV files.

```bash
uv add "pkpdsim[pkdb]"
```

## Development version

The current state of the `develop` branch is installed directly from GitHub:

```bash
uv add "pkpdsim @ git+https://github.com/matthiaskoenig/pkpdsim.git@develop"
```

or, with pip,

```bash
pip install git+https://github.com/matthiaskoenig/pkpdsim.git@develop
```

To work on the repository itself, with the test and documentation tooling, see [Development](development.md).

## Dependencies

| package | used for |
| --- | --- |
| [sbmlutils](https://github.com/matthiaskoenig/sbmlutils) | the factory of the models (creators, units, compartments), the qualifiers of the annotations and the console |
| [sbmlsim](https://github.com/matthiaskoenig/sbmlsim) | the simulator on the engine core (sbmlsim-core), the experiments, the fits and the credibility |

[pymetadata](https://github.com/matthiaskoenig/pymetadata), with which the COMBINE archive of a model is written, reads and writes an archive through the Rust extension [`pymetadata-core`](https://pypi.org/project/pymetadata-core/) since its 0.9.0 and is therefore no longer pure python. The core ships one abi3 wheel per platform which every CPython from 3.11 on installs, `manylinux2014_x86_64` and `manylinux2014_aarch64`, `macosx_10_12_x86_64`, `macosx_11_0_arm64` and `win_amd64`, so an install on linux with glibc, macOS or 64 bit windows needs nothing extra. On every other platform, i.e. musl based linux (Alpine), linux on armv7, ppc64le or s390x, FreeBSD, 32 bit or ARM windows, or an implementation other than CPython such as PyPy, the install falls back to the source distribution of the core and compiles it, which needs a [Rust toolchain](https://rustup.rs), i.e. `cargo`.

## Logging

`pkpdsim` does not configure logging; it logs to the loggers below the `pkpdsim` logger and leaves handlers, levels and formatting to the application.
