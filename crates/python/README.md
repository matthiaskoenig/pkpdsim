# pkpdsim-core

Rust model construction and rendering for [pkpdsim](https://pypi.org/project/pkpdsim/), with stable ABI Python bindings for CPython 3.14 and newer.

Install `pkpdsim-core` to flatten a self-contained SBML composition, merge units, compute partition coefficients or render parameter variants. A template can be reused across multiple parameter sets.

```python
from pathlib import Path
from pkpdsim_core import ModelTemplate

model = ModelTemplate(Path("body.xml").read_text(encoding="utf-8"))
for weight in (60, 75, 90):
    xml = model.render({"BW": weight})
    Path(f"body_{weight}.xml").write_text(xml, encoding="utf-8")
```

The example assumes your composed model contains a constant parameter named `BW`. The kernel rejects external model definitions. For typed PBPK definitions, physiological data, organ factories and archive validation, install `pkpdsim` and import `PBPKDefinition` from `pkpdsim.pbpk`.

See the [development guide](https://matthiaskoenig.github.io/pkpdsim/development/) and the [browser package](https://github.com/matthiaskoenig/pkpdsim/releases).
