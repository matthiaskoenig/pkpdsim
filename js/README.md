# pkpdsim-core for the browser

Build flat SBML from a self-contained Level 3 composition, then generate parameter variants without flattening the organs again. The same Rust kernel backs the Python wheel. Its input is the composed XML that pkpdsim writes beside the flat model, for example `torasemide_body.xml`. Creating a composition from a Python `PBPKDefinition`, resolving external documents and validating the finished archive still require Python.

## Build and test

From the repository root with Rust, the `wasm32-unknown-unknown` target and Node installed, run

```sh
node js/build.mjs
node --test js/test/*.test.mjs
node js/bench.mjs path/to/torasemide_body.xml
```

Deploy `loader.mjs` next to `pkpdsim_wasm.wasm`. The loader accepts a URL, bytes or a compiled `WebAssembly.Module`. The module has no imports. Keep one instance per Web Worker so that model preparation stays off the UI thread. A successful `prepare` replaces that instance's previous template.

```js
// model-worker.mjs
import { createBuilder } from "./loader.mjs";

const builder = await createBuilder();
const response = await fetch("./torasemide_body.xml");
if (!response.ok) throw new Error(response.statusText);
const parameters = builder.prepare(await response.text());
self.onmessage = ({ data }) => {
  try {
    const flat = builder.render(data);
    self.postMessage({ flat });
  } catch (error) {
    self.postMessage({ error: error.message });
  }
};
self.postMessage({ parameters });
```

```js
const worker = new Worker("./model-worker.mjs", { type: "module" });
worker.onmessage = ({ data }) => {
  if (data.parameters?.includes("BW")) worker.postMessage({ BW: 70 });
  if (data.error) console.error(data.error);
  if (data.flat) console.log(data.flat.length);
};
```

- `build(xml)` returns flat SBML directly. It leaves the prepared model unchanged.
- `prepare(xml)` returns editable global parameter ids. Parameters need a literal value and cannot be targets of initial assignments or assignment rules.
- `render({ BW: 70 })` sets finite initial values in model units. Each call starts from the original template. The caller is responsible for physiological ranges.
- `rodgersRowland(request)` computes partition coefficients in tissue order. A [complete request](./kp.json) supplies the compound, reference blood data, constants and tissue composition.
- `berezhkovskiy(request)` uses the modified Poulin and Theil method. Each `fractions` array and the `plasma` array give the water, neutral lipid and phospholipid volume fractions in that order.

```js
// Liver and adipose tissue, using Utsey 2020 reference fractions.
const [liver, adipose] = builder.berezhkovskiy({
  compound: "acid", pka: [4], logp: 2, fu: 0.1,
  plasma: [0.95, 0.0035, 0.0023], plasma_ph: 7.4,
  vo_slope: 1.115, vo_intercept: -1.35, binding_ratio: 0.5,
  tissues: [
    { adipose: false, fractions: [0.751, 0.0348, 0.0252] },
    { adipose: true, fractions: [0.18, 0.79, 0.002] },
  ],
});
```

For both methods, supply the acidic pKa first and the basic pKa second for an ordinary ampholyte (`compound: "ampholyte"`, acidic > basic) or a zwitterion (`compound: "zwitterion"`, acidic < basic).

The kernel rejects external definitions, DTD entities, documents larger than 32 MiB and XML trees exceeding one million nodes. Composition expansion has a 128 MiB work budget. Requests for parameter variants and tissue coefficients are limited to 1 MiB of JSON. These bounds apply to model data. Validate models before distribution and treat returned SBML as XML data. Use the Python archive writer for canonical formatting.

## Portable PBPK definitions

The Rust definition record can also be used before loading XML. Use plain JSON components with the same field names as the Python records. The browser validates the structure, identifiers, dynamic inputs and route relationships. It treats nested custom components as data. It cannot run Python organ factories, look up the physiological database or validate all reaction and observer semantics.

```js
const parent = builder.normalizeDefinition({
  sid: "parent",
  substances: [{ sid: "drug", mr: 300 }],
  routes: [{ kind: "oral", substance: "drug" }],
  parameters: [{ sid: "scale", value: { value: 0.75, source: "study" } }],
});
const coadministered = { sid: "second", substances: [{ sid: "other", mr: 210 }] };
const coupled = builder.combineDefinitions("coupled", [parent, coadministered]);
const scale = builder.parameterValue(coupled, "scale");
```

Coupling preserves component order and rejects conflicting records with the same identity. A parameter can be a number, a value with provenance, or a formula with an `expression` field. Only a model can evaluate a formula. JSON definition requests are limited to 4 MiB and 1024 definitions per request. To create flat SBML, pass the matching composed XML to `build` or `prepare`.
