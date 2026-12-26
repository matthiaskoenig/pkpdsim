// One import-free instance per worker. Only prepare() replaces the current template.
export async function createBuilder(source = new URL("./pkpdsim_wasm.wasm", import.meta.url)) {
  let module;
  if (source instanceof WebAssembly.Module) {
    module = source;
  } else if (source instanceof URL || typeof source === "string") {
    const response = await fetch(source);
    if (!response.ok) throw new Error(`Loading pkpdsim failed with HTTP ${response.status}`);
    module = response.headers.get("content-type") === "application/wasm"
      ? await WebAssembly.compileStreaming(response)
      : await WebAssembly.compile(await response.arrayBuffer());
  } else {
    module = await WebAssembly.compile(source);
  }
  const { exports: wasm } = await WebAssembly.instantiate(module);
  const encoder = new TextEncoder();
  const decoder = new TextDecoder("utf-8", { fatal: true });

  function call(run, input) {
    if (typeof input !== "string") throw new TypeError("expected a UTF-8 string");
    if (input.length > 32 * 1024 * 1024) throw new RangeError("input exceeds 32 MiB");
    const bytes = encoder.encode(input);
    const ptr = wasm.pkpdsim_input(bytes.length);
    if (!ptr) throw new RangeError("input buffer refused");
    new Uint8Array(wasm.memory.buffer, ptr, bytes.length).set(bytes);
    const status = run();
    // A build may grow memory and detach the input view.
    const result = decoder.decode(new Uint8Array(wasm.memory.buffer,
      wasm.pkpdsim_output_ptr(), wasm.pkpdsim_output_len()));
    if (status) throw new Error(result);
    return result;
  }

  function definitionRequest(request) {
    const json = JSON.stringify(request, (_, value) => {
      if (typeof value === "number" && !Number.isFinite(value)) {
        throw new TypeError("expected finite definition values");
      }
      return value;
    });
    return JSON.parse(call(wasm.pkpdsim_definition, json));
  }

  return {
    normalizeDefinition: definition => definitionRequest({ op: "normalize", definition }),
    combineDefinitions: (sid, definitions) => definitionRequest({ op: "combine", sid, definitions }),
    parameterValue: (definition, sid) => definitionRequest({ op: "parameter", definition, sid }),
    build: xml => call(wasm.pkpdsim_build, xml),
    prepare: xml => JSON.parse(call(wasm.pkpdsim_prepare, xml)),
    render(values = {}) {
      if (!values || typeof values !== "object" || Array.isArray(values) ||
          !Object.values(values).every(Number.isFinite)) {
        throw new TypeError("expected an object of finite parameter values");
      }
      return call(wasm.pkpdsim_render, JSON.stringify(values));
    },
    berezhkovskiy: request => JSON.parse(call(wasm.pkpdsim_berezhkovskiy, JSON.stringify(request))),
    rodgersRowland: request => JSON.parse(call(wasm.pkpdsim_rodgers_rowland, JSON.stringify(request))),
  };
}
