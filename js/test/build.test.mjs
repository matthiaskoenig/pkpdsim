import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import { gunzipSync } from "node:zlib";
import { createBuilder } from "../loader.mjs";

const read = path => readFileSync(new URL(path, import.meta.url));
const module = await WebAssembly.compile(read("../pkpdsim_wasm.wasm"));
const xml = gunzipSync(read("../../tests/pbpk/data/baseline_reference.xml.gz")).toString();

test("builds a full PBPK model without host imports", async () => {
  assert.deepEqual(WebAssembly.Module.imports(module), []);
  const builder = await createBuilder(module);
  const flat = builder.build(xml);
  assert.doesNotMatch(flat, /<comp:/);
  assert.equal((flat.match(/<unitDefinition /g) ?? []).length, 21);
  assert.match(flat, /<reaction /);
  assert.match(flat, /<species /);
  assert.ok(builder.prepare(xml).includes("BW"));
  assert.equal(builder.render(), flat);
  assert.match(builder.render({ BW: 68.5 }), /<parameter [^>]*id="BW"[^>]*value="68.5"/);
  assert.equal(builder.render(), flat);
  assert.throws(() => builder.render({ missing: 1 }), /missing/);
  assert.throws(() => builder.render({ BW: NaN }), /finite/);
  assert.throws(() => builder.build("<"), /XML/);
  assert.equal(builder.render(), flat);
  assert.throws(() => builder.build(xml.replaceAll("comp:modelDefinition", "comp:externalModelDefinition")), /external/);
  assert.throws(() => builder.build("<!DOCTYPE sbml [<!ENTITY x 'test'>]><sbml/>"), /XML/);
});

test("independent instances and batch tissue coefficients", async () => {
  const builder = await createBuilder(module);
  assert.throws(() => builder.render(), /no model/);
  const request = JSON.parse(read("../kp.json"));
  const expected = [0.305905097198465, 0.4987303173989087];
  const result = builder.rodgersRowland(request);
  assert.equal(result.length, expected.length);
  result.forEach((value, i) => assert.ok(Math.abs(value - expected[i]) < 1e-13));
  assert.throws(() => builder.rodgersRowland({ ...request, fu: 0 }));
});

test("the raw host refuses oversized input and invalid UTF-8", async () => {
  const { exports: wasm } = await WebAssembly.instantiate(module);
  assert.equal(wasm.pkpdsim_input(32 * 1024 * 1024 + 1), 0);
  const ptr = wasm.pkpdsim_input(1);
  new Uint8Array(wasm.memory.buffer)[ptr] = 255;
  assert.equal(wasm.pkpdsim_build(), 1);
  const bytes = new Uint8Array(wasm.memory.buffer, wasm.pkpdsim_output_ptr(), wasm.pkpdsim_output_len());
  assert.match(new TextDecoder().decode(bytes), /UTF-8/);
});
