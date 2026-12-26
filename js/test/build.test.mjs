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

test("Berezhkovskiy partitions and ampholyte ordering", async () => {
  const builder = await createBuilder(module);
  const request = {
    compound: "acid", pka: [4], logp: 2, fu: 0.1,
    plasma: [0.95, 0.0035, 0.0023], plasma_ph: 7.4,
    vo_slope: 1.115, vo_intercept: -1.35, binding_ratio: 0.5,
    tissues: [
      { adipose: false, fractions: [0.751, 0.0348, 0.0252] },
      { adipose: true, fractions: [0.18, 0.79, 0.002] },
    ],
  };
  const [liver, adipose] = builder.berezhkovskiy(request);
  assert.ok(Math.abs(liver - 0.845123434950) < 1e-12);
  assert.ok(Math.abs(adipose - 0.104591253563) < 1e-12);
  const ampholyte = { ...request, compound: "ampholyte", pka: [9.12, 6.78] };
  const [otherLiver, otherAdipose] = builder.berezhkovskiy(ampholyte);
  assert.equal(liver, otherLiver);
  assert.ok(otherAdipose > adipose);
  assert.throws(() => builder.berezhkovskiy({ ...ampholyte, pka: [6.78, 9.12] }), /acidic > basic/);
  assert.throws(() => builder.berezhkovskiy({ ...request, fu: 0 }), /fu/);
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

test("native definition records normalize, combine and resolve constant values", async () => {
  const builder = await createBuilder(module);
  const a = builder.normalizeDefinition({
    sid: "parent", bile_transit: 0.025, species: "Human", sex: "FEMALE", substances: [{ sid: "drug", mr: 320 }],
    parameters: [{ sid: "scale", value: { value: 0.75, source: "study" } }],
    routes: [{ substance: "drug", kind: "oral" }], dynamic: ["BW"],
  });
  assert.equal(a.sex, "female");
  assert.equal(a.species, "human");
  assert.equal(a.population, "european_icrp");
  assert.deepEqual(a.starts, {});
  const b = { sid: "inhibitor", substances: [{ sid: "met", mr: 310 }], sex: "female", dynamic: ["BW", "HCT"] };
  const both = builder.combineDefinitions("coupled", [a, b, a]);
  assert.deepEqual(both.substances.map(s => s.sid), ["drug", "met"]);
  const infusion = segment => ({ ...a, routes: [{ kind: "lumen", substance: "drug", segment }] });
  const lumen = builder.combineDefinitions("gut", [infusion("du"), infusion("jej1"), infusion("du")]);
  assert.deepEqual(lumen.routes.map(r => r.segment), ["du", "jej1"]);
  assert.equal(both.bile_transit, 0.025);
  assert.throws(() => builder.combineDefinitions("bad", [a, { ...b, bile_transit: 0.1 }]), /bile_transit/);
  assert.throws(() => builder.combineDefinitions("bad", Array(1025).fill({})), /at most 1024/);
  assert.deepEqual(both.dynamic, ["BW", "HCT"]);
  assert.equal(builder.parameterValue(both, "scale"), 0.75);
  assert.throws(() => builder.parameterValue(both, "absent"), /no parameter/);
  assert.throws(() => builder.combineDefinitions("bad", [a, { ...b, sex: "male" }]), /sex/);
  assert.throws(() => builder.combineDefinitions("bad", [a, { ...a, substances: [{ sid: "drug", mr: 310 }] }]), /differently/);
  assert.throws(() => builder.normalizeDefinition({ ...a, routes: [{ substance: "met", kind: "iv" }] }), /unknown substance/);
  assert.throws(() => builder.normalizeDefinition({ ...a, wrong: true }), /unknown field/);
  assert.throws(() => builder.normalizeDefinition({ ...a, starts: { x: Infinity } }), /finite/);
});
