// Run in a fresh process to measure a cold build followed by warm variants.
import { readFileSync } from "node:fs";
import { createBuilder } from "./loader.mjs";

const [path, parameter = "BW"] = process.argv.slice(2);
if (!path) throw new Error("Usage: node js/bench.mjs model.xml [parameter]");
const builder = await createBuilder(readFileSync(new URL("./pkpdsim_wasm.wasm", import.meta.url)));
const xml = readFileSync(path, "utf8");
const start = performance.now();
const ids = builder.prepare(xml);
const prepareMs = performance.now() - start;
if (!ids.includes(parameter)) throw new Error("Unknown or assigned parameter " + parameter);
const samples = [];
for (let i = 0; i < 21; i++) {
  const t = performance.now();
  const flat = builder.render({ [parameter]: 60 + i });
  samples.push(performance.now() - t);
  if (!flat.includes("<model")) throw new Error("No model returned");
}
samples.sort((a, b) => a - b);
console.log({ prepareMs, medianRenderMs: samples[10], parameter, variants: samples.length });
