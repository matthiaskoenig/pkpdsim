import { execFileSync } from "node:child_process";
import { copyFileSync } from "node:fs";
import { join } from "node:path";

const cwd = new URL("../", import.meta.url);
const target = "wasm32-unknown-unknown";
const cargo = args => execFileSync("cargo", args, { cwd, encoding: "utf8", stdio: ["ignore", "pipe", "inherit"] });
cargo(["build", "--locked", "--release", "--target", target, "-p", "pkpdsim-wasm"]);
const { target_directory } = JSON.parse(cargo(["metadata", "--locked", "--no-deps", "--format-version=1"]));
copyFileSync(join(target_directory, target, "release", "pkpdsim_wasm.wasm"), new URL("./pkpdsim_wasm.wasm", import.meta.url));
copyFileSync(new URL("../crates/core/tests/fixtures/kp.json", import.meta.url), new URL("./kp.json", import.meta.url));
