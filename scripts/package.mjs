import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";

const dir = await mkdtemp(join(tmpdir(), "rdkit-consumer-"));
function run(program, args, cwd = dir) {
  return execFileSync(program, args, { cwd, encoding: "utf8", stdio: ["ignore", "pipe", "inherit"] });
}
try {
  const archive = run("npm", ["pack", "--silent", "--pack-destination", dir], process.cwd())
    .trim()
    .split("\n")
    .at(-1);
  await writeFile(
    join(dir, "package.json"),
    JSON.stringify({ name: "sample", private: true, type: "module" }),
  );
  run("npm", [
    "install",
    "--ignore-scripts",
    "--no-audit",
    "--no-fund",
    "--prefer-offline",
    "./" + archive,
  ]);
  const guide = await readFile(join(dir, "node_modules/rdkit-typescript/GUIDE.md"), "utf8");
  assert.equal(guide, await readFile("GUIDE.md", "utf8"));
  const errors = `
    import { ParseError as RootError } from "rdkit-typescript";
    import { ParseError } from "rdkit-typescript/errors";
    if (ParseError !== RootError) throw new Error("Inconsistent ParseError exports");
  `;
  run(process.execPath, ["--input-type=module", "-e", errors]);
  const types = await readFile("test/types.ts", "utf8");
  await writeFile(join(dir, "api.ts"), errors + types.replace("../src/index.js", "rdkit-typescript"));
  run(resolve("node_modules/.bin/tsc"), [
    "--strict",
    "--module",
    "nodenext",
    "--target",
    "es2022",
    "--noEmit",
    "api.ts",
  ]);
  const command = join(dir, "node_modules/.bin/rdkit-ts");
  assert.equal(run(command, ["canonicalize", "OCC"]).trim(), "CCO");
  const summary = JSON.parse(run(command, ["inspect", "CCO"]));
  assert.equal(summary.formula, "C2H6O");
  const demo = run(process.execPath, ["node_modules/rdkit-typescript/examples/explore.mjs"]);
  assert.match(demo, /benzoic acid/);
  console.log(archive + " passed clean install, public types, CLI and packaged examples.");
} finally {
  await rm(dir, { recursive: true, force: true, maxRetries: 3 });
}
