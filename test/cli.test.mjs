import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import test from "node:test";

function cli(args, input = "", expectedStatus = 0) {
  const result = spawnSync(process.execPath, ["dist/cli.js", ...args], {
    encoding: "utf8",
    input,
    timeout: 30000,
  });
  assert.ifError(result.error);
  assert.equal(result.status, expectedStatus, result.stderr);
  return result;
}

test("CLI help, version, inspection and canonicalization", () => {
  assert.match(cli(["--help"]).stdout, /rdkit-ts/);
  assert.match(cli(["--version"]).stdout, /^\d{4}\.\d+/);
  assert.equal(JSON.parse(cli(["inspect", "OCC"]).stdout).formula, "C2H6O");
  assert.equal(cli(["canonicalize", "OCC"]).stdout, "CCO\n");
});

test("CLI fingerprint, similarity and substructure operations", () => {
  assert.match(cli(["fingerprint", "CCO", "--kind", "maccs"]).stdout, /^[01]{167}\n$/);
  assert.equal(cli(["similarity", "CCO", "OCC", "--metric", "dice"]).stdout, "1\n");
  assert.deepEqual(JSON.parse(cli(["match", "CCO", "CO"]).stdout), [{ atoms: [1, 2], bonds: [1] }]);
  assert.equal(JSON.parse(cli(["mcs", "CCO", "CCCO"]).stdout).numAtoms, 3);
  const svg = cli(["draw", "CCO", "--highlight", "CO", "--width", "420"]).stdout;
  assert.match(svg, /viewBox=['"]0 0 420 260/);
  assert.match(svg, /<ellipse/);
});

test("CLI conversion preserves titles from standard input and separates warnings from data", () => {
  const result = cli(
    ["convert", "-", "--to", "sdf", "--skip-invalid"],
    "OCC ethanol\nC1 broken\nO water\n",
  );
  assert.match(result.stderr, /SMILES line 2/);
  assert.match(result.stdout, /V2000/);
  const [block] = result.stdout.split("$$$$", 1);
  for (const input of [block.replaceAll("\n", "\r"), "\ufeff" + block.replaceAll("\n", "\r\n")]) {
    assert.equal(cli(["convert", "-", "--from", "mol", "--to", "smi"], input).stdout, "CCO\tethanol\n");
  }
  assert.equal(
    cli(["convert", "-", "--from", "sdf", "--to", "smi"], result.stdout).stdout,
    "CCO\tethanol\nO\twater\n",
  );
  const json = JSON.parse(cli(["convert", "-", "--from", "sdf", "--to", "json"], result.stdout).stdout);
  assert.deepEqual(
    json.map((entry) => entry.formula),
    ["C2H6O", "H2O"],
  );
  assert.equal(cli(["convert", "-", "--to", "smi"], "OCC\nC1\n", 1).stdout, "");
});

test("CLI file searches preserve names, match indices and ranking", () => {
  const records = "examples/molecules.smi";
  const acids = JSON.parse(cli(["search", records, "C(=O)[OH]"]).stdout);
  assert.deepEqual(
    acids.map((x) => x.name),
    ["acetic acid", "benzoic acid"],
  );
  assert.deepEqual(acids[0].matches[0].atoms, [1, 2, 3]);
  const hits = JSON.parse(cli(["nearest", records, "OCC", "--limit", "2", "--threshold", "0.5"]).stdout);
  assert.deepEqual(
    hits.map((hit) => hit.name),
    ["ethanol", "1-propanol"],
  );
  assert.equal(hits[0].score, 1);
});

test("CLI returns a nonzero status and a concise error for invalid inputs", () => {
  for (const args of [
    ["inspect", "C1"],
    ["match", "CO", "["],
    ["missing"],
    ["draw", "CCO", "--width", "-2"],
    ["similarity", "C"],
    ["nearest", "-", "C", "--metric", "other"],
    ["inspect", "C", "--kind", "morgan"],
    ["convert", "-", "--to", "unknown"],
  ]) {
    const result = cli(args, "", 1);
    assert.equal(result.stdout, "");
    assert.match(result.stderr, /^rdkit-ts: /);
    assert.doesNotMatch(result.stderr, /\n\s+at /);
  }
});

test("CLI validates collection options before opening the input", () => {
  const missing = "missing-collection.smi";
  for (const [args, option] of [
    [["convert", missing], "--to"],
    [["convert", missing, "--to", "other"], "--to"],
    [["convert", missing, "--from", "other", "--to", "smi"], "--from"],
    [["search", missing, "O", "--limit", "1.5"], "--limit"],
    [["nearest", missing, "O", "--limit", "x"], "--limit"],
    [["nearest", missing, "O", "--threshold", "1.1"], "--threshold"],
    [["nearest", missing, "O", "--threshold", "NaN"], "--threshold"],
  ]) {
    const result = cli(args, "", 1);
    assert.equal(result.stdout, "");
    assert.ok(result.stderr.includes(option), result.stderr);
    assert.doesNotMatch(result.stderr, /ENOENT/);
  }
});
