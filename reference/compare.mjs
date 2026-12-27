import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { initRDKit } from "rdkit-typescript";

const rd = await initRDKit();
const inputs = [
  "C",
  "O",
  "OCC",
  "CCCO",
  "CC(O)C",
  "CC(=O)O",
  "CCOC(=O)C",
  "CC(=O)N",
  "NCC(=O)O",
  "C1=CC=CC=C1",
  "c1ccccc1O",
  "O=C(O)c1ccccc1",
  "c1ccncc1",
  "c1cc[nH]c1",
  "c1ccc2ccccc2c1",
  "C1CCCCC1",
  "C1CC2CCC1C2",
  "C1CCC2(CC1)CCCC2",
  "C12C3C4C1C5C2C3C45",
  "CC(C)(C)C",
  "N[C@@H](C)C(=O)O",
  "N[C@H](C)C(=O)O",
  "C[C@@H](O)[C@H](O)C",
  "NC(C)C(=O)O",
  "F/C=C/F",
  "F/C=C\\F",
  "C#N",
  "C=C",
  "O=C=O",
  "[O-][N+](=O)c1ccccc1",
  "CS(=O)(=O)C",
  "[Na+].[Cl-]",
  "CC(=O)[O-].[Na+]",
  "[NH4+].[Cl-]",
  "[Mg+2]",
  "[Cl-]",
  "[NH4+]",
  "[OH-]",
  "[2H]O[2H]",
  "[13CH3]CO",
  "C[13CH2][18OH]",
  "Cl",
  "Br",
  "O=P(O)(O)O",
  "CCO.O",
  "[SiH4]",
  "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
  "C1COCCO1",
  "N#CCO",
  "C1=CC=C(C=C1)C=C",
];
const queries = ["[#6]", "[OH]", "[#6]=O", "C(=O)[OH]", "c:c", "[r5]", "[!#6;!#1]", "[#6]~[#6]~[#8]"];
const structures = inputs.map((input) => {
  const molecule = rd.fromSmiles(input);
  return { input, blocks: ["V2000", "V3000"].map((version) => molecule.toMolBlock({ version })) };
});
const python = spawnSync(
  process.env.PYTHON ?? "python3",
  [fileURLToPath(new URL("./rdkit_reference.py", import.meta.url))],
  {
    input: JSON.stringify({ structures, queries }),
    encoding: "utf8",
    maxBuffer: 16 * 1024 * 1024,
  },
);
if (python.error) throw python.error;
assert.equal(python.status, 0, python.stderr);
const { version, rows } = JSON.parse(python.stdout);
console.log(`RDKit.js ${rd.version} · Python RDKit ${version}`);
assert.equal(rows.length, inputs.length);
function close(a, b, label) {
  assert.ok(Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(b)), `${label}: ${a} vs ${b}`);
}
let previous;
let descriptorCount = 0;
for (const [i, input] of inputs.entries()) {
  const molecule = rd.fromSmiles(input);
  const graph = molecule.graph;
  const row = rows[i];
  const check = (actual, key) => assert.deepEqual(actual, row[key], input + " " + key);
  check(molecule.smiles, "smiles");
  check(rd.fromMolBlock(row.block).smiles, "smiles");
  check(molecule.formula, "formula");
  check(graph.formula(true), "isotopes");
  check(molecule.formalCharge, "charge");
  check(
    graph.atoms.map((a) => a.symbol),
    "elements",
  );
  check(
    graph.bonds.map((b) => [b.begin, b.end, b.order]),
    "bonds",
  );
  check(graph.components(), "components");
  check(
    queries.map((query) => molecule.substructureMatches(query).map((m) => m.atoms)),
    "matches",
  );
  check(molecule.toInchiKey(), "inchiKey");
  const values = molecule.rdkitDescriptors();
  assert.deepEqual(Object.keys(values).sort(), Object.keys(row.descriptors).sort());
  for (const [key, value] of Object.entries(row.descriptors)) {
    close(values[key], value, input + " " + key);
    ++descriptorCount;
  }
  for (const [kind, expected] of Object.entries(row.fingerprints)) {
    const options =
      kind === "chiral" ? { kind: "morgan", radius: 3, nBits: 512, useChirality: true } : { kind };
    assert.deepEqual(molecule.fingerprint(options).onBits(), expected, input + " " + kind);
  }
  const fp = molecule.fingerprint();
  previous ??= fp;
  for (const [j, metric] of ["tanimoto", "dice", "cosine"].entries()) {
    close(previous.similarity(fp, metric), row.scores[j], input + " " + metric);
  }
  previous = fp;
}
console.log(
  `Matched ${rows.length} structures, ${descriptorCount} descriptors, ${rows.length * queries.length} SMARTS queries, ${rows.length * 7} fingerprints and ${rows.length * 3} similarities.`,
);
