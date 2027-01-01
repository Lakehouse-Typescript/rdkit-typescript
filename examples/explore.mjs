// Run `npm run demo` from the repository root.

import { readFile } from "node:fs/promises";
import { initRDKit, writeSdf } from "rdkit-typescript";

const rd = await initRDKit();
const input = await readFile(new URL("./molecules.smi", import.meta.url), "utf8");
const records = [...rd.readSmiles(input)];
const library = rd.library(records);
console.log(`RDKit ${rd.version} · ${library.size} structures`);
console.table(
  records.map(({ name, molecule }) => ({
    name,
    smiles: molecule.smiles,
    formula: molecule.formula,
    mass: molecule.descriptors().exactMass.toFixed(4),
  })),
);
const acids = library.substructure("C(=O)[OH]");
console.log(
  "Carboxylic acids",
  acids.map(({ record }) => record.name),
);
const neighbors = library.similarity(rd.fromSmiles("CCCCO"), { limit: 3 });
console.table(neighbors.map(({ record, score }) => ({ name: record.name, tanimoto: score.toFixed(3) })));
const sdf = writeSdf(acids.map(({ record }) => record));
console.log(
  "SDF round trip",
  [...rd.readSdf(sdf)].map(({ molecule }) => molecule.smiles),
);
