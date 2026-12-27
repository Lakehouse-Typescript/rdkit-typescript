import {
  initRDKit,
  writeSdf,
  type Atom,
  type MoleculeRecord,
  type Match,
  type FingerprintOptions,
  type Descriptors,
  type Molecule,
  type RDKit,
  type SimilarityHit,
} from "../src/index.js";

const rd: RDKit = await initRDKit();
const molecule: Molecule = rd.fromSmiles("CCO");
const atom: Atom = molecule.graph.atoms[0];
const descriptors: Descriptors = molecule.descriptors();
const fp: FingerprintOptions = { kind: "morgan", nBits: 512, radius: 2 };
const match: Match[] = molecule.substructureMatches("CO");
const records: MoleculeRecord[] = [...rd.readSmiles("CCO ethanol")];
const lib = rd.library([{ molecule, id: 117, tag: atom.symbol }], fp);
const rows: SimilarityHit<{ molecule: Molecule; id: number; tag: string }>[] = lib.similarity(molecule);
rows[0].record.id.toFixed();
lib.substructure("CO")[0].record.tag.toUpperCase();
writeSdf(records, { version: "V3000" });
molecule.toSVG({ highlight: match, legend: descriptors.exactMass.toFixed(2) });
// @ts-expect-error MACCS has a fixed bit length.
molecule.fingerprint({ kind: "maccs", nBits: 512 });
// @ts-expect-error Graph snapshots are immutable.
atom.formalCharge = 1;
// @ts-expect-error Similarity metrics have a constrained vocabulary.
lib.similarity(molecule, { metric: "euclidean" });
