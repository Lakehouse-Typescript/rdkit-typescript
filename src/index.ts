import type { MainModule } from "@rdkit/rdkit";
import { loadEngine, type InitOptions } from "./engine.js";
import { readSdf, readSmiles, type ReadOptions, type MoleculeRecord } from "./io.js";
import {
  maximumCommonSubstructure,
  MoleculeLibrary,
  type MCSOptions,
  type MCSResult,
} from "./library.js";
import { Molecule, type ParseOptions } from "./molecule.js";
import type { FingerprintOptions } from "./fingerprint.js";

export { ParseError, type InitOptions, type InputFormat, type LoaderOptions } from "./engine.js";
export type { Descriptors, RDKitDescriptors } from "./descriptors.js";
export { Fingerprint, tanimoto, type FingerprintOptions, type SimilarityMetric } from "./fingerprint.js";
export { MolecularGraph, type Atom, type Bond, type Coordinates } from "./graph.js";
export {
  writeSdf,
  writeSmiles,
  type ReadOptions,
  type MoleculeRecord,
  type WritableRecord,
} from "./io.js";
export {
  MoleculeLibrary,
  type MCSOptions,
  type MCSResult,
  type SimilarityHit,
  type SimilarityOptions,
  type SubstructureHit,
} from "./library.js";
export {
  Molecule,
  type ParseOptions,
  type Match,
  type MatchOptions,
  type SmilesOptions,
  type MolBlockOptions,
  type DrawingOptions,
} from "./molecule.js";

export interface RDKit {
  readonly version: string;
  fromSmiles(input: string, options?: ParseOptions): Molecule;
  fromMolBlock(input: string, options?: ParseOptions): Molecule;
  canonicalize(smiles: string): string;
  readSmiles(text: string, options?: ReadOptions): Generator<MoleculeRecord>;
  readSdf(text: string, options?: ReadOptions): Generator<MoleculeRecord>;
  library<T extends { readonly molecule: Molecule }>(
    records: Iterable<T>,
    options?: FingerprintOptions,
  ): MoleculeLibrary<T>;
  maximumCommonSubstructure(molecules: readonly Molecule[], options?: MCSOptions): MCSResult;
}

function create(rd: MainModule): RDKit {
  function fromSmiles(input: string, options: ParseOptions = {}) {
    return Molecule.parse(rd, input, "SMILES", options);
  }
  const api: RDKit = {
    version: rd.version(),
    fromSmiles,
    fromMolBlock: (input, options = {}) => Molecule.parse(rd, input, "mol block", options),
    canonicalize: (smiles) => fromSmiles(smiles).smiles,
    readSmiles: (text, options = {}) => readSmiles(rd, text, options),
    readSdf: (text, options = {}) => readSdf(rd, text, options),
    library: (records, options = {}) => MoleculeLibrary.create(rd, records, options),
    maximumCommonSubstructure: (molecules, options = {}) =>
      maximumCommonSubstructure(rd, molecules, options),
  };
  return Object.freeze(api);
}

let shared: Promise<RDKit> | undefined;

/** Calls with default settings share one initialization, including concurrent callers. */
export function initRDKit(options?: InitOptions): Promise<RDKit> {
  if (options) return loadEngine(options).then(create);
  return (shared ??= loadEngine({})
    .then(create)
    .catch((error) => {
      shared = undefined;
      throw error;
    }));
}
