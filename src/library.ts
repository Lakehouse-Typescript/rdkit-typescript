import type { MainModule } from "@rdkit/rdkit";
import { integer, usingHandle, withQuery } from "./engine.js";
import type { Fingerprint, FingerprintOptions, SimilarityMetric } from "./fingerprint.js";
import { matchQuery, type Match, type MatchOptions, type Molecule } from "./molecule.js";

export interface SimilarityOptions {
  metric?: SimilarityMetric;
  threshold?: number;
  limit?: number;
}

export interface SimilarityHit<T> {
  index: number;
  record: T;
  score: number;
}
export interface SubstructureHit<T> {
  index: number;
  record: T;
  matches: Match[];
}

export interface MCSOptions {
  timeoutSeconds?: number;
  threshold?: number;
  ringMatchesRingOnly?: boolean;
  completeRingsOnly?: boolean;
  matchChiralTag?: boolean;
}
export interface MCSResult {
  smarts: string;
  numAtoms: number;
  numBonds: number;
  canceled: boolean;
}

export function maximumCommonSubstructure(
  rd: MainModule,
  molecules: readonly Molecule[],
  options: MCSOptions,
): MCSResult {
  if (molecules.length < 2) throw new RangeError("Provide at least two molecules");
  const timeout = integer(options.timeoutSeconds ?? 10, "timeoutSeconds", 1, 2147483647);
  const threshold = options.threshold ?? 1;
  if (!(threshold > 0 && threshold <= 1)) throw new RangeError("threshold must be in (0, 1]");
  return usingHandle(new rd.MolList(), (list) => {
    for (const molecule of molecules) {
      if (molecule.engine !== rd) throw new TypeError("Use molecules from the same RDKit instance");
      molecule.withMol((native) => list.append(native));
    }
    return JSON.parse(
      rd.get_mcs_as_json(
        list,
        JSON.stringify({
          Timeout: timeout,
          Threshold: threshold,
          RingMatchesRingOnly: options.ringMatchesRingOnly,
          CompleteRingsOnly: options.completeRingsOnly,
          MatchChiralTag: options.matchChiralTag,
        }),
      ),
    );
  });
}

/** Retains each source record and indexes fingerprints on the first similarity search. */
export class MoleculeLibrary<T extends { readonly molecule: Molecule }> {
  readonly #rd: MainModule;
  readonly #entries: { record: T; molecule: Molecule }[];
  readonly #options: FingerprintOptions;
  #fingerprints?: Fingerprint[];

  private constructor(rd: MainModule, records: Iterable<T>, options: FingerprintOptions) {
    this.#rd = rd;
    this.#options = { ...options };
    this.#entries = Array.from(records, (record) => {
      const molecule = record.molecule;
      if (molecule.engine !== rd) throw new TypeError("Use molecules from the same RDKit instance");
      return { record, molecule };
    });
  }

  /** @internal */
  static create<T extends { readonly molecule: Molecule }>(
    rd: MainModule,
    records: Iterable<T>,
    options: FingerprintOptions,
  ): MoleculeLibrary<T> {
    return new MoleculeLibrary(rd, records, options);
  }

  get size(): number {
    return this.#entries.length;
  }

  substructure(smarts: string, options: MatchOptions & { limit?: number } = {}): SubstructureHit<T>[] {
    const limit = integer(options.limit ?? this.size, "limit", 0, Number.MAX_SAFE_INTEGER);
    return withQuery(this.#rd, smarts, (query) => {
      const hits: SubstructureHit<T>[] = [];
      for (let index = 0; index < this.size && hits.length < limit; ++index) {
        const { molecule, record } = this.#entries[index];
        const matches = molecule.withMol((mol) => matchQuery(mol, query, options));
        if (matches.length) hits.push({ index, record, matches });
      }
      return hits;
    });
  }

  similarity(query: Molecule, options: SimilarityOptions = {}): SimilarityHit<T>[] {
    const limit = integer(options.limit ?? this.size, "limit", 0, Number.MAX_SAFE_INTEGER);
    const threshold = options.threshold ?? 0;
    if (!(threshold >= 0 && threshold <= 1)) throw new RangeError("threshold must be in [0, 1]");
    if (!limit) return [];
    const target = query.fingerprint(this.#options);
    this.#fingerprints ??= this.#entries.map(({ molecule }) => molecule.fingerprint(this.#options));
    const hits: SimilarityHit<T>[] = [];
    for (const [index, candidate] of this.#fingerprints.entries()) {
      // Even a complete subset cannot exceed this Tanimoto bound.
      if (
        (options.metric ?? "tanimoto") === "tanimoto" &&
        Math.min(candidate.count, target.count) / Math.max(candidate.count, target.count) < threshold
      )
        continue;
      const score = target.similarity(candidate, options.metric);
      if (score >= threshold) hits.push({ index, record: this.#entries[index].record, score });
    }
    hits.sort((a, b) => b.score - a.score || a.index - b.index);
    return hits.slice(0, limit);
  }
}
