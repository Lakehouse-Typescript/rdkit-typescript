import type { Mol } from "@rdkit/rdkit";
import { integer } from "./engine.js";

export interface MatchOptions {
  useChirality?: boolean;
  uniquify?: boolean;
  maxMatches?: number;
}

export interface Match {
  readonly atoms: readonly number[];
  readonly bonds: readonly number[];
}

export function matchQuery(mol: Mol, query: Mol, options: MatchOptions): Match[] {
  const maxMatches = integer(options.maxMatches ?? 1000, "maxMatches", 1, 2147483647);
  const result = JSON.parse(
    mol.get_substruct_matches(
      query,
      JSON.stringify({
        useChirality: options.useChirality ?? false,
        uniquify: options.uniquify ?? true,
        maxMatches,
      }),
    ),
  );
  // MinimalLib serializes an empty match collection as {}.
  return Array.isArray(result) ? result : [];
}
