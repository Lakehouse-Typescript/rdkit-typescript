import type { MainModule, Mol } from "@rdkit/rdkit";
import { describe, type Descriptors, type RDKitDescriptors } from "./descriptors.js";
import { integer, ParseError, usingHandle, withQuery } from "./engine.js";
import { makeFingerprint, type Fingerprint, type FingerprintOptions } from "./fingerprint.js";
import { MolecularGraph } from "./graph.js";

export interface ParseOptions {
  /** Defaults to true for SMILES and false for mol blocks. */
  removeHs?: boolean;
}

export interface SmilesOptions {
  canonical?: boolean;
  isomeric?: boolean;
  kekule?: boolean;
  allBondsExplicit?: boolean;
  allHsExplicit?: boolean;
}

export interface MatchOptions {
  useChirality?: boolean;
  uniquify?: boolean;
  maxMatches?: number;
}

export interface Match {
  readonly atoms: readonly number[];
  readonly bonds: readonly number[];
}

export interface DrawingOptions {
  width?: number;
  height?: number;
  legend?: string;
  atomIndices?: boolean;
  highlight?: Match | readonly Match[];
}

export interface MolBlockOptions {
  version?: "V2000" | "V3000";
  name?: string;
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

export function singleLine(value: string, name: string): string {
  if (/[\0\r\n]/.test(value)) throw new TypeError(`${name} must fit on one line`);
  return value;
}

const snapshotOptions = JSON.stringify({
  propertyFlags: { AllProps: true, ComputedProps: false, CoordsAsDouble: true },
});

/** Immutable molecule backed by a private RDKit binary snapshot in JavaScript memory. */
export class Molecule {
  readonly #rd: MainModule;
  readonly #data: Uint8Array;
  readonly smiles: string;
  readonly atomCount: number;
  readonly bondCount: number;
  #graph?: MolecularGraph;
  #raw?: RDKitDescriptors;
  #descriptors?: Descriptors;

  private constructor(rd: MainModule, mol: Mol) {
    this.#rd = rd;
    this.smiles = mol.get_smiles();
    this.atomCount = mol.get_num_atoms();
    this.bondCount = mol.get_num_bonds();
    this.#data = mol.get_as_uint8array(snapshotOptions);
    Object.freeze(this);
  }

  /** @internal */
  static parse(
    rd: MainModule,
    input: string,
    format: "SMILES" | "mol block",
    options: ParseOptions,
  ): Molecule {
    const isSmiles = format === "SMILES";
    const text = isSmiles ? input.trim() : input.replace(/\r\n?/g, "\n");
    if (isSmiles) {
      if (!text || /[\s\0]/.test(text) || text.startsWith("{")) {
        throw new ParseError(format, "expected one non-empty structure");
      }
    } else {
      const end = /^M  END[ \t]*$/m.exec(text);
      if (!end || text.slice(end.index + end[0].length).trim() || text.includes("\0")) {
        throw new ParseError(format, "expected a single structure ending with M  END");
      }
    }
    const mol = rd.get_mol(
      text,
      JSON.stringify({ removeHs: options.removeHs ?? isSmiles, strictParsing: true }),
    );
    if (!mol) throw new ParseError(format, "RDKit could not parse or sanitize the structure");
    return usingHandle(mol, (handle) => {
      if (!handle.get_num_atoms()) throw new ParseError(format, "expected at least one atom");
      return new Molecule(rd, handle);
    });
  }

  /** @internal */
  withMol<T>(operation: (mol: Mol) => T): T {
    const mol = this.#rd.get_mol_from_uint8array(this.#data);
    if (!mol) throw new Error("RDKit could not restore the molecule");
    return usingHandle(mol, operation);
  }

  /** @internal */
  get engine(): MainModule {
    return this.#rd;
  }

  get graph(): MolecularGraph {
    return (this.#graph ??= this.withMol((mol) => MolecularGraph.fromJSON(mol.get_json())));
  }

  get formula(): string {
    return this.graph.formula();
  }
  get formalCharge(): number {
    return this.graph.formalCharge;
  }

  rdkitDescriptors(): RDKitDescriptors {
    return (this.#raw ??= this.withMol((mol) =>
      Object.freeze(JSON.parse(mol.get_descriptors()) as RDKitDescriptors),
    ));
  }

  descriptors(): Descriptors {
    return (this.#descriptors ??= describe(this.rdkitDescriptors()));
  }

  toSmiles(options?: SmilesOptions): string {
    if (!options) return this.smiles;
    return this.withMol((mol) =>
      mol.get_smiles(
        JSON.stringify({
          canonical: options.canonical,
          doIsomericSmiles: options.isomeric,
          doKekule: options.kekule,
          allBondsExplicit: options.allBondsExplicit,
          allHsExplicit: options.allHsExplicit,
        }),
      ),
    );
  }

  toMolBlock(options: MolBlockOptions = {}): string {
    const text = this.withMol((mol) => {
      switch (options.version) {
        case "V2000":
          return mol.get_v2Kmolblock();
        case "V3000":
          return mol.get_v3Kmolblock();
        case undefined:
          return mol.get_molblock();
        default:
          throw new RangeError("Expected V2000 or V3000");
      }
    });
    return options.name === undefined
      ? text
      : singleLine(options.name, "Molecule name") + text.slice(text.indexOf("\n"));
  }

  toInchi(): string {
    const value = this.withMol((mol) => mol.get_inchi());
    if (!value) throw new Error("RDKit could not generate InChI for this structure");
    return value;
  }

  toInchiKey(): string {
    const value = this.#rd.get_inchikey_for_inchi(this.toInchi());
    if (!value) throw new Error("RDKit could not generate an InChIKey for this structure");
    return value;
  }

  withHydrogens(): Molecule {
    return this.withMol((mol) => {
      if (!mol.add_hs_in_place()) throw new Error("RDKit could not add hydrogens");
      return new Molecule(this.#rd, mol);
    });
  }

  withoutHydrogens(): Molecule {
    return this.withMol((mol) => {
      // An empty options object selects RemoveHs, which preserves isotopic and isolated H.
      if (!mol.remove_hs_in_place("{}")) throw new Error("RDKit could not remove hydrogens");
      return new Molecule(this.#rd, mol);
    });
  }

  with2DCoordinates(): Molecule {
    return this.withMol((mol) => {
      if (!mol.set_new_coords()) throw new Error("RDKit could not generate coordinates");
      return new Molecule(this.#rd, mol);
    });
  }

  fingerprint(options: FingerprintOptions = {}): Fingerprint {
    return this.withMol((mol) => makeFingerprint(mol, options));
  }

  substructureMatches(smarts: string, options: MatchOptions = {}): Match[] {
    return withQuery(this.#rd, smarts, (query) =>
      this.withMol((mol) => matchQuery(mol, query, options)),
    );
  }

  hasSubstructure(smarts: string, options: Pick<MatchOptions, "useChirality"> = {}): boolean {
    return this.substructureMatches(smarts, { ...options, maxMatches: 1 }).length > 0;
  }

  toSVG(options: DrawingOptions = {}): string {
    const width = integer(options.width ?? 360, "width", 1, 16384);
    const height = integer(options.height ?? 260, "height", 1, 16384);
    const matches: readonly Match[] = !options.highlight
      ? []
      : "atoms" in options.highlight
        ? [options.highlight]
        : options.highlight;
    const atoms = new Set<number>(),
      bonds = new Set<number>();
    for (const match of matches) {
      for (const atom of match.atoms) atoms.add(integer(atom, "atom index", 0, this.atomCount - 1));
      for (const bond of match.bonds) bonds.add(integer(bond, "bond index", 0, this.bondCount - 1));
    }
    const svg = this.withMol((mol) =>
      mol.get_svg_with_highlights(
        JSON.stringify({
          width,
          height,
          legend: options.legend,
          addAtomIndices: options.atomIndices,
          atoms: [...atoms],
          bonds: [...bonds],
        }),
      ),
    );
    if (!svg.includes("<svg")) throw new Error("RDKit could not draw this molecule");
    return svg;
  }
}
