import { integer } from "./engine.js";

const elements = (
  "* H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr " +
  "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu " +
  "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg " +
  "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split(" ");

export interface Atom {
  readonly index: number;
  readonly symbol: string;
  readonly atomicNumber: number;
  readonly formalCharge: number;
  /** Attached hydrogens represented as a count, excluding separate hydrogen atoms. */
  readonly hydrogens: number;
  readonly isotope: number;
  readonly radicalElectrons: number;
  readonly aromatic: boolean;
  readonly stereo: string;
  readonly cip: string | undefined;
}

export interface Bond {
  readonly index: number;
  readonly begin: number;
  readonly end: number;
  /** Aromatic bonds have order 1.5. Dative bonds use RDKit's code 17. */
  readonly order: number;
  readonly aromatic: boolean;
  readonly stereo: string;
  readonly stereoAtoms: readonly number[];
}

export type Coordinates = readonly [number, number] | readonly [number, number, number];

interface AtomData {
  z: number;
  impHs: number;
  chg: number;
  isotope: number;
  nRad: number;
  stereo: string;
}
interface BondData {
  bo: number;
  stereo: string;
}
interface Representation {
  name: string;
  aromaticAtoms?: number[];
  aromaticBonds?: number[];
  cipCodes?: [number, string][];
  atomRings?: number[][];
}

interface MolJSON {
  defaults: { atom: AtomData; bond: BondData };
  molecules: {
    atoms: Partial<AtomData>[];
    bonds: (Partial<BondData> & { atoms: [number, number]; stereoAtoms?: number[] })[];
    extensions?: Representation[];
    conformers?: { coords: Coordinates[] }[];
  }[];
}

/** The original, zero-based atom order is shared by the graph, SMARTS hits and SVG highlights. */
export class MolecularGraph {
  readonly atoms: readonly Atom[];
  readonly bonds: readonly Bond[];
  readonly rings: readonly (readonly number[])[];
  readonly coordinates: readonly Coordinates[] | undefined;
  readonly formalCharge: number;
  readonly #adjacent: readonly (readonly number[])[];

  /** @internal */
  static fromJSON(json: string): MolecularGraph {
    return new MolecularGraph(JSON.parse(json));
  }

  private constructor({ defaults, molecules: [mol] }: MolJSON) {
    const rep = mol.extensions?.find((ext) => ext.name === "rdkitRepresentation");
    const aromaticAtoms = new Set(rep?.aromaticAtoms);
    const aromaticBonds = new Set(rep?.aromaticBonds);
    const cip = new Map(rep?.cipCodes);
    this.atoms = Object.freeze(
      mol.atoms.map((value, index) => {
        const atom = { ...defaults.atom, ...value };
        return Object.freeze({
          index,
          symbol: elements[atom.z],
          atomicNumber: atom.z,
          formalCharge: atom.chg,
          isotope: atom.isotope,
          hydrogens: atom.impHs,
          radicalElectrons: atom.nRad,
          aromatic: aromaticAtoms.has(index),
          stereo: atom.stereo,
          cip: cip.get(index),
        });
      }),
    );
    this.formalCharge = this.atoms.reduce((sum, atom) => sum + atom.formalCharge, 0);
    const adjacent: number[][] = this.atoms.map(() => []);
    this.bonds = Object.freeze(
      mol.bonds.map((value, index) => {
        const {
          atoms: [begin, end],
          bo,
          stereo,
          stereoAtoms,
        } = { ...defaults.bond, ...value };
        adjacent[begin].push(end);
        adjacent[end].push(begin);
        const aromatic = aromaticBonds.has(index);
        return Object.freeze({
          index,
          begin,
          end,
          order: aromatic ? 1.5 : bo,
          aromatic,
          stereo,
          stereoAtoms: Object.freeze(stereoAtoms ?? []),
        });
      }),
    );
    this.#adjacent = adjacent.map((row) => Object.freeze(row));
    this.rings = Object.freeze((rep?.atomRings ?? []).map((ring) => Object.freeze(ring)));
    const coords = mol.conformers?.[0]?.coords;
    this.coordinates = coords && Object.freeze(coords.map((point) => Object.freeze(point)));
    Object.freeze(this);
  }

  /** RDKit formula order is carbon, hydrogen, then the remaining symbols alphabetically. */
  formula(separateIsotopes = false): string {
    const counts = new Map<string, Map<number, number>>();
    function add(symbol: string, isotope: number, count: number) {
      let group = counts.get(symbol);
      if (!group) counts.set(symbol, (group = new Map()));
      group.set(isotope, (group.get(isotope) ?? 0) + count);
    }
    for (const atom of this.atoms) {
      add(atom.symbol, separateIsotopes ? atom.isotope : 0, 1);
      if (atom.hydrogens) add("H", 0, atom.hydrogens);
    }
    const symbols = [...counts.keys()].filter((s) => s !== "C" && s !== "H").sort();
    let formula = "";
    for (const symbol of ["C", "H", ...symbols]) {
      const group = counts.get(symbol);
      if (!group) continue;
      for (const [isotope, count] of [...group].sort(([a], [b]) => a - b)) {
        formula += isotope ? `[${isotope}${symbol}]` : symbol;
        if (count > 1) formula += count;
      }
    }
    const charge = this.formalCharge;
    if (charge) formula += (charge > 0 ? "+" : "-") + (Math.abs(charge) > 1 ? Math.abs(charge) : "");
    return formula;
  }

  neighbors(atom: number): readonly number[] {
    return this.#adjacent[integer(atom, "atom index", 0, this.atoms.length - 1)];
  }

  /** Connected components in order of their first atom. */
  components(): number[][] {
    const result: number[][] = [];
    const seen = new Uint8Array(this.atoms.length);
    for (let atom = 0; atom < seen.length; ++atom) {
      if (seen[atom]) continue;
      const component = [atom];
      seen[atom] = 1;
      for (const current of component) {
        for (const neighbor of this.#adjacent[current]) {
          if (seen[neighbor]) continue;
          seen[neighbor] = 1;
          component.push(neighbor);
        }
      }
      result.push(component.sort((a, b) => a - b));
    }
    return result;
  }

  /** Return both endpoints, or null for atoms in separate components. */
  shortestPath(from: number, to: number): number[] | null {
    integer(from, "from", 0, this.atoms.length - 1);
    integer(to, "to", 0, this.atoms.length - 1);
    const parent = new Int32Array(this.atoms.length).fill(-1);
    parent[from] = from;
    const queue = [from];
    for (const atom of queue) {
      if (atom === to) {
        const path = [atom];
        let current = atom;
        while (current !== from) {
          current = parent[current];
          path.push(current);
        }
        return path.reverse();
      }
      for (const neighbor of this.#adjacent[atom]) {
        if (parent[neighbor] !== -1) continue;
        parent[neighbor] = atom;
        queue.push(neighbor);
      }
    }
    return null;
  }
}
