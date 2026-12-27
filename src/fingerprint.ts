import type { Mol } from "@rdkit/rdkit";
import { integer } from "./engine.js";

export type FingerprintOptions =
  | { kind?: "morgan"; radius?: number; nBits?: number; useChirality?: boolean }
  | { kind: "rdkit"; minPath?: number; maxPath?: number; nBits?: number }
  | { kind: "pattern"; nBits?: number }
  | { kind: "atomPair" | "torsion"; nBits?: number; useChirality?: boolean }
  | { kind: "maccs" };

export type SimilarityMetric = "tanimoto" | "dice" | "cosine";

const popcount = new Uint8Array(256);
for (let i = 1; i < popcount.length; ++i) popcount[i] = popcount[i >> 1] + (i & 1);

/** Packed bits in RDKit's binary text order, least significant bit first per byte. */
export class Fingerprint {
  readonly #bytes: Uint8Array;
  readonly count: number;
  readonly size: number;

  private constructor(bytes: Uint8Array, size: number) {
    this.#bytes = bytes;
    this.size = size;
    let count = 0;
    for (const byte of bytes) count += popcount[byte];
    this.count = count;
    Object.freeze(this);
  }

  static fromBytes(bytes: Uint8Array, size = bytes.length * 8): Fingerprint {
    integer(size, "size", 1, bytes.length * 8);
    if (Math.ceil(size / 8) !== bytes.length) throw new RangeError("Unexpected fingerprint byte length");
    if (size % 8 && bytes[bytes.length - 1] >>> (size % 8)) {
      throw new RangeError("Padding bits must be zero");
    }
    return new Fingerprint(new Uint8Array(bytes), size);
  }

  static fromBitString(bits: string): Fingerprint {
    if (!/^[01]+$/.test(bits)) throw new TypeError("Expected a non-empty bit string");
    const bytes = new Uint8Array(Math.ceil(bits.length / 8));
    for (let i = 0; i < bits.length; ++i) {
      if (bits[i] === "1") bytes[i >> 3] |= 1 << (i & 7);
    }
    return new Fingerprint(bytes, bits.length);
  }

  toBytes(): Uint8Array {
    return this.#bytes.slice();
  }

  isSet(index: number): boolean {
    integer(index, "bit index", 0, this.size - 1);
    return !!(this.#bytes[index >> 3] & (1 << (index & 7)));
  }

  onBits(): number[] {
    const result: number[] = [];
    for (let i = 0; i < this.#bytes.length; ++i) {
      let value = this.#bytes[i];
      while (value) {
        result.push(i * 8 + 31 - Math.clz32(value & -value));
        value &= value - 1;
      }
    }
    return result;
  }

  toBitString(): string {
    const bits = new Array<string>(this.size).fill("0");
    for (const index of this.onBits()) bits[index] = "1";
    return bits.join("");
  }

  similarity(other: Fingerprint, metric: SimilarityMetric = "tanimoto"): number {
    if (other.size !== this.size) throw new RangeError("Fingerprints must have equal bit lengths");
    let common = 0;
    for (let i = 0; i < this.#bytes.length; ++i) common += popcount[this.#bytes[i] & other.#bytes[i]];
    const sum = this.count + other.count;
    switch (metric) {
      case "tanimoto":
        return sum ? common / (sum - common) : 0;
      case "dice":
        return sum ? (2 * common) / sum : 0;
      case "cosine":
        return common ? common / Math.sqrt(this.count * other.count) : 0;
      default:
        throw new RangeError("Unknown similarity metric");
    }
  }
}

export function tanimoto(a: Fingerprint, b: Fingerprint): number {
  return a.similarity(b);
}

export function makeFingerprint(mol: Mol, options: FingerprintOptions): Fingerprint {
  if (options.kind === "maccs") return Fingerprint.fromBytes(mol.get_maccs_fp_as_uint8array(), 167);
  const nBits = integer(options.nBits ?? 2048, "nBits", 8, 1 << 24);
  if (nBits % 8) throw new RangeError("nBits must be a multiple of 8");
  const details = JSON.stringify;
  let bytes: Uint8Array;
  switch (options.kind) {
    case undefined:
    case "morgan": {
      const radius = integer(options.radius ?? 2, "radius", 0, 255);
      bytes = mol.get_morgan_fp_as_uint8array(
        details({ radius, nBits, useChirality: options.useChirality }),
      );
      break;
    }
    case "rdkit": {
      const minPath = integer(options.minPath ?? 1, "minPath", 1, 31);
      const maxPath = integer(options.maxPath ?? 7, "maxPath", minPath, 31);
      bytes = mol.get_rdkit_fp_as_uint8array(details({ minPath, maxPath, nBits }));
      break;
    }
    case "pattern":
      bytes = mol.get_pattern_fp_as_uint8array(details({ nBits }));
      break;
    case "atomPair":
      bytes = mol.get_atom_pair_fp_as_uint8array(details({ nBits, useChirality: options.useChirality }));
      break;
    case "torsion":
      bytes = mol.get_topological_torsion_fp_as_uint8array(
        details({ nBits, useChirality: options.useChirality }),
      );
      break;
    default:
      throw new RangeError("Unknown fingerprint kind");
  }
  return Fingerprint.fromBytes(bytes, nBits);
}
