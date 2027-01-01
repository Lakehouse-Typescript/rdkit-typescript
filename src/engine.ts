import type { MainModule, Mol } from "@rdkit/rdkit";

export type InputFormat = "SMILES" | "SMARTS" | "mol block" | "SDF";

/** Identifies the offending format and, for collections, its one-based position. */
export class ParseError extends Error {
  constructor(
    readonly format: InputFormat,
    readonly reason: string,
    readonly position?: number,
    options?: ErrorOptions,
  ) {
    const location =
      position === undefined ? "" : ` ${format === "SMILES" ? "line" : "record"} ${position}`;
    super(`Invalid ${format}${location}: ${reason}`, options);
    this.name = "ParseError";
  }
}

export function integer(value: number, name: string, min: number, max: number): number {
  if (!Number.isInteger(value) || value < min || value > max) {
    throw new RangeError(`${name} must be an integer between ${min} and ${max}`);
  }
  return value;
}

/** Native handles stay within one synchronous operation, including error paths. */
export function usingHandle<H extends { delete(): void }, T>(handle: H, operation: (handle: H) => T): T {
  try {
    return operation(handle);
  } finally {
    handle.delete();
  }
}

export function withQuery<T>(rd: MainModule, smarts: string, operation: (query: Mol) => T): T {
  const text = smarts.trim();
  if (!text || /[\s\0]/.test(text)) {
    throw new ParseError("SMARTS", "expected one non-empty pattern");
  }
  const query = rd.get_qmol(text);
  if (!query) throw new ParseError("SMARTS", "check the atom, bond and ring expressions");
  return usingHandle(query, operation);
}

export interface LoaderOptions {
  locateFile?: (file: string) => string;
}

export interface InitOptions {
  /** Override the WebAssembly file location, for example after bundling. */
  wasmUrl?: string | URL;
  /** Supply a preloaded RDKit.js factory in a browser using a classic script. */
  loader?: (options: LoaderOptions) => Promise<MainModule>;
}

export async function loadEngine(options: InitOptions): Promise<MainModule> {
  // The CommonJS build exports the factory both directly and as .default.
  const loader = options.loader ?? (await import("@rdkit/rdkit")).default.default;
  const url = options.wasmUrl?.toString();
  return loader(url === undefined ? {} : { locateFile: () => url });
}
