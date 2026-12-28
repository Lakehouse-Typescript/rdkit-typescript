import type { MainModule } from "@rdkit/rdkit";
import { ParseError } from "./engine.js";
import { Molecule, singleLine, type MolBlockOptions, type ParseOptions } from "./molecule.js";

export interface MoleculeRecord {
  readonly molecule: Molecule;
  readonly name: string;
  readonly properties: Readonly<Record<string, string>>;
}

export interface ReadOptions extends ParseOptions {
  /** Skip malformed records after reporting them. The default is to throw. */
  onError?: (error: ParseError) => void;
}

export type WritableRecord = Pick<MoleculeRecord, "molecule"> &
  Partial<Omit<MoleculeRecord, "molecule">>;

function* lines(text: string): Generator<string> {
  let start = text.charCodeAt(0) === 0xfeff ? 1 : 0;
  for (const end of text.matchAll(/\r\n?|\n/g)) {
    yield text.slice(start, end.index);
    start = end.index + end[0].length;
  }
  if (start < text.length) yield text.slice(start);
}

function report(options: ReadOptions, format: "SMILES" | "SDF", position: number, cause: unknown) {
  if (!(cause instanceof ParseError)) throw cause;
  const error = new ParseError(format, cause.reason, position, { cause });
  if (!options.onError) throw error;
  options.onError(error);
}

export function* readSmiles(
  rd: MainModule,
  text: string,
  options: ReadOptions,
): Generator<MoleculeRecord> {
  let position = 0;
  for (const line of lines(text)) {
    ++position;
    const entry = line.trim();
    if (!entry || entry.startsWith("#")) continue;
    const split = entry.search(/\s/);
    const smiles = split === -1 ? entry : entry.slice(0, split);
    const name = split === -1 ? "" : entry.slice(split).trim();
    let molecule: Molecule;
    try {
      molecule = Molecule.parse(rd, smiles, "SMILES", options);
    } catch (error) {
      report(options, "SMILES", position, error);
      continue;
    }
    yield { molecule, name, properties: {} };
  }
}

function parseRecord(rd: MainModule, block: string[], options: ReadOptions): MoleculeRecord {
  const end = block.findIndex((line) => /^M  END[ \t]*$/.test(line));
  if (end < 0) throw new ParseError("SDF", "missing M  END");
  const molecule = Molecule.parse(rd, block.slice(0, end + 1).join("\n") + "\n", "mol block", options);
  const properties = new Map<string, string>();
  for (let i = end + 1; i < block.length; ++i) {
    if (block[i] === "") continue;
    const key = /^>\s*<([^<>]+)>/.exec(block[i])?.[1];
    if (!key) throw new ParseError("SDF", `expected a property header at line ${i + 1}`);
    if (properties.has(key)) throw new ParseError("SDF", `duplicate property ${key}`);
    const start = ++i;
    while (i < block.length && block[i] !== "") ++i;
    properties.set(key, block.slice(start, i).join("\n"));
  }
  return { molecule, name: block[0], properties: Object.fromEntries(properties) };
}

export function* readSdf(rd: MainModule, text: string, options: ReadOptions): Generator<MoleculeRecord> {
  let position = 0;
  let block: string[] = [];
  function parse(): MoleculeRecord | undefined {
    ++position;
    try {
      return parseRecord(rd, block, options);
    } catch (error) {
      report(options, "SDF", position, error);
    }
  }
  for (const line of lines(text)) {
    if (!/^\$\$\$\$[ \t]*$/.test(line)) {
      block.push(line);
      continue;
    }
    const record = parse();
    if (record) yield record;
    block = [];
  }
  if (block.some((line) => line.trim())) {
    const record = parse();
    if (record) yield record;
  }
}

export function writeSmiles(records: Iterable<WritableRecord>): string {
  let text = "";
  for (const { molecule, name } of records) {
    text += molecule.smiles + (name ? "\t" + singleLine(name, "Molecule name") : "") + "\n";
  }
  return text;
}

export function writeSdf(
  records: Iterable<WritableRecord>,
  options: Pick<MolBlockOptions, "version"> = {},
): string {
  let text = "";
  for (const { molecule, name, properties } of records) {
    const block = molecule.toMolBlock(name === undefined ? options : { ...options, name });
    const title = block.slice(0, block.indexOf("\n"));
    if (/^\$\$\$\$[ \t]*$/.test(title) || /^M  END[ \t]*$/.test(title)) {
      throw new TypeError("Molecule name conflicts with an SDF delimiter");
    }
    text += block.trimEnd() + "\n";
    for (const [key, raw] of Object.entries(properties ?? {})) {
      if (!key || /[<>\0\r\n]/.test(key)) throw new TypeError("Invalid SDF property name");
      const value = raw.replace(/\r\n?/g, "\n");
      if (
        value.includes("\0") ||
        /^\$\$\$\$[ \t]*$/m.test(value) ||
        (value && /(^\n|\n\n|\n$)/.test(value))
      ) {
        throw new TypeError(`Property ${key} contains an SDF delimiter`);
      }
      text += `>  <${key}>\n` + (value ? value + "\n" : "") + "\n";
    }
    text += "$$$$\n";
  }
  return text;
}
