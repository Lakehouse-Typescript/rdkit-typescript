#!/usr/bin/env node
import { readFileSync } from "node:fs";
import { extname } from "node:path";
import { parseArgs } from "node:util";
import {
  initRDKit,
  writeSdf,
  writeSmiles,
  type FingerprintOptions,
  type Molecule,
  type MoleculeRecord,
  type ReadOptions,
  type SimilarityMetric,
} from "./index.js";

const help = `Usage: rdkit-ts <command> [arguments] [options]

  inspect SMILES                       Print a structure summary and descriptors
  canonicalize SMILES                  Write canonical isomeric SMILES
  fingerprint SMILES                   Write a fingerprint as a bit string
  similarity SMILES SMILES             Compare two fingerprints
  match SMILES SMARTS                  List matching atom and bond indices
  mcs SMILES SMILES [...]              Find a maximum common substructure
  draw SMILES [--highlight SMARTS]     Write SVG, with optional --width and --height
  convert FILE --to smi|sdf|json       Convert a collection
  search FILE SMARTS                   Return records with matching substructures
  nearest FILE SMILES                  Rank records by fingerprint similarity

Use - for standard input. The file extension selects the input format.
  --from smi|sdf|mol                   Set the input format (stdin defaults to smi)
  --skip-invalid                       Report and skip bad SMI or SDF records
  --limit N                            Limit search or nearest hits
  --threshold NUMBER                   Minimum similarity, from 0 to 1
  --chiral                             Require stereochemistry for SMARTS matches
  --kind morgan|rdkit|pattern|atomPair|torsion|maccs
  --metric tanimoto|dice|cosine
  --help, -h                           Show help
  --version, -v                        Show the RDKit engine version

Example:
  rdkit-ts inspect CCO
`;

function numberOption(text: string | undefined, fallback: number, name: string) {
  if (text === undefined) return fallback;
  if (!text.trim() || !Number.isFinite(Number(text))) throw new Error(`Expected a number for --${name}`);
  return Number(text);
}

function inputFormat(file: string, from?: string) {
  const format = from ?? (extname(file).slice(1).toLowerCase() || "smi");
  if (format === "smi" || format === "smiles") return "smi";
  if (format === "sdf" || format === "sd") return "sdf";
  if (format === "mol") return "mol";
  throw new Error("Use --from smi, sdf or mol");
}

function summary(molecule: Molecule) {
  return {
    smiles: molecule.smiles,
    formula: molecule.formula,
    formalCharge: molecule.formalCharge,
    atomCount: molecule.atomCount,
    bondCount: molecule.bondCount,
    ...molecule.descriptors(),
  };
}

const flags: Record<string, string[]> = {
  inspect: [],
  canonicalize: [],
  fingerprint: ["kind"],
  similarity: ["kind", "metric"],
  match: ["chiral"],
  mcs: [],
  draw: ["width", "height", "highlight"],
  convert: ["from", "to", "skip-invalid"],
  search: ["from", "skip-invalid", "chiral", "limit"],
  nearest: ["from", "skip-invalid", "kind", "metric", "threshold", "limit"],
};

async function main() {
  const {
    positionals: [command, ...args],
    values,
  } = parseArgs({
    allowPositionals: true,
    options: {
      help: { type: "boolean", short: "h" },
      version: { type: "boolean", short: "v" },
      "skip-invalid": { type: "boolean" },
      chiral: { type: "boolean" },
      kind: { type: "string" },
      metric: { type: "string" },
      from: { type: "string" },
      to: { type: "string" },
      width: { type: "string" },
      height: { type: "string" },
      highlight: { type: "string" },
      limit: { type: "string" },
      threshold: { type: "string" },
    },
  });
  if (values.help || (!command && !values.version)) return help;
  if (values.version) return (await initRDKit()).version;
  if (!Object.hasOwn(flags, command))
    throw new Error(`Unknown command "${command}". Use --help for usage.`);
  for (const flag of Object.keys(values)) {
    if (!flags[command].includes(flag)) throw new Error(`Unexpected option --${flag} for ${command}`);
  }
  const count = ["similarity", "match", "nearest", "search"].includes(command) ? 2 : 1;
  if (command === "mcs" ? args.length < 2 : args.length !== count) {
    throw new Error(`Wrong number of arguments for ${command}. Use --help for usage.`);
  }
  const kind = values.kind ?? "morgan";
  if (!["morgan", "rdkit", "pattern", "atomPair", "torsion", "maccs"].includes(kind))
    throw new Error("Unknown fingerprint kind");
  const fp = { kind } as FingerprintOptions;
  const metric = values.metric ?? "tanimoto";
  if (!["tanimoto", "dice", "cosine"].includes(metric)) throw new Error("Unknown similarity metric");
  const similarityMetric = metric as SimilarityMetric;
  const [first, second] = args;
  const format = flags[command].includes("from") ? inputFormat(first, values.from) : undefined;
  if (command === "convert" && !["smi", "sdf", "json"].includes(values.to ?? ""))
    throw new Error("Use --to smi, sdf or json");
  const limit = numberOption(values.limit, Number.MAX_SAFE_INTEGER, "limit");
  if (!Number.isSafeInteger(limit) || limit < 0)
    throw new Error("Expected a nonnegative safe integer for --limit");
  const threshold = numberOption(values.threshold, 0, "threshold");
  if (threshold < 0 || threshold > 1) throw new Error("Expected --threshold between 0 and 1");
  const rd = await initRDKit();
  const useChirality = values.chiral ?? false;
  const json = (result: unknown) => JSON.stringify(result, null, 2);
  switch (command) {
    case "canonicalize":
      return rd.canonicalize(first);
    case "inspect":
      return json(summary(rd.fromSmiles(first)));
    case "fingerprint":
      return rd.fromSmiles(first).fingerprint(fp).toBitString();
    case "similarity":
      return String(
        rd
          .fromSmiles(first)
          .fingerprint(fp)
          .similarity(rd.fromSmiles(second).fingerprint(fp), similarityMetric),
      );
    case "match":
      return json(rd.fromSmiles(first).substructureMatches(second, { useChirality }));
    case "mcs":
      return json(rd.maximumCommonSubstructure(args.map((text) => rd.fromSmiles(text))));
    case "draw": {
      const molecule = rd.fromSmiles(first);
      return molecule.toSVG({
        highlight: values.highlight === undefined ? [] : molecule.substructureMatches(values.highlight),
        width: numberOption(values.width, 360, "width"),
        height: numberOption(values.height, 260, "height"),
      });
    }
  }
  const text = readFileSync(first === "-" ? 0 : first, "utf8");
  const options: ReadOptions = values["skip-invalid"]
    ? { onError: (error) => console.error(error.message) }
    : {};
  let records: Iterable<MoleculeRecord>;
  if (format === "mol") {
    const block = text.replace(/^\ufeff/, "");
    const [name] = block.split(/[\r\n]/, 1);
    records = [{ name, molecule: rd.fromMolBlock(block), properties: {} }];
  } else {
    records = format === "sdf" ? rd.readSdf(text, options) : rd.readSmiles(text, options);
  }
  if (command === "convert") {
    if (values.to === "smi") return writeSmiles(records);
    if (values.to === "sdf") return writeSdf(records);
    return json(
      Array.from(records, ({ name, molecule, properties }) => ({
        name,
        properties,
        ...summary(molecule),
      })),
    );
  }
  const lib = rd.library(records, fp);
  const hits =
    command === "search"
      ? lib.substructure(second, { useChirality, limit })
      : lib.similarity(rd.fromSmiles(second), {
          metric: similarityMetric,
          threshold,
          limit,
        });
  return json(
    hits.map(({ record, ...hit }) => ({
      ...hit,
      name: record.name,
      smiles: record.molecule.smiles,
      properties: record.properties,
    })),
  );
}

try {
  const output = await main();
  if (output) process.stdout.write(output.endsWith("\n") ? output : output + "\n");
} catch (error) {
  let message = error instanceof Error ? error.message : String(error);
  if (
    error instanceof TypeError &&
    "code" in error &&
    String(error.code).startsWith("ERR_PARSE_ARGS_")
  ) {
    message = `${message.split(". To specify a positional argument")[0]}\nRun rdkit-ts --help for usage.`;
  }
  console.error("rdkit-ts:", message);
  process.exitCode = 1;
}
