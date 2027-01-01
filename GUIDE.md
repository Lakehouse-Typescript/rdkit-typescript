# RDKit TypeScript — Search and conversion guide

[Project overview](README.md) · [Quick start](README.md#quick-start) · [CLI](README.md#command-line) · [Features](FEATURES.md)

## Find and draw a substructure

```ts
import { writeFile } from "node:fs/promises";
import { initRDKit } from "rdkit-typescript";

const rd = await initRDKit();
const acid = rd.fromSmiles("CC(=O)O");
const matches = acid.substructureMatches("C(=O)[OH]");
console.log(matches[0].atoms); // [1, 2, 3]

const svg = acid.toSVG({ width: 480, height: 300, highlight: matches });
await writeFile("acetic-acid.svg", svg);
```

The same atom and bond indices drive the graph, SMARTS results and highlights. Use `{ useChirality: true }` to include stereochemistry in matching.

## Search and convert collections

```ts
import { initRDKit, writeSdf } from "rdkit-typescript";

const rd = await initRDKit();
const records = [...rd.readSmiles("OCC ethanol\nCCCO propanol\nCC(=O)O acetic acid")];
const library = rd.library(records, { kind: "morgan", radius: 2, nBits: 2048 });
const hits = library.similarity(rd.fromSmiles("CCO"), { threshold: 0.5, limit: 2 });

for (const { record, score } of hits) {
  console.log(record.name, score.toFixed(3));
}

const acids = library.substructure("C(=O)[OH]");
const sdf = writeSdf(acids.map(({ record }) => record), { version: "V3000" });
console.log([...rd.readSdf(sdf)][0].name); // acetic acid
```

Each collection reader yields records lazily from a string. Each record has a molecule, a name and string properties. A `ParseError` identifies the one-based SMILES line or SDF record. Supply `onError` to report those positions while processing the rest of the file.

```ts
import { initRDKit, writeSmiles } from "rdkit-typescript";

const rd = await initRDKit();
const rows = rd.readSmiles("# Samples\r\nO\tSample 01\r\nOCC\tSample 02\r\n", {
  onError: (error) => console.warn(error.position, error.reason),
});
process.stdout.write(writeSmiles(rows)); // O\tSample 01\nCCO\tSample 02\n
```

`writeSmiles` consumes the iterator directly. It writes one row per record, with a tab between the canonical SMILES and the optional name. Spaces within a name stay together.

The library keeps your original metadata, computes fingerprints on the first similarity search and reuses them on later searches. Equal scores retain input order. See the [API guide](FEATURES.md) for formats, fingerprint settings and graph conventions.

## Command line

Use `rdkit-ts` after installing the package, or `node dist/cli.js` in this checkout. Quote SMILES and SMARTS so the shell passes through brackets and parentheses.

```sh
rdkit-ts inspect 'c1ccccc1O'
rdkit-ts canonicalize 'OCC'
rdkit-ts match 'CC(=O)O' 'C(=O)[OH]'
rdkit-ts draw 'CC(=O)O' --highlight 'C(=O)[OH]' > acid.svg
rdkit-ts fingerprint 'CCO' --kind maccs
rdkit-ts similarity 'CCO' 'CCCO' --metric dice
rdkit-ts mcs 'Oc1ccccc1' 'Cc1ccccc1'
printf 'OCC ethanol\nCCCO propanol\n' | rdkit-ts convert - --to sdf > alcohols.sdf
rdkit-ts convert alcohols.sdf --to json
rdkit-ts --help
```

File commands infer the input format from the extension. Use `-` for standard input and `--from sdf` or `--from mol` to select the format of a pipe. For a MOL file, the first line becomes the record name. The converter accepts LF, CRLF and CR line endings and treats an initial UTF-8 byte order mark as file metadata.

Use `--skip-invalid` to keep converted records on standard output and send diagnostics to standard error.

## Browsers

Serve the compiled ES modules and the two RDKit.js assets on the same site. In this example, `/dist/` contains the package build and `/vendor/` contains `RDKit_minimal.js` and `RDKit_minimal.wasm` from the installed `@rdkit/rdkit` package. Serve the binary as `application/wasm`.

```html
<img id="drawing" alt="Phenol" />
<script src="/vendor/RDKit_minimal.js"></script>
<script type="module">
  import { initRDKit } from "/dist/index.js";
  const rd = await initRDKit({
    loader: window.initRDKitModule,
    wasmUrl: "/vendor/RDKit_minimal.wasm",
  });
  const svg = rd.fromSmiles("Oc1ccccc1").toSVG();
  document.querySelector("#drawing").src =
    "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svg);
</script>
```

For bundlers that handle the JavaScript factory, pass the public binary URL through `initRDKit({ wasmUrl })`. The [RDKit.js documentation](https://rdkitjs.com/) covers framework-specific asset loading.

## Local verification

| Command | Purpose |
| --- | --- |
| `npm test` | Build and run the library and CLI tests |
| `npm run typecheck` | Check strict TypeScript usage |
| `npm run format:check` | Check formatting |
| `npm run test:package` | Install an archive in a temporary consumer and exercise types, CLI and examples |
| `npm run test:browser` | Run the module in headless Chrome, with `CHROME` selecting the executable |
| `npm run test:reference` | Compare 50 structures with Python RDKit, with `PYTHON` selecting the interpreter |

The reference check uses a separate Python environment. For a reproducible comparison, use the same RDKit release in both environments. Run `node dist/cli.js --version` to see the engine version.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install rdkit
PYTHON=.venv/bin/python npm run test:reference
```
