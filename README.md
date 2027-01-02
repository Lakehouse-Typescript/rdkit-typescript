# RDKit TypeScript - Search molecular structures with SMARTS and fingerprints

Find a substructure in a collection of molecules, rank similar compounds by fingerprint or highlight a match in an SVG. The library runs in Node.js and browsers.

The [RDKit.js WebAssembly engine](https://rdkitjs.com/) runs locally. TypeScript handles graph traversal, file conversion and similarity rankings.

Node.js 20+ · [Quick start](#quick-start) · [Install from source](#install-from-source) · [CLI](#command-line) · [Features](https://github.com/Lakehouse-Typescript/rdkit-typescript/blob/main/FEATURES.md) · [Search and conversion guide](GUIDE.md) · [Ecosystem](https://github.com/Lakehouse-Typescript/lakehouse-ecosystem-docs) · [Apache 2.0](LICENSE)

<a id="try-it-locally"></a>

## Quick start

From the repository root, build the package and search the [sample collection](examples/molecules.smi) in two ways.

```sh
npm ci
npm run demo
node dist/cli.js search examples/molecules.smi 'C(=O)[OH]'
node dist/cli.js nearest examples/molecules.smi 'OCC' --limit 3
```

- **By structure.** `search` finds the SMARTS pattern `C(=O)[OH]` in acetic acid and benzoic acid.
- **By similarity.** `nearest` ranks molecules against ethanol (`OCC`). Ethanol itself scores 1.0, followed by 1-propanol at 0.556.

## Inspect a molecule

Save this as `ethanol.mjs` in the repository root and run `node ethanol.mjs` to inspect the atoms in a SMILES string.

```js
import { initRDKit } from "rdkit-typescript";

const rd = await initRDKit();
const ethanol = rd.fromSmiles("OCC");

console.log(ethanol.smiles, ethanol.formula);      // CCO C2H6O
console.log(ethanol.descriptors().molecularWeight); // 46.069
console.log(ethanol.graph.atoms[0].symbol);        // O
console.log(ethanol.graph.shortestPath(0, 2));     // [0, 1, 2]
console.log(ethanol.toInchiKey());                 // LFQSCWFLJHTTHZ-UHFFFAOYSA-N
```

Why does atom 0 print as `O` when the first line starts with `CCO`? The graph keeps the input order from `OCC`. The `smiles` property returns the canonical form, `CCO`.

Run `npm pack` to create a local archive.

[Highlight a match](GUIDE.md#find-and-draw-a-substructure) · [Command line](GUIDE.md#command-line) · [Browsers](GUIDE.md#browsers)

The TypeScript library uses [Apache-2.0](LICENSE). The [RDKit.js dependency](https://github.com/rdkit/rdkit/blob/master/license.txt) uses BSD-3-Clause. See [NOTICE](NOTICE) for attribution.

## Command line

After `npm run build`, use `node dist/cli.js --help` for options or `node dist/cli.js --version` to check the version. The installed command is `rdkit-ts`.

Try `node dist/cli.js inspect CCO`, then compare the result with `OCC`. The two strings describe the same connectivity. Use the same pair to check how the nearest-match example handles atom order.

## Install from source

### Run the local CLI

After `npm install` and `npm run build` in the repository root, use these commands to see the options and version for `rdkit-ts`.

```sh
npm run --silent cli -- --help
npm run --silent cli -- --version
```

### Test the npm archive

From the repository root, install this checkout in a temporary project. The installed `rdkit-ts` command reports its compatibility version.

```sh
npm install
app=$(mktemp -d)
npm pack --silent --pack-destination "$app"
npm --prefix "$app" install "$app"/*.tgz
"$app/node_modules/.bin/rdkit-ts" --version
```
