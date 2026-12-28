# RDKit TypeScript — Molecular graphs, fingerprints and SMARTS search

Read SMILES, compare molecular fingerprints and draw matching substructures as SVG in Node.js or a browser. The [RDKit.js WebAssembly engine](https://rdkitjs.com/) runs locally. TypeScript handles graph traversal, file conversion and similarity rankings.

Node.js 20+ · [Quick start](#quick-start) · [Features](https://github.com/Lakehouse-Typescript/rdkit-typescript/blob/main/FEATURES.md) · [Search and conversion guide](GUIDE.md) · [Ecosystem](https://github.com/Lakehouse-Typescript/lakehouse-ecosystem-docs) · [Apache 2.0](LICENSE)

<a id="try-it-locally"></a>

## Quick start

From the checkout, search the [sample collection](examples/molecules.smi) and rank the closest matches to ethanol.

```sh
npm ci
npm run demo
node dist/cli.js search examples/molecules.smi 'C(=O)[OH]'
node dist/cli.js nearest examples/molecules.smi 'OCC' --limit 3
```

The SMARTS query finds acetic acid and benzoic acid. Ethanol ranks first by similarity with a score of 1.0, followed by 1-propanol at 0.556.

## Inspect a molecule

Save this as `ethanol.mjs` in the checkout and run `node ethanol.mjs`.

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

Graph indices follow input order. Oxygen is atom 0 in `OCC` even though canonical SMILES starts with carbon. Run `npm pack` to create a local archive.

[Highlight a match](GUIDE.md#find-and-draw-a-substructure) · [Command line](GUIDE.md#command-line) · [Browsers](GUIDE.md#browsers)

The TypeScript library uses [Apache-2.0](LICENSE). The [RDKit.js dependency](https://github.com/rdkit/rdkit/blob/master/license.txt) uses BSD-3-Clause. See [NOTICE](NOTICE) for attribution.
