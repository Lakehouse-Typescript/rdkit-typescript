# API guide

[Project overview](README.md) · [Quick start](README.md#quick-start) · [CLI](README.md#command-line) · [Guide](GUIDE.md)

[Input and output](#input-and-output) · [Graphs and descriptors](#graphs-and-descriptors) · [Substructures and drawing](#substructures-and-drawing) · [Fingerprints and search](#fingerprints-and-search)

Call `const rd = await initRDKit()` once per process or browser worker. `rd.version` identifies the active chemistry engine. Passing explicit initialization options creates a separate engine instance.

## Input and output

| API | Behavior |
| --- | --- |
| `rd.fromSmiles(text, options)` | Parse one SMILES string, sanitize the structure and assign stereochemistry |
| `rd.canonicalize(text)` | Return canonical isomeric SMILES |
| `rd.fromMolBlock(text, options)` | Read a V2000 or V3000 structure with its title and coordinates |
| `rd.readSmiles(text, options)` | Yield one record per data line, taking the first token as SMILES and the remainder as the name |
| `rd.readSdf(text, options)` | Yield records with names, structures and tagged string properties |
| `writeSmiles(records)` | Write canonical SMILES and optional tab-separated names |
| `writeSdf(records, { version })` | Write one mol block and its properties per record |
| `mol.toSmiles(options)` | Control `canonical`, `isomeric`, `kekule`, `allHsExplicit` and `allBondsExplicit` |
| `mol.toMolBlock({ name, version })` | Choose `"V2000"`, `"V3000"` or automatic selection |
| `mol.toInchi()`, `mol.toInchiKey()` | Generate standard InChI identifiers for supported structures |

The `removeHs` parser option defaults to true for SMILES and false for mol blocks. Use one structure per call to the single-molecule readers. Collection readers accept LF, CRLF and CR line endings and a leading byte order mark. SMILES files can include blank lines and comments starting with `#`.

Use a unique name per SDF property. A blank line ends each value. A line containing `$$$$` ends the record. Writers accept records containing a `molecule` plus optional `name` and `properties`. SDF preserves multiline text, Unicode and empty property values. `writeSdf` keeps the original MOL title when you omit `name`. Set `name` to a string to replace it or to `""` for a blank title.

Import `ParseError` from `rdkit-typescript/errors` or the main package. Its `position` identifies the one-based line in a SMILES file or the one-based record in an SDF file. Pass an `onError` callback to record each error and continue reading.

## Graphs and descriptors

| Member | Meaning |
| --- | --- |
| `mol.smiles`, `mol.formula`, `mol.formalCharge` | Canonical SMILES, molecular formula and net charge |
| `mol.atomCount`, `mol.bondCount` | Explicit graph sizes |
| `mol.graph.atoms` | Atom indices, symbols, atomic numbers, charges, isotopes, attached H counts, radicals, aromaticity, stereo and CIP labels |
| `mol.graph.bonds` | Endpoints, bond order, aromaticity and stereochemical references |
| `mol.graph.rings` | RDKit ring atom indices |
| `mol.graph.neighbors(i)` | Atoms joined by one bond to atom `i` |
| `mol.graph.components()` | Connected components in order of first atom |
| `mol.graph.shortestPath(i, j)` | A shortest unweighted atom path including both endpoints, or `null` across components |
| `mol.graph.formula(true)` | Separate isotope counts, such as `[2H]2O` |
| `mol.graph.coordinates` | First conformer as ordered 2D or 3D tuples, or `undefined` |
| `mol.withHydrogens()`, `mol.withoutHydrogens()` | New molecules with explicit or collapsed H atoms, preserving isotope labels |
| `mol.with2DCoordinates()` | New molecule with an RDKit layout |
| `mol.descriptors()` | Common values including molecular weight, exact mass, logP, TPSA, donors, acceptors, rings and rotatable bonds |
| `mol.rdkitDescriptors()` | All 43 MinimalLib descriptor values under their original names |

Average molecular weight and exact mass are in daltons. TPSA is in square ångströms. `descriptors().totalAtoms` includes hydrogens counted on other atoms. For ethanol, the ordinary SMILES graph has three atoms and the total atom count is nine.

## Substructures and drawing

`mol.substructureMatches(smarts, options)` returns an array of `{ atoms, bonds }` with zero-based target indices in query order. Defaults are `uniquify: true`, `maxMatches: 1000` and `useChirality: false`. `mol.hasSubstructure(smarts)` requests the first match.

`mol.toSVG({ highlight, width, height, legend, atomIndices })` returns an SVG string. Highlight one match or an array of matches. The default image is 360 by 260 pixels.

`rd.maximumCommonSubstructure(molecules, options)` accepts at least two molecules from one engine and returns `{ smarts, numAtoms, numBonds, canceled }`. The default search includes every molecule and uses a ten-second timeout. Tune `threshold`, `timeoutSeconds`, `matchChiralTag`, `ringMatchesRingOnly` and `completeRingsOnly`. A true `canceled` flag identifies a partial result.

## Fingerprints and search

Use `mol.fingerprint(options)` to create packed bits. The default is a 2,048-bit Morgan fingerprint of radius two. Variable sizes accept multiples of eight from 8 through 16,777,216 bits.

| `kind` | Settings |
| --- | --- |
| `morgan` | `nBits`, `radius`, `useChirality` |
| `rdkit` | `nBits`, `minPath` and `maxPath`, with paths of 1–7 bonds by default |
| `pattern` | `nBits` |
| `atomPair`, `torsion` | `nBits`, `useChirality` |
| `maccs` | 167 positions, including reserved position zero |

Read `size`, `count`, `isSet(i)` and `onBits()`. Convert with `toBitString()` and `Fingerprint.fromBitString(text)`, or `toBytes()` and `Fingerprint.fromBytes(bytes, size)`. Binary storage uses the least significant bit first within each byte. Pass the logical size of 167 when loading MACCS bytes.

Compare fingerprints with the same kind and settings. Use `tanimoto(a, b)` or `a.similarity(b, metric)` with `"tanimoto"`, `"dice"` or `"cosine"`. Comparisons with empty bit sets return zero.

`rd.library(records, fingerprintOptions)` accepts any iterable of records with a `molecule` from the same engine. Keep these records stable during searches. Both methods return original records and zero-based input indices.

- `library.substructure(smarts, options)` compiles a single query and returns matching records in input order, including the individual matches. `limit` caps records and `maxMatches` caps matches per record.
- `library.similarity(queryMolecule, { metric, threshold, limit })` ranks by descending score, with input order breaking ties. The threshold is inclusive, from zero to one. The first search caches each record's fingerprint in memory.
