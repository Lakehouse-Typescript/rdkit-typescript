import assert from "node:assert/strict";
import test from "node:test";
import { initRDKit, ParseError } from "rdkit-typescript";

const rd = await initRDKit();

test("default and concurrent initialization share a single module", async () => {
  const [a, b] = await Promise.all([initRDKit(), initRDKit()]);
  assert.equal(a, b);
  assert.equal(a, rd);
  assert.match(rd.version, /^\d{4}\.\d+\.\d+/);
});

test("canonical SMILES and graph order serve separate purposes", () => {
  const m = rd.fromSmiles(" OCC ");
  assert.equal(m.smiles, "CCO");
  assert.equal(m.toSmiles(), "CCO");
  assert.equal(m.toSmiles({ canonical: false }), "OCC");
  assert.equal(m.toSmiles({ allHsExplicit: true }), "[CH3][CH2][OH]");
  assert.equal(m.toSmiles({ allBondsExplicit: true }), "C-C-O");
  assert.equal(m.atomCount, 3);
  assert.equal(m.bondCount, 2);
  assert.deepEqual(
    m.graph.atoms.map((a) => [a.symbol, a.hydrogens]),
    [
      ["O", 1],
      ["C", 2],
      ["C", 3],
    ],
  );
  assert.deepEqual(m.graph.neighbors(1), [0, 2]);
  assert.equal(m.graph, m.graph);
  assert.throws(() => (m.graph.atoms[0].symbol = "H"), TypeError);
  assert.throws(() => m.graph.neighbors(0).push(42), TypeError);
  assert.throws(() => (m.smiles = "C"), TypeError);
});

test("aromaticity, fused rings and Kekulé output", () => {
  const benzene = rd.fromSmiles("C1=CC=CC=C1");
  assert.equal(benzene.smiles, "c1ccccc1");
  assert.equal(benzene.toSmiles({ kekule: true }), "C1=CC=CC=C1");
  assert.ok(benzene.graph.atoms.every((atom) => atom.aromatic));
  assert.ok(benzene.graph.bonds.every((bond) => bond.aromatic && bond.order === 1.5));
  assert.equal(benzene.graph.rings[0].length, 6);
  assert.equal(rd.fromSmiles("c1ccc2ccccc2c1").graph.rings.length, 2);
  assert.equal(rd.fromSmiles("C12C3C4C1C5C2C3C45").graph.rings.length, 6);
});

test("shortest paths respect branches, ring closures and disconnected components", () => {
  const graph = rd.fromSmiles("CC(O)C1CCCCC1.[Na+]").graph;
  assert.deepEqual(graph.shortestPath(2, 8), [2, 1, 3, 8]);
  assert.deepEqual(graph.shortestPath(2, 2), [2]);
  assert.equal(graph.shortestPath(2, 9), null);
  assert.deepEqual(graph.components(), [[0, 1, 2, 3, 4, 5, 6, 7, 8], [9]]);
  for (const index of [-1, 10, 1.5, NaN]) {
    assert.throws(() => graph.neighbors(index), RangeError);
    assert.throws(() => graph.shortestPath(0, index), RangeError);
  }
});

test("formula order, isotopes, radicals and formal charges", () => {
  for (const [input, formula, charge] of [
    ["[Ca+2]", "Ca+2", 2],
    ["[O-]C(=O)C", "C2H3O2-", -1],
    ["[Na+].[Cl-]", "ClNa", 0],
    ["[NH4+].[Cl-]", "H4ClN", 0],
    ["[2H]O[2H]", "H2O", 0],
    ["[13CH3]CO", "C2H6O", 0],
    ["[CH3]", "CH3", 0],
    ["C*", "CH3*", 0],
    ["[Og]", "Og", 0],
  ]) {
    const m = rd.fromSmiles(input);
    assert.equal(m.formula, formula, input);
    assert.equal(m.formalCharge, charge, input);
  }
  assert.equal(rd.fromSmiles("[CH3]").graph.atoms[0].radicalElectrons, 1);
  assert.equal(rd.fromSmiles("[2H]O[2H]").graph.formula(true), "[2H]2O");
  assert.equal(rd.fromSmiles("[13CH3]CO").graph.formula(true), "C[13C]H6O");
});

test("stereochemistry, chirality-aware matching and InChI identities", () => {
  const m = rd.fromSmiles("C[C@H](O)Cl");
  assert.equal(m.graph.atoms[1].cip, "R");
  assert.equal(m.toSmiles({ isomeric: false }), "CC(O)Cl");
  assert.equal(m.hasSubstructure("C[C@@H](O)Cl"), true);
  assert.equal(m.hasSubstructure("C[C@@H](O)Cl", { useChirality: true }), false);
  assert.equal(m.hasSubstructure("C[C@H](O)Cl", { useChirality: true }), true);
  const alkene = rd.fromSmiles("Cl/C=C/Cl");
  assert.equal(alkene.graph.bonds[1].stereo, "trans");
  assert.deepEqual(alkene.graph.bonds[1].stereoAtoms, [0, 3]);
  assert.notEqual(alkene.toInchiKey(), rd.fromSmiles("Cl/C=C\\Cl").toInchiKey());
  const ethanol = rd.fromSmiles("OCC");
  assert.equal(ethanol.toInchi(), "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3");
  assert.equal(ethanol.toInchiKey(), "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
});

test("descriptor names, units and cached values", () => {
  const m = rd.fromSmiles("OCC");
  const d = m.descriptors();
  assert.equal(d, m.descriptors());
  assert.ok(Object.isFrozen(d));
  assert.equal(d.totalAtoms, 9);
  assert.equal(d.heavyAtoms, 3);
  assert.equal(d.molecularWeight, 46.069);
  assert.ok(Math.abs(d.exactMass - 46.041864812) < 1e-8);
  assert.equal(d.tpsa, 20.23);
  assert.equal(d.hydrogenBondAcceptors, 1);
  assert.equal(d.hydrogenBondDonors, 1);
  assert.equal(m.rdkitDescriptors().exactmw, d.exactMass);
  assert.equal(Object.keys(m.rdkitDescriptors()).length, 43);
  assert.equal(rd.fromSmiles("c1ccccc1O").descriptors().aromaticRings, 1);
});

test("hydrogen operations preserve isotopes, isolated hydrogen and source values", () => {
  const m = rd.fromSmiles("N[C@@H](C)C(=O)O");
  const expanded = m.withHydrogens();
  assert.equal(m.atomCount, 6);
  assert.equal(expanded.atomCount, 13);
  assert.equal(expanded.formula, m.formula);
  assert.equal(expanded.withoutHydrogens().smiles, m.smiles);
  assert.equal(rd.fromSmiles("[H]OC", { removeHs: false }).atomCount, 3);
  assert.equal(rd.fromSmiles("[H]OC").atomCount, 2);
  for (const input of ["[H]", "[H][H]", "[2H]O[2H]", "[Na+].[H-]"]) {
    const source = rd.fromSmiles(input);
    assert.equal(source.withoutHydrogens().smiles, source.smiles);
  }
});

test("layout and highlighted SVG preserve source order and coordinates", () => {
  const m = rd.fromSmiles("CC(=O)O");
  const hits = m.substructureMatches("C(=O)[OH]");
  assert.deepEqual(hits, [{ atoms: [1, 2, 3], bonds: [1, 2] }]);
  const svg = m.toSVG({
    width: 480,
    height: 240,
    atomIndices: true,
    highlight: hits,
    legend: "Acetic acid",
  });
  assert.match(svg, /viewBox=['"]0 0 480 240['"]/);
  assert.match(svg, /class=['"]atom-2['"]/);
  assert.match(svg, /<ellipse/);
  assert.equal(m.graph.coordinates, undefined);
  const layout = m.with2DCoordinates();
  assert.equal(layout.smiles, m.smiles);
  assert.equal(layout.graph.coordinates.length, 4);
  assert.ok(layout.graph.coordinates.every((p) => p.length === 2 && p.every(Number.isFinite)));
  assert.throws(() => m.toSVG({ height: 0 }), RangeError);
  assert.throws(() => m.toSVG({ highlight: { atoms: [4], bonds: [] } }), RangeError);
  assert.throws(() => m.toSVG({ highlight: { atoms: [], bonds: [-1] } }), RangeError);
});

test("invalid single structures and patterns fail with the correct format", () => {
  for (const input of ["", " ", "C1CC", "CCO extra", "C\nC", "C\0O", "c1cc1", "C(C)(C)(C)(C)C", "[]"]) {
    assert.throws(
      () => rd.fromSmiles(input),
      (e) => e instanceof ParseError && e.format === "SMILES",
    );
  }
  for (const pattern of ["", "[", "C1CC", "C extra"]) {
    assert.throws(
      () => rd.fromSmiles("CC").hasSubstructure(pattern),
      (e) => e instanceof ParseError && e.format === "SMARTS",
    );
  }
  assert.equal(rd.canonicalize("OCC"), "CCO");
});
