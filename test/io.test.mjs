import assert from "node:assert/strict";
import test from "node:test";
import { initRDKit, ParseError, writeSdf, writeSmiles } from "rdkit-typescript";

const rd = await initRDKit();
const molecule = rd.fromSmiles("N[C@@H](C)C(=O)O");

test("SMILES reader accepts a BOM, comments, blank lines, tabs and multi-word names", () => {
  const text = "\ufeff# sample\r\n  \r\nOCC ethanol\r\nCCC\tpropane sample\nO";
  const records = [...rd.readSmiles(text)];
  assert.deepEqual(
    records.map((r) => r.name),
    ["ethanol", "propane sample", ""],
  );
  assert.equal(writeSmiles(records), "CCO\tethanol\nCCC\tpropane sample\nO\n");
  assert.equal(writeSmiles([]), "");
  assert.throws(() => writeSmiles([{ molecule, name: "one\ntwo" }]), TypeError);
});

test("strict and tolerant SMILES readers report physical line numbers", () => {
  const text = "# heading\nO water\n\nC1 broken\nCC valid\n";
  const strict = rd.readSmiles(text);
  assert.equal(strict.next().value.name, "water");
  assert.throws(
    () => strict.next(),
    (e) => e instanceof ParseError && e.position === 4 && e.format === "SMILES",
  );
  const errors = [];
  const records = [...rd.readSmiles(text, { onError: (e) => errors.push(e) })];
  assert.equal(errors.length, 1);
  assert.equal(errors[0].position, 4);
  assert.deepEqual(
    records.map((r) => r.name),
    ["water", "valid"],
  );
});

test("mol block versions round-trip titles, stereo, charges, labels and hydrogen options", () => {
  for (const version of ["V2000", "V3000"]) {
    for (const smiles of [
      "[13CH3]O",
      "C[C@H](O)Cl",
      "O=C([O-])C.[Na+]",
      "Cl/C=C/Cl",
      "[CH3:8][OH:10]",
    ]) {
      const source = rd.fromSmiles(smiles);
      const block = source.toMolBlock({ version, name: "sample" });
      assert.ok(block.startsWith("sample\n"));
      assert.ok(block.includes(version));
      const result = rd.fromMolBlock(block.replaceAll("\n", "\r\n"));
      assert.equal(result.smiles, source.smiles);
      assert.equal(result.graph.coordinates.length, source.atomCount);
    }
  }
  const hydrogens = molecule.withHydrogens().toMolBlock();
  assert.equal(rd.fromMolBlock(hydrogens).atomCount, 13);
  assert.equal(rd.fromMolBlock(hydrogens, { removeHs: true }).atomCount, 6);
});

test("single-molecule parsing rejects truncated structures and multiple blocks", () => {
  const block = molecule.toMolBlock();
  for (const input of [
    "",
    "CCO",
    "broken\nM  END",
    block.slice(0, -7),
    block + block,
    block + "$$$$\n",
  ]) {
    assert.throws(
      () => rd.fromMolBlock(input),
      (e) => e instanceof ParseError && e.format === "mol block",
    );
  }
  assert.throws(() => molecule.toMolBlock({ version: "other" }), RangeError);
  assert.throws(() => molecule.toMolBlock({ name: "a\rb" }), TypeError);
});

test("SDF preserves names, empty values, multiline properties and unusual keys", () => {
  const properties = {
    source: "lab 1",
    empty: "",
    notes: "one\ntwo",
    ["__proto__"]: "text",
    ["details in Å"]: "β",
  };
  const source = [{ molecule, properties, name: "alanine α" }, { molecule: rd.fromSmiles("O") }];
  for (const version of ["V2000", "V3000"]) {
    const sdf = writeSdf(source, { version });
    assert.equal((sdf.match(/^\$\$\$\$$/gm) ?? []).length, 2);
    for (const text of [sdf, "\ufeff" + sdf.replaceAll("\n", "\r\n"), sdf.slice(0, -5)]) {
      const [first, second] = [...rd.readSdf(text)];
      assert.equal(first.name, "alanine α");
      assert.equal(first.molecule.smiles, molecule.smiles);
      assert.deepEqual(first.properties, properties);
      assert.equal(second.name, "");
      assert.equal(second.molecule.smiles, "O");
      assert.deepEqual(second.properties, {});
    }
  }
  assert.deepEqual([...rd.readSdf("")], []);
  assert.equal(writeSdf([]), "");
});

test("SDF recovery continues at the next record and reports duplicate tags", () => {
  const good = writeSdf([{ molecule, name: "good" }]);
  const bad = good.slice(0, -5) + ">  <x>\na\n\n>  <x>\nb\n\n$$$$\n";
  const text = good + "broken\n$$$$\n" + bad + good;
  assert.throws(() => [...rd.readSdf(text)], /Invalid SDF record 2/);
  const errors = [];
  const records = [...rd.readSdf(text, { onError: (e) => errors.push(e) })];
  assert.deepEqual(
    records.map((r) => r.name),
    ["good", "good"],
  );
  assert.deepEqual(
    errors.map((e) => e.position),
    [2, 3],
  );
  assert.match(errors[1].message, /duplicate property x/);
  assert.throws(
    () => [
      ...rd.readSdf("wrong\n$$$$", {
        onError() {
          throw new Error("cancel");
        },
      }),
    ],
    /cancel/,
  );
});

test("SDF keeps the MOL title unless the record supplies a name", () => {
  for (const version of ["V2000", "V3000"]) {
    const source = rd.fromMolBlock(molecule.toMolBlock({ version, name: "Sample α" }));
    const sdf = writeSdf(
      [{ molecule: source }, { molecule: source, name: "Override" }, { molecule: source, name: "" }],
      { version },
    );
    assert.deepEqual(
      Array.from(rd.readSdf(sdf), (record) => record.name),
      ["Sample α", "Override", ""],
    );
  }
  const reserved = rd.fromMolBlock(molecule.toMolBlock({ name: "$$$$" }));
  assert.throws(() => writeSdf([{ molecule: reserved }]), /SDF delimiter/);
  assert.match(writeSdf([{ molecule: reserved, name: "Sample" }]), /^Sample\n/);
});

test("writers reject ambiguous SDF fields before returning text", () => {
  for (const properties of [
    { "x>": "" },
    { "": "empty" },
    { x: "a\n\nb" },
    { x: "\nx" },
    { x: "abc\r" },
    { x: "abc\n$$$$\nxyz" },
  ]) {
    assert.throws(() => writeSdf([{ molecule, properties }]), TypeError);
  }
  assert.throws(() => writeSdf([{ molecule, name: "$$$$" }]), TypeError);
});
