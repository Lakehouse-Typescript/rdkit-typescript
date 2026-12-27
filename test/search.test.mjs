import assert from "node:assert/strict";
import test from "node:test";
import { Fingerprint, initRDKit, ParseError, tanimoto } from "rdkit-typescript";

const rd = await initRDKit();
const ethanol = rd.fromSmiles("CCO");

test("Morgan and MACCS positions follow RDKit bit indices", () => {
  const fp = ethanol.fingerprint();
  assert.equal(fp.size, 2048);
  assert.deepEqual(fp.onBits(), [80, 222, 294, 807, 1057, 1410]);
  assert.equal(fp.count, 6);
  assert.equal(fp.isSet(80), true);
  assert.equal(fp.isSet(79), false);
  assert.equal(fp.similarity(rd.fromSmiles("OCC").fingerprint()), 1);
  const maccs = ethanol.fingerprint({ kind: "maccs" });
  assert.equal(maccs.size, 167);
  assert.deepEqual(maccs.onBits(), [82, 109, 114, 139, 153, 155, 157, 160, 164]);
  assert.equal(maccs.toBytes().length, 21);
  assert.equal(maccs.toBitString().length, 167);
});

test("fingerprints round-trip in binary and textual form with copy isolation", () => {
  for (const kind of ["morgan", "rdkit", "atomPair", "torsion", "pattern", "maccs"]) {
    const fp = rd
      .fromSmiles("c1ccccc1CO")
      .fingerprint(kind === "maccs" ? { kind } : { kind, nBits: 512 });
    const bytes = fp.toBytes();
    const copy = Fingerprint.fromBytes(bytes, fp.size);
    const bits = fp.toBitString();
    bytes.fill(0);
    assert.equal(copy.toBitString(), bits);
    assert.equal(fp.toBitString(), bits);
    assert.deepEqual(Fingerprint.fromBitString(bits).onBits(), fp.onBits());
    assert.ok(fp.count > 0);
  }
  assert.deepEqual([...Fingerprint.fromBitString("1000000101").toBytes()], [129, 2]);
});

test("Tanimoto, Dice and cosine use intersection counts and handle zero bits", () => {
  const a = Fingerprint.fromBitString("1100"),
    b = Fingerprint.fromBitString("1011"),
    empty = Fingerprint.fromBitString("0000");
  assert.equal(tanimoto(a, b), 1 / 4);
  assert.equal(a.similarity(b, "dice"), 2 / 5);
  assert.equal(a.similarity(b, "cosine"), 1 / Math.sqrt(6));
  for (const metric of ["tanimoto", "dice", "cosine"]) {
    assert.equal(empty.similarity(a, metric), 0);
    assert.equal(empty.similarity(empty, metric), 0);
  }
  assert.throws(() => a.similarity(b, "bogus"), RangeError);
});

test("invalid fingerprint sizes, options and bit access are rejected", () => {
  for (const options of [
    { nBits: 0 },
    { nBits: 255 },
    { radius: -1 },
    { radius: 1.5 },
    { kind: "rdkit", minPath: 4, maxPath: 2 },
    { kind: "bad" },
  ]) {
    assert.throws(() => ethanol.fingerprint(options), RangeError);
  }
  assert.throws(() => Fingerprint.fromBitString("1x"), TypeError);
  assert.throws(() => Fingerprint.fromBitString(""), TypeError);
  assert.throws(() => Fingerprint.fromBytes(Uint8Array.of(128), 7), RangeError);
  assert.throws(() => Fingerprint.fromBytes(Uint8Array.of(0, 0), 8), RangeError);
  assert.throws(() => ethanol.fingerprint().isSet(2048), RangeError);
  assert.throws(() => tanimoto(ethanol.fingerprint(), ethanol.fingerprint({ nBits: 512 })), RangeError);
});

test("chiral Morgan fingerprints distinguish enantiomers on request", () => {
  const a = rd.fromSmiles("N[C@H](C)C(=O)O");
  const b = rd.fromSmiles("N[C@@H](C)C(=O)O");
  assert.equal(tanimoto(a.fingerprint(), b.fingerprint()), 1);
  assert.ok(tanimoto(a.fingerprint({ useChirality: true }), b.fingerprint({ useChirality: true })) < 1);
});

test("query matching handles symmetry, absent results and limits", () => {
  const m = rd.fromSmiles("c1ccccc1");
  assert.equal(m.substructureMatches("cc").length, 6);
  assert.equal(m.substructureMatches("cc", { uniquify: false }).length, 12);
  assert.equal(m.substructureMatches("cc", { maxMatches: 2 }).length, 2);
  assert.deepEqual(m.substructureMatches("CO"), []);
  assert.throws(() => m.substructureMatches("cc", { maxMatches: 0 }), RangeError);
  assert.equal(m.hasSubstructure("c1ccccc1"), true);
});

test("library searches retain metadata, limit hits and resolve ties by input order", () => {
  const records = ["CCCO", "CCO", "OCC", "c1ccccc1", "CC(=O)O"].map((text, id) => ({
    id,
    molecule: rd.fromSmiles(text),
  }));
  const lib = rd.library(records);
  assert.equal(lib.size, 5);
  const hits = lib.substructure("CO", { limit: 2 });
  assert.equal(hits[0].record, records[0]);
  assert.deepEqual(
    hits.map((hit) => hit.index),
    [0, 1],
  );
  assert.deepEqual(hits[0].matches, [{ atoms: [2, 3], bonds: [2] }]);
  assert.deepEqual(
    lib.similarity(ethanol, { threshold: 1 }).map((hit) => hit.record.id),
    [1, 2],
  );
  assert.deepEqual(
    lib.similarity(ethanol, { limit: 3 }).map((hit) => hit.index),
    [1, 2, 0],
  );
  for (const metric of ["tanimoto", "cosine", "dice"]) {
    const expected = records
      .map(({ molecule }, index) => ({
        index,
        score: ethanol.fingerprint().similarity(molecule.fingerprint(), metric),
      }))
      .sort((a, b) => b.score - a.score);
    for (const threshold of [0, 0.5, expected[2].score, 1]) {
      const actual = lib
        .similarity(ethanol, { metric, threshold })
        .map(({ index, score }) => ({ index, score }));
      assert.deepEqual(
        actual,
        expected.filter((hit) => hit.score >= threshold),
      );
    }
  }
  assert.deepEqual(lib.similarity(ethanol, { limit: 0 }), []);
  assert.deepEqual(rd.library([]).substructure("CO"), []);
  assert.throws(() => lib.substructure("["), ParseError);
  assert.throws(() => lib.similarity(ethanol, { threshold: NaN }), RangeError);
  assert.throws(() => lib.substructure("CC", { limit: -1 }), RangeError);
});

test("maximum common substructure is reusable as SMARTS and releases temporary inputs", () => {
  const molecules = ["Oc1ccccc1", "Cc1ccccc1", "Clc1ccccc1"].map((text) => rd.fromSmiles(text));
  const result = rd.maximumCommonSubstructure(molecules, {
    completeRingsOnly: true,
    ringMatchesRingOnly: true,
  });
  assert.equal(result.canceled, false);
  assert.equal(result.numAtoms, 6);
  assert.equal(result.numBonds, 6);
  for (const molecule of molecules) assert.ok(molecule.hasSubstructure(result.smarts));
  assert.throws(() => rd.maximumCommonSubstructure([ethanol]), RangeError);
  assert.throws(() => rd.maximumCommonSubstructure(molecules, { threshold: 0 }), RangeError);
  assert.throws(() => rd.maximumCommonSubstructure(molecules, { timeoutSeconds: -1 }), RangeError);
});

test("native objects from different WebAssembly instances remain isolated", async () => {
  const second = await initRDKit({});
  const m = second.fromSmiles("CCC");
  assert.throws(() => rd.maximumCommonSubstructure([ethanol, m]), /same RDKit instance/);
  assert.throws(() => rd.library([{ molecule: m }]), /same RDKit instance/);
  assert.ok(m.hasSubstructure("C"));
  assert.equal(rd.maximumCommonSubstructure([ethanol, rd.fromSmiles("CCC")]).numAtoms, 2);
});
