"""Independent Python RDKit results for the local differential tests."""
import json
import sys

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator as fp, rdMolDescriptors as desc

inputs = json.load(sys.stdin)
queries = [Chem.MolFromSmarts(pattern) for pattern in inputs["queries"]]
properties = desc.Properties()
generators = {
    "morgan": fp.GetMorganGenerator(radius=2).GetFingerprint,
    "chiral": fp.GetMorganGenerator(radius=3, fpSize=512, includeChirality=True).GetFingerprint,
    "rdkit": fp.GetRDKitFPGenerator().GetFingerprint,
    "pattern": Chem.PatternFingerprint,
    "maccs": desc.GetMACCSKeysFingerprint,
    "atomPair": fp.GetAtomPairGenerator().GetFingerprint,
    "torsion": fp.GetTopologicalTorsionGenerator().GetFingerprint,
}
rows = []
previous = None
for entry in inputs["structures"]:
    mol = Chem.MolFromSmiles(entry["input"])
    canonical = Chem.MolToSmiles(mol)
    for block in entry["blocks"]:
        check = Chem.MolFromMolBlock(block, removeHs=False)
        assert check is not None and Chem.MolToSmiles(check) == canonical, entry["input"]
    fingerprints = {name: generate(mol) for name, generate in generators.items()}
    current = fingerprints["morgan"]
    if previous is None:
        previous = current
    rows.append({
        "smiles": canonical,
        "formula": desc.CalcMolFormula(mol),
        "isotopes": desc.CalcMolFormula(mol, True, False),
        "charge": Chem.GetFormalCharge(mol),
        "elements": [a.GetSymbol() for a in mol.GetAtoms()],
        "bonds": [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in mol.GetBonds()],
        "components": Chem.GetMolFrags(mol),
        "matches": [mol.GetSubstructMatches(query) for query in queries],
        "inchiKey": Chem.MolToInchiKey(mol),
        "descriptors": dict(zip(properties.GetPropertyNames(), properties.ComputeProperties(mol))),
        "fingerprints": {key: list(bits.GetOnBits()) for key, bits in fingerprints.items()},
        "scores": [metric(previous, current) for metric in (
            DataStructs.TanimotoSimilarity, DataStructs.DiceSimilarity, DataStructs.CosineSimilarity
        )],
        "block": Chem.MolToMolBlock(mol),
    })
    previous = current

json.dump({"version": rdBase.rdkitVersion, "rows": rows}, sys.stdout, allow_nan=False)
