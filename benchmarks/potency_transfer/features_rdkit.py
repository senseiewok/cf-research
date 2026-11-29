"""Standardise structures and compute features with RDKit (run in the git-ignored cf-bio venv).

Usage: <cf-bio python> features_rdkit.py --raw <folder with raw_activities.json> --out <features.json>
Standardisation (done.md step 3): largest fragment, neutralise, canonical tautomer, no stereochemistry.
Features (step 7): Morgan radius 2 on 2048 folded bits, counts folded to 256 bins, seven descriptors.
Only activities that pass step 1 (pChEMBL present, relation '=', not a potential duplicate) are processed.
"""
import hashlib
import json
import os
import sys

from rdkit import Chem, __version__ as rdkit_version
from rdkit import RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")


def main():
    raw = sys.argv[sys.argv.index("--raw") + 1]
    out = sys.argv[sys.argv.index("--out") + 1]
    rows = json.load(open(os.path.join(raw, "raw_activities.json"), encoding="utf8"))
    smiles = sorted({r["canonical_smiles"] for r in rows if r.get("canonical_smiles") and r.get("pchembl_value") not in (None, "")
                     and r.get("standard_relation") == "=" and str(r.get("potential_duplicate")) not in ("1", "True", "true")})
    chooser, uncharger = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
    taut = rdMolStandardize.TautomerEnumerator()
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    smiles_map, feats, bad = {}, {}, 0
    for s in smiles:
        try:
            m = Chem.MolFromSmiles(s)
            if m is None:
                raise ValueError("unparsable")
            m = chooser.choose(m)
            m = uncharger.uncharge(m)
            m = taut.Canonicalize(m)
            Chem.RemoveStereochemistry(m)
            key = Chem.MolToSmiles(m, isomericSmiles=False)
            smiles_map[s] = key
            if key in feats:
                continue
            cnt = gen.GetCountFingerprintAsNumPy(m)
            bits = 0
            counts = [0.0] * 256
            for i, v in enumerate(cnt):
                if v:
                    bits |= 1 << i
                    counts[i % 256] += float(v)
            desc = [Descriptors.MolWt(m), Descriptors.MolLogP(m), float(rdMolDescriptors.CalcNumHBD(m)), float(rdMolDescriptors.CalcNumHBA(m)),
                    rdMolDescriptors.CalcTPSA(m), float(rdMolDescriptors.CalcNumAromaticRings(m)), rdMolDescriptors.CalcFractionCSP3(m)]
            feats[key] = {"bits": hex(bits), "counts": counts, "desc": desc}
        except Exception:  # noqa: BLE001
            smiles_map[s] = None
            bad += 1
    res = {"rdkit": rdkit_version, "structures": len(smiles), "unparsable": bad, "compounds": len(feats), "smiles_map": smiles_map, "features": feats,
           "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest()}
    with open(out, "w", encoding="utf8") as f:
        json.dump(res, f)
    print(json.dumps({k: res[k] for k in ("rdkit", "structures", "unparsable", "compounds")}))


if __name__ == "__main__":
    main()
