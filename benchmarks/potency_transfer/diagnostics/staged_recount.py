"""Counts only: how many qualifying assays / unit documents under each stage of the benchmark pipeline (no potency outcome)."""
import json, os, sys
sys.path.insert(0, sys.argv[1])
import core
data = sys.argv[2]
raw = json.load(open(os.path.join(data, "raw_activities.json"), encoding="utf8"))
docs = json.load(open(os.path.join(data, "documents.json"), encoding="utf8"))
fj = json.load(open(os.path.join(data, "features.json"), encoding="utf8"))
dtype = {k: v.get("doc_type") for k, v in docs.items()}
ident = {s: s for s in fj["smiles_map"]}                       # identity = the raw structure string (no standardisation)
def run(label, comp, ref, inhib, pub):
    old_ref, old_tag = core.REF_DOCS, core.tag_stratum
    core.REF_DOCS = ref
    if not inhib:
        core.tag_stratum = lambda d: "other" if old_tag(d) == "inhibitor" else old_tag(d)
    dt = dtype if pub else {k: "PUBLICATION" for k in docs}
    t = core.build_tables(raw, comp, dt, 20)
    core.REF_DOCS, core.tag_stratum = old_ref, old_tag
    print("%-62s qualifying assays %2d  unit documents %2d" % (label, t["counts"]["qualifying_assays"], t["counts"]["unit_documents"]))
run("raw structure identity; no inhibitor excl; no ref removal; any doc type", ident, 10**9, False, False)
run("+ publication only", ident, 10**9, False, True)
run("+ inhibitor exclusion", ident, 10**9, True, True)
run("+ reference removal (>=4 documents)", ident, 4, True, True)
run("+ standardised identity (the benchmark pipeline)", fj["smiles_map"], 4, True, True)
run("standardised identity only (no inhibitor excl, no ref removal)", fj["smiles_map"], 10**9, False, True)
