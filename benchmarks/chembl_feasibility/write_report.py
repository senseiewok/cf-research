"""Write results/RESULTS.md from results/counts.json (standard library only). Every number comes from the JSON."""
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def main():
    d = json.load(open(os.path.join(R, "counts.json"), encoding="utf8"))
    if d.get("status") != "complete":
        text = "# ChEMBL feasibility look\n\nThe look was **incomplete**: %s. No reading is given.\n" % d.get("reason")
        open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write(text)
        return
    c, s = d["counts"], d["strata"]
    types = c["by_standard_type_pchembl"]
    docs = Counter(v["doc_type"] for v in d["documents"].values())
    big = sum(1 for a in c["assays"] if a["nodup"]["qualifies"])
    sized = sum(1 for a in c["assays"] if a["nodup"]["compounds"] >= 20)
    L = [
        "# ChEMBL feasibility look for CFTR potency data (count-only)",
        "",
        "ChEMBL release %s, target CHEMBL4051 (human CFTR), one complete look under `../done.md`. Counts and per-assay summaries only: no compound identifiers, structures or "
        "individual potency values were kept. Data: ChEMBL, CC BY-SA 3.0. Evidence tier T0 until a person outside the lab reads it; this is a feasibility record, not a result." % d["chembl_release"],
        "",
        "## Reading, as pre-registered: **%s**" % d["reading"].upper(),
        "The larger of the two strata that can satisfy the reading (potentiator, corrector) has **%d** qualifying journal documents; 10 are needed to proceed to a pre-registered test, "
        "and 5 to 9 is \"borderline\", for the maintainer to decide. A qualifying document is a journal article (not a patent or deposition) with at least one assay of at least 20 distinct "
        "parent compounds and a median-collapsed pChEMBL range of at least 1.0, after removing rows ChEMBL flags as potential duplicates. Stratum tags come from keywords in the assay description and are a heuristic." % d["largest_stratum_qualifying_publication_documents"],
        "",
        "| Stratum | Qualifying assays | Qualifying journal documents | Distinct first authors | Qualifying patent or dataset documents (not counted) |",
        "|-|-|-|-|-|",
    ]
    for k in ("potentiator", "corrector", "inhibitor", "other", "no description"):
        v = s[k]
        L.append("| %s | %d | %d | %d | %d |" % (k, v["qualifying_assays"], v["qualifying_publication_documents"], v["distinct_first_authors"], v["qualifying_non_publication_documents"]))
    L += [
        "",
        "Inhibitor, other and no-description assays are shown for information and cannot satisfy the reading.",
        "",
        "## What the data look like",
        "- %d activities on the target in all; %d pass the frozen filter (a pChEMBL value and relation \"=\"), in %d assays from %d documents (%s)." % (
            c["total_activities"], c["filtered_activities"], c["distinct_assays"], c["distinct_documents"], ", ".join("%d %s" % (v, k.lower()) for k, v in docs.most_common())),
        "- Only %d assays have at least 20 distinct parent compounds, and %d of those also span a range of at least 1.0 after duplicates are removed (the qualifying assays above, over all strata)." % (sized, big),
        "- By activity type, with a pChEMBL value present / absent: " + "; ".join("%s %d / %d" % (k, v["pchembl_present"], v["pchembl_absent"]) for k, v in types.items()) + ".",
        "  So most of the potentiator and corrector literature that reports efficacy or percent activity (ACTIVITY, EMAX, %MAX and similar) has no pChEMBL value and lies outside the frozen filter; "
        "a \"could not test\" or \"borderline\" here reads as \"not enough pChEMBL-grade data\", not \"not enough data\".",
        "- Assays by type (among filtered activities): %s. Assay variant: %s." % (c["filtered_by_assay_type"], c["filtered_by_assay_variant"]),
        "- Rows flagged as potential duplicates: %d; validity comments: %s; relations among potency types: %s." % (c["potential_duplicate_rows"], c["data_validity_comment"], c["relation_among_potency_types"]),
        "",
        "## What this means for the parked test",
        "The parked proposal (revision 2) needs at least 10 held-out series, each with at least 20 compounds in one assay and at least 1 log of range, before it can run, "
        "and its interval method assumes that many series. The potentiator stratum reaches %d qualifying journal documents, below that floor, and the compounds in one document often share a scaffold, "
        "so real series (after structure clustering) could be fewer. Most activities are in assays of one mutant (F508del) or with no variant stated, so the data also mix channel variants. "
        "Lowering the floor to run anyway would make the interval statistics unreliable. These are observations; the decision to keep the test parked, drop it, or rescope it is the maintainer's." % s["potentiator"]["qualifying_publication_documents"],
        "",
        "## Not claimed",
        "Nothing about drug design, efficacy or people. ChEMBL potency comes from many labs, cell systems and assay formats; a count says how much data exist, not that they are comparable.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(L))


if __name__ == "__main__":
    main()
