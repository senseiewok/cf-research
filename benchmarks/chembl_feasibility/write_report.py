"""Write results/RESULTS.md from results/counts.json (standard library only). Every number comes from the JSON."""
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def meaning_lines(d):
    s = d["strata"]
    best = d["largest_stratum_qualifying_publication_documents"]
    pot, cor, oth = (s[k]["qualifying_publication_documents"] for k in ("potentiator", "corrector", "other"))
    out = ["The parked proposal (revision 2, in the maintainer's scratch folder, not committed) ends its test as `could_not_test` when fewer than 10 held-out series qualify. "
           "In document terms the larger stratum reaches %d (potentiator %d, corrector %d), %s that floor of 10. Documents are only a screen for series: structure clustering "
           "can merge documents into fewer series or split one patent or deposition into many, so the true number of series could be lower or higher." % (
               best, pot, cor, "meeting" if best >= 10 else "below")]
    if oth > max(pot, cor):
        out.append("The keyword rule filed %d qualifying journal documents under \"other\", more than either stratum that can satisfy the reading; it may be sending activator or agonist assays "
                   "there. The rule is frozen; a corrected rule would be a labelled second look, not an edit." % oth)
    out.append("Among the filtered activities most are in assays of one variant (F508del) or with no variant stated, so the data mix channel variants. "
               "These are observations; whether to keep the test parked, drop it or rescope it is the maintainer's decision.")
    return out


def main():
    d = json.load(open(os.path.join(R, "counts.json"), encoding="utf8"))
    if d.get("status") != "complete":
        text = "# ChEMBL feasibility look\n\nThe look was **incomplete**: %s. No reading is given.\n" % d.get("reason")
        open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write(text)
        return
    global MEANING
    MEANING = meaning_lines(d)
    c, s = d["counts"], d["strata"]
    types = c["by_standard_type_pchembl"]
    docs = Counter(v["doc_type"] for v in d["documents"].values())
    big = sum(1 for a in c["assays"] if a["nodup"]["qualifies"])
    sized = sum(1 for a in c["assays"] if a["nodup"]["compounds"] >= 20)
    L = [
        "# ChEMBL feasibility look for CFTR potency data (count-only)",
        "",
        "ChEMBL release %s, target CHEMBL4051 (human CFTR), one complete look under `../done.md`. Counts, per-assay summaries (assay id, document id, stratum tag, number of compounds, range and spread) and per-document bibliographic rows (document id, type, journal, year, first author) only: "
        "no compound identifiers, structures or individual potency values were kept. Data: ChEMBL, CC BY-SA 3.0. Evidence tier T0 until a person outside the lab reads it; this is a feasibility record, not a result." % d["chembl_release"],
        "",
        "## Reading, as pre-registered: **%s**" % d["reading"].upper(),
        "The larger of the two strata that can satisfy the reading (potentiator, corrector) has **%d** qualifying journal documents; 10 are needed to proceed to a pre-registered test, "
        "and 5 to 9 is \"borderline\", for the maintainer to decide. A qualifying document is a journal article (not a patent or deposition) with at least one assay of at least 20 distinct "
        "parent compounds and a median-collapsed pChEMBL range of at least 1.0, after removing rows ChEMBL flags as potential duplicates. Stratum tags come from keywords in the assay description and are a heuristic." % d["largest_stratum_qualifying_publication_documents"],
        "",
        "| Stratum | Qualifying assays | of which spread (IQR) at least 0.5 | Qualifying assays if duplicates were kept | Qualifying journal documents | Distinct first authors | Qualifying patent or dataset documents (not counted) |",
        "|-|-|-|-|-|-|-|",
    ]
    for k in ("potentiator", "corrector", "inhibitor", "other", "no description"):
        v = s[k]
        L.append("| %s | %d | %d | %d | %d | %d | %d |" % (k, v["qualifying_assays"], v["qualifying_assays_with_iqr_at_least_0_5"], v["qualifying_assays_counting_duplicates"],
                                                      v["qualifying_publication_documents"], v["distinct_first_authors"], v["qualifying_non_publication_documents"]))
    L += [
        "",
        "Inhibitor, other and no-description assays are shown for information and cannot satisfy the reading.",
        "",
        "## What the data look like",
        "- %d activities on the target in all; %d pass the frozen filter (a pChEMBL value and relation \"=\"), in %d assays from %d documents (%s)." % (
            c["total_activities"], c["filtered_activities"], c["distinct_assays"], c["distinct_documents"], ", ".join("%d %s" % (v, k.lower()) for k, v in docs.most_common())),
        "- %d assays in all strata have at least 20 distinct parent compounds after duplicate removal; %d of them also span a range of at least 1.0, so the range rule screened %s out." % (
            sized, big, "none" if sized == big else str(sized - big)),
        "- By activity type, with a pChEMBL value present / absent: " + "; ".join("%s %d / %d" % (k, v["pchembl_present"], v["pchembl_absent"]) for k, v in types.items()) + ".",
        "  Records with no pChEMBL value (so outside the frozen filter) include " + ", ".join(
            "%s %d" % (k, v["pchembl_absent"]) for k, v in sorted(types.items(), key=lambda kv: -kv[1]["pchembl_absent"])[:6] if v["pchembl_absent"]) +
        ". This look did not examine which strata those records belong to, so it cannot say how much potentiator or corrector data lie outside the filter; "
        "a \"borderline\" or \"could not test\" here reads as \"not enough pChEMBL-grade data\", not \"not enough data\".",
        "- Assays by type (among filtered activities): %s. Assay variant: %s." % (c["filtered_by_assay_type"], c["filtered_by_assay_variant"]),
        "- Rows flagged as potential duplicates: %d; validity comments: %s; relations among potency types: %s." % (c["potential_duplicate_rows"], c["data_validity_comment"], c["relation_among_potency_types"]),
        "",
        "## What this means for the parked test",
        *MEANING,
        "",
        "## Not claimed",
        "Nothing about drug design, efficacy or people. ChEMBL potency comes from many labs, cell systems and assay formats; a count says how much data exist, not that they are comparable.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(L))


if __name__ == "__main__":
    main()
