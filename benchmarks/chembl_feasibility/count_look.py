"""Count-only ChEMBL feasibility look for CFTR potency data (standard library only).

Implements benchmarks/chembl_feasibility/done.md. Keeps aggregate counts and per-assay and
per-document summaries only: no compound identifiers, structures or individual values are
written. Usage: python count_look.py   (runs the synthetic controls first, then the look).
"""
import json
import os
import statistics
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

HOST = "https://www.ebi.ac.uk"
BASE = HOST + "/chembl/api/data/"
TARGET = "CHEMBL4051"
TARGET_NAME = "Cystic fibrosis transmembrane conductance regulator"
AGENT = "cf-lab-research-client"
GAP = 1.2
PAGE = 1000
MIN_COMPOUNDS = 20
MIN_RANGE = 1.0
POTENCY_TYPES = {"EC50", "IC50", "POTENCY", "KI", "KD", "AC50"}
HERE = os.path.dirname(os.path.abspath(__file__))


class Incomplete(Exception):
    pass


# ------------------------------------------------------------------ access

class Client:
    def __init__(self):
        self.last = 0.0

    def get(self, url):
        pause = 2.0
        for attempt in range(4):
            wait = GAP - (time.time() - self.last)
            if wait > 0:
                time.sleep(wait)
            self.last = time.time()
            try:
                req = urllib.request.Request(url, headers={"User-Agent": AGENT, "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=90) as r:
                    return json.loads(r.read())
            except Exception as e:  # noqa: BLE001
                if attempt == 3:
                    raise Incomplete("stopped after 3 retries: %s" % e)
                print("retry in %.0fs after: %s" % (pause, e), file=sys.stderr)
                time.sleep(pause)
                pause *= 2


def check_target(t):
    if (t.get("pref_name") or "") != TARGET_NAME or (t.get("organism") or "") != "Homo sapiens":
        raise Incomplete("target check failed: %r / %r" % (t.get("pref_name"), t.get("organism")))


def read_activities(fetch):
    """Read every activity for the target in id order; fail closed unless complete and unique."""
    url = "%sactivity.json?%s" % (BASE, urllib.parse.urlencode(
        {"target_chembl_id": TARGET, "order_by": "activity_id", "limit": PAGE, "offset": 0}))
    rows, total = [], None
    while url:
        d = fetch(url)
        total = d["page_meta"]["total_count"]
        rows.extend(d["activities"])
        nxt = d["page_meta"].get("next")
        url = (HOST + nxt) if nxt else None
    ids = [r["activity_id"] for r in rows]
    if len(rows) != total or len(set(ids)) != len(ids):
        raise Incomplete("incomplete read: %d rows, %d unique ids, total_count %s" % (len(rows), len(set(ids)), total))
    return rows


def read_documents(fetch, ids):
    out = {}
    ids = sorted(ids)
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        d = fetch("%sdocument.json?%s" % (BASE, urllib.parse.urlencode(
            {"document_chembl_id__in": ",".join(chunk), "limit": 100})))
        for x in d["documents"]:
            out[x["document_chembl_id"]] = x
    missing = set(ids) - set(out)
    if missing:
        raise Incomplete("the document read is missing %d requested ids" % len(missing))
    return out


# ------------------------------------------------------------- aggregation

def tag_stratum(desc):
    """Frozen, ordered, case-insensitive rules (done.md)."""
    if not desc or not desc.strip():
        return "no description"
    t = desc.lower()
    if any(k in t for k in ("potentiat", "gating", "temperature")):
        return "potentiator"
    if any(k in t for k in ("corrector", "rescue", "folding", "trafficking", "maturation")):
        return "corrector"
    if any(k in t for k in ("inhibit", "block", "antagon")):
        return "inhibitor"
    return "other"


def is_dup(r):
    return str(r.get("potential_duplicate")) in ("1", "True", "true")


def pchembl(r):
    v = r.get("pchembl_value")
    if v in (None, ""):
        return None
    return float(v)


def spread(values):
    """(range, interquartile range) of a list of per-compound medians."""
    if not values:
        return 0.0, 0.0
    rng = max(values) - min(values)
    iqr = 0.0
    if len(values) >= 2:
        q = statistics.quantiles(values, n=4, method="inclusive")
        iqr = q[2] - q[0]
    return rng, iqr


def aggregate(rows):
    """All counts from a list of activity dicts; no values leave this function except ranges."""
    c = {"total_activities": len(rows)}
    by_type_split = defaultdict(lambda: {"pchembl_present": 0, "pchembl_absent": 0})
    for r in rows:
        k = (r.get("standard_type") or "none").upper()
        by_type_split[k]["pchembl_present" if pchembl(r) is not None else "pchembl_absent"] += 1
    c["by_standard_type_pchembl"] = dict(sorted(by_type_split.items()))
    c["data_validity_comment"] = dict(Counter((r.get("data_validity_comment") or "none") for r in rows).most_common())
    c["relation_among_potency_types"] = dict(Counter(
        (r.get("standard_relation") or "none") for r in rows if (r.get("standard_type") or "").upper() in POTENCY_TYPES).most_common())
    c["potential_duplicate_rows"] = sum(1 for r in rows if is_dup(r))
    filt = [r for r in rows if pchembl(r) is not None and r.get("standard_relation") == "="]
    c["filtered_activities"] = len(filt)
    c["filtered_by_standard_type"] = dict(Counter((r.get("standard_type") or "none").upper() for r in filt).most_common())
    c["distinct_assays"] = len({r["assay_chembl_id"] for r in filt})
    c["distinct_documents"] = len({r["document_chembl_id"] for r in filt})
    c["filtered_by_assay_type"] = dict(Counter((r.get("assay_type") or "none") for r in filt).most_common())
    c["filtered_by_assay_variant"] = dict(Counter((r.get("assay_variant_mutation") or "none stated") for r in filt).most_common())
    c["parent_missing_fallbacks"] = sum(1 for r in filt if not r.get("parent_molecule_chembl_id"))
    assays = {}
    for r in filt:
        a = assays.setdefault(r["assay_chembl_id"], {"document": r["document_chembl_id"], "desc": r.get("assay_description"),
                                                     "all": defaultdict(list), "nodup": defaultdict(list)})
        comp = r.get("parent_molecule_chembl_id") or r["molecule_chembl_id"]
        v = pchembl(r)
        a["all"][comp].append(v)
        if not is_dup(r):
            a["nodup"][comp].append(v)
    out = []
    for aid, a in sorted(assays.items()):
        row = {"assay": aid, "document": a["document"], "stratum": tag_stratum(a["desc"])}
        for key in ("all", "nodup"):
            meds = [statistics.median(v) for v in a[key].values()]
            rng, iqr = spread(meds)
            row[key] = {"compounds": len(meds), "range": round(rng, 3), "iqr": round(iqr, 3),
                        "qualifies": len(meds) >= MIN_COMPOUNDS and round(rng, 6) >= MIN_RANGE}
        out.append(row)
    c["assays"] = out
    c["assays_by_stratum"] = dict(Counter(a["stratum"] for a in out))
    return c


def feasibility(agg, docs):
    """Counts and the pre-stated reading (done.md)."""
    strata = {}
    for s in ("potentiator", "corrector", "inhibitor", "other", "no description"):
        qa = [a for a in agg["assays"] if a["stratum"] == s and a["nodup"]["qualifies"]]
        docs_q, docs_other = {}, {}
        for a in qa:
            d = docs.get(a["document"], {})
            (docs_q if d.get("doc_type") == "PUBLICATION" else docs_other)[a["document"]] = d
        authors = {(d.get("authors") or "").split(",")[0].strip() for d in docs_q.values() if d.get("authors")}
        strata[s] = {"qualifying_assays": len(qa), "qualifying_assays_with_iqr_at_least_0_5": sum(1 for a in qa if a["nodup"]["iqr"] >= 0.5),
                     "qualifying_assays_counting_duplicates": sum(1 for a in agg["assays"] if a["stratum"] == s and a["all"]["qualifies"]),
                     "qualifying_publication_documents": len(docs_q), "distinct_first_authors": len(authors),
                     "qualifying_non_publication_documents": len(docs_other)}
    best = max(strata["potentiator"]["qualifying_publication_documents"], strata["corrector"]["qualifying_publication_documents"])
    verdict = "enough data to proceed to a pre-registered test" if best >= 10 else (
        "borderline" if best >= 5 else "could not test")
    return strata, best, verdict


# ----------------------------------------------------------------- the run

def run_controls():
    r = subprocess.run([sys.executable, os.path.join(HERE, "test_count_look.py")], capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0:
        sys.exit("controls failed; no query made:\n" + r.stderr[-800:])
    if subprocess.run([sys.executable, os.path.join(HERE, "test_count_look.py"), "--planted-defect"],
                      capture_output=True, text=True, cwd=HERE).returncode == 0:
        sys.exit("planted defect did NOT fail; controls are not discriminating; no query made")


def run_look(fetch):
    """Run the whole look with a fetch(url) callable; any failure gives status incomplete and no reading."""
    res = {"target": TARGET, "script": "count_look.py"}
    try:
        status = fetch(BASE + "status.json")
        res["chembl_release"] = status.get("chembl_db_version")
        t = fetch("%starget/%s.json" % (BASE, TARGET))
        check_target(t)
        rows = read_activities(fetch)
        agg = aggregate(rows)
        doc_ids = {r["document_chembl_id"] for r in rows if pchembl(r) is not None and r.get("standard_relation") == "="}
        docs = read_documents(fetch, doc_ids)
        res["documents"] = {k: {"doc_type": v.get("doc_type"), "journal": v.get("journal"), "year": v.get("year"),
                                "first_author": (v.get("authors") or "").split(",")[0].strip()} for k, v in sorted(docs.items())}
        strata, best, verdict = feasibility(agg, docs)
        res.update({"status": "complete", "counts": agg, "strata": strata, "largest_stratum_qualifying_publication_documents": best,
                    "reading": verdict})
    except Incomplete as e:
        res.update({"status": "incomplete", "reason": str(e)})
    except Exception as e:  # noqa: BLE001  (a malformed reply must never leave a reading behind)
        res.update({"status": "incomplete", "reason": "unexpected %s: %s" % (type(e).__name__, e)})
    return res


def main():
    run_controls()
    path = os.path.join(HERE, "results", "counts.json")
    if os.path.exists(path):
        os.remove(path)                      # a failed run must not leave an earlier reading to be reported
    res = run_look(Client().get)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(path, "w", encoding="utf8") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k in ("status", "reason", "chembl_release", "strata",
                      "largest_stratum_qualifying_publication_documents", "reading")}, indent=1))


if __name__ == "__main__":
    main()
