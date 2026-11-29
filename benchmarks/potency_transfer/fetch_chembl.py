"""Fetch the ChEMBL data for the potency-transfer benchmark (standard library only).

Usage: python fetch_chembl.py --out <folder outside the repository>
Reuses the throttled client from the count look (one request per 1.2 seconds, three retries).
Writes raw_activities.json, documents.json and manifest.json (release, counts, SHA-256) into --out.
The raw files hold structures and potencies, so they are never written inside the repository.
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "chembl_feasibility"))
import count_look as cl  # noqa: E402


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    if "--out" not in sys.argv:
        sys.exit("give --out <folder outside the repository>")
    out = os.path.abspath(sys.argv[sys.argv.index("--out") + 1])
    repo_root = os.path.abspath(os.path.join(HERE, "..", ".."))
    if os.path.commonpath([out, repo_root]) == repo_root:
        sys.exit("refusing to write raw ChEMBL data inside the repository: " + out)
    os.makedirs(out, exist_ok=True)
    client = cl.Client()
    status = client.get(cl.BASE + "status.json")
    cl.check_target(client.get("%starget/%s.json" % (cl.BASE, cl.TARGET)))
    rows = cl.read_activities(client.get)
    ids = {r["document_chembl_id"] for r in rows if r.get("pchembl_value") not in (None, "") and r.get("standard_relation") == "="}
    docs = cl.read_documents(client.get, ids)
    with open(os.path.join(out, "raw_activities.json"), "w", encoding="utf8") as f:
        json.dump(rows, f)
    with open(os.path.join(out, "documents.json"), "w", encoding="utf8") as f:
        json.dump(docs, f)
    manifest = {"chembl_release": status.get("chembl_db_version"), "activities": len(rows), "documents": len(docs),
                "raw_activities_sha256": sha(os.path.join(out, "raw_activities.json")),
                "documents_sha256": sha(os.path.join(out, "documents.json")),
                "fetch_script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest()}
    with open(os.path.join(out, "manifest.json"), "w", encoding="utf8") as f:
        json.dump(manifest, f, indent=1)
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
