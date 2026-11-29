"""Throttled fetch of CFTR P/LP ClinVar summaries and the MANE transcript.

Standard library only. Writes raw files into out/ (git-ignored) and a manifest.
One request every 1.2 seconds or slower; up to 3 retries with doubling pauses.
No band is computed here.
"""
import hashlib
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import date

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TERM = 'CFTR[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig])'
AGENT = "cf-lab-research-client"
GAP = 1.2
BATCH = 100
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
_last = [0.0]


def get(endpoint, params):
    url = BASE + endpoint + "?" + urllib.parse.urlencode(params)
    pause = 2.0
    for attempt in range(4):
        wait = GAP - (time.time() - _last[0])
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": AGENT})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            if attempt == 3:
                raise SystemExit("stopping after 3 retries: %s" % e)
            print("retry in %.0fs after: %s" % (pause, e), file=sys.stderr)
            time.sleep(pause)
            pause *= 2


def main():
    os.makedirs(OUT, exist_ok=True)
    s = json.loads(get("esearch.fcgi", {"db": "clinvar", "term": TERM, "retmode": "json", "retmax": 5000}))
    ids = s["esearchresult"]["idlist"]
    count = int(s["esearchresult"]["count"])
    if len(ids) != count:
        raise SystemExit("count %d != ids %d; raise retmax" % (count, len(ids)))
    ids = sorted(ids, key=int)
    records = {}
    for i in range(0, len(ids), BATCH):
        chunk = ids[i:i + BATCH]
        d = json.loads(get("esummary.fcgi", {"db": "clinvar", "id": ",".join(chunk), "retmode": "json"}))
        for u in d["result"]["uids"]:
            records[u] = d["result"][u]
        print("fetched %d of %d" % (len(records), len(ids)), file=sys.stderr)
    tx = get("efetch.fcgi", {"db": "nuccore", "id": "NM_000492.4", "rettype": "gb", "retmode": "text"})
    with open(os.path.join(OUT, "clinvar_cftr_plp.json"), "w", encoding="utf8") as f:
        json.dump(records, f)
    with open(os.path.join(OUT, "NM_000492.4.gb"), "wb") as f:
        f.write(tx)
    manifest = {
        "fetched_on_local": date.today().isoformat(),
        "esearch_term": TERM,
        "uid_count": len(ids),
        "uid_list_sha256": hashlib.sha256(",".join(ids).encode()).hexdigest(),
        "transcript_sha256": hashlib.sha256(tx).hexdigest(),
        "fetch_script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
    }
    with open(os.path.join(OUT, "manifest.json"), "w", encoding="utf8") as f:
        json.dump(manifest, f, indent=2)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
