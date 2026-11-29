"""Band classifier for CFTR ClinVar records (standard library only).

Implements benchmarks/gap_map_classifier/done.md and its addenda. Counts are of ClinVar
records, never people and never allele frequency.

Rule order follows done.md literally: the multi-term check on terms first; then the A rules
(term-based or whole-exon-notation), then B, then C. First band present in that order wins.
Terms that map to no band are ignored when another term or the notation maps (done.md rule 5
is last in the order, so a mapped rule wins before it is reached).
"""
import re

LAST_WINDOW_NT = 50
OK_CLASS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
OK_TYPES = {"single nucleotide variant", "deletion", "duplication", "insertion", "indel"}
# Addendum 2: explicit allow-list (the substring "criteria provided" also matched
# "no assertion criteria provided" and missed expert-panel and guideline statuses).
REVIEWED_STATUSES = {
    "criteria provided, single submitter",
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
}

# ---------------------------------------------------------------- transcript


def parse_genbank_exons(text):
    """Return (cds_start, cds_end, exons) from a RefSeq GenBank text. exons are
    (start, end) transcript coordinates, 1-based inclusive, in order."""
    exons = [(int(a), int(b)) for a, b in re.findall(r"^\s{5}exon\s+(\d+)\.\.(\d+)\s*$", text, re.M)]
    m = re.search(r"^\s{5}CDS\s+(\d+)\.\.(\d+)", text, re.M)
    if not m or not exons:
        raise ValueError("transcript text has no exon or CDS features")
    return int(m.group(1)), int(m.group(2)), exons


class Transcript:
    def __init__(self, cds_start, cds_end, exons):
        self.cds_start, self.cds_end, self.exons = cds_start, cds_end, exons
        self.offset = cds_start - 1  # c.1 is transcript position cds_start
        self.last_junction_c = exons[-2][1] - self.offset
        self.window_start_c = self.last_junction_c - LAST_WINDOW_NT + 1
        self.exon_last_c = {b - self.offset for _, b in exons[:-1]}   # last base of each exon but the last
        self.exon_first_c = {a - self.offset for a, _ in exons[1:]}   # first base of each exon but the first

    def check_parity(self):
        problems = []
        if len(self.exons) != 27:
            problems.append("exon count %d != 27" % len(self.exons))
        if (self.cds_start, self.cds_end) != (71, 4513):
            problems.append("CDS %d..%d != 71..4513" % (self.cds_start, self.cds_end))
        if self.last_junction_c != 4242:
            problems.append("last junction c.%d != c.4242" % self.last_junction_c)
        return problems


# ------------------------------------------------------------------ notation

_POS = r"(\*?-?\d+)([+-]\d+)?"
_RE_SIMPLE = re.compile(r"^c\.%s([ACGT]>[ACGT])$" % _POS)
_EVENTS = r"(delins|del|dup|ins|inv)"          # delins before del (addendum 2)
_RE_RANGE = re.compile(r"^c\.%s_%s%s" % (_POS, _POS, _EVENTS))
_RE_SINGLE_EVENT = re.compile(r"^c\.%s%s" % (_POS, _EVENTS))
# uncertain-endpoint deletion, e.g. c.(2988+1_2989-1)_(3468+1_3469-1)del (addendum 2):
# the certain part runs from the second token of the first bracket to the first of the second
_RE_UNCERTAIN = re.compile(r"^c\.\(%s_%s\)_\(%s_%s\)(del)$" % (_POS, _POS, _POS, _POS))


def _tpos(tr, base):
    if base.startswith("*"):
        return tr.cds_end + int(base[1:])
    n = int(base)
    return tr.cds_start + n - 1 if n > 0 else tr.cds_start + n


def parse_change(tr, cdna):
    """Return dict(start_base, start_off, end_base, end_off, kind, start_c) or None."""
    s = cdna.strip()
    m = _RE_UNCERTAIN.match(s)
    if m:
        _b1, _o1, b2, o2, b3, o3, _b4, _o4, kind = m.groups()
        b1, o1, b2, o2 = b2, o2, b3, o3   # certain deleted stretch: start=2nd token, end=3rd token
        kind = "del"
    else:
        m = _RE_RANGE.match(s)
        if m:
            b1, o1, b2, o2, kind = m.groups()
        else:
            m = _RE_SINGLE_EVENT.match(s)
            if m:
                b1, o1, kind = m.groups()
                b2, o2 = b1, o1
            else:
                m = _RE_SIMPLE.match(s)
                if not m:
                    return None
                b1, o1, _ = m.groups()
                b2, o2, kind = b1, o1, "snv"
    return {
        "start_base": b1, "start_off": int(o1) if o1 else 0,
        "end_base": b2, "end_off": int(o2) if o2 else 0,
        "kind": kind,
        "start_c": None if b1.startswith("*") else int(b1),
    }


def _key(tr, base, off):
    return (_tpos(tr, base), off)


def whole_exon_deletion(tr, ch):
    """None if not a whole-exon deletion; else (n_exons, coding_nt_removed)."""
    if ch["kind"] != "del" or ch["start_off"] == 0 or ch["end_off"] == 0:
        return None
    k1 = _key(tr, ch["start_base"], ch["start_off"])
    k2 = _key(tr, ch["end_base"], ch["end_off"])
    n, coding = 0, 0
    for a, b in tr.exons:
        if k1 <= (a, 0) and k2 >= (b, 0):
            n += 1
            lo, hi = max(a, tr.cds_start), min(b, tr.cds_end)
            if hi >= lo:
                coding += hi - lo + 1
    return (n, coding) if n else None


def boundary_check(tr, cdna):
    """Real transcript-coordinate check (addendum 2). For a canonical splice SNV (+1/+2 or -1/-2)
    the c. base number must be the last base of an exon (+) or the first base of an exon (-).
    Returns None if not applicable, else True/False."""
    m = re.match(r"^c\.(\d+)([+-])([12])[ACGT]>[ACGT]$", cdna)
    if not m:
        return None
    n = int(m.group(1))
    return (n in tr.exon_last_c) if m.group(2) == "+" else (n in tr.exon_first_c)


# ------------------------------------------------------------------- bands

A, B, C, U = "A", "B", "C", "unclassified"
ORDER = (A, B, C)


def _norm(term):
    return term.strip().lower().replace("_", " ")


def term_band(tr, term, ch):
    """Band of one consequence term, or None if the term maps to no band."""
    t = _norm(term)
    if t in ("nonsense", "frameshift variant", "frameshift"):
        if ch["start_base"].startswith("*"):
            return B                     # start in the 3' UTR is past the last junction
        if ch["start_c"] < 1:
            return None                  # starts in the 5' UTR: position rule does not apply
        return B if ch["start_c"] >= tr.window_start_c else A
    if t in ("splice donor variant", "splice acceptor variant"):
        return A
    if t in ("initiator codon variant", "stop lost"):
        return B
    if t == "intron variant":
        return B if 3 <= abs(ch["start_off"]) <= 8 else None
    if t in ("missense variant", "synonymous variant", "inframe deletion", "inframe insertion",
             "inframe indel", "inframe duplication"):
        return C
    return None


def classify(tr, cdna, terms, obj_type=""):
    """Return (band, reason). band is A, B, C or 'unclassified'."""
    ch = parse_change(tr, cdna) if cdna else None
    if ch is None:
        return U, "unparsable c. change"
    term_bands = {b for b in (term_band(tr, t, ch) for t in (terms or [])) if b}
    if len(term_bands) > 1:
        return U, "multi-term"
    cands, why = set(term_bands), []
    if term_bands:
        why.append("term")
    w = whole_exon_deletion(tr, ch)
    if w:
        n, coding = w
        cands.add(B if coding % 3 == 0 else A)
        why.append("whole-exon deletion (%d exons, %d coding nt)" % (n, coding))
    if not cands:
        return U, "no mapped term: " + (", ".join(sorted({_norm(t) for t in terms})) if terms else "none")
    return next(b for b in ORDER if b in cands), "+".join(why)


def in_window(tr, cdna):
    ch = parse_change(tr, cdna)
    if not ch or ch["start_off"] != 0:
        return False
    return ch["start_base"].startswith("*") or ch["start_c"] >= tr.window_start_c


# ---------------------------------------------------------------- inclusion


def get_cdna(rec, mode):
    """mode v1: frozen rule (NM_000492.4 in title and cdna_change starts with c.).
    mode v2 (addendum 1): any NM_000492.x title; cdna_change, else the title."""
    vs = (rec.get("variation_set") or [{}])[0]
    cdna = vs.get("cdna_change", "")
    title = rec.get("title", "")
    if mode == "v1":
        return cdna if "NM_000492.4" in title and cdna.startswith("c.") else ""
    if not re.search(r"NM_000492\.\d+", title):
        return ""
    if cdna.startswith("c."):
        return cdna
    m = re.search(r":(c\.\S+)", title)
    return m.group(1) if m else ""


def include(rec, mode):
    """Return (cdna, None) if included, else ("", reason)."""
    gc = rec.get("germline_classification", {})
    if gc.get("description") not in OK_CLASS:
        return "", "classification not P/LP: %s" % gc.get("description")
    cdna = get_cdna(rec, mode)
    if not cdna:
        return "", "no c. change on an NM_000492 transcript"
    if (rec.get("obj_type") or "").lower() not in OK_TYPES:
        return "", "object type: %s" % rec.get("obj_type")
    return cdna, None


def reviewed(rec):
    return (rec.get("germline_classification", {}).get("review_status") or "") in REVIEWED_STATUSES


def tally(rows):
    """Counts per band and unclassified reasons for a list of dict rows with 'band' and 'why'."""
    from collections import Counter
    c = Counter(x["band"] for x in rows)
    un = Counter(x["why"] for x in rows if x["band"] == U)
    return {"A": c[A], "B": c[B], "C": c[C], "unclassified": c[U],
            "unclassified_by_reason": dict(un.most_common()), "total": len(rows)}
