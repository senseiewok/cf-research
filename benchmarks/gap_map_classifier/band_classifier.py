"""Band classifier for CFTR ClinVar records (standard library only).

Implements benchmarks/gap_map_classifier/done.md. Counts are of ClinVar records,
never people and never allele frequency.

Implementation notes (before any count was produced):
- A deletion whose two ends are both intronic and that removes whole exons is
  banded from the c. notation (done.md rule 2 bullet 3 and rule 3 bullet 4), before the
  consequence terms are read, because ClinVar's terms for large deletions are unreliable.
- Terms that map to no band are ignored when at least one term maps; when no term
  maps, the record is unclassified and counted by its terms.
"""
import re

LAST_WINDOW_NT = 50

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
        # c. numbering: c.1 is transcript position cds_start
        self.offset = cds_start - 1
        self.last_junction_c = exons[-2][1] - self.offset  # last base of penultimate exon, c.
        self.window_start_c = self.last_junction_c - LAST_WINDOW_NT + 1

    def check_parity(self):
        """Stop the run if the transcript is not the expected NM_000492.4 shape."""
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
_RE_RANGE = re.compile(r"^c\.%s_%s(del|dup|ins|delins|inv)" % (_POS, _POS))
_RE_SINGLE_EVENT = re.compile(r"^c\.%s(del|dup|ins|delins)" % _POS)


def _tpos(tr, base):
    """Transcript coordinate of a c. base token (no offset)."""
    if base.startswith("*"):
        return tr.cds_end + int(base[1:])
    n = int(base)
    return tr.cds_start + n - 1 if n > 0 else tr.cds_start + n  # c.-1 -> cds_start-1


def parse_change(tr, cdna):
    """Return dict(start_c, start_off, end_c, end_off, kind) or None.
    start_c is the c. base number (int, 3' UTR as None) and *_off the intronic offset."""
    s = cdna.strip()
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


# ------------------------------------------------------------------- bands

A, B, C, U = "A", "B", "C", "unclassified"


def _norm(term):
    return term.strip().lower().replace("_", " ")


def term_band(tr, term, ch):
    """Band of one consequence term, or None if the term maps to no band."""
    t = _norm(term)
    pos = ch["start_c"] if ch else None
    if t in ("nonsense", "frameshift variant", "frameshift"):
        if pos is None:
            return None
        return B if pos >= tr.window_start_c else A
    if t in ("splice donor variant", "splice acceptor variant"):
        return A
    if t in ("initiator codon variant", "stop lost"):
        return B
    if t == "intron variant" and ch:
        off = ch["start_off"]
        if 3 <= abs(off) <= 8:
            return B
        return None
    if t in ("missense variant", "synonymous variant", "inframe deletion", "inframe insertion",
             "inframe indel", "inframe duplication", "inframe variant"):
        return C
    return None


def classify(tr, cdna, terms, obj_type=""):
    """Return (band, reason). band is A, B, C or 'unclassified'."""
    ch = parse_change(tr, cdna) if cdna else None
    if ch is None:
        return U, "unparsable c. change"
    if "del" in ch["kind"] and ch["kind"] == "del":
        w = whole_exon_deletion(tr, ch)
        if w:
            n, coding = w
            return (B if coding % 3 == 0 else A), "whole-exon deletion (%d exons, %d coding nt)" % (n, coding)
    bands = set()
    for t in terms or []:
        b = term_band(tr, t, ch)
        if b:
            bands.add(b)
    if len(bands) > 1:
        return U, "multi-term"
    if len(bands) == 1:
        return next(iter(bands)), "term"
    return U, "no mapped term: " + (", ".join(sorted({_norm(t) for t in terms})) if terms else "none")


def in_window(tr, cdna):
    ch = parse_change(tr, cdna)
    return bool(ch and ch["start_c"] is not None and ch["start_off"] == 0 and ch["start_c"] >= tr.window_start_c)
