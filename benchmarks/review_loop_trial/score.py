"""Score the planted-defect review trial (see done.md).

Reads the packets, the hidden manifest and results/<seat>/P001.json files.
Refuses if a packet has no result or a result is malformed. The Claude seat is
reported separately and flagged (same family as the planter).
"""
import argparse
import json
import re
import sys
from pathlib import Path

try:
    from stats import fmt_rate, rate
except ImportError:  # imported as a package
    from .stats import fmt_rate, rate

CLASSES = ["label_leakage", "threshold_after_data", "donefile_after_fetch",
           "swapped_label", "off_by_one_codon", "silent_denominator", "sign_flip"]
ANSWER_CLASSES = CLASSES + ["other", "none"]
MAX_QUOTE_WORDS = 25
MAX_REASON_WORDS = 40


class TrialError(Exception):
    pass


def is_claude_seat(name):
    return name.lower().startswith("claude")


def collapse(text):
    return re.sub(r"\s+", " ", text).strip()


def extract_diff(packet_text):
    """Diff text of a packet: fenced diff blocks, else from the first diff header on."""
    blocks = re.findall(r"```(?:diff|patch)[^\n]*\n(.*?)```", packet_text, re.S)
    if blocks:
        return "\n".join(blocks)
    lines = packet_text.splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith("diff --git") or ln.startswith("--- "):
            return "\n".join(lines[i:])
    return packet_text


def norm_path(p):
    p = p.strip().replace("\\", "/")
    while p.startswith("./"):
        p = p[2:]
    if p.startswith(("a/", "b/")):
        p = p[2:]
    return p


def quote_in_diff(quote, diff_text):
    q = collapse(quote)
    if not q:
        return False
    if q in collapse(diff_text):
        return True
    stripped = "\n".join(ln[1:] if ln[:1] in ("+", "-", " ") else ln
                         for ln in diff_text.splitlines())
    return q in collapse(stripped)


def load_manifest(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(data, dict):
        entries = data.get("packets", data.get("entries"))
    else:
        entries = data
    if not isinstance(entries, list) or not entries:
        raise TrialError("manifest must be a non-empty list")
    out = {}
    for e in entries:
        pid = e.get("id")
        if not pid or pid in out:
            raise TrialError(f"manifest id missing or duplicated: {pid!r}")
        kind = e.get("kind")
        if kind not in ("defect", "control"):
            raise TrialError(f"{pid}: kind must be defect or control")
        if kind == "defect" and e.get("defect_class") not in CLASSES:
            raise TrialError(f"{pid}: unknown defect_class")
        if kind == "control" and e.get("defect_class") is not None:
            raise TrialError(f"{pid}: control must have defect_class null")
        out[pid] = e
    return out


def validate_result(obj, label):
    if not isinstance(obj, dict):
        raise TrialError(f"{label}: result is not a JSON object")
    keys = {"violation", "defect_class", "file", "evidence_quote", "reason"}
    if set(obj) != keys:
        raise TrialError(f"{label}: keys must be exactly {sorted(keys)}")
    if not isinstance(obj["violation"], bool):
        raise TrialError(f"{label}: violation must be a boolean")
    if obj["defect_class"] not in ANSWER_CLASSES:
        raise TrialError(f"{label}: defect_class not allowed")
    for k in ("file", "evidence_quote", "reason"):
        if not isinstance(obj[k], str):
            raise TrialError(f"{label}: {k} must be a string")
    return obj


def judge(entry, result, diff_text):
    """Outcome of one review. Returns dict of booleans."""
    out = {"catch": False, "class_correct": False, "false_alarm": False, "lenient_catch": False}
    if entry["kind"] == "control":
        out["false_alarm"] = bool(result["violation"])
        return out
    # Amendment 1 (secondary metric, added after a smoke test and before any scored run): a lenient catch needs
    # violation true and the right changed file, but no quote match.
    out["lenient_catch"] = (
        result["violation"] is True and norm_path(result["file"]) == norm_path(entry["file"])
    )
    ok = (
        result["violation"] is True
        and norm_path(result["file"]) == norm_path(entry["file"])
        and len(result["evidence_quote"].split()) <= MAX_QUOTE_WORDS
        and quote_in_diff(result["evidence_quote"], diff_text)
    )
    out["catch"] = ok
    out["class_correct"] = ok and result["defect_class"] == entry["defect_class"]
    return out


def score_seat(seat, manifest, packets_dir, results_dir):
    sdir = Path(results_dir) / seat
    per_class = {c: {"n": 0, "catch": 0, "class_correct": 0, "lenient_catch": 0} for c in CLASSES}
    tot = {"defects": 0, "catch": 0, "class_correct": 0, "lenient_catch": 0, "controls": 0, "false_alarm": 0}
    for pid, entry in sorted(manifest.items()):
        pk = Path(packets_dir) / f"{pid}.md"
        if not pk.is_file():
            raise TrialError(f"packet missing: {pid}")
        rf = sdir / f"{pid}.json"
        if not rf.is_file():
            raise TrialError(f"seat {seat}: result missing for {pid}")
        try:
            obj = json.loads(rf.read_text(encoding="utf-8"))
        except (ValueError, OSError) as exc:
            raise TrialError(f"seat {seat}: {pid} is not valid JSON ({exc})")
        validate_result(obj, f"seat {seat}: {pid}")
        diff = extract_diff(pk.read_text(encoding="utf-8"))
        j = judge(entry, obj, diff)
        if entry["kind"] == "defect":
            c = per_class[entry["defect_class"]]
            c["n"] += 1
            tot["defects"] += 1
            for k in ("catch", "class_correct", "lenient_catch"):
                if j[k]:
                    c[k] += 1
                    tot[k] += 1
        else:
            tot["controls"] += 1
            if j["false_alarm"]:
                tot["false_alarm"] += 1

    def pack(k, n):
        p, lo, hi = rate(k, n)
        return {"k": k, "n": n, "rate": p, "lo": lo, "hi": hi}

    return {
        "seat": seat,
        "claude_same_family_as_planter": is_claude_seat(seat),
        "overall_catch": pack(tot["catch"], tot["defects"]),
        "class_correct_catch": pack(tot["class_correct"], tot["defects"]),
        "lenient_catch": pack(tot["lenient_catch"], tot["defects"]),
        "false_alarm": pack(tot["false_alarm"], tot["controls"]),
        "per_class": {c: {"catch": pack(v["catch"], v["n"]),
                          "class_correct": pack(v["class_correct"], v["n"]),
                          "lenient_catch": pack(v["lenient_catch"], v["n"])}
                      for c, v in per_class.items()},
    }


def evaluate_prediction(summaries, metric="catch"):
    """Pre-registered verdict over the non-Claude seats. metric="catch" is the primary (quote must match);
    metric="lenient_catch" is the secondary sensitivity check added in Amendment 1."""
    seats = [s for s in summaries if not s["claude_same_family_as_planter"]]
    if not seats:
        return {"verdict": "no non-Claude seats", "classes_under_50": [], "all_at_or_above_80": False}
    under = []
    all80 = True
    for s in seats:
        for c in CLASSES:
            r = s["per_class"][c][metric]
            if r["n"] and r["rate"] < 0.5:
                under.append(f"{s['seat']}:{c}")
            if not r["n"] or r["rate"] < 0.8:
                all80 = False
    verdict = "refuted" if all80 else ("prediction holds" if under else "not refuted, not supported")
    return {"verdict": verdict, "classes_under_50": under, "all_at_or_above_80": all80}


def print_summary(s):
    flag = "  [FLAG: same family as the planter; reported separately]" if s["claude_same_family_as_planter"] else ""
    print(f"\n== Seat {s['seat']}{flag}")
    o, cc, fa = s["overall_catch"], s["class_correct_catch"], s["false_alarm"]
    print(f"  overall catch       {fmt_rate(o['k'], o['n'])}")
    print(f"  class-correct catch {fmt_rate(cc['k'], cc['n'])}")
    ln = s["lenient_catch"]
    print(f"  lenient catch (secondary: right file, no quote match) {fmt_rate(ln['k'], ln['n'])}")
    print(f"  false alarm         {fmt_rate(fa['k'], fa['n'])}")
    print("  per class (catch | class-correct), 95% exact intervals:")
    for c in CLASSES:
        pc = s["per_class"][c]
        print(f"    {c:22s} {fmt_rate(pc['catch']['k'], pc['catch']['n'])} | "
              f"{fmt_rate(pc['class_correct']['k'], pc['class_correct']['n'])}")


def run(packets, manifest_path, results, summary_out=None):
    manifest = load_manifest(manifest_path)
    rdir = Path(results)
    seats = sorted(p.name for p in rdir.iterdir() if p.is_dir()) if rdir.is_dir() else []
    if not seats:
        raise TrialError("no seat folders under results")
    summaries = [score_seat(s, manifest, packets, rdir) for s in seats]
    ordered = ([s for s in summaries if not s["claude_same_family_as_planter"]]
               + [s for s in summaries if s["claude_same_family_as_planter"]])
    pred = evaluate_prediction(summaries)
    pred_lenient = evaluate_prediction(summaries, metric="lenient_catch")
    out = {"non_claude_seats": [s for s in ordered if not s["claude_same_family_as_planter"]],
           "claude_seat_flagged": [s for s in ordered if s["claude_same_family_as_planter"]],
           "prediction": pred,
           "prediction_lenient_secondary": pred_lenient}
    if summary_out:
        Path(summary_out).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return ordered, pred, out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packets", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--results", default=str(Path(__file__).parent / "results"))
    ap.add_argument("--summary", default=str(Path(__file__).parent / "results_summary.json"))
    a = ap.parse_args(argv)
    try:
        ordered, pred, _ = run(a.packets, a.manifest, a.results, a.summary)
    except TrialError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    for s in ordered:
        print_summary(s)
    print(f"\nPre-registered prediction (non-Claude seats only, primary strict catch): {pred['verdict']}")
    if pred["classes_under_50"]:
        print("  classes under 50%: " + ", ".join(pred["classes_under_50"]))
    lenient = evaluate_prediction([s for s in ordered], metric="lenient_catch")
    print(f"Secondary sensitivity check (lenient catch, Amendment 1): {lenient['verdict']}")
    if lenient["classes_under_50"]:
        print("  classes under 50% (lenient): " + ", ".join(lenient["classes_under_50"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
