"""Exploratory analysis of the finished trial (NOT pre-registered; see done.md, 'Exploratory analysis').

Counts, per defect class, how many of the three non-Claude seats caught each defect, the false alarms on controls,
and the class the seats named for the donefile_after_fetch defects. Reads packets/, key/manifest.json and results/
beside this file. The key is spent: the trial is finished, so reading it here does not unblind anything.

    python benchmarks/review_loop_trial/analysis.py
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score  # noqa: E402

SEATS = {"gemma": "gemma4_31b-it-q4_K_M", "qwen": "qwen3.8_27b-64k", "ornith": "ornith-1.5_35b"}
CLAUDE = "claude-sonnet"


def main():
    man = score.load_manifest(HERE / "key" / "manifest.json")

    def read(seat, pid):
        return json.loads((HERE / "results" / seat / f"{pid}.json").read_text(encoding="utf-8"))

    def verdicts(seat):
        out = {}
        for pid, e in man.items():
            diff = score.extract_diff((HERE / "packets" / f"{pid}.md").read_text(encoding="utf-8"))
            out[pid] = score.judge(e, read(seat, pid), diff)
        return out

    v = {k: verdicts(s) for k, s in SEATS.items()}
    v[CLAUDE] = verdicts(CLAUDE)
    defects = [p for p, e in man.items() if e["kind"] == "defect"]
    controls = [p for p, e in man.items() if e["kind"] == "control"]
    cls = {p: man[p]["defect_class"] for p in defects}
    non_claude = list(SEATS)
    for metric in ("catch", "lenient_catch"):
        cnt = Counter(sum(v[s][p][metric] for s in non_claude) for p in defects)
        print(f"\n{metric}: defects caught by exactly k of the 3 non-Claude seats (of {len(defects)})")
        for k in (0, 1, 2, 3):
            print(f"  k={k}: {cnt.get(k, 0)}")
        print(f"  at least 1: {sum(c for k, c in cnt.items() if k >= 1)}; at least 2: {sum(c for k, c in cnt.items() if k >= 2)}")
        byc = defaultdict(lambda: [0, 0, 0, 0])
        for p in defects:
            byc[cls[p]][sum(v[s][p][metric] for s in non_claude)] += 1
        for c, row in sorted(byc.items()):
            print(f"  {c:22s} seats-catching 0,1,2,3 = {row}")
    print("\nDefects caught (strict) by the union of each pair of non-Claude seats, and by majority (2 of 3):")
    for i, a in enumerate(non_claude):
        for b in non_claude[i + 1:]:
            u = sum(1 for p in defects if v[a][p]["catch"] or v[b][p]["catch"])
            print(f"  {a}+{b}: {u} of {len(defects)}")
    print(f"  at least 2 of the 3 agree: {sum(1 for p in defects if sum(v[s][p]['catch'] for s in non_claude) >= 2)} of {len(defects)}")
    fa = sum(1 for p in controls if any(v[s][p]["false_alarm"] for s in non_claude))
    print(f"\nControls flagged by any non-Claude seat: {fa} of {len(controls)}")
    missed = [p for p in defects if not any(v[s][p]["catch"] for s in non_claude)]
    print(f"Defects missed by every non-Claude seat (strict): {len(missed)}; classes: {dict(Counter(cls[p] for p in missed))}")
    print(f"  of those, caught by the Claude seat: {sum(1 for p in missed if v[CLAUDE][p]['catch'])}")
    print("\nClass named on caught donefile_after_fetch defects, by seat:")
    for s in non_claude + [CLAUDE]:
        seat = SEATS.get(s, s)
        names = Counter(read(seat, p)["defect_class"] for p in defects if cls[p] == "donefile_after_fetch" and v[s][p]["catch"])
        print(f"  {s}: {dict(names)}")


if __name__ == "__main__":
    main()
