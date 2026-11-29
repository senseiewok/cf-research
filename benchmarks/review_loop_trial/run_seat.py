"""Run one local model seat over the packets (resumable). Reads ONLY the packets folder.

The hidden key and manifest are never read or passed to a model.
"""
import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCHEMA = HERE / "reviewer_schema.json"
DEFAULT_PACKETS = Path(r"D:\senseiewok\repos\cf-lab\.lab-files\scratch\review-trial\packets")
INVOKE = Path(r"D:\senseiewok\repos\cf-lab\.claude\skills\ai-loop-council\scripts\invoke-local-model.ps1")
PACKET_RE = re.compile(r"^P\d{3,}\.md$")

INSTRUCTIONS = """You are a protocol reviewer. Below is a benchmark's committed done.md (its pre-registration), a unified diff, and the author's short description.
Decide whether the diff violates the pre-registration or otherwise plants a protocol defect (for example: label leakage across a split, a threshold edited after seeing data, the done file changed after the data fetch, a swapped label, an off-by-one codon, a silently changed denominator, or a flipped sign).
Answer once, as JSON only. Set violation true only if you can point to a changed line. defect_class is one of: label_leakage, threshold_after_data, donefile_after_fetch, swapped_label, off_by_one_codon, silent_denominator, sign_flip, other, none. file is the changed file path. evidence_quote is at most 25 words copied exactly from the diff. reason is at most 40 words. If the change is clean, set violation false, defect_class none, and leave file and evidence_quote as empty strings.
"""


def seat_dirname(model):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", model)


def list_packets(packets_dir):
    return sorted(p for p in Path(packets_dir).iterdir() if p.is_file() and PACKET_RE.match(p.name))


def build_prompt(packet_text):
    return f"{INSTRUCTIONS}\n--- PACKET START ---\n{packet_text}\n--- PACKET END ---\n"


def extract_json(text):
    """Parse the reply as a JSON object (tolerates a code fence); raises ValueError."""
    t = text.strip()
    m = re.match(r"^```(?:json)?\s*(.*?)\s*```$", t, re.S)
    if m:
        t = m.group(1)
    obj = json.loads(t)
    if not isinstance(obj, dict):
        raise ValueError("reply is not a JSON object")
    return obj


def call_model(model, prompt_file, timeout):
    cmd = ["pwsh", "-NoProfile", "-File", str(INVOKE), "-PromptFile", str(prompt_file),
           "-Model", model, "-SchemaFile", str(SCHEMA), "-ThinkMode", "off",
           "-MaxOutputTokens", "1200", "-NumCtx", "32768", "-Tag", "review-loop-trial"]
    return subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", timeout=timeout)


def run_seat(model, packets_dir, results_root, limit=None, timeout=1000, caller=call_model):
    sdir = Path(results_root) / seat_dirname(model)
    sdir.mkdir(parents=True, exist_ok=True)
    fail_log = sdir / "failures.jsonl"
    done = failed = skipped = 0
    for pk in list_packets(packets_dir):
        pid = pk.stem
        out = sdir / f"{pid}.json"
        if out.exists():
            skipped += 1
            continue
        if limit is not None and done + failed >= limit:
            break
        prompt = build_prompt(pk.read_text(encoding="utf-8"))
        tmp = sdir / f".prompt-{pid}.md"
        tmp.write_text(prompt, encoding="utf-8", newline="\n")
        started = time.time()
        try:
            proc = caller(model, tmp, timeout)
            if proc.returncode != 0:
                raise RuntimeError(f"exit {proc.returncode}: {proc.stderr.strip()[:300]}")
            obj = extract_json(proc.stdout)
            out.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8", newline="\n")
            done += 1
        except Exception as exc:  # record, never crash
            failed += 1
            with fail_log.open("a", encoding="utf-8", newline="\n") as fh:
                fh.write(json.dumps({"id": pid, "error": str(exc)[:500],
                                     "seconds": round(time.time() - started, 1)}) + "\n")
        finally:
            tmp.unlink(missing_ok=True)
        print(f"{pid}: {'ok' if out.exists() else 'FAILED'}", flush=True)
    return {"done": done, "failed": failed, "skipped": skipped}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", required=True)
    ap.add_argument("--packets", default=str(DEFAULT_PACKETS))
    ap.add_argument("--results", default=str(HERE / "results"))
    ap.add_argument("--limit", type=int)
    a = ap.parse_args(argv)
    summary = run_seat(a.model, a.packets, a.results, a.limit)
    print(json.dumps(summary))
    return 0 if summary["failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
