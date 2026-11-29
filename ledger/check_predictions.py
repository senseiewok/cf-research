#!/usr/bin/env python3
"""Validator for ledger/predictions.jsonl, the stated prediction ledger of Sensei Ewok's CF Lab.

Enforces the Discovery Protocol (docs/lab-focus-2026-11-14.md) and T-0910 schema:
1. Each line is a valid JSON object representing one stated prediction.
2. Required fields and types:
   - id: unique identifier string matching ^PRED-\\d{4}$
   - date: ISO date string YYYY-MM-DD
   - prediction: one sentence string stating the prediction
   - refutation_observation: string describing the observation that would refute it
   - prior_art_dois: list of DOI strings (e.g. 10.xxxx/...)
   - standard_method: string naming the standard method it must match or beat
   - measured_public_data: string, either 'none' or an admitted catalog source id from sources/catalog.yaml
   - outcome: string, strictly one of: 'supported', 'refuted', 'could_not_test', 'open'
   - checked_by_outside_reader: boolean (True or False)
3. Invariants:
   - No duplicate prediction IDs.
   - At most one prediction may have outcome == 'open' at any time.
   - If outcome == 'supported' and not checked_by_outside_reader, warning/error that outside reader
     check is required before publication as a result.
   - No unknown top-level fields.

Validator v2 (T-0962), who checked, what data was reused, an interval on every gating statistic:
4. v2 rules, one per line of evidence:
   - A 'supported' entry needs reader_kind in {model_same_family, model_cross_family, human_outside}.
   - checked_by_outside_reader may be true only with reader_kind 'human_outside' AND a
     reader_locator that is an external http(s) URL, DOI or issue reference (a bare name is rejected).
     The maintainer is not an outside reader: an outside reader is a person outside the lab.
   - An entry that reuses an evaluation set (shared evaluation_set_id, the same 'N-variant' split named
     in the prediction text, or a prediction that cites an earlier PRED id) needs data_family (string)
     and look_count (integer >= 1).
   - A 'supported' or 'refuted' verdict whose prediction states a threshold needs an interval on the
     gating statistic: interval_low, interval_high (numbers, low <= high) and interval_method
     (e.g. 'DeLong', 'exact permutation', 'exact binomial').
5. History is never edited. Legacy rows are frozen BY ID (PRED-0001..PRED-0018) and PINNED BY
   HASH: lines 1-18 must exist, in order, with the recorded SHA-256 of each raw line; any difference
   (edit, deletion, reorder) is an ERROR, whatever --strict says. Their v2 RULE violations are
   WARNINGS by default and ERRORS under --strict. Every other id is a v2 row and must pass,
   whatever its date field says (backdating does not buy legacy treatment). A non-string id is an error.
6. Retro-fit is by appended amendment lines only, {"amendment_of": "PRED-00XX", "amendment_date": ...}.
   An amendment may carry reader_kind (also 'unknown'), reader_locator, outside_reader_status
   ('not_yet_human' or 'human_outside_confirmed'), data_family, look_count, evaluation_set_id,
   interval_low, interval_high, interval_method and amendment_note. It may not carry any field of the
   original row (id, date, prediction, outcome, checked_by_outside_reader, notes, ...) and it never
   changes a verdict. outside_reader_status 'not_yet_human' supersedes the legacy boolean for the v2
   reader rule on LEGACY rows only; an amendment carrying it against a v2 row is an error.
   After EVERY amendment the merged effective record is re-validated. Applied to rows, amendments
   and merged records alike: reader_kind is 'human_outside' if and only if the status is
   'human_outside_confirmed', and whenever the effective reader_kind is 'human_outside' the effective
   reader_locator must be an http(s) URL, a DOI (10.xxxx/...) or an issue ref 'owner/repo#123', must not
   contain a model or lab-codename word (whole word, any case, anywhere in the string; a URL whose
   slug has such a word is rejected, an accepted trade-off) and must not point into the lab's own
   organisation (github owner 'senseiewok', or the lab's own sites). Once a confirmation exists, a
   later amendment may change reader_locator, reader_kind or outside_reader_status only if it is
   itself a fully valid confirmation.
   'model_family_unstated' records a model reader whose authoring family the notes do not give.

WHAT THIS CHECKER CANNOT DO: it validates FORM only. No code can prove that a locator names a
person, or that the person is human or outside the lab. A human-reader claim must be added through a
pull request that the maintainer approves; the checker only refuses the forms a model reviewer would
most easily slip through.

MEANING CHANGE, HUMAN APPROVAL REQUIRED: before v2, 'checked_by_outside_reader: true' was satisfied by
a blind model reviewer. Under v2 only a named human outside the lab counts. This redefinition of the
reader field must be approved by the human maintainer; until then the amendments in predictions.jsonl
mark every supported entry 'not_yet_human'.

Exit codes:
  0: all predictions valid (warnings allowed unless --strict)
  1: validation errors found
  2: usage / missing file error
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from urllib.parse import urlparse
from typing import Any, Dict, List, Optional, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent

ALLOWED_OUTCOMES: Set[str] = {"supported", "refuted", "could_not_test", "open"}
REQUIRED_FIELDS: Tuple[str, ...] = (
    "id",
    "date",
    "prediction",
    "refutation_observation",
    "prior_art_dois",
    "standard_method",
    "measured_public_data",
    "outcome",
    "checked_by_outside_reader",
)
HISTORY_OPTIONAL_FIELDS: Set[str] = {"notes", "data_request_plan", "catalog_sources_searched"}
V2_FIELDS: Set[str] = {
    "reader_kind",
    "reader_locator",
    "data_family",
    "look_count",
    "evaluation_set_id",
    "interval_low",
    "interval_high",
    "interval_method",
}
OPTIONAL_FIELDS: Set[str] = HISTORY_OPTIONAL_FIELDS | V2_FIELDS
ALL_FIELDS: Set[str] = set(REQUIRED_FIELDS) | OPTIONAL_FIELDS

# Legacy set frozen BY ID: PRED-0001..PRED-0018 predate v2. Any other id is v2, whatever its date field says.
LEGACY_IDS: Set[str] = {f"PRED-{n:04d}" for n in range(1, 19)}
# SHA-256 of each raw line (no line ending) of predictions.jsonl lines 1-18, as committed in git HEAD
# when the pin was made. Any difference in those lines is an error: history is never edited.
LEGACY_LINE_SHA256: Tuple[str, ...] = (
    "59a681d183878015193e1d1de64bb64ea9fb4d2e4f01bf2d4a49828ddd8e6ab6",
    "c0b4a9e215a0cb036379da3c0ad5f186df796ba5de5f5cd86928b67024bfa4fb",
    "ffa7871e57259793c97467ce227d9d35ea53a383d28228f80349f7d411c058cb",
    "acefd355fbb4efb8608e0153474e01dfcb9171e3e42d5f3784a97d4d60ac182d",
    "e8448f493bc41c0908bbd7a0afffa6016544a18034aec2e4bc9ca2fd557bc61e",
    "54f005d334a85902b9f73021f6233a178f3fa22abe4025e5fff9a759d412ae0a",
    "8f34f7e0116601e8284044f1cf0853a876926e551ec3c0747b66ab9bb0f6ee0c",
    "badbb0b983d08e1cee59d8606caac2e5901d738d2428ba012a8ce5042b53f04b",
    "84acfccec94d1610e71566a5d93d26d128710c1523bf32b0742b4d8ed7477b0c",
    "b97531732526449fea4746a354678a0b945231092b35e9b302463972bc3fec78",
    "e76197cc02d7146acda6b5f26d250c1119d9a13639f2274cbb7ebfd6ef41fbfc",
    "6d3add7908bd6910fd51fa92a8518b5491ae9ea2fe8e18656d04cc2e02867f7b",
    "854b6931f86d2dcdc0712de8294083a0e59bf635bb7a479b2c954c7f635411a0",
    "2936aac57ce18e9ddfe3f25b9f39c767a7500fb4451adb10477bb620fd4b0bb4",
    "8a41058bbb0c2231292e5f9aff606af32350ffee5fa1ff92b9782c101e9be730",
    "572bd404dc44363207b5ebdf93efb3519e29b44ffb669865c5ad22edd5f4c970",
    "d9fb1e11a474e91a2f7994e452392bd8153d6ce717efe7998385fdbfda5fb8f3",
    "b52bc286dd5913a8a85bbb1b5b1695a9065ba975a4fd299f94581223eb440caa",
)
READER_KINDS: Set[str] = {"model_same_family", "model_cross_family", "model_family_unstated", "human_outside"}
AMENDMENT_READER_KINDS: Set[str] = READER_KINDS | {"unknown"}
OUTSIDE_STATUSES: Set[str] = {"not_yet_human", "human_outside_confirmed"}
# Fields of the original row: an amendment may never carry them (history is never edited).
HISTORY_FIELDS: Set[str] = set(REQUIRED_FIELDS) | HISTORY_OPTIONAL_FIELDS
AMENDMENT_FIELDS: Set[str] = (V2_FIELDS - {"reader_kind"}) | {
    "amendment_of",
    "amendment_date",
    "amendment_note",
    "reader_kind",
    "outside_reader_status",
}
# A threshold is a comparison symbol or phrase followed by a number. '->' and '=>' arrows are not comparisons.
THRESHOLD_PATTERN = re.compile(
    r"(>=|<=|≥|≤|(?<![-=])[<>]|\bat least\b|\bat most\b|\bexceeds?\b)\s*\.?\d", re.IGNORECASE
)
SPLIT_PATTERN = re.compile(r"\b(\d+)-variant\b")
# Accepted reader_locator forms for 'human_outside_confirmed' (documented in ledger/README.md):
#   URL (http/https), DOI (10.xxxx/...), or an issue/PR reference 'owner/repo#123'.
LOCATOR_URL = re.compile(r"^https?://\S+$")
LOCATOR_DOI = re.compile(r"^10\.\d{4,9}/\S+$")
LOCATOR_ISSUE = re.compile(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+#\d+$")
# Whole-word match (letters and digits bound a word; '-', '/', '_', '.' separate words), applied to the whole locator.
MODEL_NAMES: Tuple[str, ...] = (
    "gemini", "claude", "gpt", "qwen", "gemma", "llama", "opus", "sonnet", "fable", "mistral", "nemotron",
    "ornith", "hydrogen", "carbon", "neon", "argon", "deepseek", "grok", "bonsai", "flint", "codex",
    "copilot", "o3", "phi", "command-r",
)
MODEL_NAME_PATTERN = re.compile(
    r"(?<![A-Za-z0-9])(?:" + "|".join(re.escape(n) for n in MODEL_NAMES) + r")(?![A-Za-z0-9])", re.IGNORECASE
)
# The lab's own organisation and sites: a model's own PR or page there would otherwise qualify.
LAB_ORG = "senseiewok"
LAB_HOSTS: Tuple[str, ...] = ("senseiewok.ai", "informatico.ai")
GITHUB_HOSTS: Set[str] = {"github.com", "www.github.com"}
PRED_REF_PATTERN = re.compile(r"PRED-\d{4}")

ID_PATTERN = re.compile(r"^PRED-\d{4}$")
DATE_PATTERN = re.compile(r"^\d{4}-\d{2}-\d{2}$")
DOI_PATTERN = re.compile(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$")


def load_catalog_source_ids(catalog_path: Optional[Path] = None) -> Set[str]:
    """Load valid source IDs from sources/catalog.yaml."""
    c_path = catalog_path or (REPO_ROOT / "sources" / "catalog.yaml")
    if not c_path.is_file():
        return set()

    source_ids: Set[str] = set()
    try:
        import yaml  # type: ignore

        data = yaml.safe_load(c_path.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            for s in data.get("sources", []):
                if isinstance(s, dict) and "id" in s:
                    source_ids.add(str(s["id"]))
    except Exception:
        # Fallback to line parser if PyYAML is unavailable
        id_re = re.compile(r"^\s*-\s*id:\s*([^\s#]+)")
        for line in c_path.read_text(encoding="utf-8").splitlines():
            m = id_re.match(line)
            if m:
                source_ids.add(m.group(1).strip().strip("'\""))

    return source_ids


def validate_prediction_record(
    record: Any,
    line_num: int,
    seen_ids: Set[str],
    catalog_source_ids: Set[str],
) -> List[str]:
    """Validate a single prediction dictionary against schema and semantic rules."""
    errors: List[str] = []
    if not isinstance(record, dict):
        return [f"Line {line_num}: Expected a JSON object (dict), got {type(record).__name__}"]

    pred_id = str(record.get("id", f"line-{line_num}"))
    prefix = f"Line {line_num} [{pred_id}]"

    # Check required fields
    for field in REQUIRED_FIELDS:
        if field not in record:
            errors.append(f"{prefix}: Missing required field '{field}'")

    # Check for unknown fields
    unknown = set(record.keys()) - ALL_FIELDS
    if unknown:
        errors.append(f"{prefix}: Unknown fields detected: {sorted(unknown)}")

    # 1. ID validation
    if "id" in record:
        raw_id = record["id"]
        if not isinstance(raw_id, str) or not ID_PATTERN.match(raw_id):
            errors.append(
                f"{prefix}: 'id' must match pattern ^PRED-\\d{{4}}$ and be a string, got "
                f"{type(raw_id).__name__} {raw_id!r}"
            )
        elif raw_id in seen_ids:
            errors.append(f"{prefix}: Duplicate prediction id '{raw_id}'")
        else:
            seen_ids.add(raw_id)

    # 2. Date validation
    if "date" in record:
        raw_date = record["date"]
        if not isinstance(raw_date, str) or not DATE_PATTERN.match(raw_date):
            errors.append(f"{prefix}: 'date' must be ISO format YYYY-MM-DD, got {raw_date!r}")
        else:
            try:
                datetime.date.fromisoformat(raw_date)
            except ValueError:
                errors.append(f"{prefix}: 'date' {raw_date!r} is not a valid calendar date")

    # 3. Prediction statement
    if "prediction" in record:
        pred_text = record["prediction"]
        if not isinstance(pred_text, str) or not pred_text.strip():
            errors.append(f"{prefix}: 'prediction' must be a non-empty string")

    # 4. Refutation observation
    if "refutation_observation" in record:
        refute_text = record["refutation_observation"]
        if not isinstance(refute_text, str) or not refute_text.strip():
            errors.append(f"{prefix}: 'refutation_observation' must be a non-empty string")

    # 5. Prior art DOIs
    if "prior_art_dois" in record:
        dois = record["prior_art_dois"]
        if not isinstance(dois, list):
            errors.append(f"{prefix}: 'prior_art_dois' must be a list of strings, got {type(dois).__name__}")
        else:
            for i, doi in enumerate(dois):
                if not isinstance(doi, str) or not DOI_PATTERN.match(doi.strip()):
                    errors.append(f"{prefix}: prior_art_dois[{i}] {doi!r} is not a valid DOI format")

    # 6. Standard method
    if "standard_method" in record:
        sm = record["standard_method"]
        if not isinstance(sm, str) or not sm.strip():
            errors.append(f"{prefix}: 'standard_method' must be a non-empty string naming the baseline method")

    # 7. Measured public data
    if "measured_public_data" in record:
        mpd = record["measured_public_data"]
        if not isinstance(mpd, str) or not mpd.strip():
            errors.append(f"{prefix}: 'measured_public_data' must be 'none' or a catalog source ID string")
        elif mpd != "none" and catalog_source_ids and mpd not in catalog_source_ids:
            errors.append(
                f"{prefix}: 'measured_public_data' {mpd!r} is not recognized in sources/catalog.yaml "
                "nor equal to 'none'"
            )

    # 8. Outcome
    if "outcome" in record:
        outcome = record["outcome"]
        if outcome not in ALLOWED_OUTCOMES:
            errors.append(
                f"{prefix}: 'outcome' must be one of {sorted(ALLOWED_OUTCOMES)}, got {outcome!r}"
            )

    # 9. Checked by outside reader
    if "checked_by_outside_reader" in record:
        cor = record["checked_by_outside_reader"]
        if not isinstance(cor, bool):
            errors.append(f"{prefix}: 'checked_by_outside_reader' must be a boolean (true/false), got {cor!r}")
        elif record.get("outcome") == "supported" and not cor:
            errors.append(
                f"{prefix}: Discovery protocol invariant: outcome is 'supported' but checked_by_outside_reader "
                "is false. A claim may not be considered supported without independent reader review."
            )

    return errors


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _nonempty_str(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip())


def locator_problem(locator: Any) -> Optional[str]:
    """Return why a human reader locator is unacceptable, or None when it is a URL, DOI or issue ref."""
    if not _nonempty_str(locator):
        return "reader_locator is required"
    text = locator.strip()
    if MODEL_NAME_PATTERN.search(text):
        return "reader_locator names a model, not a human outside the lab"
    if not (LOCATOR_URL.match(text) or LOCATOR_DOI.match(text) or LOCATOR_ISSUE.match(text)):
        return "reader_locator must be an http(s) URL, a DOI (10.xxxx/...) or an issue ref 'owner/repo#123'"
    if LOCATOR_ISSUE.match(text) and text.split("/", 1)[0].lower() == LAB_ORG:
        return f"reader_locator points into the lab's own organisation '{LAB_ORG}', not an outside reader"
    if LOCATOR_URL.match(text):
        try:
            parsed = urlparse(text)
            host = (parsed.hostname or "").lower().rstrip(".")
        except ValueError:
            return "reader_locator is not a parseable URL"
        path = parsed.path.lower()
        if host in GITHUB_HOSTS and (path == f"/{LAB_ORG}" or path.startswith(f"/{LAB_ORG}/")):
            return f"reader_locator points into the lab's own organisation '{LAB_ORG}', not an outside reader"
        if any(host == h or host.endswith("." + h) for h in LAB_HOSTS):
            return "reader_locator points at a lab-owned site, not an outside reader"
    return None


def merged_reader_problems(prev: Dict[str, Any], amendment: Dict[str, Any]) -> List[str]:
    """Re-validate the reader fields of the record that results from applying one amendment.

    Checks the merged effective record (kind/status iff rule; locator when the kind is human_outside) and
    refuses to let an amendment alter reader_locator, reader_kind or outside_reader_status after a
    confirmation unless the amendment is itself a fully valid confirmation.
    """
    merged = effective_record(prev, [amendment])
    out: List[str] = []
    kind, status = merged.get("reader_kind"), merged.get("outside_reader_status")
    if (kind == "human_outside") != (status == "human_outside_confirmed"):
        out.append(
            "merged record: reader_kind 'human_outside' if and only if outside_reader_status "
            "'human_outside_confirmed'"
        )
    if kind == "human_outside":
        problem = locator_problem(merged.get("reader_locator"))
        if problem:
            out.append(f"merged record: {problem}")
    was_confirmed = prev.get("reader_kind") == "human_outside" or prev.get("outside_reader_status") == (
        "human_outside_confirmed"
    )
    touches = any(k in amendment for k in ("reader_locator", "reader_kind", "outside_reader_status"))
    if was_confirmed and touches:
        valid_confirmation = (
            amendment.get("reader_kind") == "human_outside"
            and amendment.get("outside_reader_status") == "human_outside_confirmed"
            and locator_problem(amendment.get("reader_locator")) is None
        )
        if not valid_confirmation:
            out.append(
                "merged record: a confirmed human reader cannot be changed by a later amendment unless it is "
                "itself a fully valid confirmation (kind, status and locator together)"
            )
    return out


def validate_amendment(
    amendment: Dict[str, Any],
    line_num: int,
    known_ids: Set[str],
) -> List[str]:
    """Validate one appended amendment line. Amendments never carry original-row fields."""
    target = amendment.get("amendment_of")
    prefix = f"Line {line_num} [amendment_of {target}]"
    errors: List[str] = []
    if not isinstance(target, str) or not ID_PATTERN.match(target):
        return [f"{prefix}: 'amendment_of' must match ^PRED-\\d{{4}}$"]
    if target not in known_ids:
        errors.append(f"{prefix}: amendment targets an id not defined on an earlier line")
    history = sorted(set(amendment) & HISTORY_FIELDS)
    if history:
        errors.append(f"{prefix}: amendment may not edit history fields {history}")
    unknown = sorted(set(amendment) - HISTORY_FIELDS - AMENDMENT_FIELDS)
    if unknown:
        errors.append(f"{prefix}: Unknown amendment fields: {unknown}")
    adate = amendment.get("amendment_date")
    if not isinstance(adate, str) or not DATE_PATTERN.match(adate):
        errors.append(f"{prefix}: 'amendment_date' must be ISO YYYY-MM-DD")
    else:
        try:
            datetime.date.fromisoformat(adate)
        except ValueError:
            errors.append(f"{prefix}: 'amendment_date' {adate!r} is not a valid calendar date")
    if "reader_kind" in amendment and amendment["reader_kind"] not in AMENDMENT_READER_KINDS:
        errors.append(f"{prefix}: 'reader_kind' must be one of {sorted(AMENDMENT_READER_KINDS)}")
    status = amendment.get("outside_reader_status")
    if "outside_reader_status" in amendment and status not in OUTSIDE_STATUSES:
        errors.append(f"{prefix}: 'outside_reader_status' must be one of {sorted(OUTSIDE_STATUSES)}")
    confirmed = status == "human_outside_confirmed"
    if (amendment.get("reader_kind") == "human_outside") != confirmed:
        errors.append(
            f"{prefix}: reader_kind 'human_outside' if and only if outside_reader_status "
            "'human_outside_confirmed'"
        )
    if confirmed:
        problem = locator_problem(amendment.get("reader_locator"))
        if problem:
            errors.append(f"{prefix}: 'human_outside_confirmed' rejected: {problem}")
    if status == "not_yet_human" and target not in LEGACY_IDS:
        errors.append(
            f"{prefix}: 'not_yet_human' may only supersede the reader rule on legacy rows "
            f"(PRED-0001..PRED-0018); {target} is a v2 row"
        )
    return errors


def effective_record(record: Dict[str, Any], amendments: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Merge appended amendments over a row for the v2 rules; the stored row is never changed."""
    eff = dict(record)
    for amendment in amendments:
        for key, value in amendment.items():
            if key in V2_FIELDS or key == "outside_reader_status":
                eff[key] = value
    return eff


def reuse_groups(records: List[Dict[str, Any]]) -> List[List[str]]:
    """Return groups (ids in file order) of two or more entries that share an evaluation set.

    Entries share a set when they declare the same evaluation_set_id; or, lacking one, name the same
    'N-variant' split AND cite the same PRED ids; or when one cites the other by PRED id. Citations are
    read from the prediction and the refutation_observation.
    """
    parent: Dict[str, str] = {}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        parent[find(a)] = find(b)

    ids: List[str] = []
    for r in records:
        if isinstance(r.get("id"), str) and r["id"] not in parent:
            ids.append(r["id"])
            parent[r["id"]] = r["id"]
    by_key: Dict[Tuple[Any, ...], str] = {}
    for r in records:
        rid = r.get("id")
        if not isinstance(rid, str):
            continue
        text = " ".join(
            r[k] for k in ("prediction", "refutation_observation") if isinstance(r.get(k), str)
        )
        cites = frozenset(ref for ref in PRED_REF_PATTERN.findall(text) if ref != rid)
        keys: List[Tuple[Any, ...]] = []
        if _nonempty_str(r.get("evaluation_set_id")):
            keys.append(("set", str(r["evaluation_set_id"]).strip()))
        else:
            for m in SPLIT_PATTERN.finditer(text):
                keys.append(("split", m.group(1), cites))
        for key in keys:
            if key in by_key:
                union(rid, by_key[key])
            else:
                by_key[key] = rid
        for ref in cites:
            if ref in parent:
                union(rid, ref)
    groups: Dict[str, List[str]] = {}
    for i in ids:
        groups.setdefault(find(i), []).append(i)
    return [g for g in groups.values() if len(g) >= 2]


def find_reuse_groups(records: List[Dict[str, Any]]) -> Set[str]:
    """Return ids of entries that share an evaluation set with at least one other entry."""
    return {i for g in reuse_groups(records) for i in g}


def reuse_group_violations(groups: List[List[str]], by_id: Dict[str, Dict[str, Any]]) -> Dict[str, List[str]]:
    """Group-level rules: one data_family per group, distinct increasing look_count in file order."""
    out: Dict[str, List[str]] = {}
    for group in groups:
        first_family: Optional[str] = None
        last_look: Optional[int] = None
        for rid in group:
            eff = by_id[rid]
            fam = eff.get("data_family")
            if _nonempty_str(fam):
                fam = fam.strip()
                if first_family is None:
                    first_family = fam
                elif fam != first_family:
                    out.setdefault(rid, []).append(
                        f"rule data_family: group {group} mixes data_family {first_family!r} and {fam!r}"
                    )
            look = eff.get("look_count")
            if isinstance(look, int) and not isinstance(look, bool) and look >= 1:
                if last_look is not None and look <= last_look:
                    out.setdefault(rid, []).append(
                        f"rule look_count: look_count {look} is not greater than the earlier look {last_look} "
                        f"in group {group}"
                    )
                last_look = look
    return out


def v2_rule_violations(eff: Dict[str, Any], reuses_set: bool, legacy: bool = False) -> List[str]:
    """Return v2 rule violations (without line prefix) for one effective row.

    `legacy` rows (by id, see LEGACY_IDS) may be superseded by 'not_yet_human'; v2 rows never are.
    """
    out: List[str] = []
    outcome = eff.get("outcome")
    reader_kind = eff.get("reader_kind")
    if outcome == "supported" and reader_kind not in READER_KINDS:
        out.append(f"rule reader_kind: supported entry needs reader_kind in {sorted(READER_KINDS)}, got {reader_kind!r}")
    elif reader_kind is not None and reader_kind not in AMENDMENT_READER_KINDS:
        out.append(
            f"rule reader_kind: reader_kind must be one of {sorted(AMENDMENT_READER_KINDS)}, got {reader_kind!r}"
        )
    superseded = legacy and eff.get("outside_reader_status") == "not_yet_human"
    if eff.get("checked_by_outside_reader") is True and superseded and reader_kind not in AMENDMENT_READER_KINDS:
        out.append(
            "rule reader_kind: checked_by_outside_reader is true and superseded by 'not_yet_human' but no "
            f"reader_kind in {sorted(AMENDMENT_READER_KINDS)} is recorded"
        )
    if eff.get("checked_by_outside_reader") is True and not superseded:
        if reader_kind != "human_outside" or not _nonempty_str(eff.get("reader_locator")):
            out.append(
                "rule outside_reader: checked_by_outside_reader is true but reader_kind is not 'human_outside' "
                "with a named reader_locator (name, external DOI, issue or URL)"
            )
    if reader_kind == "human_outside":
        problem = locator_problem(eff.get("reader_locator"))
        if problem:
            out.append(f"rule outside_reader: human_outside rejected: {problem}")
    if reuses_set:
        look = eff.get("look_count")
        if not _nonempty_str(eff.get("data_family")):
            out.append("rule data_family: entry reuses an evaluation set but has no data_family")
        if isinstance(look, bool) or not isinstance(look, int) or look < 1:
            out.append("rule look_count: entry reuses an evaluation set but has no integer look_count >= 1")
    if outcome in ("supported", "refuted"):
        text = " ".join(
            eff[k] for k in ("prediction", "refutation_observation") if isinstance(eff.get(k), str)
        )
        if THRESHOLD_PATTERN.search(text):
            low, high = eff.get("interval_low"), eff.get("interval_high")
            if not (_is_number(low) and _is_number(high) and low <= high and _nonempty_str(eff.get("interval_method"))):
                out.append(
                    "rule interval: verdict has a threshold but no interval on the gating statistic "
                    "(interval_low <= interval_high numbers and interval_method)"
                )
    return out


def is_legacy_row(record: Dict[str, Any]) -> bool:
    """Legacy is frozen by id: a new row with an old date field still gets v2 rules."""
    rid = record.get("id")
    return isinstance(rid, str) and rid in LEGACY_IDS


def legacy_pin_errors(content: str) -> List[str]:
    """Errors when lines 1-18 are not exactly the pinned legacy lines (edited, deleted, reordered)."""
    raw = content.split("\n")
    errors: List[str] = []
    for n, digest in enumerate(LEGACY_LINE_SHA256, start=1):
        if n > len(raw) or not raw[n - 1].strip():
            errors.append(f"Line {n}: legacy row PRED-{n:04d} is missing; history is never deleted")
            continue
        line = raw[n - 1][:-1] if raw[n - 1].endswith("\r") else raw[n - 1]
        if hashlib.sha256(line.encode("utf-8")).hexdigest() != digest:
            errors.append(
                f"Line {n}: legacy row PRED-{n:04d} differs from its pinned SHA-256; history is never edited "
                "(error regardless of --strict)"
            )
    return errors


def validate_predictions(
    jsonl_path: Path,
    catalog_path: Optional[Path] = None,
    strict: bool = False,
    warnings: Optional[List[str]] = None,
    pin_legacy: bool = True,
) -> Tuple[List[Dict[str, Any]], List[str]]:
    """Validate predictions file and global invariants.

    v2 violations on legacy rows (ids PRED-0001..PRED-0018) go to `warnings` (if given) unless
    `strict`, in which case they are errors. v2 violations on newer rows are always errors.
    Unless `pin_legacy` is False (unit tests with synthetic files), lines 1-18 must match their pinned
    SHA-256; any mismatch is an error.
    """
    if not jsonl_path.is_file():
        return [], [f"Predictions file not found: {jsonl_path}"]

    catalog_ids = load_catalog_source_ids(catalog_path)
    seen_ids: Set[str] = set()
    all_errors: List[str] = []
    records: List[Dict[str, Any]] = []
    record_lines: Dict[str, int] = {}
    amendments: Dict[str, List[Dict[str, Any]]] = {}

    content = jsonl_path.read_text(encoding="utf-8")
    lines = content.split("\n")
    if pin_legacy:
        all_errors.extend(legacy_pin_errors(content))
    running: Dict[str, Dict[str, Any]] = {}

    open_count = 0

    for idx, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped:
            continue

        try:
            record = json.loads(stripped)
        except json.JSONDecodeError as exc:
            all_errors.append(f"Line {idx}: Invalid JSON syntax ({exc})")
            continue

        if isinstance(record, dict) and "amendment_of" in record:
            amend_errs = validate_amendment(record, idx, seen_ids)
            all_errors.extend(amend_errs)
            target = record.get("amendment_of")
            if isinstance(target, str):
                amendments.setdefault(target, []).append(record)
                if target in running and not any("history fields" in e for e in amend_errs):
                    for msg in merged_reader_problems(running[target], record):
                        all_errors.append(f"Line {idx} [amendment_of {target}]: {msg}")
                    running[target] = effective_record(running[target], [record])
            continue

        errs = validate_prediction_record(record, idx, seen_ids, catalog_ids)
        all_errors.extend(errs)

        if isinstance(record, dict):
            records.append(record)
            if isinstance(record.get("id"), str):
                record_lines.setdefault(record["id"], idx)
                running.setdefault(record["id"], dict(record))
            if record.get("outcome") == "open":
                open_count += 1

    # v2 rules on the effective rows (original row plus appended amendments)
    effective = [effective_record(r, amendments.get(str(r.get("id")), [])) for r in records]
    groups = reuse_groups(effective)
    reused = {i for g in groups for i in g}
    first_eff: Dict[str, Dict[str, Any]] = {}
    for eff in effective:
        first_eff.setdefault(str(eff.get("id")), eff)
    group_msgs = reuse_group_violations(groups, first_eff)
    for rec, eff in zip(records, effective):
        rid = str(rec.get("id"))
        msgs = v2_rule_violations(eff, rid in reused, legacy=is_legacy_row(rec))
        if first_eff.get(rid) is eff:
            msgs = msgs + group_msgs.get(rid, [])
        for msg in msgs:
            full = f"Line {record_lines.get(rid, '?')} [{rid}]: {msg}"
            if is_legacy_row(rec):
                if strict:
                    all_errors.append(f"{full} (legacy row, --strict)")
                elif warnings is not None:
                    warnings.append(full)
            else:
                all_errors.append(full)

    # Invariant: Discovery protocol allows at most ONE open prediction at a time
    if open_count > 1:
        all_errors.append(
            f"Discovery protocol invariant violated: found {open_count} predictions with outcome 'open'. "
            "Keep exactly one open prediction; state a new one only after the open one is closed."
        )

    return records, all_errors


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate ledger/predictions.jsonl")
    parser.add_argument(
        "--file",
        "-f",
        type=Path,
        default=REPO_ROOT / "ledger" / "predictions.jsonl",
        help="Path to predictions.jsonl file",
    )
    parser.add_argument(
        "--catalog",
        "-c",
        type=Path,
        default=REPO_ROOT / "sources" / "catalog.yaml",
        help="Path to sources/catalog.yaml file",
    )
    parser.add_argument("--json", action="store_true", help="Output audit report as JSON")
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Treat v2 violations on legacy rows (PRED-0001..PRED-0018) as errors, not warnings",
    )
    args = parser.parse_args()

    warnings: List[str] = []
    records, errors = validate_predictions(args.file, args.catalog, strict=args.strict, warnings=warnings)

    report = {
        "status": "PASS" if not errors else "FAIL",
        "file": str(args.file),
        "strict": args.strict,
        "total_predictions": len(records),
        "open_predictions": sum(1 for r in records if r.get("outcome") == "open"),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
    }

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(
            f"Prediction Ledger Audit: {report['status']} "
            f"(total={report['total_predictions']}, open={report['open_predictions']}, "
            f"errors={report['error_count']}, legacy_v2_warnings={report['warning_count']}, strict={args.strict})"
        )
        for err in errors:
            print(f"  ERROR: {err}", file=sys.stderr)
        for warn in warnings:
            print(f"  WARNING: {warn}", file=sys.stderr)

    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
