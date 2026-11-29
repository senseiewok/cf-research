#!/usr/bin/env python3
"""Unit tests for ledger/predictions.jsonl and ledger/check_predictions.py.

Verifies:
1. The repository's ledger/predictions.jsonl is 100% valid.
2. Schema enforcement on required fields, types, and allowed outcomes.
3. Discovery Protocol invariants: unique IDs, at most one open prediction,
   outside reader review before supported claims, catalog source checking.
4. Command-line interface operation.
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from ledger.check_predictions import (
    ALLOWED_OUTCOMES,
    LEGACY_IDS,
    REQUIRED_FIELDS,
    _is_number,
    locator_problem,
    load_catalog_source_ids,
    validate_prediction_record,
    validate_predictions,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
PREDICTIONS_JSONL = REPO_ROOT / "ledger" / "predictions.jsonl"
CATALOG_YAML = REPO_ROOT / "sources" / "catalog.yaml"


class TestRepoPredictionLedger(unittest.TestCase):
    """Test that the live repository file passes validation."""

    def test_repo_predictions_file_exists(self) -> None:
        self.assertTrue(PREDICTIONS_JSONL.is_file(), "ledger/predictions.jsonl must exist")

    def test_repo_predictions_pass_validation(self) -> None:
        records, errors = validate_predictions(PREDICTIONS_JSONL, CATALOG_YAML)
        self.assertEqual(errors, [], f"Repository predictions.jsonl failed validation: {errors}")
        self.assertGreaterEqual(len(records), 1, "At least one prediction must be present")

    def test_seed_prediction_pred_0001(self) -> None:
        records, errors = validate_predictions(PREDICTIONS_JSONL, CATALOG_YAML)
        self.assertEqual(errors, [])
        pred_map = {r["id"]: r for r in records}
        self.assertIn("PRED-0001", pred_map)
        p1 = pred_map["PRED-0001"]
        self.assertEqual(p1["id"], "PRED-0001")
        self.assertEqual(p1["date"], "2026-11-14")
        self.assertIn("variability check parameter W >= 0", p1["prediction"])
        self.assertIn("Observed W >= 0", p1["refutation_observation"])
        self.assertIn("10.1098/rstb.1982.0156", p1["prior_art_dois"])
        self.assertIn("10.5281/zenodo.15476468", p1["prior_art_dois"])
        self.assertEqual(p1["measured_public_data"], "none")
        self.assertEqual(p1["outcome"], "could_not_test")
        self.assertTrue(p1["checked_by_outside_reader"])


class TestPredictionRecordValidation(unittest.TestCase):
    """Unit tests for single-record schema enforcement."""

    def setUp(self) -> None:
        self.valid_record = {
            "id": "PRED-0099",
            "date": "2026-11-15",
            "prediction": "Single test sentence predicting bounded parameter behavior.",
            "refutation_observation": "Observed value outside confidence bounds.",
            "prior_art_dois": ["10.1098/rstb.1982.0156"],
            "standard_method": "Maximum-likelihood estimation.",
            "measured_public_data": "none",
            "outcome": "could_not_test",
            "checked_by_outside_reader": True,
        }
        self.catalog_ids = {"ecfspr-adr-2024", "clinicaltrials-gov"}

    def test_valid_record(self) -> None:
        seen: set[str] = set()
        errs = validate_prediction_record(self.valid_record, 1, seen, self.catalog_ids)
        self.assertEqual(errs, [])
        self.assertIn("PRED-0099", seen)

    def test_missing_required_fields(self) -> None:
        for field in REQUIRED_FIELDS:
            with self.subTest(field=field):
                rec = dict(self.valid_record)
                del rec[field]
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(
                    any(f"Missing required field '{field}'" in e for e in errs),
                    f"Expected missing field error for {field}, got {errs}",
                )

    def test_unknown_fields(self) -> None:
        rec = dict(self.valid_record)
        rec["unsupported_extra_field"] = "unexpected"
        seen: set[str] = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertTrue(any("Unknown fields detected" in e for e in errs))

    def test_optional_fields_allowed(self) -> None:
        rec = dict(self.valid_record)
        rec["notes"] = "Test note"
        rec["data_request_plan"] = "specs/test_plan.md"
        rec["catalog_sources_searched"] = ["clinicaltrials-gov"]
        seen: set[str] = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertEqual(errs, [])

    def test_invalid_id_patterns(self) -> None:
        bad_ids = ["PRED-1", "PRED-01", "PRED-001", "pred-0001", "L-0001", "PRED-12345", ""]
        for bad_id in bad_ids:
            with self.subTest(bad_id=bad_id):
                rec = dict(self.valid_record)
                rec["id"] = bad_id
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(any("'id' must match pattern" in e for e in errs))

    def test_duplicate_id_detection(self) -> None:
        seen = {"PRED-0099"}
        errs = validate_prediction_record(self.valid_record, 2, seen, self.catalog_ids)
        self.assertTrue(any("Duplicate prediction id 'PRED-0099'" in e for e in errs))

    def test_invalid_dates(self) -> None:
        bad_dates = ["2026/11/15", "2026-11", "2026-02-31", "not-a-date", ""]
        for bad_date in bad_dates:
            with self.subTest(bad_date=bad_date):
                rec = dict(self.valid_record)
                rec["date"] = bad_date
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(any("'date'" in e for e in errs))

    def test_invalid_outcome_enum(self) -> None:
        bad_outcomes = ["pending", "verified", "passed", "failed", "unknown"]
        for bad in bad_outcomes:
            with self.subTest(bad=bad):
                rec = dict(self.valid_record)
                rec["outcome"] = bad
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(any("'outcome' must be one of" in e for e in errs))

    def test_all_allowed_outcomes_accepted(self) -> None:
        for outcome in ALLOWED_OUTCOMES:
            with self.subTest(outcome=outcome):
                rec = dict(self.valid_record)
                rec["outcome"] = outcome
                rec["checked_by_outside_reader"] = True
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertEqual(errs, [])

    def test_checked_by_outside_reader_type_guard(self) -> None:
        bad_types = [1, 0, "true", "false", None, []]
        for val in bad_types:
            with self.subTest(val=val):
                rec = dict(self.valid_record)
                rec["checked_by_outside_reader"] = val
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(any("'checked_by_outside_reader' must be a boolean" in e for e in errs))

    def test_supported_outcome_requires_outside_reader(self) -> None:
        rec = dict(self.valid_record)
        rec["outcome"] = "supported"
        rec["checked_by_outside_reader"] = False
        seen: set[str] = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertTrue(any("checked_by_outside_reader is false" in e for e in errs))

    def test_prior_art_dois_format(self) -> None:
        bad_dois = ["not-a-doi", "http://doi.org/10.1234", "10.123", ""]
        for bad in bad_dois:
            with self.subTest(bad=bad):
                rec = dict(self.valid_record)
                rec["prior_art_dois"] = [bad]
                seen: set[str] = set()
                errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
                self.assertTrue(any("is not a valid DOI format" in e for e in errs))

    def test_measured_public_data_catalog_resolution(self) -> None:
        # 'none' passes
        rec = dict(self.valid_record)
        rec["measured_public_data"] = "none"
        seen: set[str] = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertEqual(errs, [])

        # Valid catalog id passes
        rec["measured_public_data"] = "ecfspr-adr-2024"
        seen = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertEqual(errs, [])

        # Unrecognized catalog id fails
        rec["measured_public_data"] = "non-existent-source-id"
        seen = set()
        errs = validate_prediction_record(rec, 1, seen, self.catalog_ids)
        self.assertTrue(any("not recognized in sources/catalog.yaml" in e for e in errs))


class TestFileLevelInvariants(unittest.TestCase):
    """Test multi-line file-level invariants (e.g. at most one open prediction)."""

    def test_multiple_open_predictions_rejected(self) -> None:
        rec1 = {
            "id": "PRED-0010",
            "date": "2026-11-14",
            "prediction": "Prediction one.",
            "refutation_observation": "Observation one.",
            "prior_art_dois": ["10.1098/rstb.1982.0156"],
            "standard_method": "Method one.",
            "measured_public_data": "none",
            "outcome": "open",
            "checked_by_outside_reader": False,
        }
        rec2 = {
            "id": "PRED-0011",
            "date": "2026-11-15",
            "prediction": "Prediction two.",
            "refutation_observation": "Observation two.",
            "prior_art_dois": ["10.1098/rstb.1982.0156"],
            "standard_method": "Method two.",
            "measured_public_data": "none",
            "outcome": "open",
            "checked_by_outside_reader": False,
        }
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", suffix=".jsonl", delete=False) as tf:
            tf.write(json.dumps(rec1) + "\n" + json.dumps(rec2) + "\n")
            temp_path = Path(tf.name)

        try:
            records, errors = validate_predictions(temp_path, CATALOG_YAML, pin_legacy=False)
            self.assertEqual(len(records), 2)
            self.assertTrue(any("found 2 predictions with outcome 'open'" in e for e in errors))
        finally:
            temp_path.unlink(missing_ok=True)

    def test_single_open_with_closed_accepted(self) -> None:
        rec1 = {
            "id": "PRED-0010",
            "date": "2026-11-14",
            "prediction": "Prediction one.",
            "refutation_observation": "Observation one.",
            "prior_art_dois": ["10.1098/rstb.1982.0156"],
            "standard_method": "Method one.",
            "measured_public_data": "none",
            "outcome": "could_not_test",
            "checked_by_outside_reader": True,
        }
        rec2 = {
            "id": "PRED-0011",
            "date": "2026-11-15",
            "prediction": "Prediction two.",
            "refutation_observation": "Observation two.",
            "prior_art_dois": ["10.1098/rstb.1982.0156"],
            "standard_method": "Method two.",
            "measured_public_data": "none",
            "outcome": "open",
            "checked_by_outside_reader": False,
        }
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", suffix=".jsonl", delete=False) as tf:
            tf.write(json.dumps(rec1) + "\n" + json.dumps(rec2) + "\n")
            temp_path = Path(tf.name)

        try:
            records, errors = validate_predictions(temp_path, CATALOG_YAML, pin_legacy=False)
            self.assertEqual(len(records), 2)
            self.assertEqual(errors, [])
        finally:
            temp_path.unlink(missing_ok=True)


def _base_row(pred_id: str = "PRED-0100", date: str = "2026-11-28", **over: object) -> dict:
    row: dict = {
        "id": pred_id,
        "date": date,
        "prediction": "A counted result with no stated threshold.",
        "refutation_observation": "A different count.",
        "prior_art_dois": ["10.1098/rstb.1982.0156"],
        "standard_method": "Hand count.",
        "measured_public_data": "none",
        "outcome": "could_not_test",
        "checked_by_outside_reader": False,
    }
    row.update(over)
    return row


def _run(rows: list, strict: bool = False) -> tuple:
    """Write rows to a temp jsonl and return (records, errors, warnings)."""
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", suffix=".jsonl", delete=False) as tf:
        tf.write("".join(json.dumps(r) + "\n" for r in rows))
        path = Path(tf.name)
    try:
        warnings: list = []
        records, errors = validate_predictions(path, CATALOG_YAML, strict=strict, warnings=warnings, pin_legacy=False)
        return records, errors, warnings
    finally:
        path.unlink(missing_ok=True)


GOOD_INTERVAL = {"interval_low": 0.61, "interval_high": 0.93, "interval_method": "DeLong"}
GOOD_HUMAN = {"reader_kind": "human_outside", "reader_locator": "https://example.org/review/42"}


class TestV2PlantedDefects(unittest.TestCase):
    """Each v2 rule has a planted defect that must be caught and a clean control that must pass."""

    def _supported(self, **over: object) -> dict:
        fields = {**GOOD_HUMAN, **over}
        return _base_row(outcome="supported", checked_by_outside_reader=True, **fields)

    def test_clean_supported_control_passes(self) -> None:
        _, errors, warnings = _run([self._supported()])
        self.assertEqual(errors, [])
        self.assertEqual(warnings, [])

    def test_supported_without_reader_kind_fails(self) -> None:
        row = self._supported()
        del row["reader_kind"]
        _, errors, _ = _run([row])
        self.assertTrue(any("rule reader_kind" in e for e in errors), errors)

    def test_supported_with_bad_reader_kind_fails(self) -> None:
        _, errors, _ = _run([self._supported(reader_kind="a friend")])
        self.assertTrue(any("rule reader_kind" in e for e in errors), errors)

    def test_model_reader_cannot_satisfy_checked_true_on_v2_row(self) -> None:
        row = _base_row(outcome="supported", checked_by_outside_reader=True, reader_kind="model_cross_family")
        # supported needs checked true (old rule), which on a v2 row needs a human: a model reader is rejected
        _, errors, _ = _run([row])
        self.assertTrue(any("rule outside_reader" in e for e in errors), errors)

    def test_checked_true_without_locator_fails(self) -> None:
        row = self._supported()
        del row["reader_locator"]
        _, errors, _ = _run([row])
        self.assertTrue(any("rule outside_reader" in e for e in errors), errors)

    def test_checked_true_with_model_reader_fails(self) -> None:
        row = self._supported(reader_kind="model_same_family")
        _, errors, _ = _run([row])
        self.assertTrue(any("rule outside_reader" in e for e in errors), errors)

    def test_reused_set_without_data_family_fails(self) -> None:
        rows = [
            _base_row("PRED-0100", evaluation_set_id="split-a", data_family="fam-1", look_count=1),
            _base_row("PRED-0101", evaluation_set_id="split-a", look_count=2),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "rule data_family" in e for e in errors), errors)
        self.assertFalse(any("PRED-0100" in e for e in errors), errors)

    def test_reused_set_without_look_count_fails(self) -> None:
        rows = [
            _base_row("PRED-0100", evaluation_set_id="split-a", data_family="fam-1", look_count=1),
            _base_row("PRED-0101", evaluation_set_id="split-a", data_family="fam-1"),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "rule look_count" in e for e in errors), errors)

    def test_reuse_found_from_text_and_citation(self) -> None:
        rows = [
            _base_row("PRED-0100", prediction="On a fixed 30-variant split a count holds.", data_family="f", look_count=1),
            _base_row("PRED-0101", prediction="On the same 30-variant split a second count holds."),
            _base_row("PRED-0102", prediction="Across the trials of PRED-0100 a third count holds."),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "rule data_family" in e for e in errors), errors)
        self.assertTrue(any("PRED-0102" in e and "rule look_count" in e for e in errors), errors)

    def test_unshared_set_control_passes(self) -> None:
        rows = [_base_row("PRED-0100"), _base_row("PRED-0101", prediction="A different 12-variant set.")]
        _, errors, warnings = _run(rows)
        self.assertEqual((errors, warnings), ([], []))

    def test_reused_set_with_fields_control_passes(self) -> None:
        rows = [
            _base_row("PRED-0100", evaluation_set_id="s", data_family="f", look_count=1),
            _base_row("PRED-0101", evaluation_set_id="s", data_family="f", look_count=2),
        ]
        _, errors, _ = _run(rows)
        self.assertEqual(errors, [])

    def test_threshold_verdict_without_interval_fails(self) -> None:
        row = _base_row(outcome="refuted", prediction="AUC >= 0.75 on the held-out set.")
        _, errors, _ = _run([row])
        self.assertTrue(any("rule interval" in e for e in errors), errors)

    def test_threshold_verdict_with_inverted_interval_fails(self) -> None:
        row = _base_row(
            outcome="refuted",
            prediction="AUC >= 0.75 on the held-out set.",
            interval_low=0.9,
            interval_high=0.6,
            interval_method="DeLong",
        )
        _, errors, _ = _run([row])
        self.assertTrue(any("rule interval" in e for e in errors), errors)

    def test_threshold_verdict_with_interval_control_passes(self) -> None:
        row = _base_row(outcome="refuted", prediction="AUC >= 0.75 on the held-out set.", **GOOD_INTERVAL)
        _, errors, _ = _run([row])
        self.assertEqual(errors, [])

    def test_threshold_without_verdict_needs_no_interval(self) -> None:
        row = _base_row(outcome="could_not_test", prediction="AUC >= 0.75 on the held-out set.")
        _, errors, _ = _run([row])
        self.assertEqual(errors, [])


class TestLegacyRowsAndAmendments(unittest.TestCase):
    """Legacy rows warn by default and fail under strict; amendments append and never edit history."""

    def _legacy(self) -> dict:
        return _base_row(
            "PRED-0005",
            date="2026-11-20",
            outcome="supported",
            checked_by_outside_reader=True,
            prediction="Accuracy >= 0.90 on a fixed benchmark.",
        )

    def test_legacy_violations_are_warnings_by_default(self) -> None:
        _, errors, warnings = _run([self._legacy()])
        self.assertEqual(errors, [])
        self.assertTrue(any("rule reader_kind" in w for w in warnings), warnings)
        self.assertTrue(any("rule interval" in w for w in warnings), warnings)

    def test_legacy_violations_are_errors_under_strict(self) -> None:
        _, errors, warnings = _run([self._legacy()], strict=True)
        self.assertEqual(warnings, [])
        self.assertTrue(any("rule reader_kind" in e and "--strict" in e for e in errors), errors)

    def test_new_row_violation_is_error_without_strict(self) -> None:
        row = self._legacy()
        row["id"], row["date"] = "PRED-0051", "2026-11-28"
        _, errors, _ = _run([row])
        self.assertTrue(any("rule reader_kind" in e for e in errors), errors)

    def test_amendment_records_reader_kind_and_supersedes_boolean(self) -> None:
        amend = {
            "amendment_of": "PRED-0005",
            "amendment_date": "2026-11-28",
            "reader_kind": "model_cross_family",
            "outside_reader_status": "not_yet_human",
        }
        records, errors, warnings = _run([self._legacy(), amend])
        self.assertEqual(errors, [])
        self.assertEqual(len(records), 1)
        self.assertFalse(any("rule reader_kind" in w or "rule outside_reader" in w for w in warnings), warnings)
        self.assertEqual(records[0]["outcome"], "supported")
        self.assertNotIn("reader_kind", records[0])

    def test_amendment_editing_history_fields_rejected(self) -> None:
        for field, value in (
            ("outcome", "refuted"),
            ("prediction", "Rewritten."),
            ("checked_by_outside_reader", False),
            ("date", "2026-11-28"),
            ("notes", "new notes"),
        ):
            with self.subTest(field=field):
                amend = {"amendment_of": "PRED-0005", "amendment_date": "2026-11-28", field: value}
                _, errors, _ = _run([self._legacy(), amend])
                self.assertTrue(any("may not edit history fields" in e for e in errors), errors)

    def test_amendment_for_missing_or_later_id_rejected(self) -> None:
        amend = {"amendment_of": "PRED-0999", "amendment_date": "2026-11-28", "reader_kind": "unknown"}
        _, errors, _ = _run([amend, self._legacy()])
        self.assertTrue(any("earlier line" in e for e in errors), errors)

    def test_amendment_human_confirmed_needs_locator(self) -> None:
        amend = {
            "amendment_of": "PRED-0005",
            "amendment_date": "2026-11-28",
            "reader_kind": "human_outside",
            "outside_reader_status": "human_outside_confirmed",
        }
        _, errors, _ = _run([self._legacy(), amend])
        self.assertTrue(any("human_outside_confirmed" in e for e in errors), errors)

    def test_repo_ledger_amendments_preserve_verdicts_and_cover_every_checked_row(self) -> None:
        lines = [json.loads(x) for x in PREDICTIONS_JSONL.read_text(encoding="utf-8").splitlines() if x.strip()]
        base = {r["id"]: r for r in lines if "amendment_of" not in r}
        amended = {r["amendment_of"] for r in lines if "amendment_of" in r}
        checked = {i for i, r in base.items() if r["checked_by_outside_reader"] is True}
        self.assertEqual(checked - amended, set(), "every row with checked_by_outside_reader true needs an amendment")
        for r in lines:
            if "amendment_of" not in r:
                continue
            self.assertFalse(set(r) & {"outcome", "prediction", "checked_by_outside_reader"})
            if "outside_reader_status" not in r:
                self.assertEqual(set(r), {"amendment_of", "amendment_date", "amendment_note"})
                continue
            if r["outside_reader_status"] == "not_yet_human":
                self.assertIn(r["amendment_of"], LEGACY_IDS)
                self.assertNotEqual(r["reader_kind"], "human_outside")
            else:
                self.assertEqual(r["outside_reader_status"], "human_outside_confirmed")
                self.assertEqual(r["reader_kind"], "human_outside")
                self.assertIsNone(locator_problem(r.get("reader_locator")))

    def test_repo_ledger_family_claims_are_not_unverifiable(self) -> None:
        lines = [json.loads(x) for x in PREDICTIONS_JSONL.read_text(encoding="utf-8").splitlines() if x.strip()]
        last_kind: dict = {}
        for r in lines:
            if "amendment_of" in r and "reader_kind" in r:
                last_kind[r["amendment_of"]] = r["reader_kind"]
        for pid in ("PRED-0007", "PRED-0008", "PRED-0009", "PRED-0011", "PRED-0012", "PRED-0016"):
            self.assertEqual(last_kind[pid], "model_family_unstated", pid)


def _amend(target: str = "PRED-0005", **over: object) -> dict:
    row: dict = {"amendment_of": target, "amendment_date": "2026-11-28"}
    row.update(over)
    return row


def _legacy_checked(pred_id: str = "PRED-0005", **over: object) -> dict:
    return _base_row(pred_id, date="2026-11-20", checked_by_outside_reader=True, **over)


CONFIRMED = {
    "reader_kind": "human_outside",
    "outside_reader_status": "human_outside_confirmed",
    "reader_locator": "https://example.org/review/42",
}


class TestReaderRuleHardening(unittest.TestCase):
    """not_yet_human is legacy-only; legacy is frozen by id; human claims need a real locator."""

    def test_not_yet_human_does_not_waive_v2_row(self) -> None:
        # v2 id and v2 date, checked true with a model reader, plus a not_yet_human amendment.
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        amend = _amend("PRED-0100", reader_kind="model_cross_family", outside_reader_status="not_yet_human")
        _, errors, _ = _run([row, amend])
        self.assertTrue(any("rule outside_reader" in e for e in errors), errors)
        self.assertTrue(any("v2 row" in e for e in errors), errors)

    def test_not_yet_human_still_waives_legacy_row(self) -> None:
        amend = _amend("PRED-0005", reader_kind="model_family_unstated", outside_reader_status="not_yet_human")
        _, errors, warnings = _run([_legacy_checked(), amend])
        self.assertEqual(errors, [])
        self.assertFalse(any("rule outside_reader" in w for w in warnings), warnings)

    def test_legacy_checked_row_without_reader_kind_still_warns(self) -> None:
        amend = _amend("PRED-0005", outside_reader_status="not_yet_human")
        _, errors, warnings = _run([_legacy_checked(), amend])
        self.assertEqual(errors, [])
        self.assertTrue(any("rule reader_kind" in w and "superseded" in w for w in warnings), warnings)

    def test_backdated_new_id_gets_v2_rules(self) -> None:
        # An old date field on a non-legacy id must not buy legacy treatment.
        row = _base_row("PRED-0101", date="2026-11-01", outcome="supported", checked_by_outside_reader=True)
        _, errors, warnings = _run([row])
        self.assertTrue(any("rule reader_kind" in e for e in errors), errors)
        self.assertFalse(any("PRED-0101" in w for w in warnings), warnings)

    def test_legacy_set_is_exactly_the_first_eighteen_ids(self) -> None:
        self.assertEqual(LEGACY_IDS, {f"PRED-{n:04d}" for n in range(1, 19)})
        # A late-dated row with a legacy id is still legacy (frozen by id, not date).
        row = _legacy_checked("PRED-0018")
        row["date"] = "2026-11-28"
        _, errors, warnings = _run([row])
        self.assertEqual(errors, [])
        self.assertTrue(warnings)

    def test_human_kind_without_confirmed_status_rejected(self) -> None:
        amend = _amend(reader_kind="human_outside", outside_reader_status="not_yet_human")
        _, errors, _ = _run([_legacy_checked(), amend])
        self.assertTrue(any("if and only if" in e for e in errors), errors)

    def test_confirmed_status_with_model_kind_rejected(self) -> None:
        amend = _amend(**{**CONFIRMED, "reader_kind": "model_cross_family"})
        _, errors, _ = _run([_legacy_checked(), amend])
        self.assertTrue(any("if and only if" in e for e in errors), errors)

    def test_confirmed_amendment_with_valid_locator_passes(self) -> None:
        for locator in (
            "https://example.org/review/42",
            "10.1234/example.2026.1",
            "someorg/somerepo#17",
        ):
            with self.subTest(locator=locator):
                amend = _amend(**{**CONFIRMED, "reader_locator": locator})
                _, errors, warnings = _run([_legacy_checked(), amend])
                self.assertEqual(errors, [])
                self.assertFalse(any("rule outside_reader" in w for w in warnings), warnings)

    def test_confirmed_amendment_on_v2_row_passes(self) -> None:
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        _, errors, _ = _run([row, _amend("PRED-0100", **CONFIRMED)])
        self.assertEqual(errors, [])

    def test_confirmed_without_locator_rejected(self) -> None:
        amend = _amend(**{k: v for k, v in CONFIRMED.items() if k != "reader_locator"})
        _, errors, _ = _run([_legacy_checked(), amend])
        self.assertTrue(any("reader_locator is required" in e for e in errors), errors)

    def test_confirmed_with_loose_locator_rejected(self) -> None:
        for locator in ("a colleague", "Dr. Example, external lab", "ftp://x.org/y", "10.12/short", "repo#3"):
            with self.subTest(locator=locator):
                amend = _amend(**{**CONFIRMED, "reader_locator": locator})
                _, errors, _ = _run([_legacy_checked(), amend])
                self.assertTrue(any("must be an http(s) URL" in e for e in errors), errors)

    def test_confirmed_with_model_named_locator_rejected(self) -> None:
        for name in ("gemini", "Claude", "GPT", "qwen", "gemma", "llama", "opus", "sonnet", "fable",
                     "mistral", "nemotron", "ornith"):
            with self.subTest(name=name):
                amend = _amend(**{**CONFIRMED, "reader_locator": f"https://example.org/{name}-review"})
                _, errors, _ = _run([_legacy_checked(), amend])
                self.assertTrue(any("names a model" in e for e in errors), errors)
        self.assertIsNotNone(locator_problem("https://example.org/OPUS"))


class TestRemainingRuleBranches(unittest.TestCase):
    """One test per remaining branch so no rule survives deletion."""

    def _verdict(self, prediction: str, **over: object) -> dict:
        return _base_row(outcome="refuted", prediction=prediction, **over)

    def _interval_errors(self, row: dict) -> list:
        _, errors, _ = _run([row])
        return [e for e in errors if "rule interval" in e]

    def test_threshold_forms_each_need_an_interval(self) -> None:
        for text in (
            "AUC < 0.5 on the set.",
            "AUC > 0.5 on the set.",
            "AUC <= 0.5 on the set.",
            "AUC >= .75 on the set.",
            "AUC \u2265 0.75 on the set.",
            "AUC \u2264 0.75 on the set.",
            "Accuracy of at least 0.9 on the set.",
            "Error of at most 0.1 on the set.",
            "AUC exceeds 0.75 on the set.",
        ):
            with self.subTest(text=text):
                self.assertTrue(self._interval_errors(self._verdict(text)), text)

    def test_arrows_and_plain_text_are_not_thresholds(self) -> None:
        for text in ("Stage A -> 5 steps then B => 3 steps.", "Counts match exactly.", "See Fig 3 at 5 sites."):
            with self.subTest(text=text):
                self.assertEqual(self._interval_errors(self._verdict(text)), [])

    def test_threshold_in_refutation_observation_needs_interval(self) -> None:
        row = _base_row(outcome="refuted", prediction="Counts match.", refutation_observation="AUC < 0.75.")
        self.assertTrue(self._interval_errors(row))

    def test_interval_method_required(self) -> None:
        row = self._verdict("AUC >= 0.75.", interval_low=0.6, interval_high=0.9)
        self.assertTrue(self._interval_errors(row))
        row["interval_method"] = "   "
        self.assertTrue(self._interval_errors(row))

    def test_interval_bounds_must_be_finite_numbers(self) -> None:
        for low, high in (("0.6", 0.9), (0.6, None), (True, 0.9), (float("-inf"), 0.9), (0.6, float("inf")),
                          (float("nan"), 0.9), (0.6, float("nan"))):
            with self.subTest(low=low, high=high):
                row = self._verdict("AUC >= 0.75.", interval_low=low, interval_high=high, interval_method="DeLong")
                # json.dumps writes inf/nan as non-standard tokens that json.loads reads back as floats
                self.assertTrue(self._interval_errors(row))
        self.assertFalse(_is_number(float("nan")))
        self.assertFalse(_is_number(float("inf")))
        self.assertTrue(_is_number(0))

    def test_look_count_guards(self) -> None:
        for bad in (True, 0, -1, "2", 1.5, None):
            with self.subTest(look=bad):
                rows = [
                    _base_row("PRED-0100", evaluation_set_id="s", data_family="f", look_count=1),
                    _base_row("PRED-0101", evaluation_set_id="s", data_family="f", look_count=bad),
                ]
                _, errors, _ = _run(rows)
                self.assertTrue(any("PRED-0101" in e and "rule look_count" in e for e in errors), errors)

    def test_bad_reader_kind_on_non_supported_row_fails(self) -> None:
        _, errors, _ = _run([_base_row(reader_kind="a friend")])
        self.assertTrue(any("rule reader_kind" in e for e in errors), errors)

    def test_model_family_unstated_is_an_allowed_kind(self) -> None:
        _, errors, _ = _run([_base_row(reader_kind="model_family_unstated")])
        self.assertEqual(errors, [])

    def test_reuse_group_must_share_one_data_family(self) -> None:
        rows = [
            _base_row("PRED-0100", evaluation_set_id="s", data_family="f1", look_count=1),
            _base_row("PRED-0101", evaluation_set_id="s", data_family="f2", look_count=2),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "mixes data_family" in e for e in errors), errors)

    def test_reuse_look_counts_must_be_distinct_and_increasing(self) -> None:
        for first, second in ((1, 1), (3, 2)):
            with self.subTest(first=first, second=second):
                rows = [
                    _base_row("PRED-0100", evaluation_set_id="s", data_family="f", look_count=first),
                    _base_row("PRED-0101", evaluation_set_id="s", data_family="f", look_count=second),
                ]
                _, errors, _ = _run(rows)
                self.assertTrue(any("PRED-0101" in e and "not greater than" in e for e in errors), errors)

    def test_unrelated_same_n_panels_do_not_merge(self) -> None:
        # Same 30-variant size but different cited rows: separate panels, so no reuse obligations.
        rows = [
            _base_row("PRED-0100", prediction="A 30-variant panel count."),
            _base_row("PRED-0101", prediction="On PRED-0100 data, a 30-variant panel count.", data_family="f", look_count=1),
            _base_row("PRED-0102", prediction="Another 30-variant panel count, cf PRED-0050.", data_family="g", look_count=1),
        ]
        _, errors, _ = _run(rows)
        self.assertFalse(any("PRED-0102" in e for e in errors), errors)

    def test_multiple_splits_in_one_text_are_all_found(self) -> None:
        rows = [
            _base_row("PRED-0100", prediction="Panels of 12-variant and 30-variant sizes."),
            _base_row("PRED-0101", prediction="A second 30-variant panel."),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "rule data_family" in e for e in errors), errors)

    def test_citation_in_refutation_observation_counts_as_reuse(self) -> None:
        rows = [
            _base_row("PRED-0100", data_family="f", look_count=1),
            _base_row("PRED-0101", refutation_observation="A different count than PRED-0100 gave."),
        ]
        _, errors, _ = _run(rows)
        self.assertTrue(any("PRED-0101" in e and "rule data_family" in e for e in errors), errors)


class TestAmendmentValidation(unittest.TestCase):
    """Every amendment check has its own test."""

    def _errors(self, *amendments: dict) -> list:
        _, errors, _ = _run([_legacy_checked(), *amendments])
        return errors

    def test_unknown_amendment_field_rejected(self) -> None:
        errors = self._errors(_amend(reader_kind="unknown", surprise="x"))
        self.assertTrue(any("Unknown amendment fields" in e for e in errors), errors)

    def test_bad_reader_kind_rejected(self) -> None:
        errors = self._errors(_amend(reader_kind="a friend"))
        self.assertTrue(any("'reader_kind' must be one of" in e for e in errors), errors)

    def test_bad_status_rejected(self) -> None:
        errors = self._errors(_amend(outside_reader_status="maybe"))
        self.assertTrue(any("'outside_reader_status' must be one of" in e for e in errors), errors)

    def test_bad_amendment_date_rejected(self) -> None:
        for bad in ("2026-13-45", "28/11/2026", None):
            with self.subTest(bad=bad):
                errors = self._errors(_amend(amendment_date=bad, reader_kind="unknown"))
                self.assertTrue(any("'amendment_date'" in e for e in errors), errors)

    def test_amendment_targeting_a_later_line_rejected(self) -> None:
        errors = self._errors_order()
        self.assertTrue(any("earlier line" in e for e in errors), errors)

    def _errors_order(self) -> list:
        # The amendment comes BEFORE the row it targets, although the id exists later in the file.
        _, errors, _ = _run([_amend("PRED-0005", reader_kind="unknown"), _legacy_checked()])
        return errors

    def test_malformed_target_rejected(self) -> None:
        errors = self._errors(_amend("PRED-5", reader_kind="unknown"))
        self.assertTrue(any("'amendment_of' must match" in e for e in errors), errors)

    def test_later_amendment_supersedes_earlier_reader_kind(self) -> None:
        first = _amend(reader_kind="model_cross_family", outside_reader_status="not_yet_human")
        second = _amend(reader_kind="model_family_unstated", outside_reader_status="not_yet_human")
        self.assertEqual(self._errors(first, second), [])


def _repo_raw_lines() -> list:
    return PREDICTIONS_JSONL.read_text(encoding="utf-8").split("\n")[:-1]


def _run_pinned(raw_lines: list, strict: bool = False) -> tuple:
    """Write raw lines to a temp file and validate WITH the legacy hash pin on."""
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", suffix=".jsonl", delete=False, newline="\n") as tf:
        tf.write("\n".join(raw_lines) + "\n")
        path = Path(tf.name)
    try:
        warnings: list = []
        records, errors = validate_predictions(path, CATALOG_YAML, strict=strict, warnings=warnings)
        return records, errors, warnings
    finally:
        path.unlink(missing_ok=True)


MODEL_LOCATOR = "Gemini 4 Argon, blind reviewer"


class TestRedTeamHardening(unittest.TestCase):
    """Each test fails if its fix (A locator on rows, B hash pin, C merged re-validation, D own org,
    E word-bounded denylist, F non-string id) is removed."""

    def test_a_new_row_with_model_named_locator_rejected(self) -> None:
        row = _base_row(
            outcome="supported", checked_by_outside_reader=True, reader_kind="human_outside",
            reader_locator=MODEL_LOCATOR,
        )
        _, errors, _ = _run([row])
        self.assertTrue(any("names a model" in e for e in errors), errors)

    def test_a_human_outside_row_without_locator_rejected(self) -> None:
        row = _base_row(checked_by_outside_reader=True, reader_kind="human_outside")
        _, errors, _ = _run([row])
        self.assertTrue(any("reader_locator is required" in e for e in errors), errors)

    def test_a_good_locator_row_control_passes(self) -> None:
        row = _base_row(
            outcome="supported", checked_by_outside_reader=True, reader_kind="human_outside",
            reader_locator="https://example.org/reports/2026/review-1",
        )
        _, errors, _ = _run([row])
        self.assertEqual(errors, [])

    def test_b_repo_file_passes_pin(self) -> None:
        _, errors, _ = _run_pinned(_repo_raw_lines())
        self.assertEqual(errors, [])

    def test_b_line_17_edited_in_place_is_error(self) -> None:
        lines = _repo_raw_lines()
        row = json.loads(lines[16])
        row.update(reader_kind="human_outside", reader_locator=MODEL_LOCATOR)
        lines[16] = json.dumps(row)
        _, errors, _ = _run_pinned(lines)
        self.assertTrue(any("Line 17" in e and "pinned SHA-256" in e for e in errors), errors)

    def test_b_legacy_edit_is_error_not_warning_even_without_strict(self) -> None:
        lines = _repo_raw_lines()
        lines[16] = lines[16] + " "
        _, errors, warnings = _run_pinned(lines, strict=False)
        self.assertTrue(any("Line 17" in e for e in errors), errors)
        self.assertFalse(any("pinned SHA-256" in w for w in warnings), warnings)

    def test_b_deleted_legacy_line_is_error(self) -> None:
        lines = _repo_raw_lines()
        del lines[4]
        _, errors, _ = _run_pinned(lines)
        self.assertTrue(any("pinned SHA-256" in e or "missing" in e for e in errors), errors)

    def test_b_truncated_file_reports_missing_legacy_rows(self) -> None:
        _, errors, _ = _run_pinned(_repo_raw_lines()[:10])
        self.assertTrue(any("Line 18" in e and "missing" in e for e in errors), errors)

    def test_c_later_amendment_swapping_locator_rejected(self) -> None:
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        confirm = _amend("PRED-0100", **CONFIRMED)
        swap = _amend("PRED-0100", amendment_date="2026-11-29", reader_locator="Gemini 4 Argon")
        _, errors, _ = _run([row, confirm, swap])
        self.assertTrue(any("Line 3" in e for e in errors), errors)

    def test_c_later_amendment_swapping_to_another_valid_locator_rejected(self) -> None:
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        swap = _amend("PRED-0100", reader_locator="https://example.org/other")
        _, errors, _ = _run([row, _amend("PRED-0100", **CONFIRMED), swap])
        self.assertTrue(any("cannot be changed" in e for e in errors), errors)

    def test_c_later_amendment_downgrading_kind_rejected(self) -> None:
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        down = _amend("PRED-0100", reader_kind="model_cross_family")
        _, errors, _ = _run([row, _amend("PRED-0100", **CONFIRMED), down])
        self.assertTrue(any("merged record" in e for e in errors), errors)

    def test_c_later_fully_valid_confirmation_is_accepted(self) -> None:
        row = _base_row("PRED-0100", checked_by_outside_reader=True)
        again = _amend("PRED-0100", **{**CONFIRMED, "reader_locator": "https://example.org/review/43"})
        _, errors, _ = _run([row, _amend("PRED-0100", **CONFIRMED), again])
        self.assertEqual(errors, [])

    def test_d_own_org_locators_rejected(self) -> None:
        for locator in (
            "senseiewok/cf-lab#5",
            "SenseiEwok/cf-research#9",
            "https://github.com/senseiewok/cf-lab/pull/5",
            "https://github.com/SenseiEwok/cf-lab/pull/5",
            "https://www.github.com/senseiewok/cf-lab/issues/1",
        ):
            with self.subTest(locator=locator):
                self.assertIn("own organisation", locator_problem(locator) or "")
        row = _base_row(checked_by_outside_reader=True, reader_kind="human_outside",
                        reader_locator="senseiewok/cf-lab#5")
        _, errors, _ = _run([row])
        self.assertTrue(any("own organisation" in e for e in errors), errors)

    def test_d_other_github_locators_accepted(self) -> None:
        for locator in ("https://github.com/someone/repo/pull/5", "someone/repo#5"):
            self.assertIsNone(locator_problem(locator), locator)

    def test_e_denylist_is_word_bounded_and_extended(self) -> None:
        for word in ("hydrogen", "carbon", "neon", "argon", "deepseek", "grok", "bonsai", "flint", "codex",
                     "copilot", "o3", "phi", "command-r"):
            with self.subTest(word=word):
                self.assertIn("names a model", locator_problem(f"https://example.org/{word.title()}/review") or "")
        self.assertIn("names a model", locator_problem("https://example.org/reports/Hydrogen-review") or "")
        self.assertIsNone(locator_problem("https://example.org/reports/2026/review-1"))
        self.assertIsNone(locator_problem("https://example.org/philosophy/carbonate"))

    def test_f_non_string_id_is_clear_error_not_crash(self) -> None:
        for bad in ([1], {"a": 1}, 7, None):
            with self.subTest(bad=bad):
                row = _base_row()
                row["id"] = bad
                _, errors, _ = _run([row])
                self.assertTrue(any("and be a string, got " + type(bad).__name__ in e for e in errors), errors)
        _, errors, _ = _run([_amend(target=["PRED-0001"])])
        self.assertTrue(any("amendment_of" in e for e in errors), errors)

    def test_h_repo_wording_amendments_present_and_change_nothing_else(self) -> None:
        lines = [json.loads(x) for x in _repo_raw_lines()]
        # Lines 38 to 42 are the five note-only wording amendments. Rows and amendments appended after them
        # (a new prediction, a later amendment) are not this test's business, so it must not look past line 42.
        self.assertGreaterEqual(len(lines), 42)
        notes_only = {}
        for r in lines[37:42]:
            self.assertEqual(set(r), {"amendment_of", "amendment_date", "amendment_note"})
            notes_only[r["amendment_of"]] = r["amendment_note"]
        self.assertEqual(set(notes_only), {"PRED-0010", "PRED-0011", "PRED-0012", "PRED-0013", "PRED-0016"})
        for note in notes_only.values():
            self.assertIn("session id", note)


class TestCLIExecution(unittest.TestCase):
    """Test CLI invocation of check_predictions.py."""

    def test_cli_strict_fails_on_repo_file_with_warning_count(self) -> None:
        cli_path = REPO_ROOT / "ledger" / "check_predictions.py"
        res = subprocess.run(
            [sys.executable, str(cli_path), "--file", str(PREDICTIONS_JSONL), "--json", "--strict"],
            capture_output=True,
            text=True,
        )
        report = json.loads(res.stdout)
        self.assertEqual(res.returncode, 1)
        self.assertEqual(report["warning_count"], 0)
        self.assertGreater(report["error_count"], 0)

    def test_cli_on_repo_file(self) -> None:
        cli_path = REPO_ROOT / "ledger" / "check_predictions.py"
        res = subprocess.run(
            [sys.executable, str(cli_path), "--file", str(PREDICTIONS_JSONL), "--json"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(res.returncode, 0, f"CLI exited with error: {res.stderr}")
        report = json.loads(res.stdout)
        self.assertEqual(report["status"], "PASS")
        self.assertEqual(report["error_count"], 0)


if __name__ == "__main__":
    unittest.main()
