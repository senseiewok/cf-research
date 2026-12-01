"""Generate grounded structure cards and archive tables from the 24-entry CFTR citation sheet.

Enforces the soft-envelope rule (>= 6.0 A structures are table-only outlines, never sharp
3D tubes), excludes unpublished entries from the interactive picker, uses UniProt P13569
residue numbering (explicitly documenting 8EIQ's E1370Q vs E1371Q offset), and attaches
primary-grounded caveats per entry. Standard library only.
"""
from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT_SHEET = REPO / "films" / "measured-shapes-cftr" / "citation-sheet.json"

SOFT_ENVELOPE_MIN_RES_A = 6.0
CURATED_9_IDS = ("6MSM", "5UAK", "7SVR", "8FZQ", "6O2P", "7SVD", "8EIQ", "8UBR", "9DW9")
SOFT_ENVELOPE_IDS = ("8EJ1", "9DW4", "9DW7")
UNPUBLISHED_IDS = ("9Y1Q", "9Y4T")

RESEARCH_BOUNDARY = (
    "Only the protein's backbone is drawn. Medicines and other bound molecules are not shown. "
    "Differences between pictures may come from different samples, conditions, and resolution. "
    "Research, not medical advice."
)


def load_citation_sheet(path: Path = DEFAULT_SHEET) -> list[dict[str, Any]]:
    rows = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(rows, list) or not rows:
        raise ValueError(f"Empty or invalid citation sheet: {path}")
    return rows


def is_soft_envelope(row: dict[str, Any]) -> bool:
    return float(row["resolution_A"]) >= SOFT_ENVELOPE_MIN_RES_A or row.get("render") == "soft envelope"


def validate_curated_ids(rows: list[dict[str, Any]], curated_ids: tuple[str, ...] = CURATED_9_IDS) -> None:
    by_id = {r["pdb_id"]: r for r in rows}
    for pid in curated_ids:
        if pid not in by_id:
            raise ValueError(f"Curated structure {pid} missing from citation sheet")
        row = by_id[pid]
        if is_soft_envelope(row):
            raise ValueError(f"Curated structure {pid} ({row['resolution_A']} A) violates soft-envelope rule (>= {SOFT_ENVELOPE_MIN_RES_A} A)")
        if not row.get("peer_reviewed_paper"):
            raise ValueError(f"Curated structure {pid} has no peer-reviewed paper yet")


def format_differences_uniprot(row: dict[str, Any]) -> str:
    pid = row["pdb_id"]
    diff = (row.get("differences_from_uniprot_modelled") or "").strip()
    pdb_eng = (row.get("engineered_mutation_pdb") or "").strip()
    r508 = (row.get("cftr_residue_508") or "").strip()
    parts: list[str] = []
    if r508 == "F508del":
        parts.append("F508del (residue 508 absent)")
    if diff:
        if pid == "8EIQ" and pdb_eng == "E1370Q" and diff == "E1371Q":
            parts.append("E1371Q (UniProt numbering; PDB engineered field lists E1370Q due to delta-F508 offset)")
        elif not pdb_eng and "E1371Q" in diff:
            parts.append(f"{diff} (UniProt numbering; PDB engineered-mutation header left blank)")
        else:
            parts.append(f"{diff} (UniProt numbering)")
    return "; ".join(parts) if parts else "none recorded in modeled CFTR residues"


def build_card(row: dict[str, Any], curated_set: set[str] | None = None) -> dict[str, Any]:
    pid = row["pdb_id"]
    curated = curated_set if curated_set is not None else set(CURATED_9_IDS)
    soft = is_soft_envelope(row)
    published = bool(row.get("peer_reviewed_paper"))
    diff = (row.get("differences_from_uniprot_modelled") or "").strip()
    ligands = (row.get("ligands") or "").strip()
    other = (row.get("other_chains") or "").strip()

    if soft:
        render_status = "outline_only"
        status_label = f"Outline only ({row['resolution_A']} A)"
    elif not published:
        render_status = "unpublished_table_only"
        status_label = "Deposited, paper not yet published"
    elif pid in curated:
        render_status = "curated_3d"
        status_label = "In 3D viewer"
    else:
        render_status = "atomic_table_only"
        status_label = "Atomic coordinates (table only)"

    caveats: list[str] = [RESEARCH_BOUNDARY]
    if soft:
        caveats.append("Too blurry to place single residues cleanly; excluded from the sharp 3D tube picker and shown as a soft outline.")
    if row.get("cftr_residue_508") == "F508del":
        caveats.append("F508del protein with one added lab change, purified. Shows where compounds sat in this sample, not how well a medicine works in anyone.")
    if "E1371Q" in diff:
        caveats.append("Has a change made by scientists at UniProt position 1371 (E to Q), not found in patients.")
    if pid in ("8V7Z", "8V81"):
        caveats.append("Carries six changes made by scientists (S492P, S495P, A534P, I539T, R555K, E1371Q), none a patient variant.")
    if "laboratory tool" in ligands.lower() or "inhibitor" in ligands.lower():
        caveats.append("Contains a laboratory inhibitor, not a medicine.")
    elif "experimental" in ligands.lower() or "computer screening" in ligands.lower():
        caveats.append("Contains an experimental compound, not an approved medicine.")
    if "Bos taurus" in other:
        caveats.append("Its partner kinase (PKA-C, from cattle) is not drawn in the CFTR backbone trace.")
    if not published:
        caveats.append("Deposited in the PDB; paper not yet published (no DOI, not peer reviewed). Differs from UniProt P13569 at V470M; do not classify V470M as lab-made without a paper.")

    return {
        "pdb_id": pid,
        "released": row["released"],
        "resolution_A": row["resolution_A"],
        "render_status": render_status,
        "status_label": status_label,
        "in_curated_9": pid in curated,
        "pdb_title": row["pdb_title"],
        "residue_508": row["cftr_residue_508"],
        "differences_uniprot": format_differences_uniprot(row),
        "ligands": ligands or "none",
        "other_chains": other or "none",
        "citation": row["citation"],
        "doi": row.get("doi") or "",
        "peer_reviewed_paper": published,
        "licence": row["licence"],
        "caveats": caveats,
    }


def build_all_cards(rows: list[dict[str, Any]], curated_ids: tuple[str, ...] = CURATED_9_IDS) -> list[dict[str, Any]]:
    validate_curated_ids(rows, curated_ids)
    curated_set = set(curated_ids)
    ordered = sorted(rows, key=lambda r: (r["released"], r["pdb_id"]))
    return [build_card(r, curated_set) for r in ordered]


def render_24_table_html(cards: list[dict[str, Any]]) -> str:
    esc = html.escape
    body_rows: list[str] = []
    for c in cards:
        pid = esc(c["pdb_id"])
        rcsb = f'<a href="https://www.rcsb.org/structure/{pid}" rel="noopener noreferrer">{pid}</a>'
        if c["doi"]:
            paper = f'{esc(c["citation"])} (<a href="https://doi.org/{esc(c["doi"])}" rel="noopener noreferrer">DOI</a>)'
        else:
            paper = "Deposited, paper not yet published (not peer reviewed)"
        body_rows.append(
            "      <tr>"
            f'<th scope="row">{rcsb}</th>'
            f'<td>{esc(c["released"])}</td>'
            f'<td>{esc(str(c["resolution_A"]))} &Aring;</td>'
            f'<td>{esc(c["status_label"])}</td>'
            f'<td>{esc(c["residue_508"])}</td>'
            f'<td>{esc(c["differences_uniprot"])}</td>'
            f'<td>{esc(c["ligands"])}</td>'
            f"<td>{paper}</td>"
            "</tr>"
        )
    head = (
        '      <tr><th scope="col">PDB ID</th><th scope="col">Released</th><th scope="col">Resolution</th>'
        '<th scope="col">Model Status</th><th scope="col">Residue 508</th>'
        '<th scope="col">UniProt P13569 Differences</th><th scope="col">Ligands</th><th scope="col">Paper / DOI</th></tr>'
    )
    return (
        '<div class="cftr-tablewrap" tabindex="0" role="region" aria-label="All 24 human CFTR cryo-EM entries">\n'
        '  <table class="cftr-table">\n'
        "    <caption>24 human CFTR cryo-EM entries from a single RCSB PDB search on November 28, 2026 (CC0 1.0; not a complete census or timeline).</caption>\n"
        f"    <thead>\n{head}\n    </thead>\n    <tbody>\n" + "\n".join(body_rows) + "\n    </tbody>\n  </table>\n</div>"
    )


def export_meta_json(rows: list[dict[str, Any]], out_path: Path) -> list[dict[str, Any]]:
    cards = build_all_cards(rows)
    payload = {
        "schema_version": 1,
        "snapshot_date": "2026-11-28",
        "curated_9": list(CURATED_9_IDS),
        "soft_envelope_min_resolution_A": SOFT_ENVELOPE_MIN_RES_A,
        "entries": cards,
    }
    Path(out_path).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return cards
