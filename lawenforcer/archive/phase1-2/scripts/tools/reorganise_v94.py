#!/usr/bin/env python3
"""Move the v94 top-level document sprawl into the foldered layout.

Written 2026-08-17.  The v94 root had accumulated 466 loose markdown files:
298 gate records, 114 topic documents and 54 prompts/workplans/audits, all
in one directory with the monolith, its build byproducts and the deposit
zips.  Finding "the current status of claim X" meant knowing which of six
overlapping ledgers was freshest.

This script is idempotent and re-runnable: files already in place are left
alone.  Run with --dry-run first.

BASENAMES ARE NEVER CHANGED.  The monolith cites 30 documents as bare
\\texttt{FILENAME.md} with no path, and the gate tooling keys off basenames,
so a move must preserve every name exactly.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

V94 = Path(__file__).resolve().parent.parent.parent

# --- documents that stay at the root -----------------------------------
ROOT_KEEP = {"../record/README_working_repository.md", "../record/START_HERE.md", "../record/STATUS_generated.md", "../record/PAPERS.md"}

# --- the normative set: the docs that define current truth --------------
CANON = {
    "FOUNDATION_CONTRACT_v94.md",
    "LOGICAL_CHAIN_v94.md",
    "PREDICTIONS_LEDGER_v94.md",
    "PREDICTIONS_LEDGER_v94.md",
    "GATE_INDEX.md",
    "SCRIPT_NUMBER_LEDGER.md",
    "CURRENT_STATE_LEDGER.md",
}

# --- publication-facing ------------------------------------------------
TO_PUBLICATION = {"ZENODO_DESCRIPTION.md"}

# --- reference ledgers that carry a gate number but are not gate records -
# build_gate_index.py keeps the same exclusion list; both of these cite a
# script early enough that the number extractor picks one up.
NOT_A_GATE = {"ADE_INPUT_DECOMPOSITION.md", "NUMERICAL_STACK_SETUP_v94.md"}

# --- programme-level audits, reviews and stocktakes ---------------------
# Topic-level audits (I3_DEPENDENCY_AUDIT etc.) are research documents and
# stay in topics/; only whole-programme retrospectives land here.
AUDIT_PREFIXES = (
    "PROGRAMME_STOCKTAKE", "PROGRAMME_AUDIT", "PROGRAMME_GAP_EVALUATION",
    "INDEPENDENT_AUDIT_REPORT", "AUDIT_FINDINGS_DETAIL", "STRUCTURE_REVIEW",
    "VERIFICATION_LEDGER", "VERAS_SERIES_COMPARISON", "SUBMISSION_READINESS",
    "P0_FIXES_CHANGELOG", "COHERENCY_CHECK", "STANDALONE_PASS_REPORT",
    "SCRIPT_CITATION_AUDIT", "LEAN_FORMALISATION_AUDIT",
    "EXTERNAL_LITERATURE_MECHANISM_REVIEW",
)

# --- forward-looking working documents ---------------------------------
WORKPLAN_PREFIXES = ("RESEARCH_PROMPT_", "NEXT_SESSION_PROMPT")
WORKPLAN_SUFFIXES = ("_PROMPT.md", "_WORKPLAN.md")

SCRIPT_RE = re.compile(r"`?(\d{2,4})_[A-Za-z0-9_]+\.py`?")
# Ten gate records open "(v94, script 479)" with no .py filename and no
# "Gate NNN" header, so both of the patterns above miss them.
LOOSE_SCRIPT_RE = re.compile(r"\bscript\s+(\d{2,4})\b", re.IGNORECASE)
GATE_HDR_RE = re.compile(
    r"^\s*(?:>\s*)?(?:#{1,6}\s*)?\*{0,2}Gate\s+(\d{2,4})\b",
    re.MULTILINE | re.IGNORECASE,
)


def load_gate_numbers() -> dict[str, int]:
    """file -> gate number, from the generated gates.json."""
    p = V94 / "gates.json"
    if not p.exists():
        return {}
    return {r["file"]: r["gate"]
            for r in json.loads(p.read_text(encoding="utf-8"))
            if r.get("gate")}


def gate_bin(path: Path, known: dict[str, int]) -> str:
    """Century bucket for a gate record, mirroring the ledger/ split.

    Ten gate documents carry no 'Gate NNN' registration header -- they open
    with '(v94, script NNN)' instead.  build_gate_index.py leaves those
    unnumbered; here the script number is an adequate filing key, since
    gate and script numbers advance together.
    """
    n = known.get(path.name)
    if n is None:
        head = "\n".join(
            path.read_text(encoding="utf-8", errors="replace").split("\n")[:40])
        m = (GATE_HDR_RE.search(head) or SCRIPT_RE.search(head)
             or LOOSE_SCRIPT_RE.search(head))
        if m:
            n = int(m.group(1))
    if n is None:
        return "gates/unnumbered"
    lo = (n // 100) * 100
    return f"gates/{lo:03d}-{lo + 99:03d}"


def classify(path: Path, known: dict[str, int]) -> str | None:
    """Destination directory relative to V94, or None to leave in place.

    Order matters.  Naming drifted over the programme's life: 122 genuine
    gate records predate the "_GATE_v94.md" convention (WP1_KREIN_TRACE_
    SUMMARY.md *is* the gate 88 record), so a gate number in gates.json has
    to count as evidence of gate-hood.  But that number is extracted from
    the first script the document cites, which means prompts and ledgers
    pick one up merely by referring to a gate -- RESEARCH_PROMPT_input3 gets
    95, NEXT_SESSION_PROMPT_2026-07-31 gets 197.  So the workplan and audit
    rules must be tested BEFORE the gate-number rule, not after it.
    """
    name = path.name
    if name in ROOT_KEEP:
        return None
    if name in CANON:
        return "canon"
    if name in TO_PUBLICATION:
        return "publication"
    if name.startswith(WORKPLAN_PREFIXES) or name.endswith(WORKPLAN_SUFFIXES):
        return "workplans"
    if name.startswith(AUDIT_PREFIXES):
        return "audits"
    if name not in NOT_A_GATE and (name.endswith("_GATE_v94.md") or name in known):
        return gate_bin(path, known)
    return "topics"


def main() -> int:
    dry = "--dry-run" in sys.argv
    known = load_gate_numbers()

    moves: list[tuple[Path, Path]] = []
    for p in sorted(V94.glob("*.md")):
        dest_dir = classify(p, known)
        if dest_dir is None:
            continue
        moves.append((p, V94 / dest_dir / p.name))

    # The paper and its build inputs get their own home.
    for extra in ("sm_from_lorentzian_metrics_standalone_clean.tex",
                  "sm_from_lorentzian_metrics_standalone_clean.pdf",
                  "discrete_sector_parameter_free.tex",
                  "tectonic.exe"):
        src = V94 / extra
        if src.exists():
            moves.append((src, V94 / "paper" / extra))

    # gates.json is generated data for the canon index; keep them together.
    if (V94 / "gates.json").exists():
        moves.append((V94 / "gates.json", V94 / "canon" / "gates.json"))
    if (V94 / "AUDIT_RAW_DATA.json").exists():
        moves.append((V94 / "AUDIT_RAW_DATA.json",
                      V94 / "audits" / "AUDIT_RAW_DATA.json"))

    tally: dict[str, int] = {}
    collisions: list[str] = []
    for src, dst in moves:
        rel = dst.parent.relative_to(V94).as_posix()
        tally[rel] = tally.get(rel, 0) + 1
        if dst.exists() and src.resolve() != dst.resolve():
            collisions.append(f"{src.name} -> {rel}/ (already exists)")

    if collisions:
        print(f"REFUSING TO MOVE: {len(collisions)} name collisions")
        for c in collisions[:20]:
            print("  " + c)
        return 1

    for rel, n in sorted(tally.items()):
        print(f"{n:>4}  {rel}/")
    print(f"{'-' * 34}\n{len(moves):>4}  files total")

    if dry:
        print("\n(dry run -- nothing moved)")
        return 0

    for src, dst in moves:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dst))
    print(f"\nmoved {len(moves)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
