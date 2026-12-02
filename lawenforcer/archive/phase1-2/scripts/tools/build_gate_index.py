#!/usr/bin/env python3
"""
build_gate_index.py  --  machine-readable index of the v94 document corpus.

WHY THIS EXISTS
---------------
349 gate documents sit in one flat directory with no index, so every question
becomes grep archaeology, and there is no way to tell a LIVE document from a
RETRACTED or SUPERSEDED one without opening it.  The second problem is not
hypothetical: on 2026-08-09 two month-stale reports were read as current and a
whole line of work was aimed at a target that no longer existed.

Outputs, both regenerable:
  gates.json      -- machine-readable, one record per document
  GATE_INDEX.md   -- human-readable table, newest first

DESIGN RULES
------------
1. Status is INFERRED ONLY from an explicit banner already present in a
   document.  The tool never guesses that something is live.  Documents with no
   banner are reported as `unmarked` and counted, so the gap stays visible.
2. A field that is sometimes wrong is worse than an absent one.  The
   certificate tally is deliberately NOT extracted -- see the note in parse().
3. This source is ASCII-only.  An earlier version embedded a warning glyph in a
   regex; a shell rewrite mangled its encoding and silently disabled status
   detection.  Decoration is stripped at match time instead.

Usage:  python scripts/tools/build_gate_index.py [--check]
        --check is read-only: it reports stale generated outputs and exits
        non-zero if either output is stale or any document is unmarked.
"""

from __future__ import annotations

import json
import re
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gatelib import doc_paths  # noqa: E402

V94 = Path(__file__).resolve().parent.parent.parent
# Both outputs live in canon/ since the 2026-08-17 reorganisation.
OUT_JSON = V94 / "canon" / "gates.json"
OUT_MD = V94 / "canon" / "GATE_INDEX.md"

# Documents that are ledgers/notes rather than gate records.
NON_GATE = {
    "SCRIPT_NUMBER_LEDGER.md", "PREDICTIONS_LEDGER_v94.md", "GATE_INDEX.md",
    "LOGICAL_CHAIN_v94.md", "CURRENT_STATE_LEDGER.md", "../record/README_working_repository.md",
    "../record/START_HERE.md", "../record/STATUS_generated.md", "ZENODO_DESCRIPTION.md", "../record/PAPERS.md",
    "ADE_INPUT_DECOMPOSITION.md", "NUMERICAL_STACK_SETUP_v94.md",
    "FOUNDATION_CONTRACT_v94.md",
    # canon syntheses of the 2026-09 construction passes: they cite scripts
    # early, so the number extractor would file them as unnumbered gates.
    "PROGRAMME_STATUS_2026-09-07.md", "CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    "CLASSICAL_REFERENCE_MODEL_2026-09-08.md",
}

BANNER_LINES = 12
STATUS_WORDS = ("RETRACTED", "VOID", "PARTLY STALE", "STALE", "SUPERSEDED")
CANON = {"PARTLY STALE": "STALE"}

VERDICT_EXIT_RE = re.compile(
    r"\*\*VERDICT:\s*EXIT\s+(.+?)\.\*\*", re.IGNORECASE | re.DOTALL)
LABELLED_EXIT_RE = re.compile(
    r"\*\*Exit:\*\*\s*\*\*(.+?)\.\*\*", re.IGNORECASE | re.DOTALL)
BOLD_EXIT_RE = re.compile(
    r"\*\*EXIT\s+(.+?)(?:\.\*\*|\*\*)", re.IGNORECASE | re.DOTALL)
PLAIN_EXIT_RE = re.compile(r"^\s*EXIT\s+([^\r\n]+)$", re.MULTILINE)
SELECTED_EXIT_RE = re.compile(
    r"\bselect(?:s|ed)?\s+EXIT\s+([0-9A-Z][0-9A-Za-z+/_-]*)\b",
    re.IGNORECASE,
)
EXIT_RE = re.compile(r"\bEXIT\s+([0-9A-Z][0-9A-Za-z+/_-]*)\b")
DATE_RE = re.compile(r"\b(20\d\d-\d\d-\d\d)\b")
SCRIPT_RE = re.compile(r"`?(\d{2,4}_[A-Za-z0-9_]+\.py)`?")

# The gate number comes from the registration header -- "**Gate NNN - date**"
# -- NOT from any mention of a gate anywhere in the text.  An earlier version
# mislabelled gate 534 as 533 because that document cites its predecessor
# before naming itself.
GATE_HDR_RE = re.compile(
    r"^\s*(?:>\s*)?(?:#{1,6}\s*)?\*{0,2}Gate\s+(\d{2,4})\b",
    re.MULTILINE | re.IGNORECASE,
)
# Two stronger self-declarations, tried BEFORE the loose header pattern.
#
# GATE_HDR_RE anchors to line start but cannot tell a registration header from
# a wrapped continuation of a "**Consumes:**" list.  Four documents declared
# "**Gate:** 414" on line 3 and were indexed from a consumed gate named at the
# start of line 6 -- 414 filed as 336, 417 as 337, 342 as 341, 338 as 339.
# Each mislabelling was contradicted by the document's own certificate
# filename (scripts/414_s_principle_orientation_bit.py, etc.).
GATE_DECL_RE = re.compile(r"^\*{2}Gate:\*{2}\s*(\d{2,4})\b", re.MULTILINE)
GATE_TITLE_RE = re.compile(r"^#{1,6}\s*Gate\s+(\d{2,4})\b",
                           re.MULTILINE | re.IGNORECASE)
GATE_FALLBACK_RE = re.compile(r"\bscripts?/(\d{2,4})_")


def banner_status(text: str) -> str:
    """Status from a deliberate banner in the opening lines, else 'unmarked'.

    A banner is a heading or blockquote line whose first WORD is a status word.
    Prose that merely mentions a retraction does not count -- an earlier version
    matched any occurrence and flagged the predictions ledger and the README as
    RETRACTED because they *describe* retractions.
    """
    for line in text.split("\n")[:BANNER_LINES]:
        s = line.strip()
        if not s or not (s.startswith("#") or s.startswith(">")):
            continue
        core = re.sub(r"^[^A-Za-z]+", "", s).upper()
        for w in STATUS_WORDS:
            if core.startswith(w):
                return CANON.get(w, w)
    return "unmarked"


def parse(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")

    gate = None
    m = (GATE_DECL_RE.search(text) or GATE_TITLE_RE.search(text)
         or GATE_HDR_RE.search(text) or GATE_FALLBACK_RE.search(text))
    if m:
        gate = int(next(g for g in m.groups() if g))

    ms = SCRIPT_RE.search(text)

    title = path.stem
    for line in text.split("\n"):
        s = line.strip()
        if s.startswith("# "):
            title = s[2:].strip()
            break

    # NO TALLY IS EXTRACTED.  Three successive regexes failed to separate the
    # certificate result from anomaly coefficients (36/360), the CS invariant
    # (1/3), solution counts (359/359) and cross-references to other gates --
    # gate 528's 14/14 came back as 11/11.  The tally lives in the gate
    # document and only there.  Re-add it only with a parser shown correct
    # against a hand-checked sample.
    half = text[len(text) // 3:]
    # Prefer an explicit final verdict.  Modern gates often use descriptive
    # exits (for example ``HKT CONDITIONAL MATCH``), so the historical
    # one-or-two-character regex silently dropped them.  Collapse wrapped
    # Markdown verdicts to one line, then retain the old token parser only as a
    # fallback for legacy gates.
    exit_value = None
    # Modern notes preregister several possible exits and append the actual
    # adjudication later.  Regex priority therefore cannot determine the
    # result: collect every explicit verdict form and use the last occurrence
    # in document order.
    explicit_exits: list[tuple[int, str]] = []
    for regex in (VERDICT_EXIT_RE, LABELLED_EXIT_RE, BOLD_EXIT_RE,
                  PLAIN_EXIT_RE, SELECTED_EXIT_RE):
        for match in regex.finditer(text):
            value = " ".join(match.group(1).replace("`", "").split())
            explicit_exits.append((match.start(), value))
    if explicit_exits:
        exit_value = max(explicit_exits, key=lambda item: item[0])[1]
    if exit_value is None:
        exits = EXIT_RE.findall(half) or EXIT_RE.findall(text)
        exit_value = exits[-1] if exits else None
    dates = DATE_RE.findall(text)

    return {
        "file": path.name,
        # Anything filed under ledger/ or audits/ is a running record or a
        # retrospective, not a gate registration.  Before the 2026-08-17
        # foldering these lived at the root and had to be named individually
        # in NON_GATE; the split ledgers (200-299.md ...) never were, so they
        # briefly counted as 5 unparsed "gate records" with no gate number.
        "kind": ("ledger"
                 if path.name in NON_GATE
                 or path.parent.name in ("ledger", "audits", "workplans")
                 else "gate"),
        "gate": gate,
        "script": ms.group(1) if ms else None,
        "title": title,
        "status": banner_status(text),
        "exit": exit_value,
        "date": max(dates) if dates else None,
        "bytes": path.stat().st_size,
    }


BANNER_DOC = """## The banner convention

A status is recognised **only** from a deliberate banner in the first 12 lines:
a heading or blockquote line whose first word is a status word. Prose that
merely *mentions* a retraction does not count.

New gate documents should open with one of:

```markdown
> # RETRACTED 2026-08-10
> # VOID - superseded by gate NNN
> # STALE - SUPERSEDED by gates NNN/NNN
> # PARTLY STALE - section N superseded
```

followed by a short paragraph saying what is withdrawn, what survives, and
where the successor is. Live documents need no banner.
"""


def main() -> int:
    check_mode = "--check" in sys.argv
    records = [parse(p) for p in doc_paths()]

    gates = [r for r in records if r["kind"] == "gate"]
    numbered = sorted((r for r in gates if r["gate"] is not None),
                      key=lambda r: (-r["gate"], r["file"]))
    unnumbered = [r for r in gates if r["gate"] is None]

    json_text = json.dumps(records, indent=1)

    by_status: dict[str, int] = {}
    for r in gates:
        by_status[r["status"]] = by_status.get(r["status"], 0) + 1

    L = [
        "# Gate index",
        "",
        f"*Generated {date.today().isoformat()} by "
        "`scripts/tools/build_gate_index.py`. Do not hand-edit - regenerate.*",
        "",
        f"**{len(records)} documents** - {len(gates)} gate records, "
        f"{len(records) - len(gates)} ledgers/notes",
        "",
        "## Status roll-up",
        "",
        "| status | count |",
        "|---|---|",
    ]
    for k in ("RETRACTED", "VOID", "STALE", "SUPERSEDED", "unmarked"):
        if k in by_status:
            L.append(f"| {k} | {by_status[k]} |")
    L += [
        "",
        "`unmarked` means the document carries no explicit status banner. It is",
        "**not** a claim that the document is live - it is the gap this index",
        "exists to make visible.",
        "",
        BANNER_DOC,
        "## Gates, newest first",
        "",
        "| gate | status | exit | title | file |",
        "|---|---|---|---|---|",
    ]
    for r in numbered:
        st = r["status"] if r["status"] != "unmarked" else ""
        exit_text = (r["exit"] or "")[:66]
        L.append(f"| {r['gate']} | {st} | {exit_text} "
                 f"| {(r['title'] or '')[:66]} | `{r['file']}` |")

    if unnumbered:
        L += ["", "## No gate number found", ""]
        L += [f"- `{r['file']}`" for r in sorted(unnumbered,
                                                 key=lambda x: x["file"])]

    md_text = "\n".join(L) + "\n"

    stale = []
    if check_mode:
        if not OUT_JSON.is_file() or OUT_JSON.read_text(
                encoding="utf-8", errors="replace") != json_text:
            stale.append(OUT_JSON.name)
        if not OUT_MD.is_file() or OUT_MD.read_text(
                encoding="utf-8", errors="replace") != md_text:
            stale.append(OUT_MD.name)
    else:
        OUT_JSON.write_text(json_text, encoding="utf-8")
        OUT_MD.write_text(md_text, encoding="utf-8")

    print(f"documents scanned : {len(records)}")
    print(f"gate records      : {len(gates)}  "
          f"({len(numbered)} numbered, {len(unnumbered)} unparsed)")
    for k, v in sorted(by_status.items(), key=lambda kv: -kv[1]):
        print(f"  {k:<12s}    : {v}")
    if check_mode:
        print("\n--check: generated outputs "
              + ("STALE: " + ", ".join(stale) if stale else "current"))
    else:
        print(f"\nwrote {OUT_JSON.name} and {OUT_MD.name}")

    if check_mode and (stale or by_status.get("unmarked")):
        if by_status.get("unmarked"):
            print(f"--check: {by_status['unmarked']} unmarked documents")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
