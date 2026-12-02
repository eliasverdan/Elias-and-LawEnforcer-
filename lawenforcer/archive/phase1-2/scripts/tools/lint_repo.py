#!/usr/bin/env python3
"""
lint_repo.py  --  mechanical consistency checks over the v94 corpus.

Checks the classes of defect that were found BY HAND in the 522-537 arc, so
they surface automatically next time:

  L1  every \\ref has a \\label                  (dangling cross-references)
  L2  every cited script number exists on disk   (gate 528 found a theorem
                                                  citing a route it disclaimed)
  L3  every cited .md proof note exists          (broken paper->note links)
  L4  every predictions-ledger row has a status and a falsification condition
  L5  soft flag: "not yet derived" / "no such consumer" / "never computed"
      style claims, which go stale silently -- exactly how the scope note came
      to say a Starobinsky mass had "no such consumer" after one was built

L1-L4 are hard checks.  L5 is a REVIEW LIST, not a failure: it prints claims
whose truth has to be re-confirmed by a human periodically.

Usage:  python scripts/tools/lint_repo.py [--strict]
        --strict makes L5 findings count toward the exit code
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gatelib import Cert, tex, norm, doc_paths, find_doc  # noqa: E402

V94 = Path(__file__).resolve().parent.parent.parent
MONO = "sm_from_lorentzian_metrics_standalone_clean.tex"
PRED = find_doc("PREDICTIONS_LEDGER_v94.md") or V94 / "PREDICTIONS_LEDGER_v94.md"

STALE_PHRASES = [
    "not yet derived", "no such consumer", "never computed",
    "has never been", "not available", "is not claimed",
    "remains open", "not performed here",
]


def md_cells(row: str) -> list[str]:
    """Split a markdown table row on cell separators only.

    A naive split('|') breaks on two things this ledger contains: pipes inside
    inline code spans (`|V_cb|`, `|d1|=|d2|`) and markdown-escaped pipes
    (\\|Omega_K\\|).  Version 1 of this lint ignored both and reported four
    rows as lacking a falsification condition when row 21's is 602 characters
    long; version 2 fixed only the code spans and still mis-parsed three.
    Mask both, split, restore.
    """
    spans: list[str] = []

    def stash(m: re.Match) -> str:
        spans.append(m.group(0))
        return f"\x00{len(spans) - 1}\x00"

    masked = re.sub(r"`[^`]*`", stash, row)
    masked = re.sub(r"\\\|", stash, masked)
    cells = [x.strip() for x in masked.strip().strip("|").split("|")]
    return [re.sub(r"\x00(\d+)\x00", lambda m: spans[int(m.group(1))], x)
            for x in cells]


def main() -> int:
    strict = "--strict" in sys.argv
    c = Cert("lint", "repo consistency lint",
             "Mechanical checks for the defect classes found by hand in 522-537.")
    src = tex.load(MONO)

    # ---------------------------------------------------------------- L1
    c.section("L1  dangling cross-references")
    refs, labels = tex.refs(src), tex.labels(src)
    dangling = sorted(refs - labels)
    c.check("every \\ref resolves to a \\label", not dangling,
            f"{len(refs)} refs, {len(labels)} labels"
            + (f"; DANGLING: {dangling[:6]}" if dangling else ""))

    unused = sorted(labels - refs)
    c.determine("labels defined but never referenced", f"{len(unused)}")

    # ---------------------------------------------------------------- L2
    c.section("L2  cited scripts exist on disk")
    cited = tex.cited_scripts(src)
    on_disk = {int(p.name.split("_")[0])
               for p in (V94 / "scripts").glob("*.py")
               if p.name[:1].isdigit()}
    missing = sorted(cited - on_disk)
    c.check("every cited script number exists", not missing,
            f"{len(cited)} cited, {len(on_disk)} on disk"
            + (f"; MISSING: {missing[:8]}" if missing else ""))

    # ---------------------------------------------------------------- L3
    c.section("L3  cited proof notes exist")
    notes = set(re.findall(r"\\textsf\{([A-Za-z0-9_\\]+\.md)\}", src))
    notes = {n.replace("\\_", "_") for n in notes}
    present = {p.name for p in doc_paths()}
    absent = sorted(notes - present)
    c.check("every cited .md proof note exists", not absent,
            f"{len(notes)} cited" + (f"; MISSING: {absent[:6]}" if absent else ""))

    # ---------------------------------------------------------------- L4
    c.section("L4  predictions ledger completeness")
    if PRED.exists():
        rows = [ln for ln in PRED.read_text(encoding="utf-8",
                                            errors="replace").split("\n")
                if re.match(r"^\|\s*\d+\s*\|", ln)]
        c.determine("numbered prediction rows", len(rows))
        thin = [md_cells(r)[0] for r in rows if len(md_cells(r)) < 6]
        c.check("every row has all six columns", not thin,
                f"thin rows: {thin}" if thin else "")
        nofalsi = [cs[0] for r in rows
                   if len(cs := md_cells(r)) >= 6 and len(cs[5]) < 40]
        c.check("every row carries a falsification condition", not nofalsi,
                f"rows lacking one: {nofalsi}" if nofalsi else "")
    else:
        c.check("predictions ledger present", False)

    # ---------------------------------------------------------------- L5
    c.section("L5  claims that go stale silently  (REVIEW LIST, not failures)")
    found: list[tuple[str, str]] = []
    for phrase in STALE_PHRASES:
        for m in re.finditer(re.escape(phrase), src, flags=re.I):
            ctx = norm(src[max(0, m.start() - 90): m.end() + 90])
            found.append((phrase, ctx))
    c.determine("stale-prone claims in the monolith", len(found))
    seen: set[str] = set()
    shown = 0
    for phrase, ctx in found:
        if phrase in seen or shown >= 8:
            continue
        seen.add(phrase)
        shown += 1
        print(f"      \"{phrase}\"  ...{ctx[:130]}...")
    print("\n      Each of these asserts something is ABSENT. Re-confirm "
          "periodically:")
    print("      the scope note said a Starobinsky mass had 'no such consumer'")
    print("      for weeks after the 483-486 arc built one.")

    c.assert_("L5 is a review list, not a lint failure. Absence claims cannot "
              "be verified mechanically -- only re-read.",
              "gate 533/534 post-mortem")

    rc = c.report()
    if strict and found:
        print(f"\n--strict: {len(found)} stale-prone claims to review")
        return 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
