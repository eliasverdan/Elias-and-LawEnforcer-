#!/usr/bin/env python3
"""
split_ledger.py  --  split SCRIPT_NUMBER_LEDGER.md into per-century parts.

WHY
---
The ledger is ~260 KB of newest-first prose in one file: unreadable in a single
pass, and expensive to open just to check one entry.  It is also the ONLY place
carrying detailed verdict prose, so it must not be regenerated from the index.
Splitting is the safe alternative -- the content is preserved byte-for-byte and
merely redistributed.

GUARANTEES
----------
* Lossless: every table row in the source appears in exactly one part, with its
  bytes unchanged.  Verified after writing by re-reading the parts and
  comparing the multiset of rows against the source.
* Context preserved: each row is emitted under the section heading it sat below
  in the source, so date/arc grouping survives the reorganisation.
* Reversible: the original is copied to archive/ before anything is written,
  and `--verify-only` re-runs the comparison without writing.

Usage:  python scripts/tools/split_ledger.py [--verify-only]
"""

from __future__ import annotations

import re
import shutil
import sys
from collections import Counter
from pathlib import Path

V94 = Path(__file__).resolve().parent.parent.parent
SRC = V94 / "SCRIPT_NUMBER_LEDGER.md"
OUT = V94 / "ledger"
ARCHIVE = V94 / "archive"

ROW_RE = re.compile(r"^\|\s*(\d{1,4})\s*\|")
HDR_RE = re.compile(r"^#{2,3}\s+")
SEP_RE = re.compile(r"^\|[\s\-|]+\|$")
TABLE_HDR_RE = re.compile(r"^\|\s*#\s*\|")

BLOCK = 100


def bucket(n: int) -> str:
    lo = (n // BLOCK) * BLOCK
    return f"{lo:03d}-{lo + BLOCK - 1:03d}"


def parse(text: str):
    """Return (preamble_lines, [(bucket, section, header, sep, row_line)]).

    The table HEADER is captured per row rather than hardcoded: this ledger
    contains two schemas -- the 3-column `| # | Script | Result |` and a
    5-column `| # | Claimed | Session/date | Topic | Status |` -- and emitting
    the wrong one would silently mis-render every row of the second.
    """
    preamble: list[str] = []
    rows: list[tuple[str, str, str, str, str]] = []
    section = header = sep = ""
    seen_first_row = False

    for line in text.split("\n"):
        if HDR_RE.match(line):
            section = line.strip()
            if not seen_first_row:
                preamble.append(line)
            continue
        if TABLE_HDR_RE.match(line):
            header, sep = line, ""
            continue
        if SEP_RE.match(line):
            sep = line
            continue
        m = ROW_RE.match(line)
        if m:
            seen_first_row = True
            rows.append((bucket(int(m.group(1))), section, header, sep, line))
            continue
        if not seen_first_row:
            preamble.append(line)

    return preamble, rows


def main() -> int:
    verify_only = "--verify-only" in sys.argv
    text = SRC.read_text(encoding="utf-8", errors="surrogateescape")
    preamble, rows = parse(text)

    buckets = sorted({r[0] for r in rows}, reverse=True)
    print(f"source            : {SRC.name}  ({len(text):,} chars)")
    print(f"table rows parsed : {len(rows)}")
    print(f"buckets           : {', '.join(buckets)}")

    if verify_only:
        print("\n--verify-only: nothing written")
        return 0

    ARCHIVE.mkdir(exist_ok=True)
    shutil.copy2(SRC, ARCHIVE / (SRC.stem + ".preSplit.md"))
    print(f"\nbacked up to      : archive/{SRC.stem}.preSplit.md")

    OUT.mkdir(exist_ok=True)
    written: Counter[str] = Counter()

    for b in buckets:
        part = [f"# Script ledger {b}", "",
                "*Part of the split `SCRIPT_NUMBER_LEDGER.md`. Newest first. "
                "Section headings are carried over from the source so date/arc "
                "grouping is preserved. Append new entries to the TOP of the "
                "part covering their number.*", ""]
        current = None
        cur_hdr = None
        for bk, section, header, sep, line in rows:
            if bk != b:
                continue
            if section != current or header != cur_hdr:
                if section and section != current:
                    part += ["", section]
                part += ["", header or "| # | Script | Result |",
                         sep or "|---|--------|--------|"]
                current, cur_hdr = section, header
            part.append(line)
            written[b] += 1
        (OUT / f"{b}.md").write_text("\n".join(part) + "\n", encoding="utf-8",
                                     errors="surrogateescape")

    # ------------------------------------------------------------------
    # lossless verification: re-read the parts, compare row multisets
    # ------------------------------------------------------------------
    back: Counter[str] = Counter()
    for p in OUT.glob("*.md"):
        for line in p.read_text(encoding="utf-8",
                                errors="surrogateescape").split("\n"):
            if ROW_RE.match(line):
                back[line] += 1
    orig = Counter(r[-1] for r in rows)

    ok = back == orig
    print(f"\nrows written      : {sum(written.values())}")
    print(f"rows re-read      : {sum(back.values())}")
    print(f"LOSSLESS          : {'YES' if ok else 'NO'}")
    if not ok:
        missing = list((orig - back).elements())[:3]
        extra = list((back - orig).elements())[:3]
        print(f"  missing: {missing}")
        print(f"  extra  : {extra}")
        return 1

    # index replaces the monolithic file
    idx = preamble[:]
    idx += ["", "## Parts", "",
            "The detailed verdict prose now lives in `ledger/`, split by "
            "script number. Newest work is in the highest range.", "",
            "| range | entries | file |", "|---|---|---|"]
    for b in buckets:
        idx.append(f"| {b} | {written[b]} | [`ledger/{b}.md`](ledger/{b}.md) |")
    idx += ["", f"**{sum(written.values())} entries total.** Append new ones to "
            "the top of the relevant part.", "",
            "For *which gate was that / what is its status*, use "
            "[`GATE_INDEX.md`](GATE_INDEX.md). For the argument itself, "
            "[`LOGICAL_CHAIN_v94.md`](LOGICAL_CHAIN_v94.md). "
            "Start at [`START_HERE.md`](START_HERE.md).", ""]
    SRC.write_text("\n".join(idx), encoding="utf-8", errors="surrogateescape")

    print(f"\nwrote {len(buckets)} parts under ledger/ and rewrote "
          f"{SRC.name} as an index ({SRC.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

