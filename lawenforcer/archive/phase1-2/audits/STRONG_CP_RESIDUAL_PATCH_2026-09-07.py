#!/usr/bin/env python3
"""Prepared, NOT EXECUTED by the read-only reviewer.

Default/--check: validate the exact bounded replacement plan without writing.
--apply: root-owned integration, saving the original source before replacement.
No numerical ansatz is recalculated or generally invalidated by this patch.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "audits" / "STRONG_CP_RESIDUAL_PATCH_DATA_2026-09-07.json"


def labels(text):
    return Counter(re.findall(r"\\label\{([^}]+)\}", text))


def environment_balance(text):
    begins = Counter(re.findall(r"\\begin\{([^}]+)\}", text))
    ends = Counter(re.findall(r"\\end\{([^}]+)\}", text))
    return {key: begins[key] - ends[key] for key in begins.keys() | ends.keys()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    plan = json.loads(DATA.read_text(encoding="utf-8"))
    source = ROOT / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"
    original_bytes = source.read_bytes()
    bom = original_bytes.startswith(b"\xef\xbb\xbf")
    original = original_bytes.decode("utf-8-sig")
    newline = "\r\n" if "\r\n" in original else "\n"
    if newline == "\r\n" and "\n" in original.replace("\r\n", ""):
        raise RuntimeError("Mixed line endings: review manually before applying")
    before = original.replace("\r\n", "\n")
    after = before
    for operation in plan["operations"]:
        count = after.count(operation["old"])
        if count != 1:
            raise RuntimeError(f"{operation['name']}: expected one exact anchor, found {count}; no file written")
        after = after.replace(operation["old"], operation["new"], 1)
    if labels(before) != labels(after):
        raise RuntimeError("Label inventory changed; no file written")
    old_balance = environment_balance(before)
    new_balance = environment_balance(after)
    for name in old_balance.keys() | new_balance.keys():
        if old_balance.get(name, 0) != new_balance.get(name, 0):
            raise RuntimeError(f"Environment balance changed for {name}; no file written")
    digest = hashlib.sha256(original_bytes).hexdigest()
    backup = None
    if args.apply:
        backup = ROOT / "tmp" / "whole_construction_repair_2026-09-07" / "strong_cp" / "residual_cp"
        backup.mkdir(parents=True, exist_ok=True)
        backup = backup / f"monolith_pre_residual_cp_{digest[:16]}.tex"
        if backup.exists():
            if backup.read_bytes() != original_bytes:
                raise RuntimeError("Existing backup differs; no source written")
        else:
            backup.write_bytes(original_bytes)
        encoded = after.replace("\n", newline).encode("utf-8")
        if bom:
            encoded = b"\xef\xbb\xbf" + encoded
        source.write_bytes(encoded)
    print(json.dumps({"mode": "APPLIED" if args.apply else "CHECK ONLY",
                      "operations": len(plan["operations"]),
                      "labels_preserved": True,
                      "environment_balance_preserved": True,
                      "source_sha256_before": digest,
                      "backup": str(backup) if backup else None}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
