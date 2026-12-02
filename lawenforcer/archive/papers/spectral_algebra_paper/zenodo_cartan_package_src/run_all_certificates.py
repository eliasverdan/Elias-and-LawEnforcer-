#!/usr/bin/env python3
"""Run and integrity-check the six optional Paper-I certificates."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent
CERTIFICATES = HERE / "certificates"
MANIFEST = HERE / "certificates_manifest.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    total_passed = 0
    total_expected = 0

    for record in manifest["certificates"]:
        path = CERTIFICATES / record["file"]
        expected_hash = record["sha256"]
        actual_hash = sha256(path)
        if actual_hash != expected_hash:
            print(f"FAIL integrity: {record['file']}")
            return 1

        completed = subprocess.run(
            [sys.executable, "-u", str(path)],
            cwd=HERE,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )
        print(f"\n===== {record['file']} =====")
        print(completed.stdout, end="")
        match = re.search(
            r"Script \d+ audit:\s*(\d+)/(\d+)", completed.stdout
        ) or re.search(r"(\d+)/(\d+) checks passed", completed.stdout)
        if completed.returncode != 0 or match is None:
            print(f"FAIL runner: return code {completed.returncode}")
            return 1

        passed, counted = map(int, match.groups())
        expected = int(record["expected_checks"])
        if passed != expected or counted != expected:
            print(
                f"FAIL count: expected {expected}/{expected}, "
                f"received {passed}/{counted}"
            )
            return 1
        total_passed += passed
        total_expected += expected

    print(f"\nGRAND TOTAL: {total_passed} / {total_expected}")
    return 0 if total_passed == total_expected == 87 else 1


if __name__ == "__main__":
    raise SystemExit(main())
