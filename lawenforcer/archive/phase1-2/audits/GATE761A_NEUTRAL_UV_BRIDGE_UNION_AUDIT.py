#!/usr/bin/env python3
"""Exact set-union audit for the finite neutral UV bridge 8 <= q <= 11.

The q>=8 and q>=10 compactified certificates use s=1/q and record every
unresolved rectangle.  The q>=11 certificate is complete.  This script takes
the exact union of their proved complements and writes the remaining bridge
as an explicit disjoint rectangle ledger.  It performs no new fit, threshold
change, or physical approximation.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any


AUDIT_DIR = Path(__file__).resolve().parent
Q8_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE_RESULT.json"
Q10_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_COMPACTIFIED_Q10_RESULT.json"
Q11_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_BRIDGE_UNION_RESULT.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def clipped_rectangle(
    entry: dict[str, Any], s0: float, s1: float
) -> dict[str, float] | None:
    left = max(float(entry["s0"]), s0)
    right = min(float(entry["s1"]), s1)
    if not right > left:
        return None
    return {
        "s0": left,
        "s1": right,
        "theta0": float(entry["theta0"]),
        "theta1": float(entry["theta1"]),
    }


def intersection(
    left: dict[str, Any], right: dict[str, Any], s0: float, s1: float
) -> dict[str, float] | None:
    low_s = max(float(left["s0"]), float(right["s0"]), s0)
    high_s = min(float(left["s1"]), float(right["s1"]), s1)
    low_t = max(float(left["theta0"]), float(right["theta0"]))
    high_t = min(float(left["theta1"]), float(right["theta1"]))
    if high_s <= low_s or high_t <= low_t:
        return None
    return {"s0": low_s, "s1": high_s, "theta0": low_t, "theta1": high_t}


def theta_bin(entry: dict[str, Any], theta_max: float) -> int:
    midpoint = 0.5 * (float(entry["theta0"]) + float(entry["theta1"]))
    return min(63, max(0, int(math.floor(64.0 * midpoint / theta_max))))


def main() -> None:
    q8 = load(Q8_PATH)
    q10 = load(Q10_PATH)
    q11 = load(Q11_PATH)
    if not bool(q11["certificate"]["complete"]):
        raise AssertionError("the q>=11 theorem must be complete")

    theta_max = float(q8["certificate"]["domain"]["theta"][1])
    s_11 = 1.0 / 11.0
    s_10 = 1.0 / 10.0
    s_8 = 1.0 / 8.0
    bridge_area = (s_8 - s_11) * theta_max
    u8 = q8["certificate"]["unresolved_boxes"]
    u10 = q10["certificate"]["unresolved_boxes"]

    remaining: list[dict[str, Any]] = []
    # On 8 <= q < 10 (s > 0.1), only the q>=8 atlas applies.
    for entry in u8:
        rectangle = clipped_rectangle(entry, s_10, s_8)
        if rectangle is not None:
            rectangle["source"] = "q8_unresolved_below_q10"
            remaining.append(rectangle)

    # On 10 <= q <= 11, a point remains open only if both atlases left it
    # unresolved.  The 64 theta bins are common ancestors of both dyadic
    # partitions and make the exact rectangle intersection inexpensive.
    u10_by_bin: dict[int, list[dict[str, Any]]] = {index: [] for index in range(64)}
    for entry in u10:
        u10_by_bin[theta_bin(entry, theta_max)].append(entry)
    for left in u8:
        if float(left["s1"]) <= s_11 or float(left["s0"]) >= s_10:
            continue
        for right in u10_by_bin[theta_bin(left, theta_max)]:
            rectangle = intersection(left, right, s_11, s_10)
            if rectangle is not None:
                rectangle["source"] = "intersection_q8_q10_unresolved"
                remaining.append(rectangle)

    for entry in remaining:
        entry["q_min"] = 1.0 / float(entry["s1"])
        entry["q_max"] = 1.0 / float(entry["s0"])
        entry["bridge_area_fraction"] = (
            (float(entry["s1"]) - float(entry["s0"]))
            * (float(entry["theta1"]) - float(entry["theta0"]))
            / bridge_area
        )

    unresolved_fraction = sum(
        float(entry["bridge_area_fraction"]) for entry in remaining
    )
    sources: dict[str, dict[str, float | int]] = {}
    for source in ("q8_unresolved_below_q10", "intersection_q8_q10_unresolved"):
        subset = [entry for entry in remaining if entry["source"] == source]
        sources[source] = {
            "rectangles": len(subset),
            "bridge_area_fraction": sum(
                float(entry["bridge_area_fraction"]) for entry in subset
            ),
        }

    payload = {
        "result": "PARTIAL-FINITE-UV-BRIDGE-CERTIFICATE",
        "freeze": {"card_changes": 0, "threshold_changes": 0, "canonical_edits": 0},
        "domain": {
            "q": [8.0, 11.0],
            "s": [s_11, s_8],
            "theta": [0.0, math.pi],
        },
        "set_identity": (
            "U_bridge=(U8 intersect {s>=1/10}) union "
            "(U8 intersect U10 intersect {1/11<=s<=1/10}); q>=11 is certified"
        ),
        "partition": {
            "certified_area_fraction": 1.0 - unresolved_fraction,
            "unresolved_area_fraction": unresolved_fraction,
            "unresolved_rectangles": len(remaining),
            "source_breakdown": sources,
            "unresolved_q_min": min(float(entry["q_min"]) for entry in remaining),
            "unresolved_q_max": max(float(entry["q_max"]) for entry in remaining),
            "unresolved_theta_min": min(float(entry["theta0"]) for entry in remaining),
            "unresolved_theta_max": max(float(entry["theta1"]) for entry in remaining),
        },
        "unresolved_rectangles": remaining,
        "scope": {
            "finite_bridge_zero_exclusion_complete": not remaining,
            "q_at_least_11_zero_exclusion_complete": True,
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            Q8_PATH.name: sha256(Q8_PATH),
            Q10_PATH.name: sha256(Q10_PATH),
            Q11_PATH.name: sha256(Q11_PATH),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
    }
    OUTPUT_PATH.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "result": payload["result"],
                "partition": payload["partition"],
                "hashes": payload["hashes"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    if remaining:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
