#!/usr/bin/env python3
"""No-fit positivity health check for the Route-H Wentzell successor.

This reads the frozen synthetic Card only.  It does not alter coefficients or
infer the still-missing canonically normalized hypercharge direction.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def hermitian(encoded: dict[str, list[list[float]]]) -> np.ndarray:
    return np.asarray(encoded["real"], dtype=float) + 1j * np.asarray(
        encoded["imag"], dtype=float
    )


def eigs(matrix: np.ndarray) -> list[float]:
    return [float(value) for value in np.linalg.eigvalsh(matrix)]


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    card = json.loads(card_path.read_text(encoding="utf-8"))
    normal = card["boundary_gauge"]["normal"]
    junction = normal["junction"]

    octet = np.asarray(junction["octet_8_1_0"]["matrix"], dtype=float)
    weak = np.asarray(junction["weak_triplet_1_3_0"]["matrix"], dtype=float)
    neutral = np.asarray(
        junction["neutral_singlet_1_1_0"]["matrix"], dtype=float
    )
    charged = hermitian(junction["charged_singlet_1_1_1"]["matrix"])
    relative = np.array([1.0, -1.0]) / np.sqrt(2.0)

    full_spectra = {
        "junction.octet_8_1_0": eigs(octet),
        "junction.weak_triplet_1_3_0": eigs(weak),
        "junction.neutral_singlet_1_1_0": eigs(neutral),
        "junction.charged_singlet_1_1_1": eigs(charged),
    }
    octet_relative = float(relative @ octet @ relative)
    weak_relative = float(relative @ weak @ relative)
    neutral_lower = float(np.linalg.eigvalsh(neutral)[0])
    charged_spectrum = eigs(charged)

    scalar_entries = {
        "junction.leptoquark_3_1_2over3": float(
            junction["leptoquark_3_1_2over3"]["coefficient"]
        ),
        "junction.higgs_doublet_1_2_1over2": float(
            junction["higgs_doublet_1_2_1over2"]["coefficient"]
        ),
    }
    for side in ("short_far", "long_far"):
        for key, value in normal[side].items():
            if key != "support":
                scalar_entries[f"{side}.{key}"] = float(value)

    tested_margins = [
        *(value for spectrum in full_spectra.values() for value in spectrum),
        octet_relative,
        weak_relative,
        neutral_lower,
        *charged_spectrum,
        *scalar_entries.values(),
    ]
    tolerance = 1.0e-12
    negative_count = sum(value < -tolerance for value in tested_margins)
    result = {
        "status": (
            "PASS / SYNTHETIC-CARD-IN-PSD-WENTZELL-SUBCHART"
            if negative_count == 0
            else "FAIL / NEGATIVE-WENTZELL-MARGIN"
        ),
        "coefficient_changes": 0,
        "card_sha256": sha256(card_path),
        "full_block_eigenvalues": full_spectra,
        "route_h_compressions": {
            "junction.octet_relative_scalar": octet_relative,
            "junction.weak_relative_scalar": weak_relative,
            "junction.neutral_rank3_lower_bound": neutral_lower,
            "junction.neutral_note": (
                "basis-independent lower bound; exact rank-3 spectrum requires "
                "the canonically whitened hypercharge column absent from Card"
            ),
            "junction.charged_full_eigenvalues": charged_spectrum,
        },
        "zero_semidefinite_scalar_entries": scalar_entries,
        "minimum_tested_margin": min(tested_margins),
        "smallest_strictly_positive_tested_margin": min(
            value for value in tested_margins if value > tolerance
        ),
        "strictly_negative_entries_or_eigenvalues": negative_count,
        "zero_margin_count": sum(abs(value) <= tolerance for value in tested_margins),
        "tolerance": tolerance,
        "scope": {
            "synthetic_fixture_only": True,
            "maximal_card_indefinite_charts_excluded": False,
            "full_bfv_operator_positivity_proved": False,
            "strong_ellipticity_proved": False,
        },
    }
    result["script_sha256"] = sha256(Path(__file__).resolve())
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
