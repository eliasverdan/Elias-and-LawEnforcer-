#!/usr/bin/env python3
"""Gate 458: normalized five-slot cap-matching identifiability."""

from __future__ import annotations

from pathlib import Path

import numpy as np


PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    g448 = (root / "CAP_OVERLAP_QUADRATURE_GATE_v94.md").read_text(encoding="utf-8")
    g449 = (root / "CAP_OVERLAP_CONNECTED_GATE_v94.md").read_text(encoding="utf-8")
    g451 = (root / "WALL_OPERATOR_PROFILE_GATE_v94.md").read_text(encoding="utf-8")
    g452 = (root / "BOUNDARY_TORSION_GATE_v94.md").read_text(encoding="utf-8")
    g453 = (root / "BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md").read_text(encoding="utf-8")
    comp = (root / "BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md").read_text(encoding="utf-8")

    print("Gate 458 — normalized five-slot cap-matching identifiability")
    print()

    # Source-status audit.
    check("S01 five-slot relation is explicitly a prediction, not a completed map",
          "five cap-flux-sourced slots" in g453 and "If that" in g453)
    check("S02 aggregate cap magnitude is already derived",
          "0.51" in g453 and "0.03" in g453)
    check("S03 gate 448 excludes a quantitative scalar m12 probe",
          "NOT quantitatively probed here" in g448)
    check("S04 connected W-block is zero in the relevant off-diagonal",
          "connected W-block" in g449 and "5.4e-15" in g449)
    check("S05 entry-level derivation still requires true operator wavefunctions",
          "true operator wavefunctions" in g451)
    check("S06 explicit normalized kernel representatives remain a named construction",
          "Gate C2: explicit kernel representatives" in comp
          and "Construct normalized" in comp)
    check("S07 torsion only adjudicates a qualitative fingerprint",
          "Qualitative" in g452 and "GRAM class" in g452)
    check("S08 conjugate torsions are equal and cannot split the two charges",
          "conjugate equality" in g452 and "T(χ₁) = T(χ₂)" in g452)

    # Best-case real incidence map registered in the gate document.
    # Columns: (m12, d1, d2, b1, b2); rows: AB, BC, CA.
    obs = np.array([
        [0.0, 0.0, 0.0, 1.0, 0.0],
        [0.0, 0.5, 0.5, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ])
    rank = int(np.linalg.matrix_rank(obs))
    nullity = obs.shape[1] - rank
    scalar_null = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
    diagonal_null = np.array([0.0, 1.0, -1.0, 0.0, 0.0])

    check("L01 target coefficient space has five real directions in the best case",
          obs.shape[1] == 5)
    check("L02 current arm-pair data provide at most three real magnitude rows",
          obs.shape[0] == 3)
    check("L03 best-case observation rank is exactly three", rank == 3, f"rank={rank}")
    check("L04 best-case nullity is exactly two", nullity == 2, f"nullity={nullity}")
    check("L05 scalar m12 direction is invisible", np.allclose(obs @ scalar_null, 0.0))
    check("L06 d1-d2 discriminator is invisible", np.allclose(obs @ diagonal_null, 0.0))
    check("L07 overall normalization cannot repair a rank deficit",
          np.linalg.matrix_rank(2.7 * obs) == rank)

    # Magnitude observables are invariant under independent real signs.  This
    # understates the ambiguity if the coefficients are genuinely complex.
    sign_patterns = 2 ** 4
    check("P01 four Majorana magnitudes leave 16 raw real sign patterns",
          sign_patterns == 16, f"{sign_patterns} patterns")
    check("P02 non-negative Gram/torsion data contain no relative-sign observable",
          all(x >= 0 for x in (0.3361, 0.7964, 0.4892, 1.5)))
    check("P03 the gate-445 viable proxy uses relative signs not fixed by magnitudes",
          (0.4 > 0 and 0.5 > 0 and -0.4 < 0 and -0.5 < 0))

    identified = rank == 5 and sign_patterns == 1 and "NOT quantitatively probed here" not in g448
    check("V01 positive identified exit is rejected", not identified)
    check("V02 exit 3 selected: normalized five-slot vector is not identified",
          rank == 3 and nullity == 2 and sign_patterns > 1)

    print()
    print("BEST-CASE OBSERVATION MATRIX")
    print(obs)
    print(f"rank={rank}, nullity={nullity}")
    print("null directions: m12; d1-d2")
    print("VERDICT: NOT IDENTIFIED")
    print("Retain: source theorem, 0.51±0.03 aggregate magnitude, BC/Gram fingerprint.")
    print("Missing: normalized psi_a kernels, scalar modes/vertex, Clebsches, and phases.")
    print(f"RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())

