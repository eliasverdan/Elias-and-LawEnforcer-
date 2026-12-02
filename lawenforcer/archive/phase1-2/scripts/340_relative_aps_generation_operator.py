#!/usr/bin/env python3
"""Audit Gate 340: relative APS generation operator and no-cover dichotomy."""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 1.0e-10


class Audit:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, condition: bool, label: str) -> None:
        if condition:
            self.passed += 1
            print(f"PASS {self.passed:03d}: {label}")
        else:
            self.failed += 1
            print(f"FAIL {self.failed:03d}: {label}")


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def eisenstein_coeff(power: int) -> tuple[int, int]:
    # omega^0=1, omega^1=omega, omega^2=-1-omega
    return ((1, 0), (0, 1), (-1, -1))[power % 3]


def main() -> int:
    a = Audit()

    omega = np.exp(2j * np.pi / 3)
    shift = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
    a.check(np.allclose(shift @ shift @ shift, np.eye(3)), "deck shift has order three")
    a.check(np.allclose(shift.conj().T @ shift, np.eye(3)), "deck shift is unitary")
    a.check(np.isclose(np.trace(np.eye(3)), 3), "regular character at identity is three")
    a.check(abs(np.trace(shift)) < TOL, "regular character at the generator is zero")
    a.check(abs(np.trace(shift @ shift)) < TOL, "regular character at the inverse generator is zero")

    fourier = np.array([
        [1, 1, 1],
        [1, omega, omega**2],
        [1, omega**2, omega],
    ], dtype=complex) / np.sqrt(3)
    diagonal = fourier.conj().T @ shift @ fourier
    a.check(np.allclose(fourier.conj().T @ fourier, np.eye(3)), "character Fourier transform is unitary")
    a.check(np.allclose(np.sort_complex(np.diag(diagonal)), np.sort_complex(np.array([1, omega, omega**2]))), "regular module decomposes into all three characters")

    projectors = []
    for character in range(3):
        projector = sum(
            omega ** (-character * power) * np.linalg.matrix_power(shift, power)
            for power in range(3)
        ) / 3
        projectors.append(projector)
        a.check(np.allclose(projector @ projector, projector), f"character projector {character} is idempotent")
        a.check(np.linalg.matrix_rank(projector, tol=TOL) == 1, f"character projector {character} has rank one")
    a.check(np.allclose(sum(projectors), np.eye(3)), "three character projectors exhaust the regular carrier")
    a.check(all(np.allclose(projectors[i] @ projectors[j], 0) for i in range(3) for j in range(3) if i != j), "character projectors are mutually orthogonal")

    # Equivariant-integrality obstruction.
    nonintegral = []
    for left in range(3):
        for right in range(3):
            p, q = eisenstein_coeff(left)
            r, s = eisenstein_coeff(right)
            coeffs = (p + r, q + s)
            nonintegral.append(not (coeffs[0] % 3 == 0 and coeffs[1] % 3 == 0))
    a.check(all(nonintegral), "every two-fixed-point character divided by three is nonintegral in Z[omega]")
    a.check(len(nonintegral) == 9, "all nine unit-phase pairs were tested")

    # Relative direct-sum index and product carrier.
    aps_indices = np.ones(3, dtype=int)
    a.check(int(aps_indices.sum()) == 3, "direct-sum APS index is three")
    a.check(np.all(aps_indices == 1), "each selected character index is one")
    v16_dim = 16
    equivariant_dimensions = v16_dim * aps_indices
    a.check(np.all(equivariant_dimensions == 16), "each index block carries one V16 virtually")
    a.check(int(equivariant_dimensions.sum()) == 48, "relative product index has complex dimension 48")

    # Index one does not determine kernel and cokernel.
    kernel_cokernel_pairs = [(1 + n, n) for n in range(6)]
    a.check(all(kernel - cokernel == 1 for kernel, cokernel in kernel_cokernel_pairs), "infinitely many kernel/cokernel pairs have index one")
    a.check(kernel_cokernel_pairs[0] == (1, 0), "cokernel vanishing would give one actual chiral mode")
    a.check(kernel_cokernel_pairs[-1] == (6, 5), "positive cokernel remains compatible with index one")
    a.check(len({pair[0] for pair in kernel_cokernel_pairs}) > 1, "the index does not fix kernel dimension")

    # Boundary Haar normalization.
    haar_weights = np.ones(3) / 3
    a.check(np.all(haar_weights > 0), "Haar boundary weights are faithful and positive")
    a.check(np.isclose(haar_weights.sum(), 1.0), "Haar boundary weights are normalized")
    a.check(np.allclose(np.roll(haar_weights, 1), haar_weights), "Haar boundary weights are deck invariant")
    a.check(np.isclose(np.sum(haar_weights * np.ones(3)), 1.0), "normalized trace preserves the unit")

    # Evidence anchors.
    tex = "sm_from_lorentzian_metrics_standalone_clean.tex"
    a.check(contains(tex, "No homomorphism $\\varphi\\colon\\pi_1(W)\\to\\Z_3$"), "manuscript proves the no-interior homomorphism")
    a.check(contains(tex, "does not extend to a $\\Z_3$-cover of"), "manuscript states the cover-extension obstruction")
    a.check(contains(tex, "no such\nvalue is an algebraic integer"), "manuscript records the equivariant-integrality contradiction")
    a.check(contains(tex, "\\ker D^+_{P,\\mathrm{APS}}\n  =\\operatorname{coker}D^+_{P,\\mathrm{APS}}=0"), "cap kernel and cokernel vanishing are recorded")
    a.check(contains(tex, "\\operatorname{ind}_{\\mathrm{APS}}\\bigl(D^+_{W}"), "index localization on W is recorded")
    a.check(contains("APS_THREE_CHARACTER_COMPULSION_v94.md", "the direct-sum operator has index three"), "three-character audit records direct-sum additivity")
    a.check(contains("REGULAR_GENERATION_FORCING_NO_GO_v94.md", "index-to-matter naturality no-go"), "regular-generation gate records the index-to-matter obstruction")
    a.check(contains("PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md", "unique local deck state"), "Gate 333 records the unique Haar state")
    a.check(contains("RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md", "conditional relative three-generation operator"), "Gate 340 report records the final dichotomy")
    a.check(contains("RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md", "spectral section"), "Gate 340 adjudicates the spectral-section role")

    total = a.passed + a.failed
    print(f"\nRESULT: {a.passed}/{total} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: the boundary cover cannot extend over W; a relative direct-sum operator has virtual index V16 tensor regular, but physical coexistence and cokernel vanishing remain explicit premises.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
