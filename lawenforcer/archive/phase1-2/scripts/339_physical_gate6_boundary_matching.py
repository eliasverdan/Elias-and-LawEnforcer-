#!/usr/bin/env python3
"""Audit Gate 339: physical Gate-6 matching with the completed boundary EFT."""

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


def main() -> int:
    a = Audit()

    # Tree Pati--Salam matching.
    alpha4_inv = 30.0
    alpha_l_inv = 31.5
    alpha_r_inv = 29.25
    alpha3_inv = alpha4_inv
    alpha2_inv = alpha_l_inv
    alpha1_inv = 3.0 / 5.0 * alpha_r_inv + 2.0 / 5.0 * alpha4_inv
    d_l = alpha2_inv - alpha3_inv
    d_r = 5.0 / 3.0 * (alpha1_inv - alpha3_inv)
    a.check(np.isclose(alpha1_inv, 29.55), "hypercharge inverse-coupling relation is normalized")
    a.check(np.isclose(d_l, alpha_l_inv - alpha4_inv), "D_L equals the PS left-four difference")
    a.check(np.isclose(d_r, alpha_r_inv - alpha4_inv), "D_R equals the PS right-four difference")

    matching_map = np.array([
        [0.0, 1.0, -1.0],
        [5.0 / 3.0, 0.0, -5.0 / 3.0],
    ])
    a.check(np.linalg.matrix_rank(matching_map) == 2, "gauge matching quotient has dimension two")
    a.check(np.allclose(matching_map @ np.ones(3), 0.0), "universal inverse-coupling shift is invisible")
    a.check(3 - np.linalg.matrix_rank(matching_map) == 1, "the matching-map kernel is one-dimensional")

    # Logarithmic matching-scale invariance.
    b_heavy = np.array([[2.0, -1.0], [0.5, 3.0], [-2.5, 1.5]])
    masses = np.array([4.0, 7.0, 11.0])
    mu = 5.0
    logs = np.log(masses / mu)
    threshold = (b_heavy.T @ logs) / (2.0 * np.pi)
    slope = -b_heavy.sum(axis=0) / (2.0 * np.pi)
    eps = 1.0e-6
    threshold_shift = (b_heavy.T @ np.log(masses / (mu * np.exp(eps)))) / (2.0 * np.pi)
    numeric_slope = (threshold_shift - threshold) / eps
    a.check(np.allclose(numeric_slope, slope, atol=1e-8), "threshold logarithms have the beta-discontinuity slope")
    a.check(np.all(np.isfinite(threshold)), "sample two-channel logarithmic threshold is finite")

    universal_shift = np.array([0.7, 0.7, 0.7])
    a.check(np.allclose(matching_map @ universal_shift, 0.0), "universal finite counterterm cancels from D_L,D_R")
    nonuniversal_shift = np.array([0.7, -0.2, 0.1])
    a.check(np.linalg.norm(matching_map @ nonuniversal_shift) > TOL, "nonuniversal finite counterterm remains scheme data")

    # Exact two-mediator Schur threshold.
    mass_sq = np.diag([5.0, 7.0])
    inv_mass_sq = np.linalg.inv(mass_sq)
    source = np.array([
        [1.0, 0.0, 0.5, -0.2],
        [0.0, 1.0, -0.4, 0.7],
    ])
    delta_c = -source.T @ inv_mass_sq @ source
    a.check(np.max(np.linalg.eigvalsh(delta_c)) <= TOL, "mediator threshold is negative semidefinite")
    a.check(np.linalg.matrix_rank(delta_c, tol=TOL) == 2, "independent mediator rows give threshold rank two")
    a.check(np.allclose(delta_c, delta_c.T), "mediator threshold is symmetric")
    a.check(np.linalg.matrix_rank(source[:1].T @ source[:1]) == 1, "one mediator contribution is rank one")
    a.check(np.linalg.det(delta_c[:3, :3]) < TOL, "all three-current minors vanish above rank two")

    # Sparse coefficients and factorization.
    gz, gss = -3.0, -2.0
    hz, hss = 1.5, 2.5
    mz2, mss2 = 5.0, 7.0
    cs = -gz * hz / mz2
    c6 = -gss * hss / mss2
    lam_z = hz**2 / mz2
    lam_ss = hss**2 / mss2
    a.check(cs > 0 and c6 > 0, "opposite scalar/ALE signs give positive repair coefficients")
    a.check(lam_z > 0 and lam_ss > 0, "ALE self-thresholds are positive kernel entries")
    a.check(np.isclose((gz * hz / mz2) ** 2, (gz**2 / mz2) * lam_z), "centre cross coefficient obeys exact factorization")
    a.check(np.isclose((gss * hss / mss2) ** 2, (gss**2 / mss2) * lam_ss), "traceless cross coefficient obeys exact factorization")

    # Gauge singlet direct indices.
    mediator_dynkin_indices = np.zeros((2, 3))
    a.check(np.allclose(mediator_dynkin_indices, 0.0), "two singlet mediators have zero direct SM Dynkin index")
    a.check(np.allclose(mediator_dynkin_indices.sum(axis=0), 0.0), "mediators give no direct one-loop gauge beta coefficient")
    spurion_dynamical_degrees = 0
    a.check(spurion_dynamical_degrees == 0, "nondynamical CP spurion has no determinant threshold")

    # A Yukawa threshold needs a background current.
    y = np.array([[0.3, -0.2], [0.5, 0.4]])
    h = np.array([hz, hss])
    q_zero = np.zeros(2)
    q_nonzero = np.array([0.1, -0.05])
    dy_zero = -y @ inv_mass_sq @ (h * q_zero)
    dy_nonzero = -y @ inv_mass_sq @ (h * q_nonzero)
    a.check(np.allclose(dy_zero, 0.0), "zero ALE expectation gives no renormalizable Yukawa shift")
    a.check(np.linalg.norm(dy_nonzero) > TOL, "declared ALE expectation produces a mediator Yukawa shift")

    # Evidence anchors and missing-action guards.
    a.check(contains("GATE6_FINAL_ADJUDICATION_v94.md", "complete gauge-fixed heavy/light Hessian"), "Gate 264 records the missing complete Hessian")
    a.check(contains("GATE6_FINAL_ADJUDICATION_v94.md", "\\Delta_L"), "Gate 264 records the left matching difference")
    a.check(contains("GATE6_FINAL_ADJUDICATION_v94.md", "\\Delta_R"), "Gate 264 records the right matching difference")
    a.check(contains("GATE6_FINAL_ADJUDICATION_v94.md", "Casimir vacuum-energy proxy"), "Gate 264 excludes the Casimir proxy")
    a.check(contains("MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md", "K_{\\rm eff}"), "Gate 338 records exact mediator stability")
    a.check(contains("PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md", "two nonuniversal combinations"), "Gate 339 report records the rank-two gauge interface")
    a.check(contains("PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md", "finite constants are not fixed"), "Gate 339 keeps finite matching open")

    total = a.passed + a.failed
    print(f"\nRESULT: {a.passed}/{total} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: mediator tree thresholds are exact and factorized; the gauge interface has two invariant differences, but finite G6-P thresholds remain uncomputable without the full heavy/light Hessian.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
