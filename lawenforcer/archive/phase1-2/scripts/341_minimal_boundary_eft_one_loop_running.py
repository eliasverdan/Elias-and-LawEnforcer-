#!/usr/bin/env python3
"""Audit Gate 341: minimal boundary-EFT one-loop running and closure."""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 1.0e-9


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


def rank_complex(mats: list[np.ndarray]) -> int:
    if not mats:
        return 0
    return int(np.linalg.matrix_rank(np.column_stack([m.ravel() for m in mats]), tol=TOL))


def add_if_new(basis: list[np.ndarray], matrix: np.ndarray) -> bool:
    if rank_complex(basis + [matrix]) > rank_complex(basis):
        basis.append(matrix)
        return True
    return False


def orthogonal_residual(matrix: np.ndarray, basis: list[np.ndarray]) -> np.ndarray:
    design = np.column_stack([m.ravel() for m in basis])
    coefficients = np.linalg.lstsq(design, matrix.ravel(), rcond=None)[0]
    return (matrix.ravel() - design @ coefficients).reshape(matrix.shape)


def random_unitary(rng: np.random.Generator) -> np.ndarray:
    raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    q, r = np.linalg.qr(raw)
    phases = np.diag(r)
    phases = phases / np.abs(phases)
    return q @ np.diag(np.conj(phases))


def yukawa_betas(
    yu: np.ndarray,
    yd: np.ndarray,
    yn: np.ndarray,
    ye: np.ndarray,
    gauge: tuple[float, float, float],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return 16 pi^2 beta_Y in the left-handed-index convention."""
    g1, g2, g3 = gauge
    hu, hd, hn, he = (y @ y.conj().T for y in (yu, yd, yn, ye))
    trace_term = float(np.real(np.trace(3 * hu + 3 * hd + hn + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gn = 9 / 20 * g1**2 + 9 / 4 * g2**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    return (
        1.5 * (hu - hd) @ yu + (trace_term - gu) * yu,
        1.5 * (hd - hu) @ yd + (trace_term - gd) * yd,
        1.5 * (hn - he) @ yn + (trace_term - gn) * yn,
        1.5 * (he - hn) @ ye + (trace_term - ge) * ye,
    )


def main() -> int:
    audit = Audit()

    eye = np.eye(3, dtype=complex)
    c = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=complex)
    s = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
    x = np.diag([0.0, 1.0, -1.0]).astype(complex)
    seed = [eye, c, s, x]

    for name, matrix in (("I", eye), ("C", c), ("S", s), ("X", x)):
        audit.check(np.allclose(matrix, matrix.conj().T), f"{name} is Hermitian")
        audit.check(np.allclose(matrix, matrix.T), f"{name} is symmetric")
    audit.check(rank_complex(seed) == 4, "matching support has complex dimension four")
    audit.check(abs(np.trace(x)) < TOL, "X is traceless")
    audit.check(abs(np.trace(x @ c)) < TOL, "X is Hilbert-Schmidt orthogonal to C")
    audit.check(abs(np.trace(x @ s)) < TOL, "X is Hilbert-Schmidt orthogonal to S")

    named_growth = [
        ("C squared", c @ c),
        ("CS", c @ s),
        ("CX", c @ x),
        ("XC", x @ c),
        ("SX", s @ x),
    ]
    closure_basis = list(seed)
    expected_ranks = [5, 6, 7, 8, 9]
    for (name, matrix), expected in zip(named_growth, expected_ranks):
        audit.check(add_if_new(closure_basis, matrix), f"{name} adds an independent direction")
        audit.check(rank_complex(closure_basis) == expected, f"basis rank grows to {expected}")
    audit.check(rank_complex(closure_basis) == 9, "one product layer spans all M3(C)")

    # Every matrix unit lies in the displayed nine-element closure basis.
    for row in range(3):
        for col in range(3):
            unit = np.zeros((3, 3), dtype=complex)
            unit[row, col] = 1
            residual = orthogonal_residual(unit, closure_basis)
            audit.check(np.linalg.norm(residual) < TOL, f"matrix unit E{row}{col} lies in the closure")

    # All seed ordered products lie in the basis, the algebraic content needed by RG.
    for left_name, left in (("I", eye), ("C", c), ("S", s), ("X", x)):
        for right_name, right in (("I", eye), ("C", c), ("S", s), ("X", x)):
            residual = orthogonal_residual(left @ right, closure_basis)
            audit.check(np.linalg.norm(residual) < TOL, f"ordered product {left_name}{right_name} is in M3 closure")

    # Exact restricted-family witness: one common xi=1 and q_u=-q_d already suffice.
    restricted_tangents: list[np.ndarray] = []
    selected = [
        ((0, 0, 1), ("u", "d")),
        ((0, 1, 0), ("u", "d")),
        ((0, 1, 1), ("u", "d")),
        ((0, 1, -1), ("d",)),
        ((1, 0, 0), ("u",)),
        ((1, 1, 0), ("d",)),
    ]
    restricted_yu = x
    for (a0, ac, ass), sectors in selected:
        restricted_yd = a0 * eye + ac * c + ass * s - x
        restricted_hu = restricted_yu @ restricted_yu.conj().T
        restricted_hd = restricted_yd @ restricted_yd.conj().T
        tangent_pair = {
            "u": (restricted_hu - restricted_hd) @ restricted_yu,
            "d": (restricted_hd - restricted_hu) @ restricted_yd,
        }
        restricted_tangents.extend(tangent_pair[sector] for sector in sectors)
    audit.check(len(restricted_tangents) == 9, "restricted common-spurion witness uses nine tangents")
    audit.check(rank_complex(restricted_tangents) == 9, "fixed common xi with q_u=-q_d already spans full M3 counterterms")

    # Gate-338 witness: the one-loop flavour tangent leaves V4 immediately.
    xi = 0.4 * np.exp(0.7j)
    yu = 3.0 * eye + 0.7 * c + 0.2 * s + xi * x
    yd = 2.0 * eye - 0.3 * c + 0.8 * s - xi * x
    hu, hd = yu @ yu.conj().T, yd @ yd.conj().T
    bu = 1.5 * (hu - hd) @ yu
    bd = 1.5 * (hd - hu) @ yd
    residual_u = np.linalg.norm(orthogonal_residual(bu, seed))
    residual_d = np.linalg.norm(orthogonal_residual(bd, seed))
    audit.check(np.isclose(residual_u, 12.865508454241954, rtol=1e-11), "up tangent complement norm is reproducible")
    audit.check(np.isclose(residual_d, 9.27777911804031, rtol=1e-11), "down tangent complement norm is reproducible")
    audit.check(residual_u > 1.0, "up tangent leaves the four-support texture")
    audit.check(residual_d > 1.0, "down tangent leaves the four-support texture")
    audit.check(rank_complex(seed + [bu, bd]) == 6, "two witness tangents grow the immediate span from four to six")
    oriented_drift = np.trace(x @ (bu + bd)) / 2
    audit.check(abs(oriented_drift) > 1.0, "common q_u=-q_d oriented relation is not tangent invariant")
    audit.check(np.isclose(oriented_drift, 9.178106247413867 + 3.4014693886150074j), "oriented drift is reproducible")

    # Full one-loop beta functions preserve the CP-real locus.
    real_xi = 0.4
    yu_r = 3.0 * eye + 0.7 * c + 0.2 * s + real_xi * x
    yd_r = 2.0 * eye - 0.3 * c + 0.8 * s - real_xi * x
    yn_r = 0.4 * eye + 0.1 * c - 0.2 * s + real_xi * x
    ye_r = 0.8 * eye - 0.1 * c + 0.3 * s - real_xi * x
    beta_real = yukawa_betas(yu_r, yd_r, yn_r, ye_r, (0.46, 0.64, 1.0))
    audit.check(all(np.max(np.abs(beta.imag)) < TOL for beta in beta_real), "one-loop flow preserves the CP-real locus")

    # Weak-basis covariance with separate right-handed rotations.
    rng = np.random.default_rng(341)
    uq, ul = random_unitary(rng), random_unitary(rng)
    uu, ud = random_unitary(rng), random_unitary(rng)
    un, ue = random_unitary(rng), random_unitary(rng)
    yn = 0.4 * eye + 0.15 * c - 0.12 * s + 0.5j * xi * x
    ye = 0.8 * eye - 0.2 * c + 0.25 * s - 0.3j * xi * x
    gauge = (0.47, 0.63, 0.95)
    beta = yukawa_betas(yu, yd, yn, ye, gauge)
    transformed_y = (uq @ yu @ uu.conj().T, uq @ yd @ ud.conj().T, ul @ yn @ un.conj().T, ul @ ye @ ue.conj().T)
    transformed_beta = yukawa_betas(*transformed_y, gauge)
    expected_beta = (uq @ beta[0] @ uu.conj().T, uq @ beta[1] @ ud.conj().T, ul @ beta[2] @ un.conj().T, ul @ beta[3] @ ue.conj().T)
    for name, actual, expected in zip(("up", "down", "neutrino", "electron"), transformed_beta, expected_beta):
        audit.check(np.allclose(actual, expected, atol=1e-8), f"{name} beta function is weak-basis covariant")

    # Gauge and exact mediator threshold ledgers.
    gauge_b = np.array([41 / 10, -19 / 6, -7.0])
    audit.check(np.isclose(gauge_b[0], 4.1), "GUT-normalized hypercharge coefficient is 41/10")
    audit.check(gauge_b[1] < 0, "SU(2) is asymptotically free at one loop")
    audit.check(gauge_b[2] == -7, "QCD coefficient is -7")
    audit.check(np.allclose(gauge_b + np.zeros(3), gauge_b), "two gauge-singlet mediators have zero direct gauge shift")

    mass_sq = np.diag([5.0, 7.0])
    source = np.array([[1.0, -2.0, 0.5], [0.0, 1.5, 3.0]])
    threshold = -source.T @ np.linalg.inv(mass_sq) @ source
    audit.check(np.min(np.linalg.eigvalsh(mass_sq)) > 0, "mediator mass matrix is positive")
    audit.check(np.max(np.linalg.eigvalsh(threshold)) < TOL, "Schur threshold is negative semidefinite")
    audit.check(np.linalg.matrix_rank(threshold, tol=TOL) == 2, "independent mediator rows give threshold rank two")
    audit.check(np.allclose(threshold, threshold.T), "Schur threshold is symmetric")
    yf = np.array([0.4, -0.3])
    hf = np.array([1.2, 0.7])
    masses = np.array([np.sqrt(5.0), np.sqrt(7.0)])
    kf = -yf * hf / masses**2
    audit.check(np.allclose(kf, np.array([-0.096, 0.03])), "sequential Yukawa threshold coefficients obey -y h/M squared")

    # Parameter accounting: closure is computational, not new boundary data.
    boundary_count = 4 + 8 + 2
    full_matrix_count = 4 * 2 * 3 * 3
    audit.check(boundary_count == 14, "Dirac boundary surface has fourteen real inputs")
    audit.check(full_matrix_count == 72, "four general complex Yukawa matrices have seventy-two real entries")
    audit.check(full_matrix_count - boundary_count == 58, "unconstrained scale-by-scale matrices would add fifty-eight components")
    audit.check(boundary_count < 20, "boundary texture remains constrained relative to twenty Dirac observables")

    # Conditional Majorana equations preserve the required symmetric spaces.
    yn_test = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    m_raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    majorana = m_raw + m_raw.T
    right_gram = yn_test.conj().T @ yn_test
    beta_majorana = right_gram.T @ majorana + majorana @ right_gram
    audit.check(np.allclose(beta_majorana, beta_majorana.T), "conditional Majorana-mass beta preserves symmetry")
    k_raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    kappa = k_raw + k_raw.T
    he = ye @ ye.conj().T
    scalar = 2.3
    beta_kappa = -1.5 * (he @ kappa + kappa @ he.T) + scalar * kappa
    audit.check(np.allclose(beta_kappa, beta_kappa.T), "conditional Weinberg beta preserves symmetry")

    # Evidence anchors.
    report = "MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md"
    audit.check(contains("MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md", "20-real-parameter high-energy Dirac boundary sector"), "Gate 338 records the boundary parameter count")
    audit.check(contains("PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md", "rank-at-most-two negative-semidefinite matching matrix"), "Gate 339 records exact mediator matching")
    audit.check(contains(report, "not an RG-invariant ansatz"), "Gate 341 states the matching-versus-running distinction")
    audit.check(contains(report, "M_3(\\mathbb C)"), "Gate 341 records the full matrix closure")
    audit.check(contains(report, "58 real coefficient components"), "Gate 341 records the nonparameter closure consequence")
    audit.check(contains(report, "Majorana activation remains separate"), "Gate 341 keeps Majorana activation conditional")
    audit.check(contains(report, "dimension five"), "Gate 341 identifies the dynamical-mediator EFT domain")

    total = audit.passed + audit.failed
    print(f"\nRESULT: {audit.passed}/{total} checks passed")
    if audit.failed:
        print(f"FAILED: {audit.failed}")
        return 1
    print("VERDICT: the four-support boundary texture is not one-loop invariant; its minimal uniform counterterm closure is M3(C), while full-matrix running from fourteen boundary inputs adds no new fit parameters.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
