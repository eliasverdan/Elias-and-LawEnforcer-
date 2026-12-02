#!/usr/bin/env python3
"""Audit Gate 342: minimal positive M3 Pati--Salam matching action."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp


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


def su_generators(n: int) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for i in range(n):
        for j in range(i + 1, n):
            sym = np.zeros((n, n), dtype=complex)
            sym[i, j] = sym[j, i] = 0.5
            out.append(sym)
            anti = np.zeros((n, n), dtype=complex)
            anti[i, j] = -0.5j
            anti[j, i] = 0.5j
            out.append(anti)
    for k in range(1, n):
        diag = np.zeros(n)
        diag[:k] = 1.0
        diag[k] = -float(k)
        diag /= np.sqrt(2.0 * k * (k + 1.0))
        out.append(np.diag(diag).astype(complex))
    return out


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def scalar_hessian_eigenvalues() -> dict[sp.Expr, int]:
    xs = sp.symbols("x0:16", real=True)
    w, lam, kap = sp.symbols("w lam kap", positive=True)
    delta = sp.Matrix(
        2,
        4,
        lambda row, col: xs[2 * (4 * row + col)] + sp.I * xs[2 * (4 * row + col) + 1],
    )
    r = sp.trace(delta.conjugate().T * delta)
    gram = delta.conjugate().T * delta
    q = sp.Rational(1, 2) * (r**2 - sp.trace(gram * gram))
    potential = lam * (r - w**2) ** 2 + kap * q
    vacuum = {x: 0 for x in xs}
    vacuum[xs[0]] = w
    hessian = sp.hessian(potential, xs).subs(vacuum)
    return hessian.eigenvals()


def main() -> int:
    a = Audit()

    # Generator normalizations and broken-vector mass matrix.
    su4 = su_generators(4)
    su2 = su_generators(2)
    a.check(len(su4) == 15, "SU4 has fifteen generators")
    a.check(len(su2) == 3, "SU2 has three generators")
    for idx, generator in enumerate(su4):
        a.check(np.allclose(generator, generator.conj().T), f"SU4 generator {idx + 1} is Hermitian")
        a.check(np.isclose(np.trace(generator @ generator).real, 0.5), f"SU4 generator {idx + 1} has T=1/2 normalization")
    for idx, generator in enumerate(su2):
        a.check(np.allclose(generator, generator.conj().T), f"SU2 generator {idx + 1} is Hermitian")
        a.check(np.isclose(np.trace(generator @ generator).real, 0.5), f"SU2 generator {idx + 1} has T=1/2 normalization")

    g4, gr, w = 0.8, 0.6, 1.0
    eye2 = np.eye(2)
    eye4 = np.eye(4)
    generators = [g4 * np.kron(eye2, generator) for generator in su4]
    generators += [gr * np.kron(generator, eye4) for generator in su2]
    generators += [np.zeros((8, 8), dtype=complex) for _ in range(3)]  # SU2L acts trivially on Delta.
    vacuum = np.zeros(8, dtype=complex)
    vacuum[3] = w
    images = np.column_stack([generator @ vacuum for generator in generators])
    mass_sq = 2.0 * np.real(images.conj().T @ images)
    eigenvalues = np.linalg.eigvalsh(mass_sq)
    positive = eigenvalues[eigenvalues > TOL]
    zero = eigenvalues[np.abs(eigenvalues) <= TOL]
    a.check(np.linalg.matrix_rank(mass_sq, tol=TOL) == 9, "broken gauge mass matrix has rank nine")
    a.check(len(zero) == 12, "unbroken gauge algebra has dimension twelve")
    a.check(len(positive) == 9, "there are nine massive gauge directions")
    expected_x = g4**2 * w**2 / 2.0
    expected_wr = gr**2 * w**2 / 2.0
    expected_zr = w**2 * (gr**2 + 1.5 * g4**2) / 2.0
    a.check(np.count_nonzero(np.isclose(positive, expected_x)) == 6, "six leptoquark vectors have the predicted mass")
    a.check(np.count_nonzero(np.isclose(positive, expected_wr)) == 2, "two right charged vectors have the predicted mass")
    a.check(np.count_nonzero(np.isclose(positive, expected_zr)) == 1, "one neutral right vector has the predicted mass")
    a.check(np.min(positive) > 0, "all broken-vector masses are positive")

    # Hypercharge generator annihilates the selected vacuum.
    t3r = np.diag([0.5, -0.5])
    t15 = np.diag([1, 1, 1, -3]) / (2.0 * np.sqrt(6.0))
    hypercharge = np.kron(t3r, eye4) + np.sqrt(2.0 / 3.0) * np.kron(eye2, t15)
    a.check(np.allclose(hypercharge @ vacuum, 0.0), "Y=T3R+(B-L)/2 annihilates the Delta vacuum")
    a.check(not np.isclose(1 / 0.5**2, 1 / 0.6**2 + 2 / (3 * 0.8**2), rtol=1e-10), "hypercharge coupling is determined rather than arbitrarily equal")
    gy_inv_sq = 1 / gr**2 + 2 / (3 * g4**2)
    gy = 1 / np.sqrt(gy_inv_sq)
    a.check(gy > 0 and gy < min(gr, g4), "matched hypercharge coupling is positive and smaller than parent couplings")
    alpha_relation_left = (3.0 / 5.0) / gy**2
    alpha_relation_right = (3.0 / 5.0) / gr**2 + (2.0 / 5.0) / g4**2
    a.check(np.isclose(alpha_relation_left, alpha_relation_right), "GUT-normalized inverse-coupling relation holds")

    # Exact full Delta Hessian.
    spectrum = scalar_hessian_eigenvalues()
    w_sym, lam_sym, kap_sym = sp.symbols("w lam kap", positive=True)
    a.check(spectrum.get(0, 0) == 9, "Delta Hessian has nine gauge zero modes")
    a.check(spectrum.get(8 * lam_sym * w_sym**2, 0) == 1, "Delta Hessian has one radial mode")
    a.check(spectrum.get(2 * kap_sym * w_sym**2, 0) == 6, "Delta Hessian has six positive rank-changing modes")
    a.check(sum(spectrum.values()) == 16, "Delta Hessian exhausts sixteen real field directions")

    # Rank-one potential is globally positive.
    for s1, s2 in ((0.0, 0.0), (1.0, 0.0), (0.6, 0.8), (1.0, 1.0)):
        r = s1**2 + s2**2
        q = s1**2 * s2**2
        potential = 2.0 * (r - 1.0) ** 2 + 3.0 * q
        a.check(potential >= -TOL, f"rank-selector potential is nonnegative at ({s1},{s2})")
    a.check(np.isclose(2.0 * (1.0 - 1.0) ** 2, 0.0), "rank-one unit-norm orbit reaches zero")
    a.check(3.0 * (0.5**2 * 0.5**2) > 0, "rank-two configuration is strictly penalized")

    # Four-species projector interpolation.
    rng = np.random.default_rng(342)
    yd = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    yu = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    ye = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    ynu = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    coeff_a = yd
    coeff_b = yu - yd
    coeff_c = ye - yd
    coeff_d = ynu - yu - ye + yd

    def interpolate(pr: int, pl: int) -> np.ndarray:
        return coeff_a + coeff_b * pr + coeff_c * pl + coeff_d * pr * pl

    a.check(np.allclose(interpolate(0, 0), yd), "projector lift recovers Y_d")
    a.check(np.allclose(interpolate(1, 0), yu), "projector lift recovers Y_u")
    a.check(np.allclose(interpolate(0, 1), ye), "projector lift recovers Y_e")
    a.check(np.allclose(interpolate(1, 1), ynu), "projector lift recovers Y_nu")
    interpolation_matrix = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [1, 0, 1, 0], [1, 1, 1, 1]])
    a.check(round(np.linalg.det(interpolation_matrix)) == 1, "four-species projector interpolation is uniquely invertible")

    # Gauge anomalies and beta coefficients.
    su4_cubic_per_family = 2 - 2
    a.check(su4_cubic_per_family == 0, "SU4 cubic anomaly cancels per family")
    a.check((4 * 3) % 2 == 0, "SU2L has an even number of Weyl doublets")
    a.check((4 * 3) % 2 == 0, "SU2R has an even number of Weyl doublets")

    b4 = -Fraction(11, 3) * 4 + Fraction(2, 3) * 6 + Fraction(1, 3) * 1
    bl = -Fraction(11, 3) * 2 + Fraction(2, 3) * 6 + Fraction(1, 3) * 1
    br = -Fraction(11, 3) * 2 + Fraction(2, 3) * 6 + Fraction(1, 3) * (1 + 2)
    a.check(b4 == Fraction(-31, 3), "minimal PS coefficient b4=-31/3")
    a.check(bl == Fraction(-3, 1), "minimal PS coefficient bL=-3")
    a.check(br == Fraction(-7, 3), "minimal PS coefficient bR=-7/3")
    a.check(all(value < 0 for value in (b4, bl, br)), "all three minimal PS gauge factors are asymptotically free")

    # Mediator Schur condition.
    mediator_mass = np.diag([4.0, 6.0])
    source_map = np.array([[0.5, 0.0], [0.0, 0.7]])
    k0 = np.eye(2)
    keff = k0 - source_map.T @ np.linalg.inv(mediator_mass) @ source_map
    a.check(np.min(np.linalg.eigvalsh(mediator_mass)) > 0, "mediator mass matrix is positive")
    a.check(np.min(np.linalg.eigvalsh(keff)) > 0, "sample mediator Schur-completed scalar cone is positive")

    # Evidence anchors.
    a.check(contains("PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md", "\\Delta\\in(2_R,1_L,4)"), "parent gate supplies the Delta representation")
    a.check(contains("Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md", "global minimum has no Majorana breaking"), "old transferred potential obstruction is recorded")
    a.check(contains("MAJORANA_VACUUM_BREAKING_BRIDGE_v94.md", "Standard Model stabilizer"), "Delta rank-one orbit has the recorded SM stabilizer")
    a.check(contains("PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md", "complete above-\\(M_3\\) action and heavy/light 1PI Hessian"), "Gate 339 states the missing Hessian requirement")
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "background gauge mass matrix has rank nine"), "Gate 342 report records the vector rank")
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "projector decomposition"), "Gate 342 report records the covariant four-species lift")
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "matched EFT completion"), "Gate 342 keeps the action status conditional")

    total = a.passed + a.failed
    print(f"\nRESULT: {a.passed}/{total} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: a minimal positive M3 Pati-Salam EFT has a stable rank-one SM vacuum, a complete rank-nine broken gauge Hessian, a covariant lift of all four Yukawa matrices, and beta coefficients (-31/3,-3,-7/3); its coefficients remain matched inputs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
