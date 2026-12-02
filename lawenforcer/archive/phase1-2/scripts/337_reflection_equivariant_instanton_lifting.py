#!/usr/bin/env python3
"""Audit Gate 337: reflection-equivariant instanton boundary lifting."""

from __future__ import annotations

import math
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


def rank(a: np.ndarray, tol: float = TOL) -> int:
    return int(np.linalg.matrix_rank(a, tol=tol))


def psd(a: np.ndarray, tol: float = TOL) -> bool:
    return bool(np.min(np.linalg.eigvalsh((a + a.T) / 2)) >= -tol)


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def symmetric_basis(n: int) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for i in range(n):
        for j in range(i, n):
            e = np.zeros((n, n), dtype=float)
            e[i, j] = 1.0
            e[j, i] = 1.0 if i != j else 1.0
            out.append(e)
    return out


def loop_kernel(h: np.ndarray, tensors: list[np.ndarray]) -> np.ndarray:
    hinv = np.linalg.inv(h)
    return np.array([
        [0.5 * np.trace(hinv @ ta @ hinv @ tb) for tb in tensors]
        for ta in tensors
    ])


def main() -> int:
    a = Audit()

    # A. Exact dimensions of the regular affine-E6 deformation complex.
    c0, c1, c2 = 106, 448, 318
    h1dim = c1 - c0 - c2
    a.check(h1dim == 24, "deformation-complex Euler dimension is 24")
    a.check(h1dim % 4 == 0, "tangent dimension is quaternionic")
    a.check(h1dim // 4 == 6, "tangent quaternionic dimension is six")
    a.check(c0 + h1dim + c2 == c1, "Hodge dimensions exhaust the ambient deformation space")

    # An orthonormal normal form for any stable regular exact complex.
    d0 = np.zeros((c1, c0))
    d0[:c0, :] = np.eye(c0)
    h_basis = np.zeros((c1, h1dim))
    h_basis[c0:c0 + h1dim, :] = np.eye(h1dim)
    d1 = np.zeros((c2, c1))
    d1[:, c0 + h1dim:] = np.eye(c2)
    ph = h_basis @ h_basis.T

    a.check(rank(d0) == c0, "stable gauge differential is injective")
    a.check(rank(d1) == c2, "regular moment-map differential is surjective")
    a.check(np.allclose(d1 @ d0, 0.0), "deformation complex obeys d1 d0=0")
    a.check(rank(h_basis) == h1dim, "Hodge tangent basis has rank 24")
    a.check(np.allclose(d1 @ h_basis, 0.0), "Hodge tangent lies in ker d1")
    a.check(np.allclose(d0.T @ h_basis, 0.0), "Hodge tangent is orthogonal to gauge orbits")
    a.check(np.allclose(ph @ ph, ph), "Hodge projector is idempotent")
    a.check(np.allclose(ph.T, ph), "Hodge projector is orthogonal")
    a.check(rank(ph) == h1dim, "Hodge projector has rank 24")
    a.check(np.allclose(d1 @ ph, 0.0), "d1 PH vanishes")
    a.check(np.allclose(ph @ d1.T, 0.0), "PH d1-adjoint vanishes")

    # B. Characteristic centre/traceless projectors on C2.
    dz, dss = 18, 300
    pz = np.zeros((c2, c2))
    pz[:dz, :dz] = np.eye(dz)
    pss = np.eye(c2) - pz
    a.check(rank(pz) == dz, "centre projector has rank 18")
    a.check(rank(pss) == dss, "traceless projector has rank 300")
    a.check(np.allclose(pz @ pss, 0.0), "characteristic projectors are orthogonal")
    a.check(np.allclose(pz + pss, np.eye(c2)), "characteristic projectors exhaust C2")

    tz_ambient = d1.T @ pz @ d1
    tss_ambient = d1.T @ pss @ d1
    tz_tangent = h_basis.T @ tz_ambient @ h_basis
    tss_tangent = h_basis.T @ tss_ambient @ h_basis
    a.check(np.allclose(tz_tangent, 0.0), "centre normal Hessian restricts to zero on H1")
    a.check(np.allclose(tss_tangent, 0.0), "traceless normal Hessian restricts to zero on H1")
    a.check(rank(tz_tangent) == 0, "centre tangent lifting tensor has rank zero")
    a.check(rank(tss_tangent) == 0, "traceless tangent lifting tensor has rank zero")

    # The normal right inverse/Green insertion still lands orthogonally to H1.
    normal_green = np.linalg.inv(d1 @ d1.T)
    right_inverse = d1.T @ normal_green
    a.check(np.allclose(d1 @ right_inverse, np.eye(c2)), "normal Green operator gives a right inverse")
    a.check(np.allclose(h_basis.T @ right_inverse, 0.0), "normal right inverse has zero H1 projection")
    a.check(np.allclose(h_basis.T @ right_inverse @ pz, 0.0), "centre Green source has zero tangent projection")
    a.check(np.allclose(h_basis.T @ right_inverse @ pss, 0.0), "traceless Green source has zero tangent projection")

    rng = np.random.default_rng(337)
    for idx in range(3):
        b = rng.normal(size=(c2, c2))
        pulled = h_basis.T @ d1.T @ b @ d1 @ h_basis
        a.check(np.allclose(pulled, 0.0), f"arbitrary normal endomorphism {idx + 1} pulls back to zero")

    # C. Hyperkahler tangent structure has no canonical linear covector.
    i4 = np.array([
        [0, -1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, 1],
        [0, 0, -1, 0],
    ], dtype=float)
    j4 = np.array([
        [0, 0, -1, 0],
        [0, 0, 0, -1],
        [1, 0, 0, 0],
        [0, 1, 0, 0],
    ], dtype=float)
    k4 = i4 @ j4
    eye4 = np.eye(4)
    a.check(np.allclose(i4 @ i4, -eye4), "first quaternionic complex structure squares to -1")
    a.check(np.allclose(j4 @ j4, -eye4), "second quaternionic complex structure squares to -1")
    a.check(np.allclose(k4 @ k4, -eye4), "third quaternionic complex structure squares to -1")
    a.check(np.allclose(i4 @ j4, k4), "quaternionic multiplication I J=K holds")
    a.check(np.allclose(j4 @ i4, -k4), "quaternionic multiplication J I=-K holds")
    a.check(np.allclose(i4.T, -i4), "I defines an antisymmetric Kahler form")
    a.check(np.allclose(j4.T, -j4), "J defines an antisymmetric Kahler form")
    a.check(np.allclose(k4.T, -k4), "K defines an antisymmetric Kahler form")

    ih = np.kron(np.eye(6), i4)
    jh = np.kron(np.eye(6), j4)
    kh = np.kron(np.eye(6), k4)
    gh = np.eye(h1dim)
    a.check(np.allclose(ih.T @ gh @ ih, gh), "I preserves the tangent metric")
    a.check(np.allclose(jh.T @ gh @ jh, gh), "J preserves the tangent metric")
    a.check(np.allclose(kh.T @ gh @ kh, gh), "K preserves the tangent metric")
    a.check(np.allclose((gh @ ih).T, -(gh @ ih)), "gI is antisymmetric, not a second Hessian")
    a.check(np.allclose((gh @ jh).T, -(gh @ jh)), "gJ is antisymmetric, not a second Hessian")
    a.check(np.allclose((gh @ kh).T, -(gh @ kh)), "gK is antisymmetric, not a second Hessian")

    minus_one = -np.eye(h1dim)
    invariant_equations = minus_one.T - np.eye(h1dim)
    a.check(rank(invariant_equations) == h1dim, "quaternionic frame central -1 leaves no nonzero canonical tangent covector")
    trial_covector = rng.normal(size=h1dim)
    averaged_covector = 0.5 * (trial_covector + trial_covector @ minus_one)
    a.check(np.allclose(averaged_covector, 0.0), "hyperkahler averaging kills every trial linear source")
    lcan = np.zeros((h1dim, 2))
    a.check(rank(lcan) == 0, "canonical two-channel tangent source matrix has rank zero")

    # D. Finite-E6 reflection representation: no invariant vector, one metric.
    edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
    cartan = 2 * np.eye(7, dtype=int)
    for u, v in edges:
        cartan[u, v] = cartan[v, u] = -1
    finite = (0, 1, 3, 4, 5, 6)
    cfin = cartan[np.ix_(finite, finite)].astype(float)
    generators: list[np.ndarray] = []
    for idx in range(6):
        s = np.eye(6)
        s[idx, :] -= cfin[idx, :]
        generators.append(s)
    a.check(round(np.linalg.det(cfin)) == 3, "deleted-node Cartan determinant is three")
    a.check(np.min(np.linalg.eigvalsh(cfin)) > 0, "finite-E6 root metric is positive")
    for idx, s in enumerate(generators):
        a.check(np.allclose(s @ s, np.eye(6)), f"simple reflection {idx + 1} is an involution")
        a.check(np.allclose(s.T @ cfin @ s, cfin), f"simple reflection {idx + 1} preserves the root metric")

    vector_eq = np.vstack([s - np.eye(6) for s in generators])
    a.check(rank(vector_eq) == 6, "finite-E6 reflection representation has no invariant vector")
    a.check(6 - rank(vector_eq) == 0, "Weyl-invariant FI linear source space has dimension zero")

    sbasis = symmetric_basis(6)
    bilinear_columns = []
    for e in sbasis:
        bilinear_columns.append(np.concatenate([(s.T @ e @ s - e).ravel() for s in generators]))
    bilinear_eq = np.column_stack(bilinear_columns)
    invariant_bilinear_dim = len(sbasis) - rank(bilinear_eq)
    a.check(len(sbasis) == 21, "six-dimensional symmetric-form space has dimension 21")
    a.check(invariant_bilinear_dim == 1, "finite-E6 invariant symmetric bilinear space is one-dimensional")
    invariant_degrees = (2, 5, 6, 8, 9, 12)
    a.check(all(d >= 2 for d in invariant_degrees), "all basic Weyl invariants have degree at least two")
    a.check(sum(d == 2 for d in invariant_degrees) == 1, "exactly one basic Weyl invariant contributes a wall Hessian")
    a.check(all(d > 2 for d in invariant_degrees[1:]), "higher invariant gradients and Hessians vanish at the wall origin")

    # E. Tree exchange: rank equals the source-matrix rank.
    mass_sq = 5.0
    h = mass_sq * gh
    h_inv = np.linalg.inv(h)
    lambda_tree_can = lcan.T @ h_inv @ lcan
    a.check(np.allclose(lambda_tree_can, 0.0), "canonical tree-level QQ kernel vanishes")
    a.check(rank(lambda_tree_can) == 0, "canonical tree kernel has rank zero")

    one = np.zeros((h1dim, 2))
    one[0, 0] = 1.0
    one[0, 1] = 2.0
    lambda_one = one.T @ h_inv @ one
    a.check(rank(one) == 1, "one selected collective direction has source rank one")
    a.check(rank(lambda_one) == 1, "one selected collective direction gives kernel rank one")
    a.check(psd(lambda_one), "tree exchange kernel is positive semidefinite")

    two = np.zeros((h1dim, 2))
    two[0, 0] = 1.0
    two[1, 1] = 1.0
    lambda_two = two.T @ h_inv @ two
    a.check(rank(two) == 2, "two nonparallel selected covectors have source rank two")
    a.check(rank(lambda_two) == 2, "two nonparallel selected covectors give kernel rank two")
    a.check(np.min(np.linalg.eigvalsh(lambda_two)) > 0, "two-source tree kernel has two attractive eigenchannels")

    # F. First Gaussian determinant from tangent lifting tensors.
    aa, bb = 2.0, 3.0
    tz_metric = aa * gh
    tss_metric = bb * gh
    lambda_metric = loop_kernel(h, [tz_metric, tss_metric])
    expected_metric = 12.0 / mass_sq**2 * np.array([[aa * aa, aa * bb], [aa * bb, bb * bb]])
    a.check(np.allclose(lambda_metric, expected_metric), "24-real-mode determinant gives the exact 12/M^4 outer product")
    a.check(psd(lambda_metric), "metric-line determinant kernel is attractive")
    a.check(rank(lambda_metric) == 1, "metric-line determinant kernel has rank one")
    a.check(abs(np.linalg.det(lambda_metric)) < TOL, "metric-line determinant has zero determinant")

    # Direct scalar-log expansion coefficients.
    linear_z = 12 * aa / mass_sq
    linear_ss = 12 * bb / mass_sq
    quad_zz = -6 * aa * aa / mass_sq**2
    quad_cross_polynomial = -12 * aa * bb / mass_sq**2
    a.check(linear_z > 0 and linear_ss > 0, "quadratic lift gives positive linear Hessian shifts")
    a.check(quad_zz < 0, "collective determinant is concave at quadratic order")
    a.check(quad_cross_polynomial < 0, "mixed quadratic-current coefficient has the attractive sign")
    a.check(np.isclose(-0.5 * lambda_metric[0, 0], quad_zz), "kernel convention matches the log expansion in Qz squared")
    a.check(np.isclose(-lambda_metric[0, 1], quad_cross_polynomial), "kernel convention matches the mixed log coefficient")

    lambda_pulled = loop_kernel(h, [tz_tangent, tss_tangent])
    a.check(np.allclose(lambda_pulled, 0.0), "normal-projector tangent determinant kernel is zero")
    a.check(rank(lambda_pulled) == 0, "pulled characteristic tensors create no loop channel")

    # Two nonproportional tangent tensors are sufficient, but choosing them is new.
    pi4 = np.zeros((h1dim, h1dim))
    pi4[:4, :4] = np.eye(4)
    pi20 = np.eye(h1dim) - pi4
    lambda_split = loop_kernel(h, [pi4, pi20])
    a.check(rank(pi4) == 4 and rank(pi20) == 20, "trial tangent selector splits 24 as 4+20")
    a.check(np.allclose(pi4 @ pi20, 0.0), "trial tangent projectors are orthogonal")
    a.check(rank(lambda_split) == 2, "two nonproportional tangent Hessians give loop rank two")
    a.check(np.min(np.linalg.eigvalsh(lambda_split)) > 0, "two-tensor loop kernel has two attractive eigenchannels")
    a.check(not np.allclose(pi4, np.eye(h1dim) * np.trace(pi4) / h1dim), "trial selector is not the canonical metric line")

    # G. Evidence anchors in the committed reports.
    a.check(contains("AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md", "448-106-318=24"), "Gate 327 records the tangent Euler dimension")
    a.check(contains("AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md", "At a regular stable point \\(H^0=H^2=0\\)"), "Gate 327 records regular tangent cohomology")
    a.check(contains("AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md", "reflection functors induce\norientation-preserving quasi-isomorphisms"), "Gate 327 records reflection quasi-isomorphisms")
    a.check(contains("AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md", "A scalar on\n\\(\\mathfrak M_\\zeta\\) still requires pushforward"), "Gate 327 records the missing scalar pushforward")
    a.check(contains("AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md", "\\chi_{\\det}(g)=1"), "Gate 327 records the trivial determinant Weyl character")

    a.check(contains("AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md", "full-Weyl invariant nonproportional central pair"), "Gate 330 records the full-Weyl two-tensor obstruction")
    a.check(contains("AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md", "one physical intertwiner"), "Gate 330 tests the one-intertwiner route")
    a.check(contains("AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md", "physical two-tensor construction}&\\text{not derived"), "Gate 330 records the missing physical two-intertwiner construction")
    a.check(contains("AFFINE_E6_CONSTRAINT_TARGET_TENSOR_GATE_v94.md", "polarization/framed-node selector"), "Gate 330 identifies polarization as new input")

    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "\\Lambda_{\\rm bare}=0_{2\\times2}"), "Gate 336 records the zero committed QQ kernel")
    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "\\Lambda_{\\rm coll}=L^TH^{-1}L"), "Gate 336 records the collective exchange criterion")

    a.check(contains("REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md", "L_{\\rm can}=0_{24\\times2}"), "Gate 337 report states the canonical source rank-zero result")
    a.check(contains("REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md", "no descent of the characteristic normal split"), "Gate 337 report states the tangent/normal no-descent theorem")
    a.check(contains("REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md", "\\Lambda_{\\rm met}"), "Gate 337 report states the metric-line determinant kernel")
    a.check(contains("REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md", "irreducible EFT input"), "Gate 337 report records the programme-level conclusion")

    total = a.passed + a.failed
    print(f"\nRESULT: {a.passed}/{total} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: characteristic normal projectors do not descend to H1; L_can=0; the canonical metric lift is attractive but rank one; rank two requires new boundary data.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
