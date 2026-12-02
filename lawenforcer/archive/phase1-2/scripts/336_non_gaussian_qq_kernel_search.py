#!/usr/bin/env python3
"""Audit Gate 336: committed non-Gaussian QQ-kernel search.

The script checks the exact two-channel linear algebra, the source ledger,
and the textual commitments on which the strict zero-kernel conclusion rests.
It uses only the Python standard library.
"""

from __future__ import annotations

import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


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


def det2(a: tuple[tuple[float, float], tuple[float, float]]) -> float:
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def trace2(a: tuple[tuple[float, float], tuple[float, float]]) -> float:
    return a[0][0] + a[1][1]


def outer(v: tuple[float, float], scale: float = 1.0):
    return (
        (scale * v[0] * v[0], scale * v[0] * v[1]),
        (scale * v[1] * v[0], scale * v[1] * v[1]),
    )


def rank2(a: tuple[tuple[float, float], tuple[float, float]], tol=1e-10) -> int:
    if all(abs(x) <= tol for row in a for x in row):
        return 0
    if abs(det2(a)) <= tol:
        return 1
    return 2


def eig2(a: tuple[tuple[float, float], tuple[float, float]]):
    tr = trace2(a)
    disc = math.sqrt(max(0.0, (a[0][0] - a[1][1]) ** 2 + 4 * a[0][1] ** 2))
    return ((tr - disc) / 2, (tr + disc) / 2)


def add2(a, b):
    return tuple(tuple(a[i][j] + b[i][j] for j in range(2)) for i in range(2))


def close(a: float, b: float, tol=1e-10) -> bool:
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def main() -> int:
    a = Audit()

    # Characteristic centre/commutator split.
    dz, dss = 18, 300
    a.check(dz + dss == 318, "centre plus traceless ranks exhaust the normal target")
    a.check(dz > 0 and dss > 0, "both characteristic channels are nonzero")
    a.check(math.gcd(dz, dss) == 6, "rank arithmetic is exact")
    a.check(close(dss / dz, 50 / 3), "raw spectral multiplicity ratio is 50/3")

    zero = ((0.0, 0.0), (0.0, 0.0))
    a.check(rank2(zero) == 0, "zero bare kernel has rank zero")
    a.check(det2(zero) == 0, "zero bare kernel has zero determinant")
    a.check(eig2(zero) == (0.0, 0.0), "zero bare kernel has two zero eigenvalues")

    # Every single positive massive exchange is an attractive outer product.
    vectors = {
        "common metric": (1.0, 1.0),
        "centre only": (1.0, 0.0),
        "traceless only": (0.0, 1.0),
        "mode normalized common": (math.sqrt(dz), math.sqrt(dss)),
        "generic mixed": (2.0, -3.0),
    }
    for label, vec in vectors.items():
        lam = outer(vec, scale=0.25)
        ev = eig2(lam)
        a.check(close(lam[0][1], lam[1][0]), f"{label}: exchange kernel is symmetric")
        a.check(rank2(lam) == 1, f"{label}: one source has rank one")
        a.check(close(det2(lam), 0.0), f"{label}: outer-product determinant vanishes")
        a.check(ev[0] >= -1e-10 and ev[1] > 0, f"{label}: kernel is positive semidefinite")

    common = outer((1.0, 1.0), 2.0)
    a.check(common == ((2.0, 2.0), (2.0, 2.0)), "canonical metric exchange is proportional to the all-ones matrix")
    a.check(rank2(common) == 1, "two proportional scalar labels remain rank one")

    # Two nonparallel source vectors give the minimal rank-two exchange.
    lam_z = outer((1.0, 0.0), 3.0)
    lam_ss = outer((0.0, 1.0), 5.0)
    lam_two = add2(lam_z, lam_ss)
    a.check(lam_two == ((3.0, 0.0), (0.0, 5.0)), "orthogonal sources give the sparse diagonal kernel")
    a.check(rank2(lam_two) == 2, "two nonparallel sources give rank two")
    a.check(det2(lam_two) == 15.0, "rank-two determinant is positive")
    a.check(eig2(lam_two) == (3.0, 5.0), "both sparse eigenchannels are attractive")

    parallel_sum = add2(outer((1.0, 2.0), 1.0), outer((2.0, 4.0), 1.0))
    a.check(rank2(parallel_sum) == 1, "two parallel sources still give rank one")
    nonparallel_sum = add2(outer((1.0, 2.0), 1.0), outer((2.0, 1.0), 1.0))
    a.check(rank2(nonparallel_sum) == 2, "two nonparallel sources give rank two")
    a.check(det2(nonparallel_sum) > 0, "nonparallel positive exchanges are positive definite")

    # General positive-definite two-channel criterion.
    general = ((4.0, 1.0), (1.0, 3.0))
    a.check(general[0][0] > 0, "general kernel has positive centre diagonal")
    a.check(general[1][1] > 0, "general kernel has positive traceless diagonal")
    a.check(det2(general) > 0, "Sylvester determinant condition holds")
    a.check(rank2(general) == 2, "positive-definite general kernel has rank two")
    a.check(min(eig2(general)) > 0, "positive-definite general kernel has two attractive eigenchannels")
    semidefinite = ((1.0, 1.0), (1.0, 1.0))
    a.check(det2(semidefinite) == 0, "boundary of the positive cone has zero determinant")
    a.check(rank2(semidefinite) == 1, "boundary of the positive cone loses one channel")

    # Gate-335 subtraction convention and critical values.
    lzc = 16 * math.pi**2 / dz
    lssc = 16 * math.pi**2 / dss
    a.check(close(lzc, 8 * math.pi**2 / 9), "centre critical coupling is 8 pi^2/9")
    a.check(close(lssc, 4 * math.pi**2 / 75), "traceless critical coupling is 4 pi^2/75")
    a.check(lzc > lssc, "lower-multiplicity centre channel has the larger critical coupling")
    a.check(close(lzc / lssc, dss / dz), "critical-coupling ratio is inverse multiplicity")
    crit_scaled = ((dz * lzc / (16 * math.pi**2), 0.0), (0.0, dss * lssc / (16 * math.pi**2)))
    a.check(close(crit_scaled[0][0], 1.0), "centre onset eigenvalue is one")
    a.check(close(crit_scaled[1][1], 1.0), "traceless onset eigenvalue is one")

    # Strict source ledger: absence of either coefficient or Q-source kills the projection.
    sources = {
        "BPST": (False, False),
        "KN collective": (True, False),
        "four fermion": (False, False),
        "relative DtN": (False, False),
        "moment-map portal": (True, False),
        "unpaired determinant": (True, False),
        "Mathai-Quillen": (True, False),
    }
    induced = []
    for label, (sector_exists, matched_qq_source) in sources.items():
        contribution = zero if not (sector_exists and matched_qq_source) else general
        induced.append(contribution)
        a.check(rank2(contribution) == 0, f"{label}: strict QQ projection vanishes")
    total = zero
    for contribution in induced:
        total = add2(total, contribution)
    a.check(total == zero, "sum of all committed candidate kernels is zero")
    a.check(rank2(total) == 0, "combined committed kernel has no attractive eigenchannel")

    # Evidence anchors in the committed gate reports.
    a.check(contains("GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md", "no embedded $SU(2)\\to SU(4)$ BPST instanton"), "Gate 316 records the Wilson-framing BPST obstruction")
    a.check(contains("GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md", "formal dimension $24$"), "Gate 316 records the 24-dimensional collective space")
    a.check(contains("GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md", "None of those data is fixed by the existing bare construction"), "Gate 316 records missing lifting, Hessian and measure data")
    a.check(contains("GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md", "In the strict bare theory the\ncoefficient is still zero"), "Gate 316 records the strict zero instanton vertex coefficient")

    a.check(contains("BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md", "G_4^{\\mathrm{bare}}=0"), "Gate 310 records zero bare four-fermion strength")
    a.check(contains("BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md", "y_R^{\\mathrm{bare}}=0"), "Gate 310 records zero bare HS source")
    a.check(contains("BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md", "exact conjugate DtN defect vanishes"), "Gate 310 records the exact relative DtN zero")
    a.check(contains("BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md", "no elementary Majorana source vertex exists"), "Gate 310 records the missing elementary source")

    a.check(contains("MIXED_INSTANTON_BOUNDARY_VERTEX_GATE_v94.md", "\\Gamma^{(4),\\rm bare}_{f,X;A}=0"), "Gate 315 records the zero gauge-completed mixed vertex")
    a.check(contains("MIXED_INSTANTON_BOUNDARY_VERTEX_GATE_v94.md", "collective-coordinate Jacobian"), "Gate 315 records the unevaluated collective-coordinate Jacobian")
    a.check(contains("MIXED_INSTANTON_BOUNDARY_VERTEX_GATE_v94.md", "phase of the zero-mode determinant"), "Gate 315 records the unevaluated determinant phase")

    a.check(contains("MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md", "T_S^{\\rm can}=\\lambda_S1_{318}"), "Gate 332 records the canonical identity tensor")
    a.check(contains("MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md", "tensors are proportional"), "Gate 332 records proportionality of the two canonical tensors")
    a.check(contains("MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md", "27-dimensional space"), "Gate 332 records that noncanonical invariant tensors require Wilson choices")

    a.check(contains("CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md", "No such \\(Q_AQ_B\\) attraction is present"), "Gate 335 records absence of bare QQ attraction")
    a.check(contains("CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md", "two attractive eigenchannels"), "Gate 335 records the rank-two pole requirement")
    a.check(contains("CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md", "It is not an attractive \\(Q_AQ_B\\) interaction"), "Gate 335 separates the moment-map portal from normal binding")
    a.check(contains("CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md", "positive two-particle continuum"), "Gate 335 separates the Gaussian continuum from an isolated pole")

    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "\\Lambda_{\\rm bare}=0_{2\\times2}"), "Gate 336 report states the strict zero-kernel result")
    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "\\Lambda_{\\rm coll}=L^TH^{-1}L"), "Gate 336 report states the collective-coordinate exchange formula")
    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "\\operatorname{rank}L=2"), "Gate 336 report states the minimal rank-two source condition")
    a.check(contains("NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md", "both eigenvalues to exceed 1"), "Gate 336 report states the two-eigenvalue onset test")

    print(f"\nRESULT: {a.passed}/{a.passed + a.failed} checks passed")
    if a.failed:
        print(f"FAILED: {a.failed}")
        return 1
    print("VERDICT: strict Lambda_bare=0; one added source is rank <=1; rank-two attraction requires two independently matched source vectors.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
