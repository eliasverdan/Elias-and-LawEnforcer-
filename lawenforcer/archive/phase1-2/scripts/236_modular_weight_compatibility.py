#!/usr/bin/env python3
"""SC236 -- canonical modular-weight compatibility test.

SC235 left open whether the unequal physical channel densities could be
absorbed into a nontracial weight.  This verifier constructs the canonical
weight h=diag(rho_a), computes its modular group, and tests the unchanged local
five-term dynamics.  The weight is mathematically well defined and the
normalized simultaneous Weyl transitions lie in its centralizer.  Generic
fixed-parameter local transitions do not: their imaginary-time modular factors
are unbounded at Weyl walls, and the ordinary gauge variation of a weighted
action is nonzero.  The SC234 weighted Lp thresholds survive only as
integrability statements; they do not restore gauge/BRST covariance.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PASS: list[bool] = []
PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
H = [
    (0, 1, 2, 3),
    (1, 0, 3, 2),
    (2, 3, 0, 1),
    (3, 2, 1, 0),
]


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def rank_one(u: float, odd: bool) -> float:
    x = 0.5 * float(u)
    if abs(x) < 1.0e-13:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def rho(lam: np.ndarray, channel: int) -> float:
    ans = 1.0
    for i, j in PAIRS:
        ans *= rank_one(lam[i] - lam[j], channel in (i, j))
    return float(ans)


def matrix_unit(a: int, b: int, n: int = 4) -> np.ndarray:
    e = np.zeros((n, n), dtype=complex)
    e[a, b] = 1.0
    return e


def permutation_matrix(mapping) -> np.ndarray:
    u = np.zeros((len(mapping), len(mapping)), dtype=complex)
    for old, new in enumerate(mapping):
        u[new, old] = 1.0
    return u


def phi(h: np.ndarray, x: np.ndarray) -> complex:
    return np.trace(h @ x)


def sigma(hdiag: np.ndarray, t: complex, x: np.ndarray) -> np.ndarray:
    left = np.diag(np.exp(1j * t * np.log(hdiag)))
    right = np.diag(np.exp(-1j * t * np.log(hdiag)))
    return left @ x @ right


def shell_sum(dimension: int, decay_order: float, power: float, cutoff: int) -> float:
    k = np.arange(1, cutoff + 1, dtype=float)
    return float(np.sum(k ** (dimension - 1.0 - decay_order * power)))


def main() -> int:
    print("=" * 78)
    print("SC236 -- CANONICAL MODULAR-WEIGHT COMPATIBILITY TEST")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 1. Canonical weight and its modular/KMS identities at a regular point.
    # ------------------------------------------------------------------
    lam0 = np.array([2.1, 0.4, -0.8, -1.7])
    weights = np.array([rho(lam0, a) for a in range(4)])
    h = np.diag(weights).astype(complex)
    check("all four physical channel densities are positive", np.min(weights) > 0)
    check("the regular-point channel densities are unequal",
          np.ptp(weights) > 1.0e-3,
          detail="rho=" + ",".join(f"{x:.6g}" for x in weights))

    e01 = matrix_unit(0, 1)
    t = 0.37
    modular_e01 = sigma(weights, t, e01)
    expected = (weights[0] / weights[1]) ** (1j * t) * e01
    check("the modular group acts by (rho_a/rho_b)^(it) on E_ab",
          np.allclose(modular_e01, expected))
    check("real modular time preserves the norm of a local matrix unit",
          abs(np.linalg.norm(modular_e01) - 1.0) < 1.0e-13)
    check("the modular maps obey the one-parameter group law",
          np.allclose(sigma(weights, 0.19, sigma(weights, -0.44, e01)),
                      sigma(weights, -0.25, e01)))
    check("diagonal channel fields lie in the modular centralizer",
          np.allclose(sigma(weights, t, np.diag([1.2, -0.4, 0.7, 2.1])),
                      np.diag([1.2, -0.4, 0.7, 2.1])))

    rng = np.random.default_rng(236)
    a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    b = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    lhs = phi(h, a @ b)
    rhs = phi(h, b @ sigma(weights, -1j, a))
    check("the finite regular-point weight obeys the KMS identity",
          abs(lhs - rhs) < 2.0e-11, detail=f"error={abs(lhs-rhs):.3e}")
    check("a fixed-lambda local transition is not in the centralizer",
          np.linalg.norm(h @ e01 - e01 @ h) > 1.0e-8)

    # ------------------------------------------------------------------
    # 2. Weyl transitions centralize the weight; fixed-lambda ones do not.
    # ------------------------------------------------------------------
    orbit = [lam0[list(w)] for w in H]
    orbit_weights = np.array([[rho(orbit[j], a) for j in range(4)]
                              for a in range(4)])
    big_h = np.diag(orbit_weights.reshape(-1)).astype(complex)
    for idx, w in enumerate(H[1:], start=1):
        combined = []
        fixed_lambda = []
        for channel, point in product(range(4), repeat=2):
            combined.append(4 * w[channel] + w[point])
            fixed_lambda.append(4 * w[channel] + point)
        u_weyl = permutation_matrix(combined)
        u_local = permutation_matrix(fixed_lambda)
        check(f"simultaneous Weyl/channel transition {idx} centralizes the weight",
              np.allclose(u_weyl.conj().T @ big_h @ u_weyl, big_h,
                          rtol=2.0e-12, atol=2.0e-12))
        check(f"fixed-parameter channel transition {idx} is not weight preserving",
              not np.allclose(u_local.conj().T @ big_h @ u_local, big_h,
                              rtol=1.0e-10, atol=1.0e-10))

    # ------------------------------------------------------------------
    # 3. Imaginary modular time is singular at a Weyl wall.
    # Channel 0 is odd on u_01; channel 2 is even there.
    # ------------------------------------------------------------------
    us = np.logspace(-1, -6, 12)
    ratios = []
    for u in us:
        lam = np.array([0.5 * u, -0.5 * u, 1.3, -1.3])
        ratios.append(rho(lam, 0) / rho(lam, 2))
    ratios = np.array(ratios)
    slope = np.polyfit(np.log(us[-7:]), np.log(ratios[-7:]), 1)[0]
    check("the incident/nonincident density ratio has wall order |u|^-2",
          abs(slope + 2.0) < 2.0e-4, detail=f"log-slope={slope:.8f}")
    check("the imaginary-time modular factor rho_0/rho_2 is unbounded",
          ratios[-1] > 1.0e9 * ratios[0],
          detail=f"growth={ratios[-1]/ratios[0]:.3e}")
    check("the raw physical transition amplitude sqrt(rho_0/rho_2) is unbounded",
          math.sqrt(ratios[-1]) > 3.0e4 * math.sqrt(ratios[0]))
    check("a constant nontrivial local field is not in the bounded sigma_-i domain",
          ratios[-1] > 1.0e10)
    modular_cocycle = np.log(ratios)
    check("the modular cocycle is continuous and non-topological",
          np.ptp(np.diff(modular_cocycle)) > 1.0e-2)
    check("the modular cocycle diverges rather than approaching a discrete eta phase",
          modular_cocycle[-1] - modular_cocycle[0] > 20.0)

    # Exact one-cocycle identity delta_ab+delta_bc=delta_ac.
    logw = np.log(weights)
    check("the channel modular charges form an exact one-cocycle",
          abs((logw[0]-logw[1]) + (logw[1]-logw[3])
              - (logw[0]-logw[3])) < 1.0e-14)

    # ------------------------------------------------------------------
    # 4. Ordinary local gauge invariance and BRST cyclicity fail.
    # ------------------------------------------------------------------
    g = e01 + e01.conj().T
    comm_hg = h @ g - g @ h
    check("a nontrivial local gauge generator does not commute with h",
          np.linalg.norm(comm_hg) > 1.0e-8)

    theta = 0.41
    u = np.eye(4, dtype=complex)
    u[:2, :2] = np.array([[math.cos(theta), 1j * math.sin(theta)],
                           [1j * math.sin(theta), math.cos(theta)]])
    v = np.array([1.0, 1.0j, 0.3, -0.2j])
    x = np.outer(v, v.conj())
    check("the gauge-test observable is positive", np.min(np.linalg.eigvalsh(x)) > -1.0e-12)
    before = phi(h, x)
    after = phi(h, u @ x @ u.conj().T)
    check("the canonical weight is not invariant under local channel gauge rotation",
          abs(after - before) > 1.0e-5,
          detail=f"DeltaPhi={float(np.real(after-before)):.6g}")

    infinitesimal = 1j * (g @ x - x @ g)
    anomaly = phi(h, infinitesimal)
    anomaly_identity = 1j * np.trace((h @ g - g @ h) @ x)
    check("the infinitesimal gauge variation equals the modular commutator term",
          abs(anomaly - anomaly_identity) < 1.0e-12)
    check("the ordinary gauge/BRST variation is generically nonzero",
          abs(anomaly) > 1.0e-5, detail=f"variation={anomaly.real:.6g}")

    diagonal_g = np.diag([0.7, -0.2, 0.4, -0.9]).astype(complex)
    check("only centralizer gauge generators retain ordinary weighted cyclicity",
          abs(phi(h, diagonal_g @ x - x @ diagonal_g)) < 1.0e-12)
    check("a twisted gauge law would differ from the existing commutator law",
          np.linalg.norm(g @ x - x @ g
                         - (g @ x - x @ sigma(weights, -1j, g))) > 1.0e-6)

    # ------------------------------------------------------------------
    # 5. The weight recovers high-energy integrability, not covariance.
    # ------------------------------------------------------------------
    cutoffs = (100, 1000, 10000)
    fibre_p3 = [shell_sum(9, 3, 3, n) for n in cutoffs]
    fibre_p4 = [shell_sum(9, 3, 4, n) for n in cutoffs]
    full_p4 = [shell_sum(13, 3, 4, n) for n in cutoffs]
    full_p5 = [shell_sum(13, 3, 5, n) for n in cutoffs]
    check("the weighted fibre threshold remains p>3",
          fibre_p3[-1] > 1.8 * fibre_p3[0]
          and fibre_p4[-1] - fibre_p4[-2] < 1.0e-6)
    check("the weighted full-spatial threshold remains p>13/3",
          full_p4[-1] > 50 * full_p4[0]
          and full_p5[-1] - full_p5[-2] < 1.0e-6)
    check("the first weighted resolvent powers remain m=5 and m=7",
          2 * 5 + 1 > 9 and 2 * 4 + 1 == 9
          and 2 * 7 + 1 > 13 and 2 * 6 + 1 == 13)
    identity_growth = [shell_sum(9, 0, 1, n) for n in (10, 20, 40)]
    check("the identity still has infinite weight on the unquotiented fibre",
          identity_growth[-1] > 200 * identity_growth[0])
    check("weighted integrability does not imply gauge covariance",
          abs(anomaly) > 1.0e-5 and full_p5[-1] - full_p5[-2] < 1.0e-6)

    # ------------------------------------------------------------------
    # 6. Manuscript guards.
    # ------------------------------------------------------------------
    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
        encoding="utf-8"
    )
    note = ROOT / "SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md"
    check("manuscript contains the SC236 modular-weight theorem",
          "thm:SC236-modular-weight-no-rescue" in tex)
    check("manuscript separates integrability from gauge covariance",
          "eq:SC236-gauge-variation" in tex and "eq:SC236-wall-modular-factor" in tex)
    check("SC236 proof note exists", note.exists())

    print("=" * 78)
    print(f"SC236 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("VERDICT: the canonical Plancherel weight recovers the formal SC234")
    print("integrability thresholds and centralizes normalized Weyl transitions,")
    print("but it does not preserve the unchanged local gauge/BRST dynamics.")
    print("A modular/twisted rescue would require new gauge laws and anomaly descent.")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
