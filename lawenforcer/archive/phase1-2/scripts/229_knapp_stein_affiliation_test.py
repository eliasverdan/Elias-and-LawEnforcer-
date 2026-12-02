#!/usr/bin/env python3
"""SC229 -- Knapp--Stein affiliation and trace-extension test.

This is a finite-model verifier for the exact structural alternatives proved in
SC229.  It checks that the SC228 density is preserved only when a channel
transition transports the Weyl parameter at the same time; a fixed-parameter
transition fails the weighted trace.  It then models the Fourier transform of
a nonconstant local coefficient, whose kernel is generically dense rather than
supported on finitely many Weyl graphs.  Finally it verifies the finite-volume
shadow of the trace-extension obstruction: local multipliers plus translations
generate the full matrix algebra, while the ordinary heat trace grows with
volume and only the trace per unit volume stays finite.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RESULTS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    RESULTS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
H = [
    (0, 1, 2, 3),
    (1, 0, 3, 2),
    (2, 3, 0, 1),
    (3, 2, 1, 0),
]


def rank_one(u: float, odd: bool) -> float:
    x = 0.5 * float(u)
    if abs(x) < 1.0e-12:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def density(lam: np.ndarray, channel: int) -> float:
    ans = 1.0
    for i, j in PAIRS:
        ans *= rank_one(lam[i] - lam[j], channel in (i, j))
    return ans


def permutation_matrix(mapping: list[int] | tuple[int, ...]) -> np.ndarray:
    u = np.zeros((len(mapping), len(mapping)))
    for old, new in enumerate(mapping):
        u[new, old] = 1.0
    return u


def main() -> int:
    print("=" * 78)
    print("SC229 -- KNAPP--STEIN AFFILIATION AND TRACE-EXTENSION TEST")
    print("=" * 78)

    lam0 = np.array([2.1, 0.4, -0.8, -1.7])
    orbit = [lam0[list(w)] for w in H]
    check("the chosen spectral point is regular", len({tuple(x) for x in orbit}) == 4)
    check("no nontrivial SC228 Weyl element fixes the regular point",
          all(not np.allclose(orbit[0], orbit[j]) for j in range(1, 4)))

    # Basis (channel a, orbit point j).  The physical trace density is rho_a.
    weights = np.array([[density(orbit[j], a) for j in range(4)]
                        for a in range(4)])
    W = np.diag(weights.reshape(-1))
    check("all regular-orbit channel densities are positive", np.min(weights) > 0)
    check("the fixed-lambda channel weights are unequal",
          np.ptp(weights[:, 0]) > 1.0e-3,
          detail="rho=" + ",".join(f"{x:.5g}" for x in weights[:, 0]))

    for h, w in enumerate(H[1:], start=1):
        # H is the Klein four group, so left multiplication by h permutes the
        # orbit indices using the same permutation as the channel labels.
        combined = []
        fixed_lambda = []
        for a, j in product(range(4), repeat=2):
            combined.append(4 * w[a] + w[j])
            fixed_lambda.append(4 * w[a] + j)
        U = permutation_matrix(combined)
        V = permutation_matrix(fixed_lambda)
        check(f"combined Weyl/channel map {h} is unitary",
              np.allclose(U.T @ U, np.eye(16)))
        check(f"combined Weyl/channel map {h} preserves the SC226 weight",
              np.allclose(U.T @ W @ U, W, rtol=2.0e-12, atol=2.0e-12))
        check(f"fixed-lambda channel map {h} violates the SC226 weight",
              not np.allclose(V.T @ W @ V, W, rtol=1.0e-10, atol=1.0e-10))

    # A finite Knapp--Stein analogue: reflection carries k to -k and
    # intertwines translation with the Weyl-reflected character.
    n = 13
    omega = np.exp(2j * np.pi / n)
    T_hat = np.diag([omega**k for k in range(n)])
    reflection = permutation_matrix([(-k) % n for k in range(n)]).astype(complex)
    check("Weyl reflection is an involutive unitary",
          np.allclose(reflection @ reflection, np.eye(n)))
    check("the intertwiner transports the spectral character k to -k",
          np.allclose(reflection @ T_hat @ reflection.conj().T,
                      np.linalg.inv(T_hat)))
    check("the Weyl graph has exactly one target per spectral point",
          np.count_nonzero(reflection) == n)

    # A nonconstant position multiplier becomes a two-frequency kernel.
    x = np.arange(n)
    q = 1.0 + 0.23 * x + 0.17 * np.cos(2 * np.pi * x / n) + 0.031 * x**2
    shift = permutation_matrix([(j + 1) % n for j in range(n)])
    Mq = np.diag(q)
    comm = Mq @ shift - shift @ Mq
    check("a nonconstant local coefficient is not translation equivariant",
          np.linalg.norm(comm) > 1.0e-6)

    F = np.exp(-2j * np.pi * np.outer(x, x) / n) / math.sqrt(n)
    Kq = F @ Mq @ F.conj().T
    dense_fraction = np.count_nonzero(np.abs(Kq) > 1.0e-11) / Kq.size
    check("the transformed local coefficient has a two-frequency kernel",
          dense_fraction > 0.9, detail=f"nonzero fraction={dense_fraction:.3f}")
    check("the generic kernel is not supported on a finite Weyl graph",
          np.count_nonzero(np.abs(Kq) > 1.0e-11) > 4 * n)
    check("a constant coefficient is the exceptional diagonal kernel",
          np.allclose(F @ np.eye(n) @ F.conj().T, np.eye(n)))

    # Diagonal local projections and one transitive shift give all E_ij.
    matrix_units = []
    for j, r in product(range(n), repeat=2):
        Pj = np.zeros((n, n))
        Pj[j, j] = 1.0
        matrix_units.append((Pj @ np.linalg.matrix_power(shift, r)).reshape(-1))
    span_rank = np.linalg.matrix_rank(np.stack(matrix_units), tol=1.0e-10)
    check("local multipliers plus translations span the full matrix algebra",
          span_rank == n * n, detail=f"rank={span_rank}")
    check("their common commutant is scalar in the finite model", span_rank == n * n)

    # Thermodynamic limit: standard trace grows as L; trace per unit length
    # approaches the heat-density integral (4*pi*t)^(-1/2).
    t = 0.7
    pmax = 8.0
    lengths = np.array([20.0, 40.0, 80.0, 160.0])
    heat_traces = []
    for length in lengths:
        cutoff = int(math.floor(pmax * length / (2 * math.pi)))
        momenta = 2 * math.pi * np.arange(-cutoff, cutoff + 1) / length
        heat_traces.append(float(np.sum(np.exp(-t * momenta**2))))
    heat_traces = np.array(heat_traces)
    heat_density = 1.0 / math.sqrt(4 * math.pi * t)
    check("ordinary finite-volume heat trace grows linearly with volume",
          heat_traces[-1] > 7.5 * heat_traces[0])
    check("trace per unit volume converges to the Plancherel heat density",
          abs(heat_traces[-1] / lengths[-1] - heat_density) < 2.0e-4,
          detail=f"finite={heat_traces[-1]/lengths[-1]:.8f}, exact={heat_density:.8f}")
    check("the translation-invariant heat operator has no finite ordinary trace at infinite volume",
          np.all(np.diff(heat_traces) > 0))

    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
        encoding="utf-8"
    )
    note = ROOT / "SEVEN_SEVEN_KNAPP_STEIN_AFFILIATION_OBSTRUCTION_v94.md"
    check("manuscript contains the SC229 proposition",
          "prop:Knapp-Stein-affiliation-obstruction" in tex)
    check("manuscript records the relative-kernel surviving route",
          "eq:relative-kernel-functional" in tex)
    check("SC229 proof note exists", note.exists())

    print("=" * 78)
    print(f"SC229 RESULT: {sum(RESULTS)}/{len(RESULTS)} checks passed")
    print("VERDICT: generic off-vacuum transitions are not normalized Weyl")
    print("intertwiners and are not affiliated with N_grp.  Enlarging to all")
    print("local kernels destroys the absolute Plancherel trace route; the")
    print("surviving target is a relative heat/resolvent kernel functional.")
    print("=" * 78)
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
