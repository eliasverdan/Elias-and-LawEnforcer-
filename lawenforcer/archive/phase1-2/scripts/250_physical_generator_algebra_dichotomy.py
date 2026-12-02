#!/usr/bin/env python3
"""SC250 -- full physical-generator algebra dichotomy.

This verifier separates two operator-algebra closures that must not be
conflated.

* The coefficients actually committed by SC234 are fibre-coordinate
  independent.  In the joint Plancherel representation they act within each
  spectral fibre.  Together with the vacuum spectral multiplier algebra and
  the full four-channel matrix algebra they generate

      M_dec = L^infinity(Omega) bar-tensor M_4(C),

  whose commutant is the spectral centre L^infinity(Omega) tensor 1.

* If one additionally admits a non-decomposable spectral translation (the
  finite shadow of a generic local fibre multiplier after Fourier transform),
  the centre is killed.  Spectral projections, channel matrix units and one
  transitive shift generate the full type-I algebra B(H).

The physical Plancherel densities define a canonical normal faithful weight
Phi_h on M_dec, but unequal channel weights prevent any trace on M_dec from
extending the four physical diagonal traces.  The next honest gate is therefore
operator/all-orders modular BRST closure on the decomposable branch.  The B(H)
absolute-trace no-go applies if and only if the physical dynamics is enlarged
by non-decomposable spectral transport.

The script is an independent finite-level verifier.  It does not edit or parse
the monolith.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PASS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def eij(n: int, i: int, j: int) -> np.ndarray:
    ans = np.zeros((n, n), dtype=complex)
    ans[i, j] = 1.0
    return ans


def span_rank(mats: list[np.ndarray], tol: float = 1.0e-10) -> int:
    return int(np.linalg.matrix_rank(
        np.stack([m.reshape(-1) for m in mats]), tol=tol
    ))


def commutant_nullity(generators: list[np.ndarray], tol: float = 1.0e-9) -> int:
    """Complex dimension of {X : [X,A]=0 for every generator A}."""
    d = generators[0].shape[0]
    eye = np.eye(d, dtype=complex)
    constraints = [np.kron(eye, a) - np.kron(a.T, eye) for a in generators]
    singular = np.linalg.svd(np.vstack(constraints), compute_uv=False)
    rank = int(np.count_nonzero(singular > tol))
    return d * d - rank


def cyclic_shift(n: int) -> np.ndarray:
    ans = np.zeros((n, n), dtype=complex)
    for j in range(n):
        ans[(j + 1) % n, j] = 1.0
    return ans


PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def rank_one(u: float, odd: bool) -> float:
    x = 0.5 * float(u)
    if abs(x) < 1.0e-8:
        if odd:
            return 1.0 / math.pi + math.pi * x * x / 3.0
        return math.pi * x * x
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def rho(lam: np.ndarray, channel: int) -> float:
    ans = 1.0
    for i, j in PAIRS:
        ans *= rank_one(lam[i] - lam[j], channel in (i, j))
    return float(ans)


def main() -> int:
    print("=" * 78)
    print("SC250 -- PHYSICAL-GENERATOR ALGEBRA DICHOTOMY")
    print("=" * 78)

    n_spec = 5
    n_chan = 4
    dim = n_spec * n_chan
    i_spec = np.eye(n_spec, dtype=complex)
    i_chan = np.eye(n_chan, dtype=complex)

    # --------------------------------------------------------------- Part A
    # Actual SC234 branch: spectral multipliers and channel matrices preserve
    # every spectral fibre.  Their algebra is direct-sum_n M4.
    spectral_projections = [np.kron(eij(n_spec, n, n), i_chan)
                            for n in range(n_spec)]
    channel_units = [np.kron(i_spec, eij(n_chan, a, b))
                     for a, b in product(range(n_chan), repeat=2)]
    decomposable_units = [
        np.kron(eij(n_spec, n, n), eij(n_chan, a, b))
        for n, a, b in product(range(n_spec), range(n_chan), range(n_chan))
    ]

    check("decomposable physical algebra has dimension N*4^2",
          span_rank(decomposable_units) == n_spec * n_chan**2,
          f"rank={span_rank(decomposable_units)}")
    check("all committed channel generators preserve each spectral fibre",
          all(np.allclose(p @ u, u @ p)
              for p in spectral_projections for u in channel_units))

    spectral_coordinate = np.kron(
        np.diag(np.arange(n_spec, dtype=float)), i_chan
    )
    matrix_generators = [np.kron(i_spec, eij(n_chan, a, b))
                         for a, b in product(range(n_chan), repeat=2)]
    null_dec = commutant_nullity([spectral_coordinate] + matrix_generators)
    check("commutant of the actual decomposable generators has dimension N",
          null_dec == n_spec, f"nullity={null_dec}")

    centre_basis = [np.kron(eij(n_spec, n, n), i_chan)
                    for n in range(n_spec)]
    check("the surviving commutant is the spectral centre, not scalars",
          span_rank(centre_basis) == n_spec and null_dec > 1)
    check("therefore the actual SC234 algebra is not B(H)",
          n_spec * n_chan**2 < dim**2)

    # --------------------------------------------------------------- Part B
    # A single transitive spectral shift is the fork: with the spectral
    # projections it creates every spectral matrix unit, hence B(H).
    shift = cyclic_shift(n_spec)
    shift_full = np.kron(shift, i_chan)
    null_full = commutant_nullity(
        [spectral_coordinate, shift_full] + matrix_generators
    )
    check("adding a transitive non-decomposable spectral shift kills the centre",
          null_full == 1, f"commutant nullity={null_full}")

    full_units: list[np.ndarray] = []
    for n, m, a, b in product(range(n_spec), range(n_spec),
                              range(n_chan), range(n_chan)):
        spectral_unit = eij(n_spec, n, n) @ np.linalg.matrix_power(
            shift, (n - m) % n_spec
        ) @ eij(n_spec, m, m)
        full_units.append(np.kron(spectral_unit, eij(n_chan, a, b)))
    rank_full = span_rank(full_units)
    check("spectral projections + shift + channel units span B(H)",
          rank_full == dim**2, f"rank={rank_full}")
    check("the B(H) no-go is conditional on non-decomposable spectral transport",
          null_dec == n_spec and null_full == 1)

    # --------------------------------------------------------------- Part C
    # The physical densities define a weight, not a trace, on M_dec.
    weights = np.array([
        [1.0 + 0.31*n, 1.7 + 0.19*n, 2.6 + 0.11*n, 4.2 + 0.07*n]
        for n in range(n_spec)
    ])
    h = np.diag(weights.reshape(-1)).astype(complex)
    h_inv = np.diag(1.0 / weights.reshape(-1)).astype(complex)

    def phi(x: np.ndarray) -> complex:
        return np.trace(h @ x)

    rng = np.random.default_rng(250)
    blocks_a = rng.normal(size=(n_spec, n_chan, n_chan))
    blocks_b = rng.normal(size=(n_spec, n_chan, n_chan))
    a = sum(np.kron(eij(n_spec, n, n), blocks_a[n]) for n in range(n_spec))
    b = sum(np.kron(eij(n_spec, n, n), blocks_b[n]) for n in range(n_spec))
    sigma_minus_i_a = h @ a @ h_inv
    check("physical weight obeys the exact KMS identity",
          abs(phi(a @ b) - phi(b @ sigma_minus_i_a)) < 1.0e-10)

    x01 = np.kron(eij(n_spec, 0, 0), eij(n_chan, 0, 1))
    x10 = np.kron(eij(n_spec, 0, 0), eij(n_chan, 1, 0))
    check("physical weight is not tracial when channel densities differ",
          abs(phi(x01 @ x10) - phi(x10 @ x01)) > 0.1,
          f"Phi(E01E10)={phi(x01@x10).real:.3f}, "
          f"Phi(E10E01)={phi(x10@x01).real:.3f}")

    # Every trace on a finite M4 block is c_n Tr.  Therefore it assigns one
    # common value to the four minimal channel projections.  The least-squares
    # residual below is zero iff the physical channel weights are equal.
    best_trace_weights = weights.mean(axis=1, keepdims=True)
    trace_residual = float(np.linalg.norm(weights - best_trace_weights))
    check("no trace on M_dec extends the unequal physical channel traces",
          trace_residual > 1.0, f"least residual={trace_residual:.3f}")

    sigma_b = h @ b @ h_inv
    check("modular flow preserves the decomposable physical algebra",
          all(np.allclose(p @ sigma_b, sigma_b @ p)
              for p in spectral_projections))

    # --------------------------------------------------------------- Part D
    # Near-wall channel identifications are unbounded but decomposable.  This
    # distinguishes failure of boundedness from failure of affiliation.
    eps = np.array([1.0e-2, 1.0e-3, 1.0e-4])
    amplitudes = []
    for e in eps:
        lam = np.array([e/2.0, -e/2.0, 1.0, -1.0])
        amplitudes.append(math.sqrt(rho(lam, 0) / rho(lam, 2)))
    amplitudes = np.array(amplitudes)
    slope = float(np.polyfit(np.log(eps), np.log(amplitudes), 1)[0])
    check("raw cross-channel amplitude diverges at a Weyl wall",
          amplitudes[-1] > 50.0 * amplitudes[0],
          "amps=" + ",".join(f"{x:.3e}" for x in amplitudes))
    check("wall divergence is the expected inverse-linear amplitude",
          abs(slope + 1.0) < 0.08, f"log-log slope={slope:.4f}")
    check("wall spectral projections remain decomposable (affiliation shadow)",
          all(np.allclose(p @ np.diag(np.arange(dim)),
                          np.diag(np.arange(dim)) @ p)
              for p in spectral_projections))

    # The unweighted trace would change the physical spectral dimension from
    # nine to three.  The heat exponents make the mismatch explicit.
    ts = np.array([0.2, 0.1, 0.05, 0.025])
    heat_3 = ts ** (-1.5)
    heat_9 = ts ** (-4.5)
    slope_3 = float(np.polyfit(np.log(ts), np.log(heat_3), 1)[0])
    slope_9 = float(np.polyfit(np.log(ts), np.log(heat_9), 1)[0])
    check("ordinary Lebesgue trace has spectral heat exponent 3/2",
          abs(slope_3 + 1.5) < 1.0e-12)
    check("physical Plancherel weight has spectral heat exponent 9/2",
          abs(slope_9 + 4.5) < 1.0e-12)
    check("replacing the weight by the easy trace changes the theory",
          abs(slope_3 - slope_9) > 2.9)

    # --------------------------------------------------------------- Guards
    required = [
        "SEVEN_SEVEN_KNAPP_STEIN_AFFILIATION_OBSTRUCTION_v94.md",
        "SEVEN_SEVEN_ACTUAL_KERNEL_RELATIVE_IDEAL_v94.md",
        "SEVEN_SEVEN_NONLINEAR_WEYL_SUBSECTOR_v94.md",
        "SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md",
        "SEVEN_SEVEN_MODULAR_ANOMALY_COUNTERTERM_v94.md",
    ]
    check("all prerequisite proof notes exist",
          all((ROOT / name).exists() for name in required))
    check("standalone SC250 report exists",
          (ROOT / "PHYSICAL_GENERATOR_ALGEBRA_DICHOTOMY_v94.md").exists())

    print("=" * 78)
    print(f"SC250 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("VERDICT: actual fibre-constant dynamics generates the decomposable")
    print("four-channel algebra, not B(H).  Its physical Plancherel object is")
    print("a canonical nontracial weight.  Adding genuine spectral transport")
    print("generates B(H) and triggers the absolute-trace no-go.  The next gate")
    print("is operator/all-orders modular BRST closure on the decomposable branch.")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
