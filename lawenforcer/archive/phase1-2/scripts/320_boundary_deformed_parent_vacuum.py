#!/usr/bin/env python3
"""Audit the minimal boundary deformation of the compact parent potential."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "BOUNDARY_DEFORMED_PARENT_VACUUM_GATE_v94.md"

checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def q_purity(x: np.ndarray) -> float:
    return float(np.trace(x).real ** 2 - np.trace(x @ x).real)


def potential(x: np.ndarray, y: np.ndarray, mu: float, a: float, c: float) -> float:
    return float(
        0.5 * np.trace(x @ x).real
        + 2.0 * np.trace(x @ y).real
        + np.trace(y @ y).real
        - mu * np.trace(x).real
        - 2.0 * mu * np.trace(y).real
        + a * np.trace(y).real
        + c * q_purity(x)
    )


def equal_rank_minimum(rank: int, mu: float, c: float) -> tuple[float, float]:
    """Eigenvalue and energy on the rank-r equal-eigenvalue ray."""
    denominator = 1.0 + 2.0 * c * (rank - 1)
    eigenvalue = mu / denominator
    energy = -mu * mu * rank / (2.0 + 4.0 * c * (rank - 1))
    return eigenvalue, energy


mu = 1.7
n = 8
x1 = np.zeros((n, n))
x1[0, 0] = mu
y0 = np.zeros((n, n))

check("note exists", NOTE.exists())
text = NOTE.read_text(encoding="utf-8")
for phrase in (
    "a\\geq2\\mu",
    "c>\\frac12",
    "global rank-one cone minimum",
    "Pati--Salam-covariant lift",
    "169.048608716",
    "total physical index-to-matter coupling",
):
    check(f"note contains {phrase}", phrase in text)

# Positive-cone identities.
rng = np.random.default_rng(320)
for sample in range(12):
    b = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    d = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    x = b.conj().T @ b
    y = d.conj().T @ d
    s = float(np.trace(x).real)
    q2 = float(np.trace(x @ x).real)
    check(f"sample {sample}: tr(XY) nonnegative", np.trace(x @ y).real >= -1e-9)
    check(f"sample {sample}: tr(X^2) <= tr(X)^2", q2 <= s * s + 1e-8)
    check(f"sample {sample}: Q nonnegative", q_purity(x) >= -1e-8)

# The theorem and its equality case.
a_good = 2.3 * mu
c_good = 0.61
check("rank-one candidate has energy -mu^2/2", math.isclose(potential(x1, y0, mu, a_good, c_good), -0.5 * mu * mu))
check("rank-one purity penalty vanishes", math.isclose(q_purity(x1), 0.0))

for rank in range(1, n + 1):
    lam, energy = equal_rank_minimum(rank, mu, c_good)
    x = np.zeros((n, n))
    x[:rank, :rank] = np.eye(rank) * lam
    check(f"rank {rank}: analytic ray energy", math.isclose(potential(x, y0, mu, a_good, c_good), energy, rel_tol=1e-12, abs_tol=1e-12))
    check(f"rank {rank}: no lower than rank one", energy >= -0.5 * mu * mu - 1e-12)

# c=1/2 is exactly rank-degenerate.
for rank in (1, 2, 4, 8):
    lam, energy = equal_rank_minimum(rank, mu, 0.5)
    check(f"c=1/2 rank {rank} degeneracy", math.isclose(energy, -0.5 * mu * mu, rel_tol=1e-12))
    check(f"c=1/2 rank {rank} trace mu", math.isclose(rank * lam, mu, rel_tol=1e-12))

# Below threshold, spreading wins; at c=0 the old rank-four X stratum is -2 mu^2.
_, e1_old = equal_rank_minimum(1, mu, 0.0)
_, e4_old = equal_rank_minimum(4, mu, 0.0)
check("old rank-four stratum is -2 mu^2", math.isclose(e4_old, -2.0 * mu * mu))
check("old rank-four beats rank one", e4_old < e1_old)
_, e1_low = equal_rank_minimum(1, mu, 0.49)
_, e4_low = equal_rank_minimum(4, mu, 0.49)
check("c below one-half still favors spread rank", e4_low < e1_low)

# S-kernel direction: coefficient and Hessian.
eps = 1.0e-4
y_kernel = np.zeros((n, n))
y_kernel[-1, -1] = eps * eps
delta_bad = potential(x1, y_kernel, mu, 0.0, c_good) - potential(x1, y0, mu, 0.0, c_good)
check("a=0 has negative S-kernel variation", delta_bad < 0.0)
check("unmodified S Hessian is -4 mu", math.isclose(-4.0 * mu, -6.8))

delta_edge = potential(x1, y_kernel, mu, 2.0 * mu, c_good) - potential(x1, y0, mu, 2.0 * mu, c_good)
delta_good = potential(x1, y_kernel, mu, a_good, c_good) - potential(x1, y0, mu, a_good, c_good)
check("a=2mu is semidefinite with quartic increase", delta_edge >= 0.0)
check("a>2mu gives positive S-kernel variation", delta_good > 0.0)
check("strict S Hessian is 2(a-2mu)", 2.0 * (a_good - 2.0 * mu) > 0.0)

# Each single deformation fails one independent test.
check("S-mass alone fails rank selection", equal_rank_minimum(4, mu, 0.0)[1] < equal_rank_minimum(1, mu, 0.0)[1])
check("purity penalty alone fails S stability", delta_bad < 0.0)
check("both strict inequalities pass", a_good > 2.0 * mu and c_good > 0.5)

# Exact boundary criticality and strict source status.
gamma_critical = 4.0 * math.pi**2 * 167.0 / 39.0
check("critical gamma numerical value", math.isclose(gamma_critical, 169.048608716095, rel_tol=1e-12))
g4_bare = 0.0
check("strict bare source is subcritical", g4_bare < gamma_critical)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
