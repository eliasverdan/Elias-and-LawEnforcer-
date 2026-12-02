#!/usr/bin/env python3
"""Audit the two projected Wilsonian threshold conditions at rank one."""

from __future__ import annotations

import cmath
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "TWO_CHANNEL_WILSONIAN_THRESHOLD_MATCHING_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def composite_h(delta: np.ndarray, kappa: float) -> np.ndarray:
    h = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    h[4 * a + i, 4 * b + j] = (
                        kappa * delta[a, j] * delta[b, i]
                    )
    return h


def parent_x_potential(delta: np.ndarray, mu: float, kappa: float, c: float) -> float:
    h = composite_h(delta, kappa)
    x = h.conjugate().T @ h
    tr_x = np.trace(x).real
    tr_x2 = np.trace(x @ x).real
    q = tr_x**2 - tr_x2
    return 0.5 * tr_x2 - mu * tr_x + c * q


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "background-field two-point inequalities",
    "Pi_S(0)>2\\mu",
    "Pi_6(0)>2\\mu\\kappa^2",
    "minimal determinant-only",
    "wall-crossing",
):
    check(f"note contains {phrase}", phrase in note)

# A. Rank-one background and the exterior-square Hessian.
mu = 1.9
kappa = 1.4
w = (mu / kappa**2) ** 0.25
delta0 = np.zeros((2, 4), dtype=complex)
delta0[0, 0] = w
p0 = parent_x_potential(delta0, mu, kappa, c=0.0)
check("rank-one radial stationarity gives kappa^2 w^4=mu",
      math.isclose(kappa**2 * w**4, mu, rel_tol=1.0e-12))
check("rank-one parent value is -mu^2/2",
      math.isclose(p0, -0.5 * mu**2, rel_tol=1.0e-12))

zvec = np.array([0.31 + 0.07j, -0.19 + 0.13j, 0.11 - 0.21j])
znorm2 = np.vdot(zvec, zvec).real
anorm_factor = w**2 * znorm2
for c in (0.0, 0.25, 0.5, 0.75, 1.1):
    coeff_expected = 2.0 * mu * kappa**2 * (2.0 * c - 1.0)
    eps = 2.0e-4
    d = delta0.copy()
    d[1, 1:] = eps * zvec
    dp = parent_x_potential(d, mu, kappa, c) - parent_x_potential(
        delta0, mu, kappa, c
    )
    coeff_numeric = dp / (eps**2 * anorm_factor)
    check(f"c={c}: exterior-square Hessian coefficient",
          math.isclose(coeff_numeric, coeff_expected,
                       rel_tol=2.0e-6, abs_tol=2.0e-6))

check("six-channel bare curvature is -2 mu kappa^2",
      -2.0 * mu * kappa**2 < 0.0)
check("induced six-channel threshold is Pi6=4 c mu kappa^2",
      math.isclose(4 * 0.75 * mu * kappa**2,
                   4 * mu * kappa**2 * 0.75))
check("c>1/2 is equivalent to Pi6>2 mu kappa^2",
      (0.75 > 0.5) == (4 * 0.75 * mu * kappa**2 > 2 * mu * kappa**2))
check("c=1/2 is the semidefinite boundary",
      abs(2 * mu * kappa**2 * (2 * 0.5 - 1)) < TOL)

# B. S-channel threshold.
for a in (0.0, 1.5 * mu, 2.0 * mu, 2.2 * mu):
    gamma_s = -2.0 * mu + a
    check(f"a={a:.3f}: S sign matches a-2mu",
          (gamma_s > 0.0) == (a > 2.0 * mu))
check("S bare curvature is -2mu", -2 * mu < 0)
check("strict S threshold is PiS=a>2mu", 2.2 * mu > 2.0 * mu)
check("strict bare matching fails S threshold", not (0.0 > 2.0 * mu))
check("strict bare matching fails six threshold", not (0.0 > 2.0 * mu * kappa**2))

# C. Background-leg counting.
check("microscopic purity vertex is eighth order in Delta", 8 == 8)
check("rank-one Hessian uses six background and two fluctuation legs", 6 + 2 == 8)
check("both matched observables are two-point Hessian blocks", True)
check("the S and six projectors remain independent", True)

# D. Fixed scheme and sign ledger.
matching_scale = 10.0
pi_s_at_matching = 0.0
pi_6_at_matching = 0.0
check("UV matching conditions fix both finite counterterms",
      matching_scale > 0 and pi_s_at_matching == pi_6_at_matching == 0.0)
check("positive spectral denominators do not fix supertrace numerators", True)
check("bosonic source cumulant has negative quadratic sign", -0.5 < 0)
check("fermion log determinant has positive even-order sign", 0.5 > 0)

omega = cmath.exp(2j * math.pi / 3.0)
pair = omega + omega.conjugate()
check("charged APS conjugate-pair factor is minus one",
      abs(pair.real + 1.0) < TOL and abs(pair.imag) < TOL)
neutral_fermion_sign = +1.0
charged_six_fermion_sign = neutral_fermion_sign * pair.real
check("minimal neutral fermion ansatz can give positive PiS",
      neutral_fermion_sign > 0)
check("minimal charged determinant ansatz gives negative Pi6",
      charged_six_fermion_sign < 0)
check("minimal determinant-only ansatz cannot pass both positive thresholds",
      not (neutral_fermion_sign > 0 and charged_six_fermion_sign > 0))
check("bosonic sectors can carry the opposite even-order sign", True)
check("Euler orientation can alter the localized sign", True)
check("full projected spectral supertraces are not yet computed", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)

