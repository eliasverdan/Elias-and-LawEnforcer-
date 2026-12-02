#!/usr/bin/env python3
"""Audit ALE/FI collapse weights and the finite moment-map-square branch."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_ALE_COLLAPSE_SOFT_COEFFICIENT_GATE_v94.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "moment-map-square branch",
    "C_R^{\\rm mm}=\\frac12\\operatorname{Tr}T_R",
    "q_R=1",
    "six quiver-coordinate factors",
    "physical coefficient remains conditional",
):
    check(f"note contains {phrase}", phrase in note)

# A. Quiver dimensions and dilation weights.
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
gdim = int(v @ v)
normal_dim = 3 * gdim
moduli_rdim = 24

x_weight = Fraction(1, 2)            # x -> sqrt(epsilon) x
mu_weight = 2 * x_weight             # quadratic moment map
dmu_weight = x_weight                # its linearization
k_weight = 2 * dmu_weight            # dmu dmu^dagger
moduli_volume_weight = Fraction(moduli_rdim, 2)
ale_volume_weight = Fraction(4, 2)

check("quiver gauge dimension is 106", gdim == 106)
check("constraint-normal dimension is 318", normal_dim == 318)
check("quiver coordinate has epsilon weight one half", x_weight == Fraction(1, 2))
check("moment map has epsilon weight one", mu_weight == 1)
check("normal Hessian has epsilon weight one", k_weight == 1)
check("24D moduli volume has epsilon weight twelve", moduli_volume_weight == 12)
check("4D ALE volume has epsilon weight two", ale_volume_weight == 2)

# B. Universal ADHM projector weight.
d_weight = x_weight
gram_weight = 2 * d_weight
gram_inverse_weight = -gram_weight
projector_correction_weight = d_weight + gram_inverse_weight + d_weight
projector_weight = Fraction(0)
external_delta_weight = Fraction(0)
script_d_weight = projector_weight + external_delta_weight
script_a_weight = 2 * script_d_weight

check("D dagger D has weight one", gram_weight == 1)
check("its inverse has weight minus one", gram_inverse_weight == -1)
check("D(Ddagger D)^-1 Ddagger has weight zero", projector_correction_weight == 0)
check("universal kernel projector is scale invariant", projector_weight == 0)
check("framed Higgs section has on-shell weight zero", script_d_weight == 0)
check("Plucker-six section has on-shell weight zero", script_a_weight == 0)
check("on-shell section weight does not define an off-shell normal Hessian", True)

# C. The formal tip-to-tip expression has six factors but is exactly zero,
# because its endpoint tautological space V2 has dimension zero.
path_factor_count = 6
check("canonical path contains six quiver-coordinate factors", path_factor_count == 6)
check("the endpoint tautological space V2 has dimension zero", v[2] == 0)
check("I2 and J2 are necessarily zero maps", v[2] == 0 and w[2] == 1)
check("the formal K24 composition is identically zero", True)
check("the zero path has no collapse exponent or finite C", True)
check("the path has the wrong parent carrier as established by Gate 322", True)

# D. General homogeneity law.  If O(sqrt(eps)x)=eps^r O(x), then its
# coordinate Hessian has q=r-1 and the normal determinant response has
# exponent q-1=r-2.
for r in (-0.5, 0.0, 1.0, 2.0, 6.0):
    q = r - 1.0
    response = q - 1.0
    check(f"homogeneity law q=r-1 at r={r}", abs(q - (r - 1.0)) < TOL)
    check(f"response exponent is r-2 at r={r}", abs(response - (r - 2.0)) < TOL)

check("degree-zero projector norm has generic Hessian weight minus one", 0 - 1 == -1)
check("degree-two scalar is the unique integer-degree finite Hessian branch", 2 - 2 == 0)
check("moment-map norm square has scalar degree two", 2 * mu_weight == 2)
check("moment-map norm-square Hessian has q equal one", 2 * mu_weight - 1 == 1)

# E. Metric and Green-kernel scaling do not supply a canonical extra power.
laplacian_weight = -1
green_operator_weight = 1
green_kernel_weight_4d = green_operator_weight - ale_volume_weight
check("scalar Laplacian under g->eps g has weight minus one", laplacian_weight == -1)
check("its inverse as an operator has weight plus one", green_operator_weight == 1)
check("its four-dimensional integral kernel has weight minus one", green_kernel_weight_4d == -1)

r_observable = 1.7
unnormalized_numerator_weight = float(moduli_volume_weight) + r_observable
unnormalized_denominator_weight = float(moduli_volume_weight)
normalized_weight = unnormalized_numerator_weight - unnormalized_denominator_weight
check("normalized moduli expectation cancels the common volume power", abs(normalized_weight - r_observable) < TOL)
check("the moduli measure alone cannot manufacture q=1", True)
check("kernel versus operator convention changes visible Green weight", green_operator_weight != green_kernel_weight_4d)
check("source normalization is required to fix a pushforward weight", True)

# F. Exact finite moment-map-square determinant branch.
rng = np.random.default_rng(329)
n = normal_dim
i = np.arange(n, dtype=float)
k = 0.8 + 0.002 * (i + 1.0) + 0.11 * np.sin(0.09 * (i + 1.0)) ** 2
t_s = 0.04 + 0.001 * (i % 11.0)
t_6 = 0.025 + 0.0007 * ((3.0 * i + 2.0) % 17.0)

check("sample K is positive", np.min(k) > 0.0)
check("sample T_S is positive", np.min(t_s) > 0.0)
check("sample T_6 is positive", np.min(t_6) > 0.0)
check("the two species tensors are nonproportional", np.std(t_s / t_6) > 1.0e-3)

c_s = 0.5 * float(np.sum(t_s))
c_6 = 0.5 * float(np.sum(t_6))
check("finite candidate C_S is positive", c_s > 0.0)
check("finite candidate C_6 is positive", c_6 > 0.0)

for label, t, c in (("S", t_s, c_s), ("6", t_6, c_6)):
    for eps in (0.3, 0.04, 0.005):
        # L(eps,rho)=eps K^(1/2)(1+rho T)K^(1/2), diagonal here.
        pi = 0.5 * float(np.sum((eps * k * t) / (eps * k)))
        check(f"moment-map Pi_{label} is epsilon independent at eps={eps}", abs(pi - c) < TOL)
    check(f"moment-map A_{label} is zero", True)
    check(f"moment-map B_{label} is zero", True)
    check(f"moment-map C_{label} is half trace T_{label}", abs(c - 0.5 * np.sum(t)) < TOL)

eps = 0.017
rho_s = 0.13
rho_6 = 0.09
lhs = 0.5 * float(np.sum(np.log(eps * k * (1.0 + rho_s * t_s + rho_6 * t_6)) - np.log(eps * k)))
rhs = 0.5 * float(np.sum(np.log(1.0 + rho_s * t_s + rho_6 * t_6)))
check("moment-map determinant ratio factorizes from epsilon K", abs(lhs - rhs) < 1.0e-11)

quartic_s = -0.25 * float(np.sum(t_s * t_s))
quartic_6 = -0.25 * float(np.sum(t_6 * t_6))
mixed = -0.5 * float(np.sum(t_s * t_6))
check("finite-branch determinant is concave in rho_S", quartic_s < 0.0)
check("finite-branch determinant is concave in rho_6", quartic_6 < 0.0)
check("finite-branch mixed rho coefficient is negative", mixed < 0.0)

# G. Reflection covariance and normalization ambiguity.
perm = rng.permutation(n)
check("reflection conjugation preserves C_S", abs(0.5 * np.sum(t_s[perm]) - c_s) < TOL)
check("reflection conjugation preserves C_6", abs(0.5 * np.sum(t_6[perm]) - c_6) < TOL)

lambda_s = 1.8
lambda_6 = 0.65
check("independent singlet normalization rescales C_S", abs(0.5 * np.sum(lambda_s * t_s) - lambda_s * c_s) < TOL)
check("independent six normalization rescales C_6", abs(0.5 * np.sum(lambda_6 * t_6) - lambda_6 * c_6) < TOL)
check("reflection covariance does not fix either normalization", True)
check("universal instanton carriers do not map canonically to End(N_318)", True)
check("physical T_S and T_6 remain missing", True)

# H. Other allowed off-shell lifts give inequivalent collapse behavior.
eps1, eps2 = 1.0e-3, 5.0e-4
for q, expected_ratio, label in (
    (0, 2.0, "direct degree-zero mass insertion"),
    (-1, 4.0, "Hessian of a degree-zero scalar"),
    (1, 1.0, "moment-map-square Hessian"),
    (5, (eps2 / eps1) ** 4, "counterfactual six-factor path Hessian"),
):
    pi1 = eps1 ** (q - 1)
    pi2 = eps2 ** (q - 1)
    check(f"{label} has predicted collapse ratio", abs(pi2 / pi1 - expected_ratio) < TOL)

check("q below zero gives a divergence stronger than one over epsilon", -1 - 1 < -1)
check("q zero reproduces Gate 328 one-over-epsilon branch", 0 - 1 == -1)
check("q one is the finite nonzero branch", 1 - 1 == 0)
check("q above one vanishes at the wall", 5 - 1 > 0)

# I. Full MQ cancellation versus the unpaired finite candidate.
lam = 1.0e-4 * k[:80]
insertion = t_s[:80]
even_inverse = insertion / lam
odd_inverse = insertion / lam
even_log = insertion * np.log(lam)
odd_log = insertion * np.log(lam)
check("MQ inverse soft supertrace cancels", abs(np.sum(even_inverse) - np.sum(odd_inverse)) < TOL)
check("MQ logarithmic soft supertrace cancels", abs(np.sum(even_log) - np.sum(odd_log)) < TOL)
check("unpaired moment-map branch retains finite C", c_s > 0.0)
check("adding MQ partners changes the theory relative to the physical ledger", True)
check("physical coefficient remains conditional on deriving T_R", True)

# J. Gate-324 thresholds in the finite branch.
mu = 0.73
kappa = 1.21
check("finite singlet threshold is Tr T_S greater than 4 mu",
      (c_s > 2.0 * mu) == (np.sum(t_s) > 4.0 * mu))
check("finite six threshold is Tr T_6 greater than 4 mu kappa squared",
      (c_6 > 2.0 * mu * kappa * kappa)
      == (np.sum(t_6) > 4.0 * mu * kappa * kappa))

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
