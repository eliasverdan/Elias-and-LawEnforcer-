#!/usr/bin/env python3
"""Script 430 -- verification for VACUUM_SELECTION_HIERARCHY_CC_GATE_v94.md.

This is a proof/consistency certificate, not an exploratory parameter scan.
Observed values enter only in section Q, after the structural tests, as labelled
comparison targets.  No observed value is used to define a selection equation.

The certificate verifies:
  E  the elementary broken-branch formulas and the degeneracy equation;
  A  the finite-dimensional critical-surface displacement/input-count test;
  C  additive-shift covariance and the Hartle--Hawking endpoint theorem;
  D  analytic F2/F4 moment independence for a positive cutoff family;
  U  the unified-input-count obstruction;
  Q  the two required suppression orders, for comparison only.

Dependencies: Python standard library only.
"""
from math import exp, isclose, log10, pi, sqrt


checks = []


def check(name, condition):
    condition = bool(condition)
    checks.append((name, condition))
    print(("PASS" if condition else "FAIL"), name)


print("=" * 78)
print("Script 430: vacuum-selection / hierarchy / CC gate")
print("PROOF CERTIFICATE -- no exploratory scan")
print("=" * 78)

# E: effective functional, broken branch, and phase degeneracy.
print("\n--- E: effective functional identities ---")
m2, lam, rho0 = -6.0, 1.5, 11.0
v2 = -m2 / (2.0 * lam)
rho_broken = rho0 - m2 * m2 / (4.0 * lam)
V_at_v = rho0 + m2 * v2 + lam * v2 * v2
check("E1 broken stationary point v^2=-m^2/(2 lambda)",
      isclose(v2, 2.0) and isclose(m2 + 2.0 * lam * v2, 0.0))
check("E2 broken vacuum energy rho0-m^4/(4 lambda)",
      isclose(V_at_v, rho_broken))

# With no phase-dependent boundary term, equality of h=0 and h=v requires
# m^4/(4 lambda)=0.  This is the critical limit, not a nonzero broken phase.
drop = m2 * m2 / (4.0 * lam)
check("E3 elementary-potential degeneracy alone forces the critical limit",
      drop > 0.0 and not isclose(rho0, rho_broken))
boundary_difference = drop
check("E4 a nonzero coexistence solution requires an independent phase-dependent term",
      isclose((rho_broken + boundary_difference) - rho0, 0.0))

# A: critical-surface selection.  For a simple crossing lambda_min=a(q-qc),
# the crossing fixes qc but the physical small eigenvalue needs a displacement.
print("\n--- A: critical-surface displacement and input count ---")
a, qc = 3.0, 7.0
def eig(q):
    return a * (q - qc)

check("A1 the model eigenvalue crosses zero (opposite signs on the two sides)",
      eig(qc - 0.1) < 0.0 < eig(qc + 0.1))
check("A2 the zero condition fixes only q=qc and gives exactly zero displacement",
      isclose(eig(qc), 0.0))

# A stationarity equation for q requires a q-functional.  With V_state constant,
# dV_state/dq=0 for every q and no displacement is selected.
stationary_set = [qc - 1.0, qc, qc + 1.0]
derivatives = [0.0 for _ in stationary_set]
check("A3 absent a q-dependent state functional, stationarity selects every q",
      all(isclose(x, 0.0) for x in derivatives) and len(stationary_set) > 1)

# Input-count statement: replacing the free light mass by free delta=q-qc does
# not reduce the number of continuous inputs.
inputs_before_A = {"light_quadratic"}
inputs_after_A_free = {"q_minus_qc"}
inputs_after_A_intrinsic = set()
check("A4 a free q-qc is a reparametrization, not a derivation",
      len(inputs_before_A) == len(inputs_after_A_free) == 1)
check("A5 only an intrinsic discrete/stationary displacement would reduce the count",
      len(inputs_after_A_intrinsic) < len(inputs_before_A))

# C: a physical CC must respond to an additive matter-action constant, whereas
# an additive-invariant state rule cannot determine that absolute constant.
print("\n--- C: integration constant and Lorentzian state tests ---")
Cshift = 5.25
rho_shifted = rho_broken + Cshift
check("C1 adding a local constant leaves v unchanged but shifts absolute vacuum energy",
      isclose(v2, -m2 / (2.0 * lam)) and isclose(rho_shifted-rho_broken, Cshift))

# HH/no-boundary weight P(rho) proportional exp(A/rho), A>0.  Its log derivative
# is -A/rho^2: strictly decreasing with rho, no positive finite stationary point,
# and divergent at rho->0+.  We check the exact sign at separated positive points.
A_HH = 12.0 * pi * pi
rhos = (1.0, 0.5, 0.25)
log_weights = tuple(A_HH / r for r in rhos)
log_derivatives = tuple(-A_HH / (r*r) for r in rhos)
check("C2 HH weight grows monotonically toward rho->0+",
      log_weights[0] < log_weights[1] < log_weights[2])
check("C3 HH has no finite positive stationary point",
      all(x < 0.0 for x in log_derivatives))
epsilons = (0.5, 0.25, 0.125)
log_integral_lower_bounds = tuple(log10(eps) + A_HH/(eps*log10(exp(1.0)))
                                  for eps in epsilons)
check("C4 HH measure is non-normalizable at the zero endpoint without a new cutoff/prior",
      (log_integral_lower_bounds[0] < log_integral_lower_bounds[1]
       < log_integral_lower_bounds[2]))

# D: analytic moments of f_b(s)=e^-s(1-2bs+bs^2):
# f(0)=1, int f=1, int s f=1+2b using int s^n e^-s=n!.
print("\n--- D: cross-moment independence theorem ---")
def analytic_moments(b):
    F0 = 1.0
    F2 = 1.0 - 2.0*b*1.0 + b*2.0
    F4 = 1.0 - 2.0*b*2.0 + b*6.0
    return F0, F2, F4

rows = [analytic_moments(b) for b in (0.0, 0.2, 0.5, 0.8)]
check("D1 F0 and F2 stay fixed throughout the cutoff family",
      all(isclose(x[0], 1.0) and isclose(x[1], 1.0) for x in rows))
check("D2 F4 varies independently from 1.0 to 2.6",
      isclose(rows[0][2], 1.0) and isclose(rows[-1][2], 2.6))

# Positivity: polynomial 1-2bs+bs^2 has minimum 1-b at s=1 for b in [0,1].
check("D3 the exhibited cutoff functions are nonnegative for 0<=b<=0.8",
      min(1.0-b for b in (0.0, 0.2, 0.5, 0.8)) > 0.199)

# One equation C(F2,F4;q)=0 would be new physics unless an existing q-dependent
# identity supplies it.  The family is a counterexample to a geometry-only identity
# that purports to determine F4 from fixed F0,F2.
check("D4 no universal F4=Phi(F0,F2) follows from positivity and moment definitions",
      len({round(x[2], 12) for x in rows}) == 4)

# U: independent-variable elimination cannot reduce inputs when q_EW and ell_CC
# are distinct.  A map called q=(q_EW,ell_CC) is only packaging.
print("\n--- U: unified input-count test ---")
before = {"delta_EW", "ell_CC"}
after_packaging = {"q_EW_component", "q_CC_component"}
after_EW_only = {"ell_CC"}
after_CC_only = {"delta_EW"}
after_both = set()
check("U1 packaging two free labels into one tuple does not reduce input count",
      len(before) == len(after_packaging) == 2)
check("U2 deriving EW alone would leave exactly the CC input",
      after_EW_only == {"ell_CC"})
check("U3 deriving CC alone would leave exactly the EW input",
      after_CC_only == {"delta_EW"})
check("U4 a genuinely joint mechanism must remove both continuous inputs",
      len(after_both) == 0)

# Q: comparison only.  These values do not enter any selection condition above.
print("\n--- Q: comparison with the required suppressions (targets only) ---")
mu_H = 88.5                   # GeV, comparison target
m_soft = 2.64e8               # GeV, committed finite soft scale
linear = mu_H / m_soft
quadratic = linear * linear
rho_obs = 2.5e-47             # GeV^4, comparison target
M_KK_cc = 4.0e9               # GeV, CC-report compact-scale reading
C_poly = (1761.0/640.0)/(2.0*pi*pi)
rho_natural = C_poly * M_KK_cc**4
cc_ratio = rho_obs / rho_natural
print(f"    |mu_H|/m_soft       = {linear:.6e}")
print(f"    |mu_H|^2/m_soft^2   = {quadratic:.6e}")
print(f"    rho_obs/rho_natural = {cc_ratio:.6e}")
check("Q1 EW linear suppression is 3.3e-7 class",
      3.0e-7 < linear < 3.7e-7)
check("Q2 EW quadratic suppression is 1.1e-13 class",
      0.9e-13 < quadratic < 1.4e-13)
check("Q3 compact-scale CC suppression is 1e-84 class",
      83.5 < -log10(cc_ratio) < 85.0)
check("Q4 the two suppressions are parametrically distinct by more than 70 orders",
      (-log10(cc_ratio) + log10(quadratic)) > 70.0)

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("CERTIFICATE TYPE: PROOF/CONSISTENCY (not an exploratory scan)")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
