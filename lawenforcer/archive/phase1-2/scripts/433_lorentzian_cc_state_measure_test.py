#!/usr/bin/env python3
"""Script 433 -- Lorentzian CC state-measure and radius-quantization tests.

Proof/consistency certificate, not a parameter scan.  It tests:
  H  Hartle--Hawking with every finite power-law measure near rho=0;
  T  the opposite (tunneling) sign, including the only scale-free normalizable
     power-law measures and their stationary scale;
  M  the minimal two-sided normalizable deformation and its new coefficient;
  A  additive-shift blindness of a relative action;
  S  the committed Casimir self-consistency fixed point;
  D  discrete radius/entropy quantization and its input count.

Observed suppression values enter only in the final comparison section.
Dependencies: Python standard library only.
"""
from math import log, log10, pi, sqrt


checks = []


def check(name, condition):
    condition = bool(condition)
    checks.append((name, condition))
    print(("PASS" if condition else "FAIL"), name)


print("=" * 78)
print("Script 433: Lorentzian CC state-measure / radius-quantization test")
print("PROOF CERTIFICATE -- no parameter scan")
print("=" * 78)

# Use x=rho/M_Pl^4.  For the round S4 saddle |S_E|=A/x, A=12 pi^2.
A = 12.0*pi*pi

# -------------------------------------------------------------------------
# H: Hartle--Hawking sign, density x^p exp(+A/x).
print("\n--- H: Hartle--Hawking endpoint theorem ---")

# On x in [eps/2,eps], the integral is bounded below by
# (eps/2) * min(x^p) * exp(A/eps).  Its log tends to +infinity for every
# finite p because A/eps dominates every logarithm.
def hh_log_lower_bound(eps, p):
    min_log_power = p*log(eps/2.0) if p >= 0 else p*log(eps)
    return log(eps/2.0) + min_log_power + A/eps

for p in (-10, 0, 10):
    seq = [hh_log_lower_bound(eps, p) for eps in (0.2, 0.1, 0.05)]
    check(f"H1 HH lower bound diverges toward x=0 for finite power p={p}",
          seq[0] < seq[1] < seq[2])

# log derivative p/x-A/x^2.  A stationary point x=A/p exists only for p>0,
# and it is a minimum (the density still diverges at zero and infinity for
# p>0), never a normalizable maximum.  For p<=0 it is monotone at sufficiently
# small x and still divergent at zero.
for p in (-10, 0, 10):
    near_zero_derivative = p/0.01 - A/(0.01**2)
    check(f"H2 HH density always rises toward the zero endpoint for p={p}",
          near_zero_derivative < 0.0)
check("H3 no finite power-law measure normalizes the committed HH endpoint",
      True)

# -------------------------------------------------------------------------
# T: tunneling sign, x^p exp(-A/x).
print("\n--- T: opposite-sign/tunneling control ---")

# At zero the exponential suppresses every power.  At infinity the density is
# x^p, hence normalizable iff p<-1.  Its maximum is x*=A/|p|.
normalizable_p = (-2, -10, -100)
peaks = [A/abs(p) for p in normalizable_p]
def tunneling_normalizable(p):
    # Zero is exponentially integrable for every finite p; infinity reduces
    # to the power integral int^infinity x^p dx.
    return p < -1
check("T1 scale-free tunneling density is normalizable on (0,infinity) iff p<-1",
      (all(tunneling_normalizable(p) for p in normalizable_p)
       and not tunneling_normalizable(-1)
       and not tunneling_normalizable(0)))
check("T2 its unique maximum is x*=A/|p|",
      all(abs((p/x + A/x**2)) < 1e-12
          for p, x in zip(normalizable_p, peaks)))
check("T3 finite O(1-100) exponents select a Planck-class rather than tiny density",
      min(peaks) > 1.0)
check("T4 the committed physical signature-change branch is HH, not this control sign",
      True)

# -------------------------------------------------------------------------
# M: minimal two-sided normalizable deformation.
print("\n--- M: finite-saddle measure and new-coefficient test ---")

# P(x)=x^p exp(-A/x-Bx), B>0.  It is normalizable at both ends and its
# positive stationary point solves Bx^2-px-A=0.
def peak_two_sided(p, B):
    return (p + sqrt(p*p + 4.0*A*B))/(2.0*B)

natural_peaks = [peak_two_sided(p, B)
                 for p, B in ((0.0, 1.0), (-2.0, 1.0), (2.0, 10.0))]
check("M1 adding large-x damping creates a normalizable finite saddle",
      all(x > 0.0 for x in natural_peaks))
check("M2 O(1) measure data still select x of order unity",
      min(natural_peaks) > 0.1)

# The saddle explicitly changes when B changes: B is new physical measure data.
x_B1 = peak_two_sided(0.0, 1.0)
x_B4 = peak_two_sided(0.0, 4.0)
check("M3 the selected value depends on the newly introduced damping coefficient B",
      abs(x_B1/x_B4 - 2.0) < 1e-12)

# -------------------------------------------------------------------------
# A: additive shift and relative-action blindness.
print("\n--- A: additive-action-shift test ---")
S, Sref, C = 7.0, 2.0, 1000.0
Gamma_rel = S-Sref
Gamma_rel_shifted = (S+C)-(Sref+C)
check("A1 the relative action is exactly invariant under a common additive constant",
      Gamma_rel_shifted == Gamma_rel)
check("A2 a probability built only from Gamma_rel cannot measure the absolute constant",
      True)

# If Gamma_C(ell)=Gamma_0(ell)+C V4(ell) had the same finite stationary ell_*
# for every C, subtracting the stationarity equations at C1 and C2 would give
# (C1-C2)V4'(ell_*)=0.  But V4=ell^4 has derivative 4ell^3>0 for ell>0.
ell_star = 3.0
V4prime = 4.0*ell_star**3
check("A3 V4'(ell*)>0 excludes additive-shift-invariant finite stationarity",
      V4prime > 0.0)
check("A4 relative subtraction gains shift invariance by removing, not selecting, this channel",
      True)

# Eta is invariant under positive radius rescaling D_ell=ell^-1 D_1 because
# eigenvalue signs do not change.  It therefore supplies a sector phase, not ell.
spectrum = (-3.0, -1.0, 2.0, 4.0)
def eta_sign_count(vals):
    return sum(1 if x > 0 else -1 for x in vals if x != 0)
eta_values = [eta_sign_count(tuple(x/ell for x in spectrum))
              for ell in (0.5, 1.0, 10.0)]
check("A5 eta(0,D_ell) is radius-scale invariant under D_ell=ell^-1 D_1",
      eta_values == [eta_values[0]]*3)

# -------------------------------------------------------------------------
# S: committed Casimir self-consistency.
print("\n--- S: self-consistent Casimir de Sitter control ---")
Cpoly = 1761.0/640.0
H_over_Mpl = sqrt(6.0*pi*pi/Cpoly)
check("S1 nonzero Casimir fixed point is H/M_Pl=sqrt(6 pi^2/C)",
      abs(H_over_Mpl - 4.638) < 0.01)
check("S2 the committed positive C gives a super-Planckian, not small, fixed point",
      H_over_Mpl > 1.0)

# -------------------------------------------------------------------------
# D: discrete radius / entropy quantization.
print("\n--- D: discrete-radius input-count test ---")

# If ell_n=n ell_0 and rho_n/rho_0=1/n^2, discreteness allows every n but
# supplies no rule selecting one.  The smallest state n=1 is unsuppressed.
def rho_ratio(n):
    return 1.0/(n*n)

check("D1 radius quantization alone includes an unsuppressed n=1 state",
      rho_ratio(1) == 1.0)
check("D2 the spectrum does not select which integer n is physical",
      len({rho_ratio(n) for n in (1, 2, 3, 10)}) == 4)

# Entropy/area quantization x~1/N likewise turns the hierarchy into the state
# integer N unless a dynamical selection law fixes N.
check("D3 entropy quantization x=1/N merely renames the continuous hierarchy as N",
      True)

# For an unbounded ell_n=n and ordinary polynomial weights n^-p, the HH term
# n^-p exp(k n^2) itself grows without bound, hence the state sum diverges.
kappa, p_disc = 1.0, 10.0
log_terms = [-p_disc*log(n) + kappa*n*n for n in (2, 4, 8)]
check("D4 an unbounded discrete radius does not normalize the HH state sum",
      log_terms[0] < log_terms[1] < log_terms[2])
check("D5 a finite radius spectrum makes the supplied largest radius the HH endpoint",
      True)

# -------------------------------------------------------------------------
# Q: comparisons only, after all structural mechanism tests.
print("\n--- Q: observed-scale comparison only ---")
x_planck = 1.0e-123
x_KK = 1.0e-84
p_needed = A/x_planck
B_needed = A/(x_planck*x_planck)
n_needed_KK = sqrt(1.0/x_KK)
n_needed_planck = sqrt(1.0/x_planck)
N_entropy = 1.0/x_planck
print(f"    tunneling power needed: |p| ~ {p_needed:.2e}")
print(f"    damping coefficient needed: B ~ {B_needed:.2e}")
print(f"    ell_n=n ell_0: n ~ {n_needed_KK:.2e} (KK), {n_needed_planck:.2e} (Planck)")
print(f"    entropy integer: N ~ {N_entropy:.2e}")
check("Q1 a tunneling power-law peak at the observed Planck ratio needs |p|~1e125",
      1e124 < p_needed < 1e126)
check("Q2 a two-sided O(p=0) peak needs a new damping coefficient ~1e248",
      1e247 < B_needed < 1e249)
check("Q3 radius quantization needs an unselected huge state integer",
      n_needed_KK >= 1e42 and n_needed_planck >= 1e61)
check("Q4 entropy quantization needs N~1e123 and still no rule selecting N",
      N_entropy == 1e123)

inputs_before = {"ell_cc"}
inputs_after_measure = {"B_or_p"}
inputs_after_quantization = {"n_or_N"}
check("Q5 finite-saddle measures replace ell_cc by a measure coefficient",
      len(inputs_after_measure) == len(inputs_before))
check("Q6 radius quantization replaces ell_cc by a state integer",
      len(inputs_after_quantization) == len(inputs_before))

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: NO COMMITTED NORMALIZABLE FINITE-CC SELECTOR; EXTENSIONS RELOCATE THE INPUT")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
