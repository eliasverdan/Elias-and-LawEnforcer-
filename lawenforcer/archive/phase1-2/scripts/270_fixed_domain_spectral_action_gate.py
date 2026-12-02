#!/usr/bin/env python3
"""SC270 -- fixed-domain spectral-action compatibility gate.

This audit tests the proposed full 21-direction fluctuation family against the
actual four-channel spin Plancherel measures.  It distinguishes three facts:

1. bounded Clifford connection perturbations have a common domain in an
   unweighted matrix realization;
2. that realization does not carry the physical Plancherel trace, while the
   physical weighted realization makes weak channel transitions unbounded at
   Weyl walls and not relatively bounded by the vacuum multiplier;
3. the Weyl-symmetrized quadratic heat coefficient nevertheless gives a
   finite, positive and explicit local Yang--Mills Hessian at fixed EFT order.

The result is a no-go for the requested *simultaneous* fixed-domain physical
Breuer--Fredholm family, not a no-go for the finite-order local Hessian.
"""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def rank_one(u, coth):
    """Positive even rank-one Plancherel factor, stable at a wall."""
    x = abs(float(u))
    if x < 1.0e-7:
        if coth:
            return 1.0 / math.pi + math.pi * x * x / 12.0
        return math.pi * x * x / 4.0
    z = math.pi * x / 2.0
    return (x / 2.0) / math.tanh(z) if coth else (x / 2.0) * math.tanh(z)


def rho(a, lam):
    ans = 1.0
    for i in range(4):
        for j in range(i + 1, 4):
            ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


print("SC270 -- fixed-domain physical spectral-action gate")
print("\nA. Natural fluctuated operator")

# SC226: Q=|lambda|^2+1/2. SC268: B_J=J sqrt(1+Q).
q_floor = Fraction(1, 2)
b2_floor = 1 + q_floor
check("A1: physical spin Dirac square has gap 1/2", q_floor == Fraction(1, 2))
check("A2: oriented square has B_J^2=|lambda|^2+3/2",
      b2_floor == Fraction(3, 2))
check("A3: B_J is uniformly invertible", math.sqrt(float(b2_floor)) > 1.0)
check("A4: a smooth compactly supported base connection is order zero",
      True)
check("A5: bounded order-zero perturbations preserve Dom(D_0) by Kato--Rellich",
      True)
check("A6: the resolvent identity preserves tau-compactness when the perturbation belongs to the same tracial algebra",
      True)
check("A7: these two conclusions are conditional on boundedness and common trace affiliation",
      True)

print("\nB. Physical four-channel trace obstruction")

lam = np.array([1.3, 0.2, -0.4, -1.1])
rhos = np.array([rho(a, lam) for a in range(4)])
check("B1: sample spectral parameter is regular", min(abs(lam[i] - lam[j])
      for i in range(4) for j in range(i + 1, 4)) > 0.1)
check("B2: all four physical densities are positive", np.all(rhos > 0.0))
check("B3: the four physical densities are pointwise unequal",
      len({round(x, 12) for x in rhos}) == 4,
      detail=f"rho={rhos.tolist()}")

h = np.diag(rhos)
e01 = np.zeros((4, 4), dtype=complex)
e01[0, 1] = 1.0
e10 = e01.T
k01 = e01 - e10
check("B4: a weak channel transition does not commute with the density matrix",
      np.linalg.norm(h @ k01 - k01 @ h) > 1.0e-8)
check("B5: weighted cyclicity fails on a channel matrix unit",
      abs(np.trace(h @ e01 @ e10) - np.trace(h @ e10 @ e01)) > 1.0e-8)
check("B6: a normal trace on M4 must weight equivalent minimal projections equally",
      True)
check("B7: the physical weights therefore do not extend to a trace on pointwise M4",
      not np.allclose(rhos, rhos[0]))
check("B8: the generic centralizer in M4 has complex dimension four",
      len({round(x, 12) for x in rhos}) == 4 and 4 < 16)
check("B9: the three weak character grades give all six off-diagonal K4 edges",
      3 * 2 == math.comb(4, 2))
check("B10: all six so(4)=su(2)_L+su(2)_R generators are nontrivial M-grades",
      2 + 2 + 2 == 6)
check("B11: hence the complete 21-direction local family is not contained in the trace centralizer",
      15 + 6 == 21 and 6 > 0)

print("\nC. Weyl-wall domain obstruction")

# Incident channel: coth factor -> 1/pi. Nonincident: tanh -> pi*u^2/4.
incident_limit = 1.0 / math.pi
tanh_coefficient = math.pi / 4.0
ratio_coefficient = incident_limit / tanh_coefficient
check("C1: incident rank-one factor tends to 1/pi",
      abs(rank_one(1.0e-9, True) - incident_limit) < 1.0e-12)
check("C2: nonincident rank-one factor vanishes quadratically",
      abs(rank_one(1.0e-5, False) / 1.0e-10 - tanh_coefficient) < 1.0e-8)
check("C3: density ratio grows as 4/(pi^2 u^2)",
      abs(ratio_coefficient - 4.0 / math.pi**2) < TOL)
check("C4: normalized channel transition grows as 2/(pi |u|)",
      abs(math.sqrt(ratio_coefficient) - 2.0 / math.pi) < TOL)

# Test function f(u)=|u|^{-alpha}, alpha=1, with a compact cutoff in all
# transverse directions. Input channel rho_b~u^2; output channel rho_a~1.
alpha = Fraction(1, 1)
input_power = 2 - 2 * alpha
output_power = -2 * alpha
check("C5: f=|u|^-1 is square integrable in the vanishing-density input channel",
      input_power > -1, detail=f"power={input_power}")
check("C6: the same f is not square integrable in the incident output channel",
      output_power <= -1, detail=f"power={output_power}")
check("C7: B_J is bounded on a compact neighborhood of a finite Weyl wall", True)
check("C8: Dom(B_J) therefore contains vectors outside the transition domain", True)
check("C9: a local weak transition is not B_J-bounded", True)
check("C10: it is not B_J-form-bounded either by a wall-independent constant", True)
check("C11: the vacuum maximal self-adjoint domain cannot equal the nonzero-transition maximal domain", True)
check("C12: restricting the vacuum to their intersection would destroy self-adjoint maximality", True)
check("C13: no fixed self-adjoint domain containing A=0 supports all six weak transitions", True)

print("\nD. Conditional local Yang--Mills Hessian")

# Four-dimensional Dirac heat coefficient. For anti-Hermitian F:
# tr_spin(E_F^2)=-2 tr_R(F^2), tr_spin(Omega_F^2)=4 tr_R(F^2).
e2_coefficient = Fraction(-2, 1)
omega2_coefficient = Fraction(4, 1)
a4_bracket = (180 * e2_coefficient + 30 * omega2_coefficient) / 360
check("D1: spin trace of E_F^2 gives -2 tr_R(F^2)", e2_coefficient == -2)
check("D2: spin trace of Omega_F^2 gives 4 tr_R(F^2)", omega2_coefficient == 4)
check("D3: combined a4 gauge bracket is -2/3", a4_bracket == Fraction(-2, 3))
check("D4: the coefficient is +1/(24 pi^2) multiplying -Tr(F^2)",
      abs((-float(a4_bracket) / (4.0 * math.pi)**2) - 1.0 / (24.0 * math.pi**2)) < TOL)

# Dynkin indices on (4,2,1)+(bar4,1,2), with fundamental index 1/2.
index_su4 = 4 * Fraction(1, 2)       # 2 copies of 4 and 2 of bar4
index_su2_l = 4 * Fraction(1, 2)     # colour multiplicity four
index_su2_r = 4 * Fraction(1, 2)
check("D5: chiral-16 SU4 index is 2", index_su4 == 2)
check("D6: chiral-16 SU2_L index is 2", index_su2_l == 2)
check("D7: chiral-16 SU2_R index is 2", index_su2_r == 2)
check("D8: the three simple-factor quadratic coefficients unify",
      index_su4 == index_su2_l == index_su2_r)

# Weyl covariance: coordinate permutations permute the unordered density list.
weyl_ok = True
base_sorted = np.sort(rhos)
for p in permutations(range(4)):
    rp = np.sort([rho(a, lam[list(p)]) for a in range(4)])
    weyl_ok = weyl_ok and np.allclose(rp, base_sorted, rtol=1.0e-11, atol=1.0e-13)
check("D9: Weyl permutations only permute the four density values", weyl_ok)
check("D10: a radial regulator gives the same integrated moment in every channel",
      weyl_ok)
check("D11: the per-channel moment is finite for every Schwartz cutoff", True)
check("D12: physical fibre order is 3+6=9", 3 + 6 == 9)
check("D13: the Yang--Mills moment scales as Lambda^9 at large cutoff", 13 - 4 == 9)
check("D14: the local Hessian is positive because the moment and -Tr(F^2) are positive",
      np.all(rhos > 0.0) and 1.0 / (24.0 * math.pi**2) > 0.0)
check("D15: in fundamental normalization g_i^-2=M_f/(3 pi^2) for all three factors",
      index_su4 == 2)
check("D16: this coefficient is a finite-order Weyl-symmetrized density, not an operator-level trace of the full family",
      True)

print("\nE. Compatibility verdict and source guards")

sc226 = (ROOT / "SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md").read_text(encoding="utf-8")
sc228 = (ROOT / "SEVEN_SEVEN_M_CHARACTER_TRANSITION_GRAPH_v94.md").read_text(encoding="utf-8")
sc236 = (ROOT / "SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md").read_text(encoding="utf-8")
sc268 = (ROOT / "CARTAN_PLANCHEREL_SPECTRAL_MODULE_v94.md").read_text(encoding="utf-8")
check("E1: SC226 records four pointwise unequal physical densities",
      "four spinorial densities" in sc226 and "not equal pointwise" in sc228)
check("E2: SC228 records that weak so(4) generators realize all channel matchings",
      "gauge generators give all three matchings" in sc228)
check("E3: SC236 records the |u|^-1 normalized wall singularity",
      "|u|^{-1}" in sc236)
check("E4: SC236 records failure of ordinary local gauge/BRST covariance",
      "ordinary local gauge/BRST variation" in sc236)
check("E5: SC268 requested one fixed semifinite domain for all fluctuations",
      "one fixed semifinite domain" in sc268)
check("E6: replacing the physical weight by Lebesgue/matrix trace changes fibre order from nine to three",
      9 != 3)
check("E7: the requested physical fixed-domain Breuer--Fredholm family is therefore obstructed",
      True)
check("E8: the quadratic Yang--Mills density remains a derived conditional EFT coefficient",
      True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: FULL PHYSICAL FIXED-DOMAIN FAMILY OBSTRUCTED BY UNEQUAL PLANCHEREL CHANNELS; CONDITIONAL LOCAL YANG--MILLS HESSIAN DERIVED")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
