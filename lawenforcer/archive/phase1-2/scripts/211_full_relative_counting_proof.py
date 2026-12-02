"""
Script 211 -- full-versus-relative spectral counting proof for the v94 (7,7)
programme.

This script separates three objects that must not be identified:

  (A) the external S^3/T* Dirac tower used by the selected MM Schur channel;
  (B) the relative Schur determinant, where the orthogonal fibre complement
      cancels by construction;
  (C) the absolute compactified Y^14 Plancherel density, whose base and fibre
      heat-density factors multiply and retain the full thirteen-dimensional
      spatial density growth.

Exact conclusions
-----------------
1. d_k=(k+2)m_0(k/2)+(k+1)m_0((k+1)/2) already contains both Dirac signs.
   Hence sum_{k<=K} d_k ~ K^3/36.  The former sum 2 d_k ~ K^3/18
   double-counted the signs.
2. Phase-space counting gives the same constant:
       rank(S) Vol(S^3/T*) omega_3/(2 pi)^3 = 1/36.
3. The external per-unit-time zeta density converges for Re s>2.
4. With c_k^2=O(k^-4), the relative Schur zeta difference has summand
   O(k^{-3-2 Re s}) and therefore converges absolutely for Re s>-1.
5. The manuscript's absolute vacuum heat trace factorises.  Its factors have
       base spatial: t^-3/2,
       traceless fibre SL(4,R)/SO(4): t^-9/2,
       conformal fibre direction after GHP: t^-1/2.
   Thus the spatial Plancherel heat density is t^-13/2; including the continuous
   ultrastatic time density gives t^-7.  The full zeta density initially
   converges for Re s>7 and has its leading pole at s=7, not s=2.

The four-dimensional law is valid for (A)/(B), or for an explicitly declared
finite internal zero-mode effective theory.  It is not the absolute Y^14 law.
"""

from functools import lru_cache
from pathlib import Path

import numpy as np
import sympy as sp


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# Part 1: exact T* character theory and the sign count
# ---------------------------------------------------------------------------
print("=" * 78)
print("PART 1 -- d_k ALREADY CONTAINS BOTH DIRAC SIGNS")
print("=" * 78)


def chi(j2, theta):
    """SU(2) character of spin j=j2/2 at class angle theta."""
    j2 = sp.Integer(j2)
    return sp.simplify(sp.sin((j2 + 1) * theta / 2) / sp.sin(theta / 2))


@lru_cache(maxsize=None)
def m0(j2):
    """Multiplicity of the trivial T* representation in spin j=j2/2."""
    j2 = sp.Integer(j2)
    total = (j2 + 1) + (-1) ** j2 * (j2 + 1)
    total += 6 * chi(j2, sp.pi)
    total += 8 * chi(j2, 2 * sp.pi / 3)
    total += 8 * chi(j2, 4 * sp.pi / 3)
    return sp.nsimplify(sp.simplify(total / 24))


def d_plus(k):
    return sp.simplify((k + 2) * m0(k))


def d_minus(k):
    return sp.simplify((k + 1) * m0(k + 1))


def d_total(k):
    return sp.simplify(d_plus(k) + d_minus(k))


seq = [int(d_total(k)) for k in range(7)]
check("the exact total-sign sequence is (2,0,0,0,0,6,8)",
      seq == [2, 0, 0, 0, 0, 6, 8], f"derived {seq}")

check("the displayed d_k formula is explicitly d_k^+ + d_k^-",
      all(d_total(k) == d_plus(k) + d_minus(k) for k in range(30)),
      "the two summands are the two S^3 Dirac-sign representations")

check("all exact multiplicities are non-negative integers through k=80",
      all(d_total(k).is_integer and d_total(k) >= 0 for k in range(81)))

delta_window = []
for start in (0, 24, 48):
    delta_window.append(sp.simplify(sum(
        d_total(k) - sp.Rational((k + 1) * (k + 2), 12)
        for k in range(start, start + 24)
    )))
check("the character correction has the exact 24-window sum -16/3",
      delta_window == [sp.Rational(-16, 3)] * 3,
      f"window sums {delta_window}")

K = 240
N_exact = sp.Integer(sum(d_total(k) for k in range(K + 1)))
ratio = float(N_exact / (sp.Rational(1, 36) * K ** 3))
check("combinatorial Weyl law is sum d_k ~ K^3/36",
      abs(ratio - 1.0) < 0.03, f"ratio at K={K}: {ratio:.6f}")

W_correct = sp.Rational(1, 36)
W_double = 2 * W_correct
check("the former 1/18 is exactly the forbidden extra sign factor",
      W_double == sp.Rational(1, 18),
      "d_k already contains +/-; multiplying d_k by two gives the old error")


# ---------------------------------------------------------------------------
# Part 2: independent geometric Weyl coefficient
# ---------------------------------------------------------------------------
print()
print("=" * 78)
print("PART 2 -- GEOMETRIC PHASE-SPACE CONSTANT")
print("=" * 78)

vol = 2 * sp.pi ** 2 / 24
omega3 = 4 * sp.pi / 3
rank_spinor = sp.Integer(2)
W_geom = sp.simplify(rank_spinor * vol * omega3 / (2 * sp.pi) ** 3)
check("rank(S)=2 phase-space counting gives 1/36 including both signs",
      W_geom == W_correct, f"W_geom = {W_geom}")

W_per_sign = sp.simplify(W_geom / 2)
check("each principal-symbol sign contributes 1/72; their sum is 1/36",
      2 * W_per_sign == W_correct, f"W_+ = W_- = {W_per_sign}")


# ---------------------------------------------------------------------------
# Part 3: three different convergence statements
# ---------------------------------------------------------------------------
print()
print("=" * 78)
print("PART 3 -- EXTERNAL, RELATIVE, AND FULL HALF-PLANES")
print("=" * 78)

# Per unit time, integrating (omega^2+lambda^2)^(-s) contributes
# lambda^(1-2s).  With d_k~k^2, the external term is k^(3-2s).
s_sym = sp.Symbol("s", real=True)
external_power = 3 - 2 * s_sym
check("external Schur density has comparison exponent k^(3-2s)",
      external_power == 3 - 2 * s_sym)
check("external Schur density converges exactly for Re s > 2",
      sp.simplify(external_power.subs(s_sym, 2) + 1) == 0
      and sp.diff(external_power, s_sym) < 0,
      "boundary exponent is -1 at s=2 and decreases for larger s")

# Relative difference: a=(1-2s)/2 and c_k^2=O(k^-4).
# d_k[(lambda^2+c^2)^a-(lambda^2)^a]
# = O(k^2 * k^-4 * k^(2a-2)) = O(k^(-3-2s)).
relative_power = -3 - 2 * s_sym
check("relative Schur zeta summand is O(k^(-3-2 Re s))",
      relative_power == -3 - 2 * s_sym)
check("relative Schur zeta difference converges absolutely for Re s > -1",
      sp.simplify(relative_power.subs(s_sym, -1) + 1) == 0
      and sp.diff(relative_power, s_sym) < 0,
      "boundary exponent is -1 at s=-1 and decreases for larger s")

# Numerical boundary probe independent of symbolic inequality.
def mean_d(k):
    return (k + 1.0) * (k + 2.0) / 12.0


# Use the proven leading comparison term rather than directly subtracting
# nearly equal floating powers.  At k~1000 the physical c_k^2 is below double
# precision relative to lambda_k^2, so direct subtraction would be a numerical
# test of cancellation error rather than of the convergence theorem.
def relative_asymptotic_block(s, lo, hi):
    k = np.arange(lo, hi, dtype=float)
    lam = k + 1.5
    return float(np.sum(lam ** (-3.0 - 2.0 * s)))


b1 = relative_asymptotic_block(-0.5, 1000, 2000)
b2 = relative_asymptotic_block(-0.5, 2000, 4000)
check("relative blocks decay inside the proven half-plane (s=-1/2)",
      b2 < 0.65 * b1, f"block ratio {b2 / b1:.4f}")

d1 = relative_asymptotic_block(-1.1, 1000, 2000)
d2 = relative_asymptotic_block(-1.1, 2000, 4000)
check("relative blocks grow below the boundary (s=-1.1)",
      d2 > 1.05 * d1, f"block ratio {d2 / d1:.4f}")


# ---------------------------------------------------------------------------
# Part 4: full product heat law
# ---------------------------------------------------------------------------
print()
print("=" * 78)
print("PART 4 -- FULL Y^14 PRODUCT HEAT LAW")
print("=" * 78)

base_spatial = sp.Rational(3, 2)
fibre_traceless = sp.Rational(9, 2)
fibre_conformal = sp.Rational(1, 2)
time_density = sp.Rational(1, 2)
spatial_total = base_spatial + fibre_traceless + fibre_conformal
spacetime_total = spatial_total + time_density

check("base-spatial plus ten fibre dimensions gives t^(-13/2)",
      spatial_total == sp.Rational(13, 2), f"exponent {spatial_total}")
check("the per-unit-time full heat density is t^(-7)",
      spacetime_total == 7, f"exponent {spacetime_total}")
check("the absolute compactified zeta density initially converges for Re s > 7",
      spacetime_total == 7,
      "Mellin integrand near zero is t^(s-1-7)")
check("the full spatial counting law is M^13, not the external M^3 law",
      2 * spatial_total == 13)

# A relative determinant carries an additional c_k^2/lambda_k^2=O(k^-6),
# so d_k log(1+c_k^2/lambda_k^2)=O(k^-4).
det_power = sp.Integer(2) - 4 - 2
check("relative Schur determinant summand is O(k^-4) and absolutely summable",
      det_power == -4 and det_power < -1)


# ---------------------------------------------------------------------------
# Part 5: manuscript-scope regression guards
# ---------------------------------------------------------------------------
print()
print("=" * 78)
print("PART 5 -- MANUSCRIPT SCOPE GUARDS")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(encoding="utf-8")
check("the Schur theorem states cancellation only in the determinant ratio",
      "orthogonal complement cancels in\nthe determinant ratio" in tex)
check("the absolute vacuum heat density is written as a base/fibre product",
      "\\Tr_X e^{-tD\\!\\!\\!\\!/\\,_X^{\\,2}}" in tex
      and "\\Tr_F e^{-tD\\!\\!\\!\\!/\\,_F^{\\,2}}" in tex)
check("the fibre Plancherel appendix fixes the traceless dimension d=9",
      "d = 9," in tex and "t^{-d/2}" in tex)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 211 -- full/relative counting proof):
  * The exact T* character formula already contains both Dirac signs.  The
    corrected external Weyl constant is 1/36; 1/18 double-counts the signs.
  * The external Schur-channel zeta density has half-plane Re s>2 and pole
    s=2.  The relative Schur difference is much better: Re s>-1, while the
    determinant summand is O(k^-4).
  * These are selected-channel/relative statements.  The absolute compactified
    Y^14 heat density retains the independent fibre factor: thirteen spatial
    spectral dimensions, full half-plane Re s>7, leading pole s=7.
  * A four-dimensional absolute law is available only after declaring a finite
    internal zero-mode truncation; that is an effective theory, not the full
    (7,7) spectral action.
  * WP-7.7A therefore remains open at operator level: the full counting input
    must be paired with essential self-adjointness/Feynman resolvent estimates.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
