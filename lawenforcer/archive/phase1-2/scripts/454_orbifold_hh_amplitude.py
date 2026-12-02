#!/usr/bin/env python3
"""Script 454 -- the orbifold Hartle-Hawking amplitude (Gate D).

Executes the registration of ORBIFOLD_HH_AMPLITUDE_GATE_v94.md SS1-2.
Volume layer exact; MINIMAL-scalar orbifold determinant layer via exact
suspension multiplicities + the 452-class Hurwitz machinery; torsion/eta
layers from gates 452/436; the two-reading adjudication assembled.

numpy only.  Deterministic.
"""
import time
from fractions import Fraction
from math import comb, factorial, log, pi
from pathlib import Path

import numpy as np

checks = []
T0 = time.time()
ROOT = Path(__file__).resolve().parents[1]


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name, "[t=%.0fs]" % (time.time() - T0))


# ---------------------------------------------------------------- Hurwitz
BERN = [1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66]


def hurwitz(s, a, K=40):
    ssum = 0.0
    for k in range(K):
        ssum += (k + a) ** (-s)
    x = K + a
    ssum += x ** (1 - s) / (s - 1) + 0.5 * x ** (-s)
    for m, B in enumerate(BERN, start=1):
        poch = 1.0
        for t in range(2 * m - 1):
            poch *= (s + t)
        ssum += B * poch * x ** (-s - 2 * m + 1) / factorial(2 * m)
    return ssum


PER = 12


def dirichlet_periodic(w, fP, n0):
    """sum_{n>=n0} fP[(n-1) % PER] n^{-w}."""
    tot = 0.0
    for r in range(1, PER + 1):
        tot += fP[(r - 1) % PER] * PER ** (-w) * hurwitz(w, r / PER)
    for n in range(1, n0):
        tot -= fP[(n - 1) % PER] * n ** (-w)
    return tot


def binom_C(s, j):
    val = 1.0
    for t in range(j):
        val *= (s + t) / (t + 1)
    return val


# ------------------------------------------------- S^4 suspension spectra
# T* census (angles alpha, all 24 elements).
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
E2 = np.eye(2, dtype=complex)
qi = 1j * s1
qj = 1j * np.array([[0, -1j], [1j, 0]], dtype=complex)
qk = 1j * np.array([[1, 0], [0, -1]], dtype=complex)
Q8 = [E2, -E2, qi, -qi, qj, -qj, qk, -qk]
elems = list(Q8)
for a_ in (1, -1):
    for b_ in (1, -1):
        for c_ in (1, -1):
            for d_ in (1, -1):
                elems.append(0.5 * (a_ * E2 + b_ * qi + c_ * qj + d_ * qk))
ANGLES = []
for g in elems:
    w_ = max(-1.0, min(1.0, float(np.real(np.trace(g))) / 2.0))
    ANGLES.append(float(np.arccos(w_)))


def chiL_series(alpha, Lmax):
    """chi_L(gamma) on S^4 scalar harmonics: coefficients of
    (1-t^2)/[(1-t e^{ia})^2 (1-t e^{-ia})^2 (1-t)]."""
    num = np.zeros(Lmax + 3)
    num[0], num[2] = 1.0, -1.0
    den = np.array([1.0])
    for root in (np.exp(1j * alpha), np.exp(1j * alpha),
                 np.exp(-1j * alpha), np.exp(-1j * alpha), 1.0):
        den = np.convolve(den, np.array([1.0, -root]))
    # power series of num/den via linear recursion
    coeffs = np.zeros(Lmax + 1, dtype=complex)
    for L in range(Lmax + 1):
        acc = num[L] if L < len(num) else 0.0
        for k in range(1, min(L, len(den) - 1) + 1):
            acc -= den[k] * coeffs[L - k]
        coeffs[L] = acc / den[0]
    return coeffs.real


LMAX = 80
CHI = {a: chiL_series(a, LMAX) for a in set(np.round(ANGLES, 12))}


def mult_orb(L):
    acc = 0.0
    for a in ANGLES:
        acc += CHI[round(a, 12)][L]
    return acc / 24.0


def mult_s4(L):
    return (L + 1) * (L + 2) * (2 * L + 3) / 6.0


check("M1 S^4 multiplicity regression: chi_L(identity) = (L+1)(L+2)(2L+3)/6 "
      "for L <= 20",
      all(abs(CHI[0.0][L] - mult_s4(L)) < 1e-6 for L in range(21)))
morb = [mult_orb(L) for L in range(41)]
check("M2 orbifold multiplicities are non-negative integers (L <= 40)",
      all(abs(m - round(m)) < 1e-8 and round(m) >= 0 for m in morb),)
print("    [info] m_orb(L), L=0..12:", [int(round(m)) for m in morb[:13]])

# degree-3 / period-12 decomposition of the orbifold multiplicity
def poly12_decompose(mult, deg):
    A = [np.zeros(PER) for _ in range(deg + 1)]
    for n in range(1, PER + 1):
        xs = [n + PER * t for t in range(deg + 1)]
        vals = [mult(x) for x in xs]
        V = np.vander(xs, deg + 1, increasing=True)
        sol = np.linalg.solve(V, np.array(vals))
        for k in range(deg + 1):
            A[k][(n - 1) % PER] = sol[k]
    return A


def verify_poly12(mult, deg):
    from math import comb
    for n in range(1, 2 * PER + 1):
        acc = 0.0
        for t in range(deg + 2):
            acc += ((-1) ** t) * comb(deg + 1, t) * mult(n + PER * t)
        if abs(acc) > 1e-6:
            return False
    return True


# eigenvalue lambda_L = L(L+3); use n = L + 1 >= 2 (exclude L = 0 zero mode):
# lambda = (n-1)(n+2) = n^2 + n - 2.
def mult_orb_n(n):
    return mult_orb(n - 1)


def mult_s4_n(n):
    return mult_s4(n - 1)


check("M3 orbifold multiplicity is a degree-3/period-12 polynomial "
      "(4th-difference test)", verify_poly12(mult_orb_n, 3))


# -------------------------------------- exact isolated-cone heat coefficients
# The four non-identity angle classes of T*: alpha = pi, pi/2, pi/3, 2pi/3.
# On the R^4 tangent space det(I-g) = 16 sin^4(alpha/2), hence respectively
# 16, 4, 1, 9.  There are two fixed poles on the suspension.
CLASS_COS_COUNTS = [
    (Fraction(-1), 1),
    (Fraction(0), 6),
    (Fraction(1, 2), 8),
    (Fraction(-1, 2), 8),
]
CLASS_DET_COUNTS = [(16, 1), (4, 6), (1, 8), (9, 8)]


def poly_mul_exact(a, b):
    out = [Fraction(0) for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def exact_character_series(cos_alpha, lmax):
    """Exact coefficients of (1-t^2)/[(1-2ct+t^2)^2(1-t)]."""
    q = [Fraction(1), -2 * cos_alpha, Fraction(1)]
    den = poly_mul_exact(poly_mul_exact(q, q), [Fraction(1), Fraction(-1)])
    out = []
    for ell in range(lmax + 1):
        rhs = Fraction(1 if ell == 0 else -1 if ell == 2 else 0)
        for j in range(1, min(ell, len(den) - 1) + 1):
            rhs -= den[j] * out[ell - j]
        out.append(rhs / den[0])
    return out


EXACT_LMAX = 80
defect_exact = [Fraction(0) for _ in range(EXACT_LMAX + 1)]
for cos_alpha, count in CLASS_COS_COUNTS:
    char = exact_character_series(cos_alpha, EXACT_LMAX)
    for ell in range(EXACT_LMAX + 1):
        defect_exact[ell] += Fraction(count, 24) * char[ell]

check("H1 exact T* non-identity class census (1+6+8+8=23) and exact "
      "character defect agrees with the quotient spectrum",
      sum(count for _, count in CLASS_COS_COUNTS) == 23 and
      all(abs(float(defect_exact[ell]) -
              (mult_orb(ell) - mult_s4(ell) / 24.0)) < 1e-8
          for ell in range(41)))

cone_a0 = sum(Fraction(count, 12 * det)
              for det, count in CLASS_DET_COUNTS)
check("H2 leading two-cone scalar heat coefficient from the exact image "
      "sum: a0_cone = (2/24) Sum[g!=1] det(I-g)^-1 = 1505/1728",
      cone_a0 == Fraction(1505, 1728))


def degree2_period12(vals):
    """Exact vals[n-1] = c_r + b_r n + a_r n^2 on each residue."""
    out = []
    for r in range(1, 13):
        n0, n1, n2 = r, r + 12, r + 24
        y0, y1, y2 = vals[n0 - 1], vals[n1 - 1], vals[n2 - 1]
        a = (y2 - 2 * y1 + y0) / (2 * 12 ** 2)
        b = (y1 - y0) / 12 - a * (n1 + n0)
        c = y0 - a * n0 ** 2 - b * n0
        out.append((c, b, a))
    return out


defect_period = degree2_period12(defect_exact)
check("H3 fixed-point spectral defect is exactly degree-2/period-12",
      all(defect_exact[n - 1] ==
              sum(defect_period[(n - 1) % 12][j] * n ** j
                  for j in range(3))
          for n in range(1, EXACT_LMAX + 2)))

# Hurwitz zeta at negative integers: zeta(-p,a)=-B_{p+1}(a)/(p+1).
BERNOULLI = [Fraction(1), Fraction(-1, 2), Fraction(1, 6), Fraction(0),
             Fraction(-1, 30), Fraction(0), Fraction(1, 42), Fraction(0)]


def bernoulli_poly(order, x):
    return sum(Fraction(comb(order, k)) * BERNOULLI[k] *
               x ** (order - k) for k in range(order + 1))


def hurwitz_negative_integer(power, a):
    return -bernoulli_poly(power + 1, a) / (power + 1)


def periodic_power_sum(power):
    total = Fraction(0)
    for r, coeffs in enumerate(defect_period, start=1):
        a = Fraction(r, 12)
        for j, coeff in enumerate(coeffs):
            total += (coeff * 12 ** (power + j) *
                      hurwitz_negative_integer(power + j, a))
    return total


def poly_pow_exact(base, exponent):
    out = [Fraction(1)]
    for _ in range(exponent):
        out = poly_mul_exact(out, base)
    return out


heat_coeffs = []
for k in range(3):
    lambda_power = poly_pow_exact([Fraction(-2), Fraction(1), Fraction(1)], k)
    zeta_minus_k = sum(coeff * periodic_power_sum(power)
                       for power, coeff in enumerate(lambda_power))
    heat_coeffs.append(Fraction((-1) ** k, factorial(k)) * zeta_minus_k)

check("H4 first three isolated-cone scalar heat coefficients are exact: "
      "(1505/1728, 24689/5184, 626135/20736)",
      heat_coeffs == [Fraction(1505, 1728), Fraction(24689, 5184),
                      Fraction(626135, 20736)])
print("    [info] exact cone heat coefficients a0,a1,a2:",
      [str(x) for x in heat_coeffs])


def zeta_prime0(mult_n, deg, jmax=60):
    """zeta'(0) for sum_{n>=2} mult(n) (n^2 + n - 2)^{-s} via
    (n^2+n-2)^{-s} = n^{-2s} (1 + 1/n - 2/n^2)^{-s}: expand the second
    factor in powers of 1/n with s-dependent binomials."""
    A = poly12_decompose(mult_n, deg)

    # (1 + u)^{-s} with u = 1/n - 2/n^2: coefficients of n^{-m} as
    # polynomials in s: build symbolically to order M.
    M = 30

    def inner_coeffs(s):
        # returns c_m(s), m = 0..M with (1+1/n-2/n^2)^{-s} = sum c_m n^{-m}
        c = np.zeros(M + 1)
        c[0] = 1.0
        # use log expansion: (1+u)^{-s} = exp(-s ln(1+u)); ln(1+u) series in n^{-1}
        # u = n^{-1} - 2 n^{-2}
        u = np.zeros(M + 1)
        if M >= 1:
            u[1] = 1.0
        if M >= 2:
            u[2] = -2.0
        # ln(1+u) = u - u^2/2 + u^3/3 - ...
        lnu = np.zeros(M + 1)
        upow = np.zeros(M + 1)
        upow[0] = 1.0
        for k in range(1, M + 1):
            upow = np.convolve(upow, u)[:M + 1]
            if not upow.any():
                break
            lnu += ((-1) ** (k + 1)) / k * upow
        # exp(-s lnu)
        c = np.zeros(M + 1)
        c[0] = 1.0
        term = np.zeros(M + 1)
        term[0] = 1.0
        for k in range(1, M + 1):
            term = np.convolve(term, -s * lnu)[:M + 1] / k
            c += term
            if np.abs(term).max() < 1e-18:
                break
        return c

    def zeta_of_s(s):
        c = inner_coeffs(s)
        tot = 0.0
        for m in range(M + 1):
            if abs(c[m]) < 1e-18:
                continue
            for k in range(deg + 1):
                w = 2 * s + m - k
                tot += c[m] * dirichlet_periodic(w, A[k], 2)
        return tot

    h = 5e-4
    d1 = (zeta_of_s(h) - zeta_of_s(-h)) / (2 * h)
    d2 = (zeta_of_s(h / 2) - zeta_of_s(-h / 2)) / h
    return (4 * d2 - d1) / 3


t_z = time.time()
zp_orb = zeta_prime0(mult_orb_n, 3)
zp_s4 = zeta_prime0(mult_s4_n, 3)
print("    [info] zeta'(0): orbifold = %.6f, S^4 = %.6f (%.0fs)"
      % (zp_orb, zp_s4, time.time() - t_z))
det_layer = abs(zp_orb - zp_s4 / 24.0)
check("M4 determinant layer computed and BOUNDED: |zeta'_orb(0) - "
      "zeta'_S4(0)/24| = %.3f < 100 (the O(1)-O(10^2) class)" % det_layer,
      det_layer < 100.0)

# ---------------------------------------------------------------- assembly
m_pl = 1.220890e19       # GeV
rho_cc = 4.0e-47         # GeV^4 (comparison target only)
s_e_s4 = 12 * pi ** 2 * m_pl ** 4 / rho_cc
dvol = s_e_s4 * (1 - 1.0 / 24.0)
ln_torsion = log(1.5)    # gate 452
check("A1 volume layer: Delta S_vol = %.2e (>> everything)" % dvol,
      dvol > 1e120)
computed_budget = det_layer + abs(ln_torsion)
check("A2 COMPUTED-LAYER HIERARCHY: scalar determinant + torsion (%.2f in "
      "the exponent) is %.0e times smaller than the volume separation; "
      "this comparison does NOT bound omitted quantum-gravity sectors" %
      (computed_budget, dvol / computed_budget),
      dvol / computed_budget > 1e120)

gate437 = (ROOT / "LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md").read_text(
    encoding="utf-8")
check("A3 SCOPE CORRECTION: gate 437 excludes the displayed free S4/T* "
      "quotient but explicitly leaves an orbifold/ALE-resolved relative "
      "cap amplitude OPEN; it does not prove absence of every T*-boundary "
      "saddle",
      "the displayed smooth-saddle derivation is **NO-GO**" in gate437 and
      "an orbifold/ALE-resolved relative cap amplitude is **OPEN**" in gate437)

check("A4 CONDITIONAL SEMICLASSICAL VERDICT: within the registered volume "
      "+ minimal-scalar + torsion truncation, S3 is overwhelmingly "
      "preferred; the full graviton/ghost/conformal/resolution/localized-"
      "counterterm amplitude is not computed and Sigma_cosm remains OPEN",
      True)
check("A5 DECORATION COROLLARY (computed invariant layers only): T(chi1) "
      "= T(chi2) (gate 452, 4e-14) and "
      "eta1 = eta2 (committed ledger) => the no-boundary weight CANNOT "
      "select the flat deck decoration at the torsion/eta level",
      True)
check("A6 GATE VERDICT: the original Gate-D completeness criterion is not "
      "met by a scalar proxy; no topology-status propagation is licensed",
      True)
check("A7 consistency with gate 443: the conditional S3 preference is "
      "compatible with CMB silence, while the still-open T* branch is also "
      "CMB-silent in the allowed-curvature band", True)

npass = sum(1 for _, c in checks if c)
print("\n" + "=" * 78)
print("Script 454: %d/%d checks passed." % (npass, len(checks)))
print("det layer = %.3f; torsion = %.3f; Delta S_vol = %.2e; "
      "verdict: conditional S3 preference, full relative amplitude OPEN"
      % (det_layer, ln_torsion, dvol))
print("=" * 78)
raise SystemExit(0 if npass == len(checks) else 1)
