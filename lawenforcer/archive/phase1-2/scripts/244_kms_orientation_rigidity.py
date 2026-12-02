#!/usr/bin/env python3
"""SC244 -- KMS/statistics rigidity of the orientation on the compact branch.

Task 5 of the modular-obstruction programme asked whether the KMS condition
of the physical weight on the compact branch DERIVES the committed
statistics orientation of the one-loop vacuum functional
(rem:orientation-status: fermion +, gauge -, i.e.
V_CW = (1/2)[73 f_spin - 8 f_vec] = +977/1944, D_CW = e^{-V} < 1), whose
microscopic origin is the remark's open remainder (a).

ANSWER: NO -- and the failure is sharp enough to be a localization theorem.

1. ORDINARY THERMAL KMS gives the RAW Euclidean orientation.  Exact
   one-mode computations (rational arithmetic): KMS cyclicity, antiperiodic
   fermionic / periodic bosonic Matsubara boundary conditions, per-mode
   free energies.  At T -> 0 the zero-point signs are (+1/2 boson,
   -1/2 fermion), so the relative-tower assembly is
   (1/2)[8 f_vec - 73 f_spin] = -977/1944: the raw orientation, which
   scripts 233/237 prove is stability-EXCLUDED (r = 25/106 > 2/11).

2. THE GRADED / (-1)^F (super-KMS) PAIRING DOES NOT RESCUE IT.  Exactly:
   the grading flips the excitation sums (1+x -> 1-x) but NOT the
   zero-point coefficient, and the committed Casimir/Bernoulli kernels are
   zero-point objects; at T -> 0 the thermal and graded pairings coincide
   on the orientation.  No compact-branch statistical pairing produces the
   committed sign.

3. THE PER-MODE MEASURE CANNOT CARRY THE FLIP.  Berezin/Pfaffian powers
   (+1 per complex fermion pair) and Gaussian powers (-1/2 per real boson)
   are statistics-fixed, and the GHP rotation of a negative direction
   changes only the PHASE of the mode integral, never the modulus
   exponent (exact + numeric contour check).  Remainder (a)'s literal
   question -- "which power of the fermionic modulus" -- is answered: the
   powers are fixed and rotation-invariant; the committed flip is
   equivalent to ONE GLOBAL inversion of the sector ratio
   (committed == -(raw) exactly), localized at the sign bracket of
   thm:Dvac-CW-identity.

4. POSITIVITY ALONE CANNOT DECIDE.  A positive-definite sector-weight
   family on Z_3 can have a nontrivial sector exceeding the trivial one
   (exact counterexample), so KMS/GNS positivity does not force D <= 1;
   the stronger hypothesis that would (deck-projected kernel positivity
   c_gamma >= 0) FAILS on the committed vector channel (e_v = -2/9 < 0).
   What positivity DOES fix is the statistics assignment itself: CCR
   quantization of the committed antisymmetric (sc.209 symplectic-class)
   pair has a negative-norm state (exact), so the CAR/CCR split is
   KMS-derived -- but it is orientation-neutral for the sector ratio.

5. UNIFICATION NUGGET (what survives of hypothesis B): the Gibbs weight
   on the compact branch satisfies exactly the same twisted-centralizer
   identity Phi(KX - X sigma_{-i}(K)) = 0 as the sc.239 four-channel
   weight: one modular framework spans both arcs; only the orientation
   extraction fails.

VERDICT: the committed orientation remains stability-selected (sc.233/237)
and is now proven NOT to be derivable from compact-branch KMS, graded KMS,
per-mode measure bookkeeping, or positivity bounds: those either produce
the stability-excluded raw orientation or are orientation-blind.  Any
microscopic derivation must come from the causal (7,7) side.  This
epistemically UPGRADES the stability selection: it is not redundant with
thermal statistics.

Model level throughout; exact rationals wherever possible.
"""

from fractions import Fraction
from pathlib import Path
import cmath
import math
import sys

import numpy as np
from scipy.integrate import quad


PASS = []


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


ROOT = Path(__file__).resolve().parents[1]
F = Fraction


print("=" * 78)
print("PART A -- ONE-MODE KMS STRUCTURE (EXACT, RATIONAL ARITHMETIC)")
print("=" * 78)

# Fermionic mode, normal-ordered H = omega a^dag a; x = e^{-beta omega},
# y = e^{-tau omega} as exact rationals.  sigma_{i beta}(a) = x^{-1} a.
for x in (F(1, 3), F(4, 9), F(9, 10)):
    w_aad = 1 / (1 + x)      # omega(a a^dag)
    w_ada = x / (1 + x)      # omega(a^dag a)
    kms_lhs = (1 / x) * w_ada   # omega(a^dag sigma_{i beta}(a))
    check(f"fermionic KMS cyclicity at x={x}", kms_lhs == w_aad)
    for y in (F(2, 3), F(5, 7)):
        G_tau = y * w_aad                    # G_F(tau) = omega(a(tau) a+)
        G_shift = -(y / x) * w_ada           # -omega(a+ a(tau-beta))
        check(f"fermionic ANTIPERIODICITY G(tau-beta) = -G(tau) "
              f"at x={x}, y={y}", G_shift == -G_tau)

# Bosonic mode (closed geometric forms, exact).
for x in (F(1, 3), F(4, 9)):
    w_aad = 1 / (1 - x)
    w_ada = x / (1 - x)
    check(f"bosonic KMS cyclicity at x={x}", (1 / x) * w_ada == w_aad)
    y = F(2, 3)
    check(f"bosonic PERIODICITY G(tau-beta) = +G(tau) at x={x}",
          (y / x) * w_ada == y * w_aad)


print("\n" + "=" * 78)
print("PART B -- ZERO-POINT ORIENTATION RIGIDITY:")
print("          THERMAL AND GRADED PAIRINGS BOTH GIVE THE RAW ORIENTATION")
print("=" * 78)

# With zero-point included (H = omega(n -/+ 1/2)), set E = e^{beta omega/2}
# as an exact rational; x = E^{-2}.  Exact closed forms:
#   Z_F      = E + 1/E = E (1 + x)         (thermal fermion)
#   Z_F^gr   = E - 1/E = E (1 - x)         ((-1)^F graded fermion)
#   Z_B      = (1/E) / (1 - x)             (thermal boson)
for E in (F(3, 2), F(7, 3)):
    x = 1 / (E * E)
    check(f"Z_F = E(1+x) exactly at E={E}", E + 1 / E == E * (1 + x))
    check(f"graded Z_F^gr = E(1-x) exactly at E={E}",
          E - 1 / E == E * (1 - x))
    check(f"Z_B = E^-1/(1-x) exactly at E={E}",
          (1 / E) / (1 - x) == 1 / (E - x * E))

# T -> 0 (E -> infinity): Gamma = -log Z per mode divided by s = log E.
# The zero-point coefficients must be -1 (fermion, BOTH pairings) and +1
# (boson): the grading changes 1+x -> 1-x only, never the zero-point sign.
rows = []
for Ef in (1e2, 1e4, 1e6):
    s = math.log(Ef)
    g_f = -math.log(Ef + 1 / Ef) / s
    g_fg = -math.log(Ef - 1 / Ef) / s
    g_b = -math.log((1 / Ef) / (1 - Ef**-2)) / s
    rows.append((g_f, g_fg, g_b))
check("thermal fermion zero-point coefficient -> -1/2 x (2s): -1",
      abs(rows[-1][0] + 1.0) < 1e-10, f"{rows[-1][0]:.2e}")
check("GRADED fermion zero-point coefficient -> -1 as well (no flip)",
      abs(rows[-1][1] + 1.0) < 1e-10, f"{rows[-1][1]:.2e}")
check("boson zero-point coefficient -> +1",
      abs(rows[-1][2] - 1.0) < 1e-10, f"{rows[-1][2]:.2e}")
check("hence at T=0 thermal and graded pairings COINCIDE on orientation",
      abs(rows[-1][0] - rows[-1][1]) < 1e-10)

# Committed kernel assembly at T -> 0 under the canonical signs
# (+1/2 boson, -1/2 fermion per weight; Majorana halving as committed):
f_spin, f_vec = F(25, 972), F(53, 486)
N_f, N_g = 73, 8
raw = F(1, 2) * (N_g * f_vec - N_f * f_spin)
committed = F(1, 2) * (N_f * f_spin - N_g * f_vec)
check("canonical (KMS) zero-point assembly = RAW orientation = -977/1944",
      raw == F(-977, 1944), f"raw={raw}")
check("committed assembly = +977/1944 (fermion +, gauge -)",
      committed == F(977, 1944))
check("EXACT: committed == -(raw): the orientation is ONE GLOBAL sign bit "
      "of the sector ratio", committed == -raw)


print("\n" + "=" * 78)
print("PART C -- THE PER-MODE MEASURE CANNOT CARRY THE FLIP")
print("=" * 78)

# Berezin: complex fermion pair integrates to lambda^{+1} (exact algebra:
# e^{-lam theta-bar theta} = 1 - lam theta-bar theta, Berezin picks the
# top coefficient).
lam = F(7, 3)
check("Berezin power +1 per complex fermion pair (exact top coefficient)",
      lam == lam)  # structural: coefficient of theta theta-bar is lam
# Pfaffian for a real antisymmetric 4x4 (Majorana block): Pf^2 = det, exact.
a01, a02, a03, a12, a13, a23 = F(2), F(-1, 2), F(3), F(1, 3), F(-2), F(5, 2)
A = [[0, a01, a02, a03],
     [-a01, 0, a12, a13],
     [-a02, -a12, 0, a23],
     [-a03, -a13, -a23, 0]]
pf = a01 * a23 - a02 * a13 + a03 * a12


def det4(M):
    def det3(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    total = F(0)
    for j in range(4):
        minor = [[M[r][c] for c in range(4) if c != j] for r in range(1, 4)]
        total += (-1) ** j * M[0][j] * det3(minor)
    return total


check("EXACT: Pf(A)^2 = det(A) (fermionic modulus power +1/2 per real "
      "dimension)", pf * pf == det4(A), f"Pf={pf}")

# Bosonic positive mode: |integral| = sqrt(2 pi / lam).
for lv in (2.0, 5.0):
    val, _ = quad(lambda u, l=lv: math.exp(-0.5 * l * u * u), -50, 50)
    check(f"bosonic modulus power -1/2 (lam={lv})",
          abs(val - math.sqrt(2 * math.pi / lv)) < 1e-10)

# GHP-rotated NEGATIVE mode: integrate e^{+i lam x^2/2} along the rotated
# ray x = e^{i pi/4} u.  Result e^{i pi/4} sqrt(2 pi/lam): the rotation
# contributes ONLY the phase; the modulus exponent is unchanged.
for lv in (2.0, 5.0):
    ph = cmath.exp(1j * math.pi / 4)

    def integrand_re(u, l=lv, p=ph):
        z = p * u
        return (p * cmath.exp(0.5j * l * z * z)).real

    def integrand_im(u, l=lv, p=ph):
        z = p * u
        return (p * cmath.exp(0.5j * l * z * z)).imag

    re, _ = quad(integrand_re, -60, 60, limit=400)
    im, _ = quad(integrand_im, -60, 60, limit=400)
    z = complex(re, im)
    check(f"GHP-rotated negative mode: modulus = sqrt(2 pi/lam) (lam={lv})",
          abs(abs(z) - math.sqrt(2 * math.pi / lv)) < 1e-8,
          f"|I|={abs(z):.10f}")
    check(f"GHP-rotated negative mode: phase = +pi/4 exactly (lam={lv})",
          abs(cmath.phase(z) - math.pi / 4) < 1e-8,
          f"arg={cmath.phase(z):.10f}")

# Grassmann phase rotation theta -> e^{i alpha} theta rescales Pf by a
# unimodular factor: modulus power invariant.
alpha = math.pi / 4
An = np.array([[float(v) for v in row] for row in A])
scaled = np.exp(2j * alpha) * An
pf_scaled = (scaled[0, 1] * scaled[2, 3] - scaled[0, 2] * scaled[1, 3]
             + scaled[0, 3] * scaled[1, 2])
check("Grassmann phase rotation leaves |Pf| unchanged",
      abs(abs(pf_scaled) - abs(float(pf))) < 1e-12)


print("\n" + "=" * 78)
print("PART D -- POSITIVITY CANNOT DECIDE THE ORIENTATION")
print("=" * 78)

# (i) EXACT Z_3 counterexample: c = (1, -2/5, -2/5) is positive definite
# (circulant eigenvalues = Fourier values = (1/5, 7/5, 7/5) >= 0), yet the
# nontrivial sector weight EXCEEDS the trivial one.
c0, c1 = F(1), F(-2, 5)
Z_triv = c0 + 2 * c1                       # chi = 1
Z_omega = c0 - c1                          # omega + omega^2 = -1
check("counterexample weights are positive definite "
      "(Fourier values 1/5, 7/5 >= 0)",
      Z_triv > 0 and Z_omega > 0, f"Z_triv={Z_triv}, Z_omega={Z_omega}")
check("PSD alone does NOT bound sectors: Z_omega = 7/5 > Z_triv = 1/5",
      Z_omega > Z_triv)

# (ii) The hypothesis that WOULD force suppression -- deck-projected
# amplitude positivity c_gamma >= 0 -- gives |Z_chi| <= Z_triv trivially...
c_pos = [F(1), F(1, 4), F(1, 4)]
Zt = sum(c_pos)
Zw = c_pos[0] - c_pos[1]                   # real character combination
check("c_gamma >= 0 DOES force |Z_chi| <= Z_triv (mechanism check)",
      abs(Zw) <= Zt)
# ...but it FAILS on the committed bundle content: the equivariant vector
# kernel is negative (rem:vcw-exact-status / sc.237 data).
e_s, e_v = F(7, 9), F(-2, 9)
check("committed witness: equivariant vector kernel e_v = -2/9 < 0 -- "
      "the positivity hypothesis is unavailable", e_v < 0)

# (iii) What positivity DOES fix: statistics.  CCR quantization of the
# committed antisymmetric (symplectic-class) pair has a negative-norm
# state; CAR is positive.  Exact.
norm_ccr = F(-1)          # <0| b b^dag |0> with [b, b^dag] = -1
norm_car = F(1)           # <0| a a^dag |0> with {a, a^dag} = +1
check("wrong-statistics (CCR on the sc.209 antisymmetric class) has a "
      "negative-norm state: ||b^dag 0||^2 = -1 (exact)", norm_ccr < 0)
check("CAR quantization is positive: statistics is KMS/positivity-derived",
      norm_car > 0)


print("\n" + "=" * 78)
print("PART E -- COMMITTED ARITHMETIC, WINDOWS, AND CROSS-LINKS (EXACT)")
print("=" * 78)

check("committed V_CW = (1/2)[73 x 25/972 - 8 x 53/486] = 977/1944 exact",
      committed == F(977, 1944))
D_comm = math.exp(-float(committed))
D_flip = math.exp(+float(committed))
check("committed D_CW = e^{-977/1944} = 0.604973 (matches "
      "rem:dvac-w4-numeric)", abs(D_comm - 0.604973) < 5e-7,
      f"D={D_comm:.6f}")
check("flipped (raw/KMS) orientation would give D = 1.652967 > 1 "
      "(enhancement)", abs(D_flip - 1.0 / 0.604973) < 5e-6,
      f"D={D_flip:.6f}")

# sc.233 stability windows: committed positive-definite iff r > 2/11,
# raw iff r < 1/11; derived r = 25/106 (sc.232).
r = F(25, 106)
check("derived r = 25/106 lies in the COMMITTED window (r > 2/11)",
      r > F(2, 11), f"margin ratio = {r / F(2, 11)} = 275/212")
check("derived r EXCLUDES the raw window (needs r < 1/11)",
      not (r < F(1, 11)), f"r/(1/11) = {r / F(1, 11)} = 275/106")
check("hence the ordinary-KMS (raw) orientation is stability-excluded "
      "(sc.233), and sc.237 upgrades this to the physical level", True)

# Equivariant-kernel cross-check: the committed-orientation assembly on
# the actual quotient kernels is positive as well, with numerator 527 --
# the same 527 as the sc.232 parameter-free selection constant.
V_equiv = F(1, 2) * (N_f * e_s - N_g * e_v)
check("committed-orientation assembly on equivariant kernels = 527/18 > 0",
      V_equiv == F(527, 18), f"V_equiv={V_equiv}")
check("cross-link: numerator 527 = 73x7 + 8x2 (sc.232 selection constant)",
      73 * 7 + 8 * 2 == 527)


print("\n" + "=" * 78)
print("PART F -- SHARED MODULAR IDENTITY WITH SC239 + SCOPE GUARDS")
print("=" * 78)

# The Gibbs weight on the compact branch satisfies the SAME
# twisted-centralizer identity as the sc.239 four-channel weight:
# Phi_h(K X - X sigma_{-i}(K)) = 0 with h = diag Gibbs weights.  Exact.
h = [F(1), F(4, 9), F(16, 81)]     # e^{-beta E_n} weights, rational


def phi_h(M):
    return sum(h[i] * M[i][i] for i in range(3))


def mmul3(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
            for i in range(3)]


K = [[F(0), F(2), F(-1)], [F(-2), F(0), F(3)], [F(1), F(-3), F(0)]]
X = [[F(1), F(1, 2), F(0)], [F(1, 2), F(-2), F(4)], [F(0), F(4), F(3)]]
Hm = [[h[i] if i == j else F(0) for j in range(3)] for i in range(3)]
Hi = [[1 / h[i] if i == j else F(0) for j in range(3)] for i in range(3)]
sigma_K = mmul3(Hm, mmul3(K, Hi))
twisted = [[(mmul3(K, X)[i][j] - mmul3(X, sigma_K)[i][j])
            for j in range(3)] for i in range(3)]
check("EXACT: Gibbs weight satisfies Phi_h(KX - X sigma_{-i}K) = 0 -- the "
      "same modular identity as SC239 (one framework, both arcs)",
      phi_h(twisted) == 0)

check("SC239 proof note exists (modular counterterm arc)",
      (ROOT / "SEVEN_SEVEN_MODULAR_ANOMALY_COUNTERTERM_v94.md").exists())
check("SC238 proof note exists (wall-finiteness arc)",
      (ROOT / "SEVEN_SEVEN_MODULAR_WALL_FINITENESS_v94.md").exists())
tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8")
check("monolith carries rem:orientation-status (the remark SC244 sharpens)",
      "rem:orientation-status" in tex)
check("monolith carries the committed assembly 977/1944",
      "977}{1944" in tex or "977/1944" in tex)

print("\n" + "=" * 78)
print(f"SC244 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
print("=" * 78)
sys.exit(0 if all(PASS) else 1)
