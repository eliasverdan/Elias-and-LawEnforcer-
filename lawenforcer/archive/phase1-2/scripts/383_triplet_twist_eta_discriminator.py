"""
Gate 383 -- the triplet-twist eta discriminator (follow-up named by gate 382).

Gate 382 (T8) proved the two surviving family-coefficient candidates -- the
regular deck-character module chi_0+chi_1+chi_2 and the 3-dim irreducible of
T* -- differ, as class functions, by 4 x [order-4 class] and nothing else, so
any spectral functional separates them iff its order-4-class (Q8) term is
nonzero.  This gate computes that term for the twisted Dirac operator on
S^3/T* exactly.

METHOD.  For a free Gamma < SU(2) acting on round S^3 by left translation,
the flat-twisted Dirac spectrum is the S^3 spectrum +-(k+3/2) with
multiplicities given by Peter-Weyl character projection; the eta invariant
continues (Hurwitz/Lerch, evaluated in Abel form -- the sc.330-style route)
to the per-element defect sum

    eta(D_rho) = (1/|Gamma|) sum_{gamma != 1} chi_rho(gamma) F(gamma),
    F(gamma)   = 2 / (2 - tr gamma) .

CONVENTION VALIDATION (decisive, double anchor): this formula reproduces
BOTH committed eta-ledger anchors on S^3/T* EXACTLY --
    eta(trivial twist)        = 167/144
    eta(chi_1) = eta(chi_2)   = -25/144
(the equivariant eta ledger re-derived independently in SC330 by exact
Hurwitz continuation).  A wrong side/sign/orientation convention cannot hit
both exact rationals.

HEADLINE RESULTS (all exact):
    eta(regular chi_0+chi_1+chi_2) = 167/144 - 25/144 - 25/144 = 13/16
    eta(triplet)                   = -3/16
    DELTA = eta_reg - eta_triplet  = 1        (EXACTLY; nonzero)
localised, as T8 predicted, entirely on the order-4 class:
(1/24) * 6 * 4 * F(order-4) = (1/24)*24 = 1, with F(order-4) = 1.

CONSEQUENCE FOR AVENUE A5: the fork IS spectrally visible -- T8's dichotomy
resolves to its FIRST branch.  The "A5 collapses into A9" branch (the
discriminator cancels) is REFUTED.  The two rank-3 family modules are
separated by one exact unit of spectral asymmetry (one net level crossing;
visible already at the bottom of the tower: the regular module's lowest
modes are the Killing-spinor pair at +3/2, the triplet's lowest modes sit at
-5/2).  The APS rho-invariants are rho(reg) = -8/3 and rho(triplet) = -11/3:
equal mod 1 (same torsion class) but differing by the integer 1 (one unit of
spectral flow) -- so the committed counting-law/index side, not torsion
alone, is where the exclusion bites.

WHAT REMAINS (posed, not settled here): name the committed consumer that
anchors the FAMILY-twisted boundary eta at the regular values.  Candidates,
in order of plausibility: the counting law and per-sector index-one
structure (consumes per-character eta/index data); SC336's deck-charge
Dirac-form foreclosure (family-sector, but (I4)-adjacent); Gate 333's
threefold-cover Haar module (= the A9 route).  The gauge-sector V_CW/Casimir
ledger consumes WILSON-line twists, not family twists, and is not a valid
consumer for this purpose -- flagged so it is not misused.

Robustness: DELTA is invariant in nonvanishing under every affine
reconvention c*eta + d*rank (equal ranks; DELTA -> c != 0), including the
reduced form (eta+h)/2, since h = 0 for every flat twist (the quotient
spectrum is a subset of +-(k+3/2), never 0).
"""
from fractions import Fraction as Fr
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ----------------------------- exact T* --------------------------------------
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)

def qconj(q):
    return (q[0], -q[1], -q[2], -q[3])

ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
MINUS1 = (Fr(-1), Fr(0), Fr(0), Fr(0))

LIP = []
for ax in range(4):
    for s in (1, -1):
        v = [Fr(0)] * 4
        v[ax] = Fr(s)
        LIP.append(tuple(v))
HUR = [tuple(Fr(s, 2) for s in signs) for signs in product((1, -1), repeat=4)]
TSTAR = LIP + HUR
Q8 = set(LIP)

def order(g):
    n, p = 1, g
    while p != ONE:
        p = qmul(p, g)
        n += 1
    return n

# deck (abelianisation) label m(g): cosets of Q8
h6 = next(g for g in TSTAR if order(g) == 6)
COSETS = [Q8, {qmul(h6, x) for x in Q8}, {qmul(qmul(h6, h6), x) for x in Q8}]
def mlab(g):
    return next(k for k in range(3) if g in COSETS[k])

# conjugacy classes, canonical order: [1], [-1], order-4, order-3 (m asc), order-6 (m asc)
def cls_of(g):
    return frozenset(qmul(qmul(x, g), qconj(x)) for x in TSTAR)

classes, seen = [], set()
for g in TSTAR:
    if g not in seen:
        c = cls_of(g)
        classes.append(c)
        seen |= set(c)

def rep(c):
    return next(iter(c))

c1 = next(c for c in classes if ONE in c)
cm1 = next(c for c in classes if MINUS1 in c)
c4 = next(c for c in classes if order(rep(c)) == 4)
c3 = sorted((c for c in classes if order(rep(c)) == 3), key=lambda c: mlab(rep(c)))
c6 = sorted((c for c in classes if order(rep(c)) == 6), key=lambda c: mlab(rep(c)))
CLS = [c1, cm1, c4, c3[0], c3[1], c6[0], c6[1]]
NAMES = ["1", "-1", "ord4", "ord3a", "ord3b", "ord6a", "ord6b"]
check("S0 class inventory: sizes " + str([len(c) for c in CLS]),
      [len(c) for c in CLS] == [1, 1, 6, 4, 4, 4, 4])

def tr2(g):                       # trace of g as SU(2) matrix = 2 Re(q)
    return 2 * g[0]

def tr3(g):                       # triplet character = 4a^2 - 1
    return 4 * g[0] * g[0] - 1

# ------------------------- exact Q(omega) arithmetic -------------------------
# numbers a + b*omega, omega^2 = -1 - omega
def wadd(x, y):
    return (x[0] + y[0], x[1] + y[1])
def wscale(x, r):
    return (x[0] * r, x[1] * r)
def wpow_omega(m):                # omega^m as (a, b)
    return [(Fr(1), Fr(0)), (Fr(0), Fr(1)), (Fr(-1), Fr(-1))][m % 3]

# ------------------------- the defect and the etas ---------------------------
def F(g):                         # per-element eta defect
    return Fr(2, 1) / (2 - tr2(g))

def eta_int(chi):                 # integer/rational class-function twist
    s = Fr(0)
    for c in CLS[1:]:
        g = rep(c)
        s += len(c) * chi(g) * F(g)
    return s / 24

def eta_omega(a):                 # twist by the deck character chi_a
    s = (Fr(0), Fr(0))
    for c in CLS[1:]:
        g = rep(c)
        s = wadd(s, wscale(wpow_omega(a * mlab(g)), len(c) * F(g)))
    return (s[0] / 24, s[1] / 24)

print("=" * 78)
print("Gate 383: the triplet-twist eta discriminator on S^3/T*")
print("=" * 78)

print("\n-- E1/E2: convention validation on BOTH committed ledger anchors")
e_triv = eta_int(lambda g: 1)
check("E1 eta(trivial twist) = 167/144  [committed ledger anchor #1]",
      e_triv == Fr(167, 144))
e1w = eta_omega(1)
e2w = eta_omega(2)
check("E2 eta(chi_1) = eta(chi_2) = -25/144, imaginary parts exactly zero "
      "[committed ledger anchor #2]",
      e1w == (Fr(-25, 144), Fr(0)) and e2w == (Fr(-25, 144), Fr(0)))

print("\n-- E3/E4: the two rank-3 family modules")
e_reg_sum = e_triv + e1w[0] + e2w[0]
e_reg_dir = eta_int(lambda g: 3 if g in Q8 else 0)
e_q8 = Fr(0)
for g in Q8:
    if g != ONE:
        e_q8 += F(g)
e_q8 /= 8                          # eta(trivial) on S^3/Q8
check("E3 eta(regular) = 13/16 three independent ways (character sum, "
      "direct class function, Q8-pushdown eta_triv(S^3/Q8))",
      e_reg_sum == Fr(13, 16) and e_reg_dir == Fr(13, 16)
      and e_q8 == Fr(13, 16))
e_trip = eta_int(tr3)
check("E4 eta(triplet) = -3/16", e_trip == Fr(-3, 16))

print("\n-- E5: THE DISCRIMINATOR")
delta = e_reg_dir - e_trip
delta_T8 = Fr(6 * 4, 24) * F(rep(c4))   # T8 route: only the order-4 class
check("E5 DELTA = eta_reg - eta_triplet = 1 EXACTLY (nonzero)",
      delta == 1)
check("E5 T8 localisation route agrees: (1/24)*6*4*F(ord4) = 1 with "
      "F(ord4) = 1", delta_T8 == 1 and F(rep(c4)) == 1)

print("\n-- E6: APS rho-invariants (flat-bundle invariants)")
rho_reg = e_reg_dir - 3 * e_triv
rho_trip = e_trip - 3 * e_triv
check("E6 rho(regular) = -8/3, rho(triplet) = -11/3",
      rho_reg == Fr(-8, 3) and rho_trip == Fr(-11, 3))
check("E6 equal mod 1 (same torsion class 1/3) but differ by the INTEGER 1 "
      "(one unit of spectral flow)",
      (rho_reg - rho_trip) == 1
      and (rho_reg - Fr(1, 3)).denominator == 1
      and (rho_trip - Fr(1, 3)).denominator == 1)

# --------------------- spectral side: Peter-Weyl multiplicities --------------
print("\n-- E7: spectrum-level confirmation (Peter-Weyl, exact integers)")

# SU(2) character chi_k(g) (dim k+1) on each class, exact integer tables:
def chiSU2(k, name):
    if name == "1":
        return k + 1
    if name == "-1":
        return (k + 1) * (-1 if k % 2 else 1)
    if name == "ord4":                       # theta = pi/2, period 4
        return [1, 0, -1, 0][k % 4]
    if name in ("ord3a", "ord3b"):           # theta = 2pi/3, period 3
        return [1, -1, 0][k % 3]
    return [1, 1, 0, -1, -1, 0][k % 6]       # order 6, theta = pi/3

CHI_RHO = {
    "trivial": {"1": 3 - 2, "-1": 1, "ord4": 1, "ord3a": 1, "ord3b": 1,
                "ord6a": 1, "ord6b": 1},
    "regular": {"1": 3, "-1": 3, "ord4": 3, "ord3a": 0, "ord3b": 0,
                "ord6a": 0, "ord6b": 0},
    "triplet": {"1": 3, "-1": 3, "ord4": -1, "ord3a": 0, "ord3b": 0,
                "ord6a": 0, "ord6b": 0},
}
SIZES = dict(zip(NAMES, [len(c) for c in CLS]))

def mult_plus(k, rho):    # eigenvalue +(k+3/2): left factor V_k, right dim k+2
    s = sum(SIZES[n] * CHI_RHO[rho][n] * chiSU2(k, n) for n in NAMES)
    return Fr(s * (k + 2), 24)

def mult_minus(k, rho):   # eigenvalue -(k+3/2): left factor V_{k+1}, right dim k+1
    s = sum(SIZES[n] * CHI_RHO[rho][n] * chiSU2(k + 1, n) for n in NAMES)
    return Fr(s * (k + 1), 24)

ok_int = True
for rho in CHI_RHO:
    for k in range(48):
        for m in (mult_plus(k, rho), mult_minus(k, rho)):
            if m.denominator != 1 or m < 0:
                ok_int = False
check("E7 all multiplicities k<48 are non-negative integers "
      "(Peter-Weyl bookkeeping consistent); h = 0 for every flat twist "
      "(spectrum within +-(k+3/2))", ok_int)

check("E7 Killing-spinor tie-in: regular module's lowest level +3/2 has "
      "m+ = 2 per trivial character sector (m+_0(triv) = 2, m-_0(triv) = 0 "
      "-- matches prop:S3T-killing-spinors: 2 survive, 0 on the other "
      "chirality)",
      mult_plus(0, "trivial") == 2 and mult_minus(0, "trivial") == 0)
low_trip = [(k, s, int(m)) for k in range(4)
            for s, m in (("+", mult_plus(k, "triplet")),
                         ("-", mult_minus(k, "triplet"))) if m > 0]
check("E7 the triplet's lowest modes sit at -5/2 (m = 2), first positive at "
      "+7/2 (m = 4): the extra unit of asymmetry is visible at the bottom "
      "of the tower", low_trip[0] == (1, "-", 2)
      and mult_plus(0, "triplet") == 0 and mult_minus(0, "triplet") == 0
      and mult_plus(1, "triplet") == 0
      and mult_plus(2, "triplet") == 4)

print("    lowest triplet modes (k, sign, mult):", low_trip)

# Abel-summed spectral series (secondary, float, loose tolerance).
# Coefficients grow like k^2 (the gamma = -1 channel), so the truncation must
# scale with the Abel point: K ~ 30/(1-x) keeps the tail k^2 x^k negligible.
XS = (0.99, 0.995, 0.998)
KMAX = int(30 / (1 - XS[-1])) + 1
DIFF = {rho: [float(mult_plus(k, rho)) - float(mult_minus(k, rho))
              for k in range(KMAX)] for rho in ("trivial", "regular",
                                                "triplet")}

def eta_abel(rho, x):
    K = min(KMAX, int(30 / (1 - x)) + 1)
    t = 0.0
    for k in range(K):
        t += DIFF[rho][k] * x ** (k + 1.5)
    return t

seq_triv = [eta_abel("trivial", x) for x in XS]
seq_del = [eta_abel("regular", x) - eta_abel("triplet", x) for x in XS]
tgt_triv, tgt_del = 167.0 / 144.0, 1.0
conv_triv = all(abs(seq_triv[i + 1] - tgt_triv) < abs(seq_triv[i] - tgt_triv)
                for i in range(2)) and abs(seq_triv[-1] - tgt_triv) < 0.05
conv_del = all(abs(seq_del[i + 1] - tgt_del) < abs(seq_del[i] - tgt_del)
               for i in range(2)) and abs(seq_del[-1] - tgt_del) < 0.05
check("E7 Abel-summed SPECTRAL series converge to the defect-formula "
      "values (eta_triv -> 167/144, DELTA -> 1; x = 0.99, 0.995, 0.998)",
      conv_triv and conv_del)
print("    Abel eta_triv: %s -> 167/144 = %.6f" %
      (["%.4f" % v for v in seq_triv], tgt_triv))
print("    Abel DELTA  : %s -> 1" % (["%.4f" % v for v in seq_del]))

print("\n-- E8: convention robustness")
ok_rob = True
for cvt in (Fr(-1), Fr(1, 2), Fr(-1, 6), Fr(2)):
    if cvt * delta == 0:
        ok_rob = False
check("E8 DELTA nonzero under every affine reconvention c*eta + d*rank "
      "(equal ranks; tested c = -1, 1/2, -1/6, 2), incl. reduced (eta+h)/2 "
      "since h = 0", ok_rob and Fr(1, 2) * delta != 0)

# extra recorded value (observation, not a check): the spinorial-2 twist
e_spin = eta_int(tr2)
print("\n    observation: eta(spinorial-2 twist) = %s  (= 29/72; shares the "
      "numerator of prop:eta-Tstar's -29/432 under a convention factor; "
      "recorded, not adjudicated)" % e_spin)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 383: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  DELTA = eta_regular - eta_triplet = 1, EXACTLY, localised on the order-4
  (Q8) class precisely as gate 382's T8 predicted.  The convention is pinned
  by exact reproduction of BOTH committed eta-ledger anchors (167/144 and
  -25/144), the spectral (Peter-Weyl) route confirms the defect formula and
  ties the regular module's lowest level to the committed Killing-spinor
  count, and the nonvanishing survives every reconvention.

  A5 STATUS: the fork between the regular deck-character family and the
  A4-triplet family IS SPECTRALLY VISIBLE -- T8's first branch.  The
  collapse branch (A5 = A9) is refuted.  The two rank-3 modules differ by
  one exact unit of boundary spectral asymmetry (rho-invariants -8/3 vs
  -11/3: same torsion class, one unit of spectral flow apart).

  REMAINING STEP (sharply posed): identify the committed consumer that
  anchors the FAMILY-twisted boundary eta/index at the regular values;
  candidates: the counting law / per-sector index-one structure, SC336's
  deck-charge Dirac form ((I4)-adjacent), Gate 333's threefold-cover Haar
  module.  NOT a valid consumer: the gauge-sector V_CW/Casimir ledger
  (Wilson twists, not family twists).
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
