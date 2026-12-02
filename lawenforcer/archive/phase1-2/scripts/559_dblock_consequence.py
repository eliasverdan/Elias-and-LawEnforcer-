#!/usr/bin/env python3
"""Script 559 -- the D-block consequence gate (stage 3 of 3).

Executes DBLOCK_CONSEQUENCE_GATE_v94.md (registration frozen before
evaluation; hand scout DISCLOSED there).

Given g.558's derived non-zero bulk class C in {1,2} (glue-conjugate
pair), states the three D-block matching conditions and tests whether
they hold SIMULTANEOUSLY with a single choice of the one residual bit.

[PASS]/[ASSERT] tallied separately (g.522 idiom).  stdlib only.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import product

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


def mod1(x):
    return x - (x.numerator // x.denominator)


# ---------------------------------------------------------------- shared
# full-W branchings (the 555/557/558 machinery, recomputed once more)
W4 = [1, 1, 1, 0]
W_TRIV, W_OM = [0, 0], [1, 2]


def tensor(*parts):
    out = [0]
    for p_ in parts:
        out = [(x + y) % 3 for x in out for y in p_]
    return out


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


def content16(wL, wR):
    return tensor(list(W4), wL) + tensor([(-c) % 3 for c in W4], wR)


def content45(wL, wR):
    su4 = [(x - y) % 3 for x in W4 for y in W4]
    su4.remove(0)
    six = [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]

    def adj(w):
        return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]

    return su4 + adj(wL) + adj(wR) + tensor(six, wL, wR)


n16_sm = counts(content16(W_TRIV, W_OM))
n45_sm = counts(content45(W_TRIV, W_OM))
n_sm = tuple(3 * a + 2 * b for a, b in zip(n16_sm, n45_sm))
n_mi = tuple(3 * a + 2 * b for a, b in
             zip(counts(content16(W_OM, W_TRIV)),
                 counts(content45(W_OM, W_TRIV))))
n_triv = (138, 0, 0)

# ===================================================================== T1
print("=" * 72)
print("T1 -- the vanishing control: the boundary content's OWN 5d class")
print("=" * 72)
AHAT = 2


def bdry_class(N):
    return (-AHAT * sum(q * N[q] for q in range(3))) % 3


b_sm, b_mi, b_tr = bdry_class(n_sm), bdry_class(n_mi), bdry_class(n_triv)
check("T1a the committed 4d content extends over the (1,4) generator with "
      "the UNTWISTED Ahat = 2; its own Dai-Freed class is 0 for SM, "
      "mirror, AND trivial (charge sums 96, 123, 0)",
      b_sm == b_mi == b_tr == 0
      and sum(q * n_sm[q] for q in range(3)) == 96
      and sum(q * n_mi[q] for q in range(3)) == 123)
check("T1b consequence: a cancellation-form (vanishing-type) matching "
      "would be VACUOUS -- consistent with g.553's blindness theorem; the "
      "P-D condition is a NON-VANISHING reference match (the bulk class "
      "is the reference, 556 T5's 'natural carrier')",
      b_sm == 0)   # the arithmetic premise of the stated consequence

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the A4 target, recomputed")
print("=" * 72)
CLASSES = [(1, F(2), 0), (1, F(-2), 0), (6, F(0), 0),
           (4, F(-1), 1), (4, F(1), 1), (4, F(-1), 2), (4, F(1), 2)]


def w_pow(k):
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_char3d(k):
    a = b = F(0)
    for i, (size, tr, cs) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * cs)
        c = F(size) / (F(2) - tr)
        a += c * wa
        b += c * wb
    return a / 12


eta3d = [eta_char3d(k) for k in range(3)]


def phase(n):
    return sum(F(n[k]) * eta3d[k] for k in range(3))


dphi = phase(n_triv) - phase(n_sm)
d16 = F(3 * 16) * eta3d[0] - phase(tuple(3 * x for x in n16_sm))
d45 = F(2 * 45) * eta3d[0] - phase(tuple(2 * x for x in n45_sm))
dphi_m = mod1(dphi)
check("T2a Delta Phi = 292/3 with blocks 16s = 44 (integer) and 45s = "
      "160/3; Delta Phi mod 1 = 1/3 (555 regression)",
      dphi == F(292, 3) and d16 == 44 and d45 == F(160, 3)
      and dphi_m == F(1, 3))
check("T2b the target is phi-ODD: phi(Delta Phi) = 2/3 != 1/3",
      mod1(-dphi) == F(2, 3) and mod1(-dphi) != dphi_m)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- THE PAIRING: A4 target vs the bulk response")
print("=" * 72)


def bulk_value(v, h=1):
    return mod1(F(-v * h, 3))


vals = {v: bulk_value(v) for v in (1, 2)}
print("    [info] bulk response at unit background: v=1 -> %s, v=2 -> %s; "
      "A4 target %s" % (vals[1], vals[2], dphi_m))
matches = [v for v in (1, 2) if vals[v] == dphi_m]
check("T3a EXACTLY ONE glue choice matches the A4 target within the fixed "
      "555 convention: v = 2 (value 1/3); v = 1 (value 2/3) does NOT",
      matches == [2])
flip_matches = [v for v in (1, 2) if vals[v] == mod1(-dphi)]
check("T3b COVARIANCE: under the global conjugation (flip the boundary "
      "convention AND the glue) the unique match moves to v = 1 -- the "
      "conjugate solution, as it must",
      flip_matches == [1])
check("T3c NON-VACUITY: not both glue choices match in either convention",
      len(matches) == 1 and len(flip_matches) == 1
      and set(matches) != set(flip_matches))

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- A5 separation and the global solution count")
print("=" * 72)
sep_ok = True
for kind in ("Z9", "Z3xZ3"):
    if kind == "Z9":
        els, zero, phi = list(range(9)), 0, lambda a: (-a) % 9
    else:
        els, zero = list(product(range(3), repeat=2)), (0, 0)
        phi = lambda a: ((-a[0]) % 3, (-a[1]) % 3)
    nz = [a for a in els if a != zero]
    if not all(phi(a) != a for a in nz):
        sep_ok = False
check("T4a inversion moves ALL 8 non-zero elements under both extensions "
      "(553/556 regression) => for EVERY non-zero reference beta, "
      "'alpha = beta' distinguishes alpha = beta from alpha = phi(beta)",
      sep_ok)
solutions = []
for v in (1, 2):                     # the glue bit
    for o in (+1, -1):               # the boundary orientation bit
        if bulk_value(v) == mod1(o * dphi):
            solutions.append((v, o))
check("T4b the FULL system has exactly TWO global solutions, (v=2, o=+1) "
      "and (v=1, o=-1), exchanged by the simultaneous flip -- ONE "
      "conventional bit, zero residual physical freedom",
      solutions == [(1, -1), (2, +1)] or solutions == [(2, +1), (1, -1)]
      or sorted(solutions) == [(1, -1), (2, 1)])
print("    [info] global solutions (glue v, orientation o):", solutions)

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- I3 binding: exact v+c fusion + the decoration class")
print("=" * 72)
# exact T* machinery (as in 558)


def f2(x, y=0):
    return (F(x), F(y))


def f2_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def f2_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def f2_mul(a, b):
    return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def f2_neg(a):
    return (-a[0], -a[1])


def q_mul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        f2_sub(f2_sub(f2_mul(a1, a2), f2_mul(b1, b2)),
               f2_add(f2_mul(c1, c2), f2_mul(d1, d2))),
        f2_sub(f2_add(f2_add(f2_mul(a1, b2), f2_mul(b1, a2)),
                      f2_mul(c1, d2)), f2_mul(d1, c2)),
        f2_add(f2_sub(f2_add(f2_mul(a1, c2), f2_mul(c1, a2)),
                      f2_mul(b1, d2)), f2_mul(d1, b2)),
        f2_sub(f2_add(f2_add(f2_mul(a1, d2), f2_mul(d1, a2)),
                      f2_mul(b1, c2)), f2_mul(c1, b2)),
    )


def q_conj(p):
    return (p[0], f2_neg(p[1]), f2_neg(p[2]), f2_neg(p[3]))


Q_ONE = (f2(1), f2(0), f2(0), f2(0))


def closure(gens, cap=300):
    elems = {Q_ONE}
    frontier = set(gens) | {Q_ONE}
    while frontier:
        new = set()
        for g in frontier:
            for h in list(elems):
                for x in (q_mul(g, h), q_mul(h, g)):
                    if x not in elems:
                        new.add(x)
        elems |= new
        frontier = new
        if len(elems) > cap:
            raise RuntimeError("closure cap")
    return elems


half = F(1, 2)
i_q = (f2(0), f2(1), f2(0), f2(0))
j_q = (f2(0), f2(0), f2(1), f2(0))
w_q = (f2(half), f2(half), f2(half), f2(half))
Q8 = closure([i_q, j_q])
Tst = closure([i_q, j_q, w_q])
Tlist = sorted(Tst)


def coset_label(g):
    if g in Q8:
        return 0
    if q_mul(q_conj(w_q), g) in Q8:
        return 1
    return 2


LBL = [coset_label(g) for g in Tlist]
TR = [2 * g[0][0] for g in Tlist]
J2MAX = 24
CHI = [[F(1)] * 24, [F(t) for t in TR]]
for j2 in range(2, J2MAX + 2):
    CHI.append([TR[i] * CHI[j2 - 1][i] - CHI[j2 - 2][i] for i in range(24)])


def coset_sum(j2, c):
    return sum(CHI[j2][i] for i in range(24) if LBL[i] == c)


def mult_fused(j2, s):
    A0, A1, A2 = (coset_sum(j2, c) for c in (0, 1, 2))
    if s % 3 == 0:
        return F(A0 + A1 + A2, 24)
    return F(2 * A0 - A1 - A2, 48)


def mult_vc_exact(j2, v, c):
    """(1/24) sum_g conj(omega^{v c(g)} omega^{c c(g)}) chi_j(g), exact in
    the (1, omega) basis; returns (a, b) with the value a + b*omega."""
    a_tot = b_tot = F(0)
    for i in range(24):
        wa, wb = w_pow((-(v + c) * LBL[i]) % 3)
        a_tot += wa * CHI[j2][i]
        b_tot += wb * CHI[j2][i]
    return a_tot / 24, b_tot / 24


fusion_ok = True
for j2 in range(0, J2MAX + 1):
    for v in (0, 1, 2):
        for c in (0, 1, 2):
            a, b = mult_vc_exact(j2, v, c)
            if b != 0 or a != mult_fused(j2, (v + c) % 3):
                fusion_ok = False
check("T5a EXACT v+c fusion (upgrade of 221 T15's numeric leg): all nine "
      "(v,c) multiplicity towers are REAL and collapse to the three fused "
      "towers m_{(v+c) mod 3}, exact omega-arithmetic, 2j <= 24",
      fusion_ok)
V2 = F(-4, 3)
pair_v = mod1(V2)
pair_2v = mod1(4 * V2)
check("T5b the discriminant pairing of the primitive class is NON-ZERO: "
      "v^2 = -4/3 = 2/3 mod 1 (and the conjugate class pairs equally -- "
      "the pairing itself is even; the DISCRIMINATION is the bulk bit's "
      "job, not the pairing's)",
      pair_v == F(2, 3) and pair_v != 0 and pair_2v == pair_v)
resp_table = {v: bulk_value(v) for v in (1, 2)}
check("T5c the two decorations are the conjugate pair (1 != 2 in Z_3) and "
      "the bulk response separates them ({1/3, 2/3}, distinct) -- the "
      "SAME value table as T3's glue pairing: the I3 bit and the A4/A5 "
      "bit are ONE bit by construction",
      (1 % 3) != (2 % 3) and resp_table[1] != resp_table[2]
      and set(resp_table.values()) == {F(1, 3), F(2, 3)}
      and resp_table[2] == dphi_m)

# ===================================================================== T6
print("\n" + "=" * 72)
print("T6 -- sharpness controls")
print("=" * 72)
check("T6a a BLIND bulk (C = 0) matches NO target: 0 not in {1/3, 2/3}",
      F(0) not in {F(1, 3), F(2, 3)})
tm = [sorted([tr for s, tr, c in CLASSES for _ in range(s) if c == cc])
      for cc in (1, 2)]
check("T6b the even sector cannot supply the reference: rho_3d(1) = "
      "rho_3d(2) = -4/3 AND the coset trace multisets are identical "
      "(544/555 regression) -- no conjugation-even object separates the "
      "pair",
      (eta3d[1] - eta3d[0]) == (eta3d[2] - eta3d[0]) == F(-4, 3)
      and tm[0] == tm[1])
check("T6c vacuity control re-stated: exactly one glue matched in each "
      "convention (T3c) and the two matches are conjugate",
      len(matches) == 1 and len(flip_matches) == 1
      and matches[0] != flip_matches[0])

# ===================================================================== T7
print("\n" + "=" * 72)
print("T7 -- the closure statement, exactly scoped (proposals, no edits)")
print("=" * 72)
assert_note("T7a", "P-D exhibited by the matched system: conjugation-ODD "
                   "(computed: the class {1,2} and every target flip "
                   "under phi); ENERGY-VALUED (the reference is the "
                   "committed determinant-line phase, part of the "
                   "committed action -- eq:lorentzian-aps-zeta-equality); "
                   "MATCHING-TYPE (non-vanishing: alpha = C, not "
                   "alpha = 0).  The specification theorem's D-block "
                   "demand is met by the committed inflow term.")
assert_note("T7b", "THE INFLOW POSTULATE (named, not asserted as a "
                   "theorem): the committed determinant-line phase, read "
                   "as a functional of the flat Z3 background (g.558 "
                   "section 0), supplies the matching reference for the "
                   "D-block's discriminating invariants.  Its adoption is "
                   "an AUTHOR DECISION with the same standing as the "
                   "corpus's other committed measure choices.")
assert_note("T7c", "PROPOSALS ONLY (nothing edited by this gate): "
                   "(1) ledger annotation for I3/A4/A5: 'closes by "
                   "anomaly inflow up to one glue bit, CONDITIONAL on the "
                   "inflow postulate'; (2) candidate monolith remark for "
                   "the 557-559 chain (alongside the still-pending g.555 "
                   "A4 remark); (3) specification-theorem addendum: P-D "
                   "satisfiable BY THE COMMITTED CONTENT, not only by a "
                   "toy.  Monolith and prediction rows untouched.")
assert_note("T7d", "SCOPE: the glue sign stays a convention (B-convention "
                   "pattern); strong CP untouched; eta/M-block untouched; "
                   "no do-not-reopen item entered.  The A4 energy "
                   "misalignment (rem:trivial-vacuum) is UNCHANGED: the "
                   "matching layer, if adopted, overrides preference by "
                   "consistency -- exactly the structure 554's P-D "
                   "specified.")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 4 -- MACHINERY"
elif len(matches) == 2:
    verdict = "EXIT 3 -- VACUOUS (K2)"
elif len(matches) == 0:
    verdict = "EXIT 2 -- INCONSISTENT (K3)"
else:
    verdict = ("EXIT 1 -- THE D-BLOCK MATCHING SYSTEM IS CONSISTENT AND "
               "UNIQUE UP TO ONE BIT")
print("VERDICT: %s" % verdict)
print("  THE SYSTEM: bulk reference C in {1,2} (g.558, derived); targets")
print("    A4 (Delta Phi = 1/3), A5 (separation), I3 (decoration pair).")
print("  THE RESULT: exactly TWO global solutions -- (glue v=2, o=+1) and")
print("    its conjugate (v=1, o=-1) -- i.e. ONE conventional bit; within")
print("    a fixed convention the matching selects UNIQUELY.")
print("  CONTROLS: the boundary's own 5d class is 0/0/0 (cancellation")
print("    matching would be vacuous -- P-D's non-vanishing form is the")
print("    right and only one); C = 0 would match nothing; the even")
print("    sector cannot substitute.")
print("  => CONDITIONAL on the named inflow postulate, the discrete block")
print("     {I3, A4, A5} CLOSES up to one glue bit.  All changes proposed,")
print("     none applied (author decisions).")
print("Script 559: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
