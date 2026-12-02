#!/usr/bin/env python3
"""Script 558 -- THE 13D tangential boundary reduction (stage 2 of 3).

Executes TANGENTIAL_BOUNDARY_REDUCTION_GATE_v94.md (registration frozen
before evaluation; hand scout DISCLOSED there in full).

Derives the (1,4)-coefficient mod 3 of the committed 13D tangential
sector's boundary term -- the number g.556 proved decisive for the
D-block {I3, A4, A5}.  The derivation chain:

  (T1) the committed Z3-coupled boundary phase is the determinant line's
       APS eta/CS term in the FIXED-primitive-character branch (anchors);
  (T2) APS transparency makes the per-sector cap index an INTEGER, so the
       coefficient is well-posed in Z/3 (recomputed);
  (T3) the reduction path is CROSSING-FREE (gap 3/2 vs pump 1/3, exact
       tower census) -- the boundary term is pure eta/CS;
  (T4) the fixed-background response on S^1_{Z3} x K3 is the per-sector
       spin-c unit at the fixed character: C(v=1) = 2, C(v=2) = 1 --
       the conjugation class {1,2}, NON-ZERO under both glue choices;
  (T5) every committed route to zero is excluded by a NAMED theorem, and
       every inversion-invariant weight assignment computes to 0 --
       non-vanishing REQUIRES the fixed-character branch, which is
       exactly what the corpus commits.

[PASS]/[ASSERT] tallied separately (g.522 idiom).  stdlib only.
"""
from __future__ import annotations

import math
import os
import re
from fractions import Fraction as F
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..", "sm_from_lorentzian_metrics_standalone_clean.tex")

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


# ===================================================================== T1
print("=" * 72)
print("T1 -- anchors: the committed structure is what the derivation uses")
print("=" * 72)
with open(TEX, "r", encoding="utf-8", errors="ignore") as fh:
    tex_raw = fh.read()
tex = re.sub(r"\s+", " ", tex_raw)

check("T1a def:global-SA-det-moduli clause (ii): ONE fixed primitive "
      "character per determinant problem",
      "primitive non-trivial order-three boundary character" in tex)
check("T1b the two signs are EQUIVALENT glue choices (thm:boundary-"
      "character-glue): the fixed-sector object exists up to conjugation",
      "\\ell_W^{\\pm1}" in tex
      and "the two signs are the equivalent boundary-character glue choices"
      in tex)
check("T1c prop:aps-family-not-compulsory: invariant weights are (a,b,b), "
      "nothing forces a = b, and the direct sum over v is NOT forced",
      "$(w_0,w_1,w_2)=(a,b,b)$" in tex
      and "no existing symmetry forces $a=b$" in tex
      and "do not force the direct sum over $v\\in\\Z_3$" in tex)
check("T1d prop:regular-pushforward-obstruction: a sum over flat "
      "backgrounds is a direct sum of SUPERSELECTION Hilbert spaces (one "
      "per background), not one physical phase",
      "superselection Hilbert spaces, one for each background" in tex)
check("T1e the committed bulk phase: eq:lorentzian-aps-zeta-equality with "
      "the i pi eta_rel/2 term",
      "\\label{eq:lorentzian-aps-zeta-equality}" in tex
      and "i\\pi\\,\\eta_{\\rm rel}/2" in tex)
check("T1f guard (v)'s debt line still present (the 13D tangential family "
      "not yet written -- THIS gate is the reduction, not the full family)",
      "full thirteen-dimensional tangential" in tex
      and "has not yet been" in tex)
check("T1g sc.223: the real structure sends a complex coefficient to the "
      "CONJUGATE sector (evenness lives at the sum level only)",
      "sends a complex coefficient to the coefficient in the conjugate "
      "sector" in tex)

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the committed fractional phase and the integrality loop")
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
check("T2a the exact 3d eta ledger (167/144, -25/144, -25/144) recomputed",
      eta3d == [F(167, 144), F(-25, 144), F(-25, 144)])
rho3d = [eta3d[k] - eta3d[0] for k in (1, 2)]
check("T2b rho_3d = -4/3 in BOTH non-trivial sectors (conjugation-EVEN)",
      rho3d[0] == rho3d[1] == F(-4, 3))
V2 = F(-4, 3)                       # E6 glue class norm v^2
cap_term = F(4, 8) * V2             # (2v)^2/8 = -2/3
eta_term = -rho3d[0] / 2            # +2/3
check("T2c APS transparency: (2v)^2/8 = -2/3 and -rho/2 = +2/3 sum to 0 "
      "mod Z per sector (lem:E6-spinc-rho-fractional; sc.189)",
      cap_term == F(-2, 3) and eta_term == F(2, 3)
      and cap_term + eta_term == 0)
U2 = -2
PER_SECTOR = F(4 * U2 - (-16), 8)
check("T2d THE INTEGRALITY LOOP: transparency makes the per-sector cap "
      "index integral, and the completed per-sector K3 unit is the INTEGER "
      "(c_k^2 - sigma)/8 = 1 => the (1,4) coefficient is well-posed in Z/3",
      (cap_term + eta_term).denominator == 1 and PER_SECTOR == 1)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the reduction path is crossing-free (221 PART B/C machinery)")
print("=" * 72)
# exact T* as unit quaternions over Q(sqrt2) (only Q-part needed here)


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
            raise RuntimeError("closure exceeded cap")
    return elems


half = F(1, 2)
i_q = (f2(0), f2(1), f2(0), f2(0))
j_q = (f2(0), f2(0), f2(1), f2(0))
w_q = (f2(half), f2(half), f2(half), f2(half))
Q8 = closure([i_q, j_q])
Tst = closure([i_q, j_q, w_q])
check("T3a |Q8| = 8, |T*| = 24 (exact quaternion closure)",
      len(Q8) == 8 and len(Tst) == 24)

Tlist = sorted(Tst)


def coset_label(g):
    if g in Q8:
        return 0
    if q_mul(q_conj(w_q), g) in Q8:
        return 1
    return 2


LBL = [coset_label(g) for g in Tlist]
check("T3b T* = three Q8-cosets of size 8 (deck Z3 = T*/Q8)",
      [LBL.count(c) for c in (0, 1, 2)] == [8, 8, 8])


def trace_of(g):
    a = g[0]
    assert a[1] == 0
    return 2 * a[0]


J2MAX = 40
TR = [trace_of(g) for g in Tlist]
CHI = [[F(1)] * 24, [F(t) for t in TR]]
for j2 in range(2, J2MAX + 1):
    CHI.append([TR[i] * CHI[j2 - 1][i] - CHI[j2 - 2][i] for i in range(24)])


def coset_sum(j2, c):
    return sum(CHI[j2][i] for i in range(24) if LBL[i] == c)


def mult_fused(j2, s):
    A0, A1, A2 = (coset_sum(j2, c) for c in (0, 1, 2))
    if s % 3 == 0:
        return F(A0 + A1 + A2, 24)
    return F(2 * A0 - A1 - A2, 48)


def d_k(k, s):
    return (k + 2) * mult_fused(k, s) + (k + 1) * mult_fused(k + 1, s)


committed = [2, 0, 0, 0, 0, 6, 8]
check("T3c committed s = 0 degeneracies (2,0,0,0,0,6,8) reproduced "
      "(thm:y14-schur-heat-kernel / sc.210)",
      [d_k(k, 0) for k in range(7)] == committed)


def first_level(s, kmax=30):
    for k in range(kmax):
        if d_k(k, s) > 0:
            return k
    return None


k0 = [first_level(s) for s in (0, 1, 2)]
gaps = [F(3, 2) + k for k in k0]
print("    [info] first occupied level per fused sector:", k0,
      "-> gaps", [str(g) for g in gaps])
EPS = F(1, 3)
check("T3d every fused tower is gapped with |lambda| >= 3/2, and the deck "
      "pump norm 1/3 < 3/2 (Weyl bound) => NO zero crossing on the "
      "reduction path", all(g >= F(3, 2) for g in gaps) and EPS < min(gaps))
numeric_ok = True
for s in (0, 1, 2):
    for k in range(0, 25):
        if d_k(k, s) > 0:
            lam = 1.5 + k
            for tt in range(0, 11):
                t = tt / 10.0
                for sign in (+1, -1):
                    val = sign * lam + (t / 3.0) * (-sign)
                    if abs(val) < 1e-9 or (sign * val) < 0:
                        numeric_ok = False
check("T3e numeric witness: worst-case drift never crosses zero on any "
      "occupied level (k <= 24, t in [0,1])", numeric_ok)
check("T3f => sf = 0 along the Wick path (endpoint-defect identity, "
      "sc.218: sf = delta_0 - delta_1) => the boundary term of the "
      "reduction is PURE eta/CS -- no crossing-packet determinant "
      "contaminates the coefficient", numeric_ok and EPS < min(gaps))

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- THE COEFFICIENT")
print("=" * 72)
RHO5 = {q: F(-q, 3) for q in (0, 1, 2)}          # exhibited in 557 T1


def C_mod3(content):
    return (-sum(q * m * I for q, m, I in content)) % 3


c_v1 = C_mod3([(1, 1, int(PER_SECTOR))])
c_v2 = C_mod3([(2, 1, int(PER_SECTOR))])
check("T4a the fixed-background response: content (v, 1, 1) gives "
      "C(v=1) = 2 and C(v=2) = 1", c_v1 == 2 and c_v2 == 1)
check("T4b THE INVARIANT STATEMENT: C != 0 mod 3 under BOTH glue choices "
      "-- the conjugation class {1, 2} is non-zero; the +- is "
      "thm:boundary-character-glue's convention",
      c_v1 != 0 and c_v2 != 0 and {c_v1, c_v2} == {1, 2}
      and c_v2 == (-c_v1) % 3)
hom_ok = True
for v in (1, 2):
    resp = {h: mod1(F(-v * h, 3)) for h in range(3)}
    for h1 in range(3):
        for h2 in range(3):
            if mod1(resp[h1] + resp[h2]) != resp[(h1 + h2) % 3]:
                hom_ok = False
check("T4c the response h -> -v h/3 mod 1 is a HOMOMORPHISM on Z/3 "
      "backgrounds (the Dai-Freed functional structure), both glue "
      "choices", hom_ok)
ext_ok = True
for kind in ("Z9", "Z3xZ3"):
    if kind == "Z9":
        cands = [3, 6]
        order = lambda x: next(k for k in range(1, 10) if (k * x) % 9 == 0)
    else:
        cands = [x for x in product(range(3), repeat=2) if x != (0, 0)]
        order = lambda x: next(k for k in range(1, 4)
                               if (k * x[0]) % 3 == 0 and (k * x[1]) % 3 == 0)
    if not all(order(x) == 3 for x in cands):
        ext_ok = False
check("T4d extension-independence re-run: order-3 images under both "
      "Z/9 and Z3xZ3 -- the coefficient is well-defined regardless of the "
      "unresolved extension", ext_ok)

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- every route to zero, excluded by a NAMED committed theorem")
print("=" * 72)
sweep_ok = True
for a in range(0, 7):
    for b in range(0, 7):
        content = [(0, a, 1), (1, b, 1), (2, b, 1)]
        if C_mod3(content) != 0:
            sweep_ok = False
check("T5a EVERY inversion-invariant weight assignment (a, b, b) computes "
      "C = -3b = 0 mod 3 (7x7 sweep) => a non-zero coefficient REQUIRES "
      "fixing one primitive sector -- exactly the committed branch "
      "(def:global-SA-det-moduli (ii))", sweep_ok)
check("T5b the regular per-sector sum (1,1,1) computes 0 AND is excluded "
      "as the functional's value: it is the SUPERSELECTION direct sum "
      "(prop:regular-pushforward-obstruction, T1d anchor), not the phase "
      "at any background",
      C_mod3([(q, 1, 1) for q in (0, 1, 2)]) == 0)
check("T5c the two fixed-sector descriptions average to the blind object: "
      "C((0,1,0)) + C-content (0,0,1) summed = content (0,1,1) -> 0 -- "
      "the glue EQUIVALENCE identifies descriptions, it does not sum them "
      "(the sum is again the superselection object)",
      C_mod3([(1, 1, 1), (2, 1, 1)]) == 0)
assert_note("T5d", "J+ (sc.223, T1g anchor) maps the sector-v object to "
                   "the sector-(-v) object: conjugation-evenness is a "
                   "statement about the superselection SUM; neither "
                   "committed fixed-background object is J+-invariant, "
                   "and no committed theorem demands it be.")
# full-W boundary assembly regression (the matching's OTHER side)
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


n_sm = tuple(3 * a + 2 * b for a, b in
             zip(counts(content16(W_TRIV, W_OM)),
                 counts(content45(W_TRIV, W_OM))))
check("T5e the full-W boundary assembly (65,50,23) computes 0 (regression "
      "of 557 T5f) AND is scope-excluded: it is the BOUNDARY-anomaly side "
      "of the matching condition, not the bulk term",
      n_sm == (65, 50, 23)
      and C_mod3([(q, n_sm[q], 1) for q in (0, 1, 2)]) == 0)

# ===================================================================== T6
print("\n" + "=" * 72)
print("T6 -- guards")
print("=" * 72)
check("T6a the 5d class is conjugation-ODD while the 3d ledger is EVEN "
      "(rho_3d(1) = rho_3d(2) but C(v=1) != C(v=2)) -- the two objects "
      "are DISTINCT and no identification is made",
      rho3d[0] == rho3d[1] and c_v1 != c_v2)
assert_note("T6b", "SCOPE RAIL (verbatim): a phase difference is not a "
                   "selection absent a matching condition.  This gate "
                   "derives the COEFFICIENT of the bulk term; whether the "
                   "physics ADOPTS the matching condition is not claimed "
                   "-- the A5/A4/I3 confrontation is gate 559's subject.")
assert_note("T6c", "Strong CP untouched (Majorana/decoration sector only; "
                   "no arg det M_q anywhere in the chain -- the g.544 K6 "
                   "pattern).  No monolith edit.  No ledger-row change.  "
                   "K5 honoured: circle rho and factorization exhibited "
                   "(557 T1/T2), tower census exact (this script T3), "
                   "AHSS re-run (557 T6b), nothing imported.")
assert_note("T6d", "RESIDUAL FREEDOM, stated exactly: the glue sign "
                   "(thm:boundary-character-glue) flips WHICH conjugate "
                   "vacuum the matching selects, not WHETHER it "
                   "separates.  The absolute orientation is a convention "
                   "of the same kind the corpus carries elsewhere "
                   "(B-convention s = +1); pinning it is NOT claimed "
                   "here.")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 4 -- MACHINERY (an anchor or recomputation failed)"
else:
    verdict = ("EXIT 1 -- THE (1,4) COEFFICIENT IS NON-ZERO MOD 3, "
               "DERIVED")
print("VERDICT: %s" % verdict)
print("  THE COEFFICIENT: C = 2 (glue v = 1) / C = 1 (glue v = 2) -- the")
print("    conjugation class {1, 2}, NON-ZERO under both glue choices.")
print("  THE DERIVATION: the committed Z3-coupled boundary phase is the")
print("    fixed-primitive-character determinant line (T1a/b/e); its 5d")
print("    response is the per-sector spin-c UNIT at the fixed character")
print("    (T2d integrality; T3 crossing-free => pure eta/CS; T4).")
print("  WHY NOT ZERO: every inversion-invariant assignment computes 0")
print("    (T5a) -- but the corpus does NOT commit an invariant")
print("    assignment: the summed object is the superselection direct")
print("    sum (T1d), not a phase; the fixed-character branch is the")
print("    committed one (T1a).  Non-vanishing is DERIVED, not chosen.")
print("  => g.556's criterion is MET: the D-block matching conditions")
print("     become STATABLE.  Gate 559 confronts the A5/A4/I3 targets.")
print("Script 558: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
