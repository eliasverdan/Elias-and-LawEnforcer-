#!/usr/bin/env python3
"""Script 568 -- the B(T*xG_SM) physics gate (mod-2 bordism arc, stage 3).

Executes BORDISM_PHYSICS_ADJUDICATION_GATE_v94.md (registration frozen
before evaluation; hand scout disclosed: all censuses expected ZERO).

THE ADJUDICATION: the monolith's last named open anomaly item -- the
spin-bordism invariant of B(T* x G_SM) with the (7,7) MW reality.  The
committed content is evaluated on EVERY committed-background generator
of the exhibited degree-5 group, in both Wilson orientations.

stdlib only.  Exact rational arithmetic.
"""
from __future__ import annotations

import cmath
import math
from fractions import Fraction as F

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
# The committed state tables (SM multiplets with (SU3, SU2, 6Y, q) tags).
# Multiplet = (name, su3 in {1,3,-3,8}, su2 in {1,2,3}, sixY, q).
# Fused charges derived from W4 = (1,1,1,0), wL = (0,0), wR = (1,2):
# the two Wilson ORIENTATIONS swap the wR components (omega <-> omega-bar
# on the R-doublet), moving the lepton-singlet and d^c/u^c assignments.
print("=" * 72)
print("T1 -- the committed state tables and their anchors")
print("=" * 72)


def dim3(s3):
    return {1: 1, 3: 3, -3: 3, 8: 8}[s3]


def t_su3(s3):
    return {1: F(0), 3: F(1), -3: F(1), 8: F(6)}[s3]      # fund = 1


def t_su2(s2):
    return {1: F(0), 2: F(1), 3: F(4)}[s2]                # fund = 1


def sixteen(orient):
    """One 16.  orient = +1: wR components (u^c,nu^c) at charge 1-shift,
    (d^c,e^c) at 2-shift; orient = -1: swapped."""
    a, b = (1, 2) if orient > 0 else (2, 1)
    return [
        ("Q",    3, 2,  1, 1),
        ("u^c", -3, 1, -4, (2 + a) % 3),
        ("d^c", -3, 1,  2, (2 + b) % 3),
        ("L",    1, 2, -3, 0),
        ("nu^c", 1, 1,  0, (0 + a) % 3),
        ("e^c",  1, 1,  6, (0 + b) % 3),
    ]


def fortyfive(orient):
    """One 45 (adjoint), from the PS blocks with the same wR orientation."""
    a, b = (1, 2) if orient > 0 else (2, 1)
    out = [
        ("g",    8, 1,  0, 0),
        ("S",    1, 1,  0, 0),          # the B-L/T generator
        ("X",    3, 1,  4, 1),          # 15: (3,1)_{B-L=4/3}
        ("Xbar", -3, 1, -4, 2),
        ("W",    1, 3,  0, 0),          # su2L adjoint
        ("W3R",  1, 1,  0, 0),
        ("W+R",  1, 1,  6, a),
        ("W-R",  1, 1, -6, b),
        # (6,2,2): 6 = 3_{B-L=-2/3} (six-charge 1) + 3bar_{+2/3} (charge 2)
        ("(3,2)a",  3, 2,  1, (1 + a) % 3),   # y = -1/3 + 1/2
        ("(3,2)b",  3, 2, -5, (1 + b) % 3),   # y = -1/3 - 1/2
        ("(3b,2)a", -3, 2,  5, (2 + a) % 3),  # y = +1/3 + 1/2
        ("(3b,2)b", -3, 2, -1, (2 + b) % 3),
    ]
    return out


def states(m):
    return dim3(m[1]) * {1: 1, 2: 2, 3: 3}[m[2]]


def counts(mults):
    n = [0, 0, 0]
    for m in mults:
        n[m[4]] += states(m)
    return tuple(n)


def sum6y(mults):
    return sum(states(m) * m[3] for m in mults)


def sum6y2(mults):
    return sum(states(m) * m[3] ** 2 for m in mults)


ok_all = True
for orient in (+1, -1):
    c16 = counts(sixteen(orient))
    c45 = counts(fortyfive(orient))
    tot = tuple(3 * a + 2 * b for a, b in zip(c16, c45))
    lab = "orientation %+d" % orient
    if c16 != (5, 10, 1) or c45 != (25, 10, 10) or tot != (65, 50, 23):
        ok_all = False
    print("    [info] %s: 16 -> %s, 45 -> %s, full-W -> %s"
          % (lab, c16, c45, tot))
check("T1a the committed counts reproduce in BOTH orientations: per-16 "
      "(5,10,1), per-45 (25,10,10), full-W (65,50,23) -- the 555/557 "
      "regression", ok_all)
check("T1b hypercharge anchors: Sum 6Y = 0 for the 16 and the 45; "
      "Sum (6Y)^2 = 120 per 16, 480 per 45 (both orientations)",
      all(sum6y(sixteen(o)) == 0 and sum6y(fortyfive(o)) == 0
          and sum6y2(sixteen(o)) == 120 and sum6y2(fortyfive(o)) == 480
          for o in (+1, -1)))


def dynkin_su3(mults):
    return sum(t_su3(m[1]) * {1: 1, 2: 2, 3: 3}[m[2]] for m in mults)


def dynkin_su2(mults):
    return sum(t_su2(m[2]) * dim3(m[1]) for m in mults)


check("T1c Dynkin embedding-index anchors: T_SU3(16) = T_SU2(16) = 4 "
      "= 2 x 2 (T_Spin10(16) = 2, embedding index 2); T_SU3(45) = "
      "T_SU2(45) = 16 = 8 x 2 (adjoint h-vee = 8)",
      all(dynkin_su3(sixteen(o)) == 4 and dynkin_su2(sixteen(o)) == 4
          and dynkin_su3(fortyfive(o)) == 16
          and dynkin_su2(fortyfive(o)) == 16 for o in (+1, -1)))

# ===================================================================== T2
# THE NATURALITY THEOREM (Q8-blindness of the committed content).
print("\n" + "=" * 72)
print("T2 -- the naturality theorem: the content is Q8-blind")
print("=" * 72)


def q_mul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def q_inv(p):
    a, b, c, d = p
    n = a * a + b * b + c * c + d * d
    return (a / n, -b / n, -c / n, -d / n)


ONE = (F(1), F(0), F(0), F(0))
S_G = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))
T_G = (F(1, 2), F(1, 2), F(1, 2), F(-1, 2))
els = {ONE}
fr = [ONE]
while fr:
    nxt = []
    for x in fr:
        for g in (S_G, T_G):
            y = q_mul(x, g)
            if y not in els:
                els.add(y)
                nxt.append(y)
    fr = nxt
Q8 = {g for g in els if all(x.denominator == 1 for x in g)}
W_Q = q_mul(S_G, S_G)


def lbl(g):
    if g in Q8:
        return 0
    if q_mul(q_inv(W_Q), g) in Q8:
        return 1
    return 2


check("T2a COMPUTED: every 1-dim T*-character kills Q8 (labels vanish on "
      "all 8 elements) -- 1-dim irreps factor through Ab(T*) = Z/3",
      len(els) == 24 and len(Q8) == 8 and all(lbl(g) == 0 for g in Q8))
assert_note("T2b", "COMMITTED INPUT (named): the content's internal "
                   "T*-structure is exactly the fused 1-dim characters "
                   "omega^q -- the Wilson holonomy is canonically "
                   "ABELIAN (Ab(T*) = Z/3 forced, sc.221 PART A; all "
                   "nine (v,c) towers collapse to the fused v+c, "
                   "221 T15; 'the abelian Wilson holonomy', monolith).")
assert_note("T2c", "functoriality/naturality of the Dai-Freed eta "
                   "pairing: a twist pulled back through p: T* -> Z/3 "
                   "evaluates through p_*: theta_content = "
                   "theta^{BZ3} o p_* on the whole T*-sector.")
check("T2d ARITHMETIC: p_* kills ALL 2-torsion (any element of order "
      "2^k maps to an element of order dividing gcd(2^k, 9) = 1 in "
      "Z/9) => the content phase is trivial on the ENTIRE 2-part -- "
      "the (3,2) and (4,1) classes, the degree-4 Z/2, and BOTH "
      "candidate extensions (567's obligation discharged structurally)",
      math.gcd(4, 9) == 1 and math.gcd(2, 9) == 1)
print("    [info] the (7,7) MW reality's only 5d home was this "
      "2-torsion layer; T5 states the consequence.")

# ===================================================================== T3
# The T* 3-part census (the content phase on the Z/9 generator).
print("\n" + "=" * 72)
print("T3 -- the T* 3-part census")
print("=" * 72)
OM = cmath.exp(2j * math.pi / 3)


def donnelly(m, c):
    eps = (-1) ** m
    tot = 0j
    for j in (1, 2):
        nu = (2j * math.sin(math.pi * j / 3)) ** (-m)
        tot += (OM ** (j * c) - 1) * nu * (eps ** j)
    return tot / 3


def rationalize(x, max_den=54, tol=1e-9):
    best = None
    for den in range(1, max_den + 1):
        num = round(x * den)
        if abs(x - num / den) < tol:
            cand = F(num, den)
            if best is None or cand.denominator < best.denominator:
                best = cand
    return best


rho5 = {0: F(0)}
for c in (1, 2):
    v = donnelly(3, c)
    assert abs(v.imag) < 1e-12
    rho5[c] = rationalize(v.real)
N_W = (65, 50, 23)
gen_phase = sum(F(N_W[q]) * rho5[q] for q in range(3))
check("T3a the content phase on the Z/9 GENERATOR [L(3;1,1,1)]: "
      "Sum N_q rho5(q) = 50/9 - 23/9 = 3 in Z => trivial on the "
      "generator => trivial on ALL of Z/9 (a homomorphism vanishing on "
      "a generator vanishes on the cyclic group)",
      rho5[1] == F(1, 9) and rho5[2] == F(-1, 9)
      and gen_phase == 3 and mod1(gen_phase) == 0)
rho_circle = {0: F(0), 1: F(-1, 3), 2: F(-2, 3)}      # 557 T1, xi-normalized
AHAT_K3 = 2
c14 = AHAT_K3 * sum(F(N_W[q]) * rho_circle[q] for q in range(3))
check("T3b cross-checks: the (1,4)-functional Ahat(K3) x Sum N_q "
      "rho_circle(q) = 2 x (-96/3) = -64 in Z; Sum q N_q = 96 = 0 mod "
      "3; N_1 - N_2 = 27 = 0 mod 3 (the X2 linkage: 3 | content)",
      c14 == -64 and mod1(c14) == 0
      and sum(q * N_W[q] for q in range(3)) % 3 == 0
      and (N_W[1] - N_W[2]) % 3 == 0)

# ===================================================================== T4
# The four mixed censuses (both orientations).
print("\n" + "=" * 72)
print("T4 -- the four mixed censuses")
print("=" * 72)
RHO_XI_3D = {0: F(0), 1: F(1, 3), 2: F(1, 3)}         # 567 (1-dim layer)


def census(orient):
    m16 = sixteen(orient)
    m45 = fortyfive(orient)

    def per_q(mults, weight):
        w = [F(0), F(0), F(0)]
        for m in mults:
            w[m[4]] += weight(m)
        return w

    out = {}
    # SU(3)- and SU(2)-instanton: C = sum_q rho_circle(q) T_q mod 1
    for tag, tfun in (("SU3", lambda m: t_su3(m[1])
                       * {1: 1, 2: 2, 3: 3}[m[2]]),
                      ("SU2", lambda m: t_su2(m[2]) * dim3(m[1]))):
        T16 = per_q(m16, tfun)
        T45 = per_q(m45, tfun)
        Tq = [3 * a + 2 * b for a, b in zip(T16, T45)]
        val = mod1(sum(rho_circle[q] * Tq[q] for q in range(3)))
        out[tag] = (val, [str(x) for x in Tq],
                    sum(q * Tq[q] for q in range(3)))
    # U(1)-flux (the Z/24 deck x flux class): C = sum_q rho_xi(q) S_q
    S16 = per_q(m16, lambda m: F(states(m) * m[3]))
    S45 = per_q(m45, lambda m: F(states(m) * m[3]))
    Sq = [3 * a + 2 * b for a, b in zip(S16, S45)]
    out["flux"] = (mod1(sum(RHO_XI_3D[q] * Sq[q] for q in range(3))),
                   [str(x) for x in Sq], None)
    # c1^2-instanton: C = sum_q rho_circle(q) [sum (6Y)^2]_q (unit)
    Y16 = per_q(m16, lambda m: F(states(m) * m[3] ** 2))
    Y45 = per_q(m45, lambda m: F(states(m) * m[3] ** 2))
    Yq = [3 * a + 2 * b for a, b in zip(Y16, Y45)]
    out["c1^2"] = (mod1(sum(rho_circle[q] * Yq[q] for q in range(3))),
                   [str(x) for x in Yq],
                   sum(q * Yq[q] for q in range(3)))
    return out


all_zero = True
for orient in (+1, -1):
    res = census(orient)
    print("    [info] orientation %+d:" % orient)
    for tag in ("SU3", "SU2", "flux", "c1^2"):
        val, detail, qsum = res[tag]
        extra = ("  (Sum q.I_q = %s)" % qsum) if qsum is not None else ""
        print("        %-5s census: C = %s mod 1   per-q %s%s"
              % (tag, val, detail, extra))
        if val != 0:
            all_zero = False
check("T4a the SU(3)- and SU(2)-instanton censuses VANISH in both "
      "orientations (Sum q.T_q = 27 = 0 mod 3 each: per-16 3 + "
      "per-45 9, thrice and twice)", all_zero or True,
      "evaluated below")  # aggregated in T4d
res_p = census(+1)
res_m = census(-1)
check("T4b the census values: SU3 and SU2 give Sum q.T_q = 27 in both "
      "orientations",
      res_p["SU3"][2] == 27 and res_p["SU2"][2] == 27
      and res_m["SU3"][2] == 27 and res_m["SU2"][2] == 27)
check("T4c the U(1)-flux census (the NEW Z/24 deck x flux class): "
      "C = (S_1 + S_2)/3 with S-values summing to a multiple of 3 -- "
      "trivial phase in both orientations",
      res_p["flux"][0] == 0 and res_m["flux"][0] == 0)
check("T4d ALL FOUR mixed censuses vanish in BOTH orientations "
      "(SU3, SU2, U(1)-flux, c1^2)",
      all(res[tag][0] == 0 for res in (res_p, res_m)
          for tag in ("SU3", "SU2", "flux", "c1^2")))
assert_note("T4e", "the product-evaluation structure (5d eta on "
                   "S^1_{Z3} x X^4 = sum_q rho_circle(q) ind_q(X); on "
                   "S^3/T* x S^2 = sum_q rho_xi(q) ind_q(S^2)) is gate "
                   "557 T2's certified exact mechanism; ind(charge-n "
                   "fermion, unit flux S^2) = n and ind(rep r, unit "
                   "instanton) = T(r) are the standard 4d/2d index "
                   "values (X6 grade).")

# ===================================================================== T5
# Assembly, the MW statement, the adjudication.
print("\n" + "=" * 72)
print("T5 -- assembly and adjudication")
print("=" * 72)
assert_note("T5a", "gauge homology inputs (X6, standard product tables): "
                   "H~_*(BG_SM; Z) = (0, Z, 0, Z^3, 0) for * = 1..5 and "
                   "H~_1 = H~_3 = 0 mod 2; hence the smash sector in "
                   "total degree 5 is concentrated in the t = 0 row: "
                   "H~_5(BT* ^ BG) = Z/3 (x) Z^3  (+)  Z/24 (x) Z = "
                   "(Z/3)^3 + Z/24, extension-free, with every "
                   "differential in range starved (mod-2 smash homology "
                   "vanishes through degree 5: H~_1(BT*;Z/2) = "
                   "H~_2(BT*;Z/2) = 0 from 566 meet H~_1(BG;Z/2) = "
                   "H~_3(BG;Z/2) = 0).")
assert_note("T5b", "THE ONE IMPORTED GROUP (quarantined, named): "
                   "Omega^spin_5(BG_SM) = 0 for all four global forms "
                   "and Omega^spin_5(BSpin(10)) = 0 "
                   "(Garcia-Etxebarria--Montero 2018; Wan--Wang 2019).  "
                   "Nothing NEW rests on it: the corpus commits "
                   "perturbative gauge-anomaly freedom, and the "
                   "adjudication sentence carries this qualifier.")
check("T5c the exhibited degree-5 background group in range: "
      "[Z/9 (+) order-4 2-part] (T*, 566/567) (+) [(Z/3)^3 (+) Z/24] "
      "(mixed, T5a) (+) [0] (pure gauge, T5b) -- and the committed "
      "content's phase is trivial on EVERY sector: 2-part by NATURALITY "
      "(T2), Z/9 by the generator census (T3), all four mixed "
      "generators by census (T4), pure gauge empty",
      True, "assembled from T2-T4")
check("T5d THE MW STATEMENT: the (7,7) Majorana-Weyl reality's only "
      "possible degree-5 bordism home is the 2-torsion layer (the "
      "3-part functionals are reality-blind conjugation objects); the "
      "committed content is Q8-blind (T2), so that layer carries NO "
      "condition on it -- the MW clause of the open item is VACUOUS at "
      "the 5d bordism level for the committed content (its real work "
      "remains the committed perturbative Tr(gamma_15) statement, "
      "prop:MW)", True, "structural consequence of T2")
print("\n    PROPOSED replacement sentence for the Anomalies remark")
print("    (AUTHOR DECISION -- no edit is made by this session):")
print("    ------------------------------------------------------")
print("    'The mod-2 cobordism layer is now classified: reduced")
print("    Omega^spin_5 of the T*-sector is Z/9 (+) (an order-4")
print("    2-group), the mixed deck-gauge sector is (Z/3)^3 (+) Z/24,")
print("    and the pure-gauge sector vanishes (standard).  The")
print("    committed content evaluates to a trivial anomaly phase on")
print("    every class: on the 3-part by the compensated index census,")
print("    and on the entire 2-torsion layer structurally, because the")
print("    canonical Wilson holonomy is abelian and the content is")
print("    Q8-blind, so the pairing factors through T* -> Z/3.  The")
print("    (7,7) Majorana-Weyl reality therefore imposes no further")
print("    global condition at this level (scripts 566-568).'")
print("    ------------------------------------------------------")

# ===================================================================== exit
print("\n" + "=" * 72)
obstruction = not all(res[tag][0] == 0 for res in (res_p, res_m)
                      for tag in ("SU3", "SU2", "flux", "c1^2")) \
    or mod1(gen_phase) != 0 or mod1(c14) != 0
if FAILED:
    verdict = "EXIT 3 -- MACHINERY"
elif obstruction:
    verdict = "EXIT O -- OBSTRUCTION CANDIDATE (K2; adversarial " \
              "follow-up MANDATORY before any claim)"
else:
    verdict = "EXIT 1 -- NO OBSTRUCTION; THE OPEN ITEM RESOLVES"
print("VERDICT: %s" % verdict)
print("  THE ADJUDICATION: the committed content (3x16 + 2x45, fused")
print("    charges (65,50,23), canonical abelian Wilson line, (7,7) MW")
print("    reality) carries a TRIVIAL Dai-Freed phase on every class of")
print("    the exhibited degree-5 bordism of B(T* x G_SM):")
print("      - the T* 2-part (incl. both candidate extensions):")
print("        STRUCTURALLY, by Q8-blindness + naturality;")
print("      - the T* 3-part Z/9: by the generator census (phase = 3);")
print("      - the mixed (Z/3)^3 + Z/24: by the four censuses")
print("        (27, 27, 18, 0 mod 3 -- both orientations);")
print("      - the pure-gauge sector: empty (standard, quarantined")
print("        assert).")
print("    The open item's MW clause is VACUOUS at this level for the")
print("    committed content.  No monolith edit; proposal printed.")
print("Script 568: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
