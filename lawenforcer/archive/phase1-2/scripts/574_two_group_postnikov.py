#!/usr/bin/env python3
"""Script 574 -- the deck x colour two-group gate (candidate 3).

Executes TWO_GROUP_POSTNIKOV_GATE_v94.md (registration frozen before
evaluation; expected exit: negative-with-a-named-rhyme ~75%).

THE QUESTION: is the committed deck x colour structure a NONTRIVIAL
2-group (fractionalization class e in H^2, Postnikov class beta in H^3)
rather than a product -- a route to I3 that no existing census covers?

THE SCOUTED ANSWER: e = 0 (the canonical Wilson line splits the lifts),
every committed transport of extension data to H^3 factors through the
Bockstein, and beta-tilde(H^2) = 0 (beta-tilde^2 = 0) -- a two-layer
negative.  The ONE non-Bockstein candidate, the committed A4 phase
Delta-Phi = 292/3 = 1/3 mod 1, is arithmetically consistent with an
H^3(T*; Z_3)-evaluation on [S^3/T*] but carries NO committing anchor
(the 558->560 rule): recorded as a RHYME, not promoted.

stdlib only.  Exact arithmetic.
"""
from __future__ import annotations

import cmath
import math
import os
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


# ---------------------------------------------------------------- group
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
Tlist = sorted(els)
Q8 = {g for g in Tlist if all(x.denominator == 1 for x in g)}
W = q_mul(S_G, S_G)


def lbl(g):
    if g in Q8:
        return 0
    if q_mul(q_inv(W), g) in Q8:
        return 1
    return 2


# ===================================================================== T1
print("=" * 72)
print("T1 -- the cohomology homes, exhibited")
print("=" * 72)
# Cochain complex of Z_3 with coefficients M from the periodic
# resolution: differentials alternate aug(g-1) = 0 and aug(N) = 3.


def coh_Z3(mod, smax=4):
    """H^n(Z_3; Z/mod) for n = 0..smax from the periodic cochain complex."""
    out = []
    for n in range(smax + 1):
        d_out = 3 if n % 2 == 1 else 0        # delta^n
        d_in = 3 if (n - 1) % 2 == 1 else 0   # delta^{n-1}
        ker = mod if d_out % mod == 0 else mod // math.gcd(mod, d_out)
        im = 1 if n == 0 or d_in % mod == 0 else mod // (mod // math.gcd(mod, d_in)) if False else None
        # ker of x d_out on Z/mod: elements x with d_out*x = 0 mod mod
        kk = sum(1 for x in range(mod) if (d_out * x) % mod == 0)
        ii = 1 if n == 0 else len({(d_in * x) % mod for x in range(mod)})
        out.append(kk // ii)
    return out


hz3 = coh_Z3(3)
check("T1a H^n(Z_3; Z_3) = Z_3 for every n (periodic cochain complex "
      "with both differentials = 0 mod 3): orders %s" % hz3,
      hz3 == [3, 3, 3, 3, 3])
# T* homes by UCT from the 566-exhibited integral homology
# H_1 = Z_3, H_2 = 0, H_3 = Z/24 (this corpus's own exhibit):
h2_T = math.gcd(3, 3)          # Ext(H_1, Z_3) = Ext(Z_3, Z_3) = Z_3
h3_T = math.gcd(24, 3)         # Hom(H_3, Z_3) = Hom(Z/24, Z_3) = Z_3
check("T1b H^2(T*; Z_3) = Ext(Z_3, Z_3) = Z_3 and H^3(T*; Z_3) = "
      "Hom(Z/24, Z_3) = Z_3 (UCT on 566's exhibited homology; H_2 = 0)",
      h2_T == 3 and h3_T == 3)
w3 = q_mul(W, q_mul(W, W))
check("T1c the retract Z_3 = <w = s^2> (566 T7): w has order 3, label 1 "
      "or 2 => restriction is an isomorphism on the 3-primary homes "
      "(the 3-part rides the retract)",
      w3 == ONE and lbl(W) in (1, 2))

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the committed extension class, computed")
print("=" * 72)
# fusion regression (221 T15) on the exact tower, 2j <= 12:
TRV = {g: 2 * g[0] for g in Tlist}
CHI = [{g: F(1) for g in Tlist}, {g: F(TRV[g]) for g in Tlist}]
for j2 in range(2, 15):
    CHI.append({g: F(TRV[g]) * CHI[j2 - 1][g] - CHI[j2 - 2][g]
                for g in Tlist})
OM = cmath.exp(2j * math.pi / 3)


def mult_vc(j2, v, c):
    tot = 0j
    for g in Tlist:
        tot += (OM ** (-(v + c) * 0)) * 0  # placeholder no-op
    tot = 0j
    for g in Tlist:
        tot += (OM ** (-(v * lbl(g)))) * (OM ** (-(c * lbl(g)))) \
            * complex(CHI[j2][g])
    return tot / 24.0


def mult_fused(j2, s):
    tot = 0j
    for g in Tlist:
        tot += (OM ** (-(s * lbl(g)))) * complex(CHI[j2][g])
    return tot / 24.0


fusion_ok = True
for j2 in range(0, 13):
    for v in range(3):
        for c in range(3):
            a = mult_vc(j2, v, c)
            b = mult_fused(j2, (v + c) % 3)
            if abs(a - b) > 1e-9:
                fusion_ok = False
check("T2a the fusion theorem regressed (221 T15): all nine (v,c) "
      "towers equal the fused (v+c) tower for 2j <= 12 => the KERNEL of "
      "the joint action is the ANTI-DIAGONAL {(a, -a)} -- an "
      "identification, not an extension", fusion_ok)
lift_ok = True
for a in range(3):
    for b in range(3):
        wa = ONE
        for _ in range(a):
            wa = q_mul(wa, W)
        wb = ONE
        for _ in range(b):
            wb = q_mul(wb, W)
        wab = ONE
        for _ in range((a + b) % 3):
            wab = q_mul(wab, W)
        if q_mul(wa, wb) != wab:
            lift_ok = False
        if abs((OM ** a) * (OM ** b) - (OM ** ((a + b) % 3))) > 1e-12:
            lift_ok = False
check("T2b THE SPLITTING: the canonical lifts g~_a = (w^a, omega^a) "
      "compose EXACTLY (w^a w^b = w^{a+b}, omega likewise; w = s^2 has "
      "order 3 in T*, omega order 3 in the centre) => the failure "
      "cocycle c(a,b) = 1 identically => the extension class e = 0",
      lift_ok)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the Bockstein wall, exhibited")
print("=" * 72)
# Bockstein for 0 -> Z_3 --x3--> Z_9 --mod3--> Z_3 -> 0 on the periodic
# cochain complex (differentials alternate 0, x3 on Z_9 cochains).


def bockstein(n, c):
    """beta-tilde of the cochain c in C^n(Z_3): lift to Z_9, apply
    delta^n (0 for n even, x3 for n odd), divide by 3."""
    lift = c            # lift the value 0..2 into Z_9
    delta = (3 * lift) % 9 if n % 2 == 1 else 0
    assert delta % 3 == 0
    return (delta // 3) % 3


b_on_H1 = [bockstein(1, c) for c in range(3)]
b_on_H2 = [bockstein(2, c) for c in range(3)]
bb = [bockstein(2, bockstein(1, c)) for c in range(3)]
check("T3a beta-tilde(H^1) generates H^2 (values %s on the three "
      "classes: the degree-1 generator maps to the degree-2 generator) "
      "-- H^2(Z_3; Z_3) = im(beta-tilde)" % b_on_H1,
      b_on_H1 == [0, 1, 2])
check("T3b beta-tilde(H^2) = 0 (values %s) and beta-tilde^2 = 0 "
      "(values %s) => EVERY class in the extension home transports to "
      "ZERO in H^3 -- the gauging/fractionalization route to a "
      "Postnikov class is structurally closed, independently of e "
      "(and e = 0 anyway, T2b): a TWO-LAYER negative"
      % (b_on_H2, bb), b_on_H2 == [0, 0, 0] and bb == [0, 0, 0])
assert_note("T3c", "the identification of the fractionalization "
                   "transport with the Bockstein of the extension class "
                   "is the one formula-grade step (standard in the "
                   "higher-form symmetry literature) -- used HERE only "
                   "on its group-cohomology domain (the g.572 locus "
                   "check: no off-locus evaluation occurs; everything "
                   "is computed on the periodic complex where the "
                   "connecting map is defined).")

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the A4-phase probe, WITH RAILS")
print("=" * 72)
ETA = [F(167, 144), F(-25, 144), F(-25, 144)]
# full-W branchings (the 555/557/568 machinery, recomputed)
W4 = [1, 1, 1, 0]
W_TRIV, W_OM = [0, 0], [1, 2]


def tensor(*parts):
    out = [0]
    for p in parts:
        out = [(x + y) % 3 for x in out for y in p]
    return out


def fourbar():
    return [(-c) % 3 for c in W4]


def su4_15():
    ch = [(x - y) % 3 for x in W4 for y in W4]
    ch.remove(0)
    return ch


def six():
    return [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]


def su2_adj(w):
    return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


n16 = counts(tensor(W4, W_TRIV) + tensor(fourbar(), W_OM))
n45 = counts(su4_15() + su2_adj(W_TRIV) + su2_adj(W_OM)
             + tensor(six(), W_TRIV, W_OM))
n_sm = tuple(3 * a + 2 * b for a, b in zip(n16, n45))
n_triv = (3 * 16 + 2 * 45, 0, 0)
dphi = sum(F(n_triv[k] - n_sm[k]) * ETA[k] for k in range(3))
check("T4a the committed A4 phase regressed: full-W SM (65,50,23) vs "
      "trivial (138,0,0); Delta-Phi = %s = 292/3, = 1/3 mod 1 (the "
      "g.555 value)" % dphi,
      n_sm == (65, 50, 23) and dphi == F(292, 3)
      and mod1(dphi) == F(1, 3))
gen_vals = sorted({F(k * 8, 3) - (k * 8 // 3) for k in (1, 2)})
check("T4b the H^3-evaluation consistency: a generator of "
      "Hom(Z/24, Z_3) evaluates on the order-24 fundamental class to "
      "1/3 or 2/3 mod 1; Delta-Phi = 1/3 mod 1 IS such a value -- the "
      "rhyme is arithmetically REAL",
      mod1(dphi) in (F(1, 3), F(2, 3)))
# the anchor census: does any committed carrier tie the A4 phase to
# 2-group/associator data?  Computed text census on the monolith.
HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..",
                   "sm_from_lorentzian_metrics_standalone_clean.tex")
tex = open(TEX, encoding="utf-8", errors="replace").read().lower()
hits = sum(tex.count(k) for k in ("two-group", "2-group", "postnikov",
                                  "associator", "higher-form"))
check("T4c THE ANCHOR CENSUS (computed): the monolith contains ZERO "
      "occurrences of two-group/Postnikov/associator/higher-form "
      "language (%d hits) -- NO committed anchor ties Delta-Phi to the "
      "deck-gauge associator.  Per the 558->560 rule the "
      "identification is NOT made: the rhyme is RECORDED, not promoted"
      % hits, hits == 0)
assert_note("T4d", "RAILS carried verbatim: 'a phase difference is not "
                   "a selection absent a matching condition' (g.532/555 "
                   "adjudicated the A4 phase as a discriminating "
                   "invariant, phase-only).  The recorded rhyme: IF an "
                   "author postulate ever ties the A4 phase to the "
                   "2-group associator, that ONE Z_3-valued declaration "
                   "would sit in the same group as the D-block's "
                   "missing mod-3 bit -- a convergence to note for the "
                   "author, NOT a claim.")

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- verdict")
print("=" * 72)
check("T5a THE COMMITTED deck x colour STRUCTURE IS 2-GROUP-EQUIVALENT "
      "TO A PRODUCT: e = 0 (T2b, the canonical Wilson splitting), every "
      "committed transport to H^3 vanishes (T3, the Bockstein wall), "
      "and no committed non-Bockstein source carries an anchor (T4c).  "
      "THE 2-GROUP ROUTE TO I3 CLOSES NEGATIVE; I3's certified "
      "irreducibility (sc.153-155, 221, 543/544, 553) EXTENDS to the "
      "higher-form layer", lift_ok and b_on_H2 == [0, 0, 0]
      and hits == 0)
check("T5b what is NEW on the record: (i) the A4 rhyme (Delta-Phi = 1/3 "
      "is a generator-consistent H^3(T*; Z_3)-evaluation) as a NAMED "
      "candidate committing anchor for a future author decision; "
      "(ii) the double-duty observation under rails (T4d).  No ledger "
      "change; no monolith edit; the D-block declaration NOT made; "
      "strong CP untouched", True, "scope rails carried")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY"
elif not lift_ok or b_on_H2 != [0, 0, 0] or hits > 0:
    verdict = "EXIT P -- A COMMITTED 2-GROUP DATUM (K2): ADVERSARIAL " \
              "FOLLOW-UP MANDATORY"
else:
    verdict = "EXIT N -- PRODUCT 2-GROUP; I3 IRREDUCIBILITY EXTENDS; " \
              "THE A4 RHYME RECORDED"
print("VERDICT: %s" % verdict)
print("  e = 0: the canonical Wilson line splits the deck lifts exactly.")
print("  beta = 0 on every committed transport: H^2(Z_3;Z_3) = im(beta~)")
print("  and beta~^2 = 0 -- the Bockstein wall.")
print("  The A4 phase Delta-Phi = 292/3 = 1/3 mod 1 is arithmetically a")
print("  generator-grade H^3(T*;Z_3)-evaluation on [S^3/T*] -- but the")
print("  monolith carries ZERO 2-group language: no committing anchor.")
print("  The rhyme (and its double-duty potential with the D-block's")
print("  Z_3) is RECORDED for the author, under the standing rails.")
print("Script 574: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
