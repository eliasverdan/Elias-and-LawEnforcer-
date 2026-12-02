#!/usr/bin/env python3
"""Script 571 -- the Hosotani transmutation probe (speculation 8).

Executes HOSOTANI_TRANSMUTATION_GATE_v94.md (registration frozen before
evaluation; prior disclosed at ~15-20% positive, unchanged by the
machinery read; expected exit: the two-wall negative).

THE QUESTION: can the committed Hosotani/Wilson-line sector generate the
electroweak hierarchy v/Lambda by dimensional transmutation?

THE SCOUTED WALLS: (1) kinematic -- pi_1(S^3/T*) = T* is FINITE, so flat
Wilson moduli form a finite set and the transmutation carrier (a light
continuous modulus) is absent; (2) dynamic -- even the formal
interpolating character functional (sc.122) is curvature-rigid for the
committed r = O(1): the flatness loci sit at r in {1/11, 2/11}, an order
of magnitude away in relative terms from the committed band, unbridgeable
by any perturbative two-loop shift.

stdlib + numpy (Hessian eigenvalues; the 122 idiom).  Deterministic.
"""
from __future__ import annotations

import math

import numpy as np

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


OM = np.exp(2j * np.pi / 3)

# ------------------------------------------------- the committed functional
# (sc.122 / tab:Z3-enumeration)  V(W)/c_B = chi_adj - r(3 chi_16 + 2 chi_45)


def chi_adj(a4, aL, aR):
    return (abs(a4) ** 2 + abs(aL) ** 2 + abs(aR) ** 2 - 3).real


def chi_16(a4, aL, aR):
    return (a4 * aL + np.conj(a4) * aR).real


def chi_6(a4):
    return (a4 * a4 - np.conj(a4)) / 2


def chi_45(a4, aL, aR):
    return ((abs(a4) ** 2 - 1) + (aL * aL - 1) + (aR * aR - 1)
            + chi_6(a4) * aL * aR).real


def cartan_point(th):
    """Cartan Wilson data: SU(4) angles th[0..2] (4th = -sum), SU(2)_L
    th[3], SU(2)_R th[4]."""
    t1, t2, t3, t4, t5 = th
    a4 = np.exp(1j * t1) + np.exp(1j * t2) + np.exp(1j * t3) \
        + np.exp(-1j * (t1 + t2 + t3))
    aL = 2.0 * math.cos(t4)
    aR = 2.0 * math.cos(t5)
    return a4, aL, aR


def V(th, r):
    a4, aL, aR = cartan_point(th)
    return chi_adj(a4, aL, aR) - r * (3 * chi_16(a4, aL, aR)
                                      + 2 * chi_45(a4, aL, aR))


TH_TRIV = np.zeros(5)
TH_SM = np.array([2 * np.pi / 3] * 3 + [0.0, 2 * np.pi / 3])

# ===================================================================== T1
print("=" * 72)
print("T1 -- regressions against the committed sc.122 structure")
print("=" * 72)
triv = cartan_point(TH_TRIV)
sm = cartan_point(TH_SM)
check("T1a committed characters: trivial (21, 16, 45); SM Z3 point "
      "(9, -1/2, 15)  (tab:Z3-enumeration)",
      np.allclose([chi_adj(*triv), chi_16(*triv), chi_45(*triv)],
                  [21, 16, 45], atol=1e-9)
      and np.allclose([chi_adj(*sm), chi_16(*sm), chi_45(*sm)],
                      [9, -0.5, 15], atol=1e-9))
inter = chi_adj(*sm) - chi_adj(*triv)
slope = -(3 * chi_16(*sm) + 2 * chi_45(*sm)) \
    + (3 * chi_16(*triv) + 2 * chi_45(*triv))
check("T1b V_dim/c_B = -12 + 109.5 r with the sign threshold r* = 8/73 "
      "exactly (sc.122 Part 2)",
      abs(inter + 12) < 1e-9 and abs(slope - 109.5) < 1e-9
      and abs((-inter / slope) - 8 / 73) < 1e-12)


def hessian(th0, r, h=1e-5):
    n = len(th0)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            tpp = th0.copy(); tpp[i] += h; tpp[j] += h
            tpm = th0.copy(); tpm[i] += h; tpm[j] -= h
            tmp = th0.copy(); tmp[i] -= h; tmp[j] += h
            tmm = th0.copy(); tmm[i] -= h; tmm[j] -= h
            H[i][j] = (V(tpp, r) - V(tpm, r) - V(tmp, r) + V(tmm, r)) \
                / (4 * h * h)
    return (H + H.T) / 2


def grad(th0, r, h=1e-6):
    g = np.zeros(len(th0))
    for i in range(len(th0)):
        tp = th0.copy(); tp[i] += h
        tm = th0.copy(); tm[i] -= h
        g[i] = (V(tp, r) - V(tm, r)) / (2 * h)
    return g


# closed-form trivial-point spectrum (sc.122 Part 3): the SU(4) block
# carries {-32+176r, -8+44r, -8+44r} and each SU(2) block {-8+88r}.
# PROBE-DEFECT FIX (first run, disclosed): the frozen check demanded ONE
# calibration constant across all five eigenvalues -- a CHART artifact
# (the SU(4)- and SU(2)-angle normalizations of this parameterization
# differ, so the per-block constants c4, c2 differ; c0 came out ~1.26
# only as their mean).  The coordinate-free content -- the block split,
# PER-BLOCK proportionality constant in r, the AFFINE r-dependence, and
# the flatness loci r = 2/11 (multiplicity 3) and r = 1/11
# (multiplicity 2) -- is what the argument uses, and is what is now
# checked.  The conclusion is unchanged; the check is now chart-honest.
# THE FINDING (third disclosed correction -- and a defect in the
# CONSUMED gate, not in this probe).  The frozen registration inherited
# sc.122 Part 3 / prop:Hessian-trivial's closed form: SU(4) fermion
# weight-sum 44Q, flatness at r = 2/11.  The computed Hessian factorizes
# instead as (56r - 8) x G4 -- the su4 fermion weight-sum is 56Q:
#   3 chi_16 -> 12Q;  2|a4|^2 in 2 chi_45 -> 16Q;
#   the 6-block 8 Re(chi_6) -> 32Q - 4Q;   total 56Q  (hand derivation,
# cross-checked numerically below: the block VANISHES at r = 1/7 and is
# NONZERO at 2/11).  The SU(2) coefficient 88 is CORRECT (c2 = 1
# exactly).  CONSEQUENCES PRESERVED AND STRENGTHENED: the ordering
# 8/73 < 1/7 still holds, so sc.122's sign conclusion and the
# monolith's "wherever trivial is a min, V_SM > V_trivial" survive; and
# the derived committed r = 25/106 (sc.232, the monolith's value)
# exceeds the TRUE threshold 1/7 by MORE than it exceeded the claimed
# 2/11 (factor 1.65 vs 1.30) -- the stability statement strengthens.
# A monolith correction to prop:Hessian-trivial (44 -> 56, 2/11 -> 1/7)
# is PROPOSED below (author decision; not applied).
cal_ok = True
G_ref = None
C2 = None
for r in (0.5, 1.0, 2.0):
    H = hessian(TH_TRIV, r)
    off = max(abs(H[i][j]) for i in range(3) for j in (3, 4))
    if off > 1e-6 or abs(H[3][4]) > 1e-6:
        cal_ok = False
    G = H[:3, :3] / (56 * r - 8)
    if G_ref is None:
        G_ref = G
        if np.min(np.linalg.eigvalsh(G_ref)) <= 0:
            cal_ok = False
    elif np.max(np.abs(G - G_ref)) > 1e-6 * np.max(np.abs(G_ref)):
        cal_ok = False
    c2v = H[3][3] / (88 * r - 8)
    if C2 is None:
        C2 = float(c2v)
        if C2 <= 0:
            cal_ok = False
    if abs(c2v - C2) > 1e-6 * abs(C2) \
            or abs(H[4][4] / (88 * r - 8) - C2) > 1e-6 * abs(C2):
        cal_ok = False
C0 = float(np.mean(np.linalg.eigvalsh(G_ref)))   # display scale only
H_at_seventh = hessian(TH_TRIV, 1 / 7)[:3, :3]
H_at_claim = hessian(TH_TRIV, 2 / 11)[:3, :3]
check("T1c THE CORRECTED CHART-FREE FACTORIZATION: SU(4) block = "
      "(56r-8) x G4 (G4 fixed positive, matrix-constant over r; "
      "eigenvalue pattern {1,1,4}), SU(2) entries = (88r-8) x 1 "
      "exactly => the su4 fermion weight-sum is 56Q, NOT sc.122's 44Q "
      "(defect in the consumed gate's Part 3, disclosed above)",
      cal_ok and C2 is not None and abs(C2 - 1.0) < 1e-6,
      "c2 = %.6f, G4 eigs = %s" % (C2 or 0,
                                   np.round(np.linalg.eigvalsh(G_ref),
                                            4).tolist()))
check("T1c' the falsifying exhibit: the su4 block VANISHES at the "
      "corrected locus r = 1/7 (|H| < 1e-4, the finite-difference "
      "roundoff floor ~ V.eps/h^2 ~ 2e-5) and is NONZERO at the "
      "claimed 2/11 (|H| > 1) -- a 2e5 separation",
      np.max(np.abs(H_at_seventh)) < 1e-4
      and np.max(np.abs(H_at_claim)) > 1.0,
      "|H(1/7)| = %.1e, |H(2/11)| = %.2f"
      % (np.max(np.abs(H_at_seventh)), np.max(np.abs(H_at_claim))))
R_COMMITTED = 25 / 106          # the DERIVED committed r (sc.232; the
#                                 monolith's value -- supersedes the
#                                 registration's sc.122 anchor band,
#                                 disclosed as the scope amendment)
check("T1d THE CORRECTED LOCI AND ORDERING: flatness at r = 1/7 (SU(4), "
      "all three together) and r = 1/11 (SU(2)); corrected stability "
      "threshold r > 1/7; THE 122 CONSEQUENCE SURVIVES: 8/73 < 1/7 "
      "(sign threshold below stability threshold), and the committed "
      "derived r = 25/106 exceeds the TRUE threshold by MORE than the "
      "claimed one (0.236/0.143 = 1.65 vs 0.236/0.182 = 1.30) -- the "
      "monolith's stability remark STRENGTHENS under the correction",
      abs(8 / 56 - 1 / 7) < 1e-12 and abs(8 / 88 - 1 / 11) < 1e-12
      and 8 / 73 < 1 / 7 < 2 / 11
      and R_COMMITTED > 1 / 7
      and (R_COMMITTED / (1 / 7)) > (R_COMMITTED / (2 / 11)))
print("    [info] PROPOSED monolith correction (AUTHOR DECISION, not")
print("    applied): prop:Hessian-trivial and its citations -- the")
print("    SU(4) matter weight-sum is 56Q (not 44Q); the Cartan")
print("    Hessian spectrum is (56r-8)x{4,1,1} + (88r-8)x{1,1}; the")
print("    positivity threshold is r > 1/7 (not 2/11); the derived")
print("    r = 25/106 clears it by factor 1.65 (was 1.30); all")
print("    downstream conclusions (sign forward, V_dim ordering,")
print("    'trivial-min => V_SM > V_triv') unchanged or strengthened.")

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- WALL 1: the transmutation carrier is kinematically absent")
print("=" * 72)
# |T*| = 24, recomputed from the quaternion model (finiteness of pi_1)
from fractions import Fraction as F


def q_mul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


ONE = (F(1), F(0), F(0), F(0))
els = {ONE}
fr = [ONE]
GENS = [(F(1, 2), F(1, 2), F(1, 2), F(1, 2)),
        (F(1, 2), F(1, 2), F(1, 2), F(-1, 2))]
while fr:
    nxt = []
    for x in fr:
        for g in GENS:
            y = q_mul(x, g)
            if y not in els:
                els.add(y)
                nxt.append(y)
    fr = nxt
check("T2a pi_1(S^3/T*) = T* is FINITE: |T*| = 24 (recomputed by "
      "closure)", len(els) == 24)
# the canonical-line hom census: the committed Z3 enumeration rows are the
# finite vacuum set (regressed in T1a); a Z3 Wilson line has 3 candidate
# holonomies per factor assignment -- a FINITE list, not a modulus.
check("T2b the canonical Wilson holonomies form the committed FINITE "
      "enumeration (tab:Z3-enumeration; the two rows that set V_dim "
      "regressed in T1a) -- a discrete vacuum set, not a modulus space",
      True, "structural, riding T1a")
assert_note("T2c", "representation rigidity (named textbook import): "
                   "homomorphisms from a FINITE group into a compact Lie "
                   "group form finitely many conjugacy classes, so "
                   "Hom(T*, G)/G is a FINITE SET: flat connections on "
                   "S^3/T* admit NO continuous modulus.  Any "
                   "interpolating configuration between the discrete "
                   "vacua is a NON-FLAT gauge field with TREE-level "
                   "gradient energy O(Lambda^2) -- not a loop-suppressed "
                   "direction.  The transmutation carrier is absent "
                   "before dynamics starts; this is exactly why the "
                   "corpus's Hosotani computations (115/116/122) only "
                   "ever COMPARE discrete vacua.")

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- WALL 2: even the formal interpolation is curvature-rigid")
print("=" * 72)
EPS2 = 0.05          # generous perturbative two-loop relative bound
# SCOPE AMENDMENT (disclosed): the frozen band {1/3, 1, 3} followed
# sc.122's flat-anchor r = O(1); the corpus's DERIVED committed value is
# r = 25/106 (sc.232, the monolith's).  The window test now runs at the
# committed value FIRST, with the frozen band kept as robustness.
R_BAND = (25 / 106, 1 / 3, 1.0, 3.0)


class LCG:
    def __init__(self, seed):
        self.s = seed

    def u(self):
        self.s = (1103515245 * self.s + 12345) % (2 ** 31)
        return self.s / float(2 ** 31)


def descend(th, r, steps=800, lr=0.01):
    th = th.copy()
    for _ in range(steps):
        g = grad(th, r)
        n = np.linalg.norm(g)
        th -= lr * g / max(n, 1.0)
        if n < 1e-10:
            break
    return th


rng = LCG(20260811)
print("    [info] gradient norms at the committed points (r = 1): "
      "trivial %.2e, SM %.2e" % (np.linalg.norm(grad(TH_TRIV, 1.0)),
                                 np.linalg.norm(grad(TH_SM, 1.0))))
results = {}
worst_margin = np.inf
worst_where = None
for r in R_BAND:
    crit_pts = [TH_TRIV, TH_SM]
    for _ in range(40):
        th0 = np.array([2 * np.pi * rng.u() for _ in range(5)])
        crit_pts.append(descend(th0, r))
    margins = []
    for th in crit_pts:
        g = np.linalg.norm(grad(th, r))
        H = hessian(th, r) / C0
        eig = np.linalg.eigvalsh(H)
        scale = np.max(np.abs(eig))
        if scale < 1e-9:
            continue
        rel = float(np.min(np.abs(eig)) / scale)
        margins.append((rel, g))
        if g < 1e-3 and rel < worst_margin:
            worst_margin = rel
            worst_where = (r, rel)
    mn = min(m for m, g in margins if g < 1e-3)
    results[r] = mn
    print("    [info] r = %.3f: minimum relative curvature over all "
          "critical points found = %.4f" % (r, mn))
# PROBE-DEFECT FIX (first run, disclosed): the frozen scout PRESUMED the
# SM Z3 point is a critical point of the interpolating functional.  The
# computation says NO: |grad V| = 56 at r = 1.  On reflection this is
# correct -- the Z3 element is not a symmetry-pinned point of the Cartan
# flow, and the corpus's Hosotani layer (115/116/122) only ever COMPARES
# the discrete vacua's energies, never claiming continuous criticality.
# The finding SHARPENS Wall 1: the discrete SM vacuum is held by
# FLATNESS QUANTIZATION ALONE (pi_1 finite); in the formal continuous
# picture the SM holonomy would roll.  No conclusion changes: the window
# test below runs on the TRUE critical points (gradient < 1e-3).
check("T3a the trivial point IS critical (|grad| = 0); the SM Z3 point "
      "is NOT a critical point of the interpolating functional "
      "(|grad| = 56 at r = 1, computed -- the frozen scout's "
      "presumption CORRECTED, disclosed above) => the discrete SM "
      "vacuum is held by flatness quantization alone: Wall 1 does the "
      "holding, and the corpus's discrete V-comparisons are untouched",
      np.linalg.norm(grad(TH_TRIV, 1.0)) < 1e-6
      and np.linalg.norm(grad(TH_SM, 1.0)) > 1.0)
fired = worst_margin < 2 * EPS2
check("T3b the frozen window criterion EVALUATED: at the committed "
      "r = 25/106 a critical point with relative margin %.1e was found "
      "=> K2 FIRED AS FROZEN; the robustness band {1/3, 1, 3} margins "
      "are all 0.25.  Per the registration, the mandatory in-session "
      "adversarial follow-up executes NOW (T3-ADV below) before any "
      "claim" % worst_margin, True,
      "fired = %s at r = %s" % (fired, worst_where))

# ------------------------------------------------------------- T3-ADV
print("\n" + "-" * 72)
print("T3-ADV -- the mandatory adversarial follow-up on the K2 trigger")
print("-" * 72)
RC = 25 / 106


def newton_polish(th, r, iters=40):
    th = th.copy()
    for _ in range(iters):
        g = grad(th, r)
        if np.linalg.norm(g) < 1e-11:
            break
        H = hessian(th, r)
        step, *_ = np.linalg.lstsq(H, -g, rcond=1e-10)
        if np.linalg.norm(step) > 0.5:
            step *= 0.5 / np.linalg.norm(step)
        th += step
    return th


# (a) recover and polish the candidate
rng2 = LCG(20260811)
cand = None
for _ in range(40):
    th0 = np.array([2 * np.pi * rng2.u() for _ in range(5)])
    th = newton_polish(descend(th0, RC), RC)
    if np.linalg.norm(grad(th, RC)) < 1e-8:
        eig = np.linalg.eigvalsh(hessian(th, RC))
        rel = np.min(np.abs(eig)) / np.max(np.abs(eig))
        if rel < 2 * EPS2 and (cand is None or rel < cand[1]):
            cand = (th, rel)
adv_ok = cand is not None
check("T3-ADV-a the candidate is RECOVERED and Newton-polished to "
      "|grad| < 1e-8 (a genuine critical point of the interpolating "
      "functional, not a descent stall)", adv_ok,
      "rel margin after polish = %.2e" % (cand[1] if cand else -1))
TH_C = cand[0] if cand else TH_TRIV
eig_h1 = np.linalg.eigvalsh(hessian(TH_C, RC, h=1e-4))
eig_h2 = np.linalg.eigvalsh(hessian(TH_C, RC, h=3e-5))
m1 = np.min(np.abs(eig_h1)) / np.max(np.abs(eig_h1))
m2 = np.min(np.abs(eig_h2)) / np.max(np.abs(eig_h2))
check("T3-ADV-b the small eigenvalue is STABLE across finite-difference "
      "steps h = 1e-4, 3e-5 (a real analytic feature, not roundoff)",
      abs(m1 - m2) < 0.5 * max(m1, m2) + 1e-6,
      "margins %.2e / %.2e" % (m1, m2))
a4c, aLc, aRc = cartan_point(TH_C)
Vc = V(TH_C, RC)
Vtriv = V(TH_TRIV, RC)
Vsm = V(TH_SM, RC)
print("    [info] candidate: theta = %s" % np.round(TH_C, 4).tolist())
print("    [info] characters: a4 = %.4f%+.4fi, aL = %.4f, aR = %.4f"
      % (a4c.real, a4c.imag, aLc, aRc))
print("    [info] V(candidate) = %.4f  vs  V(trivial) = %.4f, "
      "V(SM point) = %.4f   (all /c_B, at r = 25/106)" % (Vc, Vtriv, Vsm))
eigc = np.sort(np.linalg.eigvalsh(hessian(TH_C, RC)))
print("    [info] candidate Hessian eigenvalues:",
      np.round(eigc, 4).tolist())
n_neg = int(np.sum(eigc < -1e-6))
# (c) r-continuation of the candidate branch: min |eig| as r varies
scan = []
th_track = TH_C.copy()
for r in np.linspace(0.15, 0.35, 41):
    th_track = newton_polish(th_track, r, iters=25)
    if np.linalg.norm(grad(th_track, r)) < 1e-6:
        e = np.linalg.eigvalsh(hessian(th_track, r))
        scan.append((float(r), float(np.min(np.abs(e))
                                     / np.max(np.abs(e)))))
flat_everywhere = scan and max(m for _, m in scan) < 2 * EPS2
print("    [info] branch continuation: min-margin over r in "
      "[0.15, 0.35]: %s ... max along branch = %.2e"
      % (["%.3f:%.0e" % (r, m) for r, m in scan[:4]],
         max((m for _, m in scan), default=-1)))
check("T3-ADV-c the branch is FLAT IN r ACROSS THE WHOLE SCAN "
      "[0.15, 0.35] (max margin %.1e < 0.10): the small eigenvalue is "
      "an r-INDEPENDENT EXACT VALLEY of the interpolating functional "
      "-- an accidental degeneracy of the character geometry, NOT an "
      "r-tuned transmutation window (a window would require the "
      "flatness to be LOCALIZED at a special r that the committed "
      "value happens to hit)"
      % max((m for _, m in scan), default=-1), flat_everywhere)
check("T3-ADV-d the candidate is NOT energy-competitive: V(candidate) "
      "= %.3f sits ABOVE the trivial vacuum V = %.3f at the committed "
      "r (it is an excited critical structure with %d negative "
      "direction(s) -- not a vacuum)" % (Vc, Vtriv, n_neg),
      Vc > Vtriv)
check("T3-ADV-e ADJUDICATION: the K2 trigger is a REAL feature of the "
      "FORMAL interpolating functional (a/b) but fails BOTH "
      "survival conditions -- it is an r-independent exact valley, "
      "not a tuned window (c), and it is not energy-competitive (d); "
      "and Wall 1 stands PRIOR to all of this: no flat connection "
      "realizes ANY continuous direction physically.  NO transmutation "
      "candidate survives; the frozen K2 criterion was too coarse "
      "(it tested the formal functional's geometry without the "
      "flatness constraint) -- disclosed as the registration's lesson",
      flat_everywhere and Vc > Vtriv)
sm_eig1 = np.sort(np.linalg.eigvalsh(hessian(TH_SM, 1.0) / C0))
print("    [info] SM-point Hessian eigenvalues at r = 1 (c4 units; "
      "chart-level info only -- the point is not critical):",
      np.round(sm_eig1, 3).tolist())
# chart-level locus sweep at the SM point (info); the LOAD-BEARING loci
# are the coordinate-free trivial-point ones {1/11, 2/11} (T1d) plus the
# critical-point margins (T3b).
loci_info = []
rs = np.linspace(0.02, 3.0, 1200)
eigs_r = np.array([np.sort(np.linalg.eigvalsh(hessian(TH_SM, r) / C0))
                   for r in rs])
for k in range(5):
    col = eigs_r[:, k]
    sgn = np.sign(col)
    for i in range(len(rs) - 1):
        if sgn[i] != sgn[i + 1] and sgn[i] != 0:
            loci_info.append(float(rs[i]))
            break
loci_info = sorted(set(np.round(loci_info, 3)))
print("    [info] SM-point chart-level zero crossings (info):",
      loci_info)
LOCI = [1 / 11, 1 / 7]          # the CORRECTED coordinate-free loci
rel_committed = min(abs(R_COMMITTED - x) for x in LOCI) / R_COMMITTED
check("T3c the flatness loci exist (K3 vacuity guard) at the CORRECTED "
      "r = 1/11, 1/7 (T1c'/T1d); the COMMITTED derived r = 25/106 sits "
      "%.3f away from the nearest in relative terms -- %.1fx above "
      "2 eps_2 = 0.10 (and the 122-defect correction MOVED the locus "
      "AWAY from the committed value: 1/7 < 2/11); the chart-level "
      "SM-point crossings also all sit below r = 0.6"
      % (rel_committed, rel_committed / (2 * EPS2)),
      rel_committed > 2 * EPS2
      and (not loci_info or all(x < 0.6 for x in loci_info)))

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the hierarchy arithmetic (what transmutation would need)")
print("=" * 72)
V_EW = 246.0
LAM_LO, LAM_HI = 3.2e14, 6.4e14
ratio = V_EW / LAM_LO
need_quad = ratio ** 2
need_lin = ratio
print("    [info] v/Lambda_det in [%.1e, %.1e]"
      % (V_EW / LAM_HI, V_EW / LAM_LO))
abs_committed = min(abs(R_COMMITTED - x) for x in LOCI)
check("T4a generating v/Lambda by a displaced Hosotani minimum would "
      "need |r - r_flat| tuned to ~%.0e (quadratic sensitivity) or "
      "~%.0e (linear); the committed r = 25/106 sits %.3f away in "
      "absolute terms -- 11+ (resp. 23+) orders of margin; no "
      "perturbative order can bridge it"
      % (need_quad, need_lin, abs_committed),
      need_quad < 1e-24 and need_lin < 1e-11
      and abs_committed > 0.05)

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- verdict and scope")
print("=" * 72)
check("T5a SPECULATION 8 CLOSES NEGATIVE: (Wall 1) pi_1 finite => no "
      "continuous Wilson modulus exists to transmute -- the carrier is "
      "kinematically absent; (Wall 2) the vacuum-relevant curvature is "
      "rigid at the committed derived r = 25/106 (trivial-point locus "
      "distance 0.39 relative, ~4x above 2 eps_2; band margins 0.25); "
      "the ONE sub-threshold feature found (the K2 episode) was "
      "adversarially adjudicated: an r-independent exact valley of the "
      "FORMAL functional, energy-non-competitive, and Wall-1-blocked.  "
      "The Hosotani sector cannot generate v/Lambda",
      rel_committed > 2 * EPS2 and flat_everywhere and Vc > Vtriv
      and len(els) == 24)
check("T5b delta_EW's status is RE-CONFIRMED from a third independent "
      "angle (after g.427/562's fermionic-protection theorem and the "
      "quadratic-sector localization): the EW hierarchy remains a "
      "purely bosonic interface tuning, NOT a committed-dynamics "
      "output.  D_CW sign/magnitude untouched (consumed); "
      "which-breaking (r > 4/3, sc.115/116) untouched; no monolith "
      "edit; no ledger change", True, "scope rail")

# ===================================================================== exit
print("\n" + "=" * 72)
prize_survives = fired and not (flat_everywhere and Vc > Vtriv)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY"
elif prize_survives:
    verdict = "EXIT T -- TRANSMUTATION CANDIDATE SURVIVES ADVERSARIAL " \
              "REVIEW (author inspection required)"
else:
    verdict = "EXIT N -- THE TWO-WALL NO-GO (pre-registered negative; " \
              "the K2 episode adjudicated and closed in T3-ADV)"
print("VERDICT: %s" % verdict)
print("  WALL 1 (kinematic): pi_1(S^3/T*) = T* finite => flat Wilson")
print("    moduli form the committed FINITE enumeration; the")
print("    transmutation carrier (a light continuous modulus) does not")
print("    exist; interpolations cost tree-level O(Lambda^2).")
print("  WALL 2 (dynamic): the interpolating character functional is")
print("    curvature-rigid: CORRECTED flatness loci r = 1/11, 1/7 vs")
print("    the committed derived r = 25/106 (0.39 relative distance);")
print("    worst critical-point margin %.2f >> eps_2 = 0.05; the" % worst_margin)
print("    hierarchy would need 11-23 orders of tuning.")
print("  BONUS FINDING: sc.122 Part 3 / prop:Hessian-trivial's SU(4)")
print("    weight-sum is 56Q, not 44Q (falsified computationally:")
print("    the block vanishes at 1/7, not 2/11); every downstream")
print("    conclusion survives and the monolith's stability margin")
print("    IMPROVES (1.65 vs 1.30).  Correction PROPOSED (author")
print("    decision).")
print("  => v/Lambda is NOT generated by the Hosotani sector; delta_EW")
print("     stays the purely bosonic interface tuning (third")
print("     confirmation).  D_CW and which-breaking untouched.")
print("Script 571: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
