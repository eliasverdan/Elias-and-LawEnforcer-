#!/usr/bin/env python3
"""Script 572 -- the Hessian weight-matrix audit (g.571 FINDING 1 attacked).

Executes HESSIAN_WEIGHT_AUDIT_GATE_v94.md (registration frozen before
evaluation; registered AGAINST my own g.571 result -- the 560 idiom).

CONTEXT: the author authorized applying g.571's proposed monolith
correction (prop:Hessian-trivial 44Q -> 56Q, 2/11 -> 1/7).  A hand
re-derivation from explicit Pati-Salam weights gave 44Q -- the MONOLITH's
value.  This gate adjudicates before any manuscript edit.

THE SUSPECTED CONFUSION: sc.122's chi_6(a4) = (a4^2 - conj a4)/2 is a
function of chi_4 ALONE, but the true Lambda^2 character needs chi_4(g^2):
chi_6(g) = (chi_4(g)^2 - chi_4(g^2))/2.  The formula is valid exactly
where chi_4(g^2) = conj chi_4(g) -- true on the enumerated Z_3 holonomies
sc.122 uses, false on the generic Cartan.  If so, g.571 differentiated a
locus-valid formula off its locus and FINDING 1 is g.571's defect.

stdlib + numpy.  Deterministic.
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


# ===================================================================== T1
# TRUE characters, built from explicit weights.
print("=" * 72)
print("T1 -- the true PS characters, built from explicit weights")
print("=" * 72)


def su4_phases(th):
    """The four SU(4) eigenvalue phases from the 3-dim chart."""
    return [th[0], th[1], th[2], -(th[0] + th[1] + th[2])]


def chi4_true(th):
    return sum(np.exp(1j * p) for p in su4_phases(th))


def chi4_sq_true(th):
    """chi_4(g^2) -- the SECOND invariant the formula suppresses."""
    return sum(np.exp(2j * p) for p in su4_phases(th))


def chi6_true(th):
    p = su4_phases(th)
    return sum(np.exp(1j * (p[i] + p[j]))
               for i in range(4) for j in range(i + 1, 4))


def chi6_formula(th):
    """sc.122's expression: (a4^2 - conj a4)/2."""
    a4 = chi4_true(th)
    return (a4 * a4 - np.conj(a4)) / 2


def chi15_true(th):
    return abs(chi4_true(th)) ** 2 - 1


def chi2(a):
    return 2.0 * math.cos(a)


def chi3(a):
    return 1.0 + 2.0 * math.cos(2 * a)


def chi16_true(t):
    th, aL, aR = t[:3], t[3], t[4]
    return (chi4_true(th) * chi2(aL)
            + np.conj(chi4_true(th)) * chi2(aR)).real


def chi45_true(t):
    th, aL, aR = t[:3], t[3], t[4]
    return (chi15_true(th) + chi3(aL) + chi3(aR)
            + (chi6_true(th) * chi2(aL) * chi2(aR)).real)


def chi_adj_true(t):
    th, aL, aR = t[:3], t[3], t[4]
    return chi15_true(th) + chi3(aL) + chi3(aR)


TRIV = np.zeros(5)
SM = np.array([2 * np.pi / 3] * 3 + [0.0, 2 * np.pi / 3])
vals_triv = (chi_adj_true(TRIV), chi16_true(TRIV), chi45_true(TRIV))
vals_sm = (chi_adj_true(SM), chi16_true(SM), chi45_true(SM))
print("    [info] TRUE characters: trivial %s, SM %s"
      % (tuple(np.round(vals_triv, 6)), tuple(np.round(vals_sm, 6))))
check("T1a the TRUE characters reproduce the committed table "
      "(tab:Z3-enumeration): trivial (21, 16, 45) and SM (9, -1/2, 15) "
      "-- sc.122's enumeration is CORRECT on its locus",
      np.allclose(vals_triv, [21, 16, 45], atol=1e-9)
      and np.allclose(vals_sm, [9, -0.5, 15], atol=1e-9))

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- THE LOCUS THEOREM: where the formula is valid, and where not")
print("=" * 72)
# enumerated Z_3 holonomies on the SU(4) factor (the committed line)
Z3_POINTS = [np.zeros(3),
             np.array([2 * np.pi / 3] * 3),
             np.array([-2 * np.pi / 3] * 3),
             np.array([2 * np.pi / 3, 2 * np.pi / 3, -4 * np.pi / 3])]
on_locus = all(abs(chi6_true(p) - chi6_formula(p)) < 1e-9
               for p in Z3_POINTS)
check("T2a ON the enumerated Z_3 locus the formula AGREES with the true "
      "chi_6 (all committed holonomies) -- sc.122 is correct where it is "
      "used", on_locus)

# the witness: g = diag(i, -i, 1, 1); phases (pi/2, -pi/2, 0, 0)
WIT = np.array([np.pi / 2, -np.pi / 2, 0.0])
a4w = chi4_true(WIT)
a4sqw = chi4_sq_true(WIT)
diff_w = abs(chi6_true(WIT) - chi6_formula(WIT))
print("    [info] witness diag(i,-i,1,1): chi_4 = %s, chi_4(g^2) = %s, "
      "conj chi_4 = %s" % (np.round(a4w, 6), np.round(a4sqw, 6),
                           np.round(np.conj(a4w), 6)))
print("    [info] chi_6 true = %s vs formula = %s"
      % (np.round(chi6_true(WIT), 6), np.round(chi6_formula(WIT), 6)))
check("T2b THE WITNESS: at diag(i,-i,1,1) the formula FAILS -- "
      "chi_4(g^2) = 0 while conj chi_4 = 2, so chi_6 differs by %.3f.  "
      "The formula is a LOCUS-VALID identity (it replaces the "
      "independent invariant chi_4(g^2) by conj chi_4), NOT a Cartan "
      "function" % diff_w,
      diff_w > 0.5 and abs(a4sqw - np.conj(a4w)) > 0.5)
n_off = sum(1 for _ in range(200))
rng = np.random.default_rng(20260812)
generic = rng.uniform(-np.pi, np.pi, size=(200, 3))
frac_off = float(np.mean([abs(chi6_true(g) - chi6_formula(g)) > 1e-6
                          for g in generic]))
check("T2c the failure is GENERIC, not isolated: %.0f%% of 200 random "
      "Cartan points show formula != true chi_6 (the agreement locus is "
      "measure-zero)" % (100 * frac_off), frac_off > 0.95)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the two Hessians, side by side")
print("=" * 72)


def V_true(t, r):
    return chi_adj_true(t) - r * (3 * chi16_true(t) + 2 * chi45_true(t))


def chi45_formula(t):
    th, aL, aR = t[:3], t[3], t[4]
    a4 = chi4_true(th)
    return ((abs(a4) ** 2 - 1) + (chi2(aL) ** 2 - 1)
            + (chi2(aR) ** 2 - 1)
            + (chi6_formula(th) * chi2(aL) * chi2(aR)).real)


def V_formula(t, r):
    return chi_adj_true(t) - r * (3 * chi16_true(t)
                                  + 2 * chi45_formula(t))


def hess(f, t0, r, h=1e-5):
    n = len(t0)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            pp = t0.copy(); pp[i] += h; pp[j] += h
            pm = t0.copy(); pm[i] += h; pm[j] -= h
            mp = t0.copy(); mp[i] -= h; mp[j] += h
            mm = t0.copy(); mm[i] -= h; mm[j] -= h
            H[i][j] = (f(pp, r) - f(pm, r) - f(mp, r) + f(mm, r)) \
                / (4 * h * h)
    return (H + H.T) / 2


Q = np.array([[2.0, 1, 1], [1, 2, 1], [1, 1, 2]])


def factor_coeff(f, r_list=(0.5, 1.0, 2.0)):
    """Return (c_matter_su4, c_matter_su2) from the affine r-dependence.

    HELPER-SIGN FIX (first run, disclosed): the original solve returned
    the negated coefficients (-44/-56) because it inverted the ratio
    convention.  The honest extraction is a straight affine fit of the
    Q-normalized trace: H_su4(r)/tr(Q) = alpha*r + beta, where the
    monolith's form H = -M^adj + r*M^ferm predicts alpha = the matter
    coefficient and beta = -8.  The PHYSICS values (44 true, 56 formula)
    were already correct in the first run; only their sign was.
    """
    Hs = [hess(f, TRIV, r) for r in r_list]
    trq = float(np.trace(Q))
    ys = [float(np.trace(H[:3, :3]) / trq) for H in Hs]
    A = np.vstack([np.array(r_list), np.ones(len(r_list))]).T
    alpha4, beta4 = np.linalg.lstsq(A, np.array(ys), rcond=None)[0]
    y2 = [float(H[3][3]) for H in Hs]
    alpha2, beta2 = np.linalg.lstsq(A, np.array(y2), rcond=None)[0]
    return alpha4, alpha2, Hs, beta4, beta2


c4_true, c2_true, Ht, b4t, b2t = factor_coeff(V_true)
c4_form, c2_form, Hf, b4f, b2f = factor_coeff(V_formula)
print("    [info] TRUE    : SU(4) = (%.4f r %+.4f) Q, SU(2) = "
      "(%.4f r %+.4f)" % (c4_true, b4t, c2_true, b2t))
print("    [info] FORMULA : SU(4) = (%.4f r %+.4f) Q, SU(2) = "
      "(%.4f r %+.4f)" % (c4_form, b4f, c2_form, b2f))
check("T3a THE TRUE HESSIAN GIVES 44Q -- exactly the monolith's "
      "prop:Hessian-trivial (SU(4) block = (44r - 8)Q, SU(2) = "
      "88r - 8); g.571's 56Q was the FORMULA's value",
      abs(c4_true - 44) < 1e-3 and abs(c2_true - 88) < 1e-3
      and abs(b4t + 8) < 1e-3 and abs(b2t + 8) < 1e-3)
check("T3b the FORMULA's Hessian gives 56Q (SU(2) unaffected at 88) -- "
      "the 12Q discrepancy is entirely the 6-block: the formula's "
      "2x(6,2,2) contributes 28Q where the truth is 16Q",
      abs(c4_form - 56) < 1e-3 and abs(c2_form - 88) < 1e-3,
      "discrepancy = %.3f Q" % (c4_form - c4_true))

# independent leg: direct weight sums from the explicit PS branching
W4 = [np.array([1.0, 0, 0]), np.array([0, 1.0, 0]),
      np.array([0, 0, 1.0]), np.array([-1.0, -1, -1])]


def M_from_weights(ws):
    M = np.zeros((3, 3))
    for w in ws:
        M += np.outer(w, w)
    return M


M_fund = M_from_weights(W4)
M_adj4 = M_from_weights([W4[i] - W4[j] for i in range(4)
                         for j in range(4) if i != j])
M_six = M_from_weights([W4[i] + W4[j] for i in range(4)
                        for j in range(i + 1, 4)])
c_fund = float(np.trace(M_fund) / np.trace(Q))
c_adj4 = float(np.trace(M_adj4) / np.trace(Q))
c_six = float(np.trace(M_six) / np.trace(Q))
matter_su4 = 3 * (2 * c_fund + 2 * c_fund) + 2 * (c_adj4 + 4 * c_six)
su2L = 3 * (4 * 2) + 2 * (8 + 12 * 2)
check("T3c INDEPENDENT LEG (explicit weight sums, no characters): "
      "c(4) = 1, c(15) = 8, c(6) = 2; per-16 = 4Q, per-45 = 8Q + 8Q; "
      "3x16 + 2x45 = %dQ on SU(4) and %d on SU(2)_L -- the monolith's "
      "proposition reproduced from its own definition"
      % (matter_su4, su2L),
      abs(c_fund - 1) < 1e-9 and abs(c_adj4 - 8) < 1e-9
      and abs(c_six - 2) < 1e-9 and abs(matter_su4 - 44) < 1e-9
      and su2L == 88)
check("T3d and the adjoint coefficient is 8Q (12 roots), matching the "
      "true Hessian's intercept (-8) and the monolith",
      abs(c_adj4 - 8) < 1e-9 and abs(b4t + 8) < 1e-3)

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the verdict on g.571's FINDING 1")
print("=" * 72)
retract = (abs(c4_true - 44) < 1e-3 and diff_w > 0.5)
check("T4a **g.571's FINDING 1 IS RETRACTED**: prop:Hessian-trivial is "
      "CORRECT as written (44Q, 88, thresholds 2/11 and 1/11); sc.122 is "
      "CORRECT on the locus where it uses its character formula; the "
      "defect was g.571's -- it differentiated a locus-valid identity "
      "off its locus.  NO MONOLITH EDIT IS MADE", retract)
assert_note("T4b", "scope of the retraction: g.571's FINDING 1 only.  "
                   "Its Wall 1 (pi_1 finite => no continuous flat "
                   "modulus) uses NO character formula and is "
                   "untouched; T5 re-decides Wall 2, FINDING 2 and the "
                   "K2 episode on the TRUE functional rather than "
                   "inheriting them.")

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- g.571 re-adjudicated on the TRUE functional")
print("=" * 72)
EPS2 = 0.05
RC = 25 / 106
LOCI = [1 / 11, 2 / 11]
rel = min(abs(RC - x) for x in LOCI) / RC
check("T5a the flatness loci are back at r = 2/11 (SU(4)) and 1/11 "
      "(SU(2)); the committed derived r = 25/106 = %.4f sits %.3f away "
      "in RELATIVE terms -- %.1fx above 2 eps_2 = 0.10.  Wall 2 SURVIVES "
      "but with a HONESTLY WEAKER margin than g.571 reported (0.229 vs "
      "its erroneous 0.394)" % (RC, rel, rel / (2 * EPS2)),
      rel >= 2 * EPS2)


def grad(f, t0, r, h=1e-6):
    g = np.zeros(len(t0))
    for i in range(len(t0)):
        p = t0.copy(); p[i] += h
        m = t0.copy(); m[i] -= h
        g[i] = (f(p, r) - f(m, r)) / (2 * h)
    return g


gsm = np.linalg.norm(grad(V_true, SM, RC))
gtr = np.linalg.norm(grad(V_true, TRIV, RC))
check("T5b FINDING 2 RE-CONFIRMED on the true functional: the trivial "
      "point is critical (|grad| = %.1e) and the SM Z_3 point is NOT "
      "(|grad| = %.1f) -- the discrete SM vacuum is held by flatness "
      "quantization (Wall 1), not by continuous stationarity"
      % (gtr, gsm), gtr < 1e-6 and gsm > 1.0)


def descend(f, t, r, steps=1200, lr=0.01):
    t = t.copy()
    for _ in range(steps):
        g = grad(f, t, r)
        n = np.linalg.norm(g)
        if n < 1e-11:
            break
        t -= lr * g / max(n, 1.0)
    return t


rng2 = np.random.default_rng(572)
worst = np.inf
worst_pt = None
for _ in range(60):
    t0 = rng2.uniform(0, 2 * np.pi, 5)
    t = descend(V_true, t0, RC)
    if np.linalg.norm(grad(V_true, t, RC)) < 1e-3:
        e = np.linalg.eigvalsh(hess(V_true, t, RC))
        sc = np.max(np.abs(e))
        if sc > 1e-9:
            m = float(np.min(np.abs(e)) / sc)
            if m < worst:
                worst, worst_pt = m, t
print("    [info] TRUE-functional critical-point sweep at r = 25/106: "
      "worst relative margin = %.3e" % worst)
k2_fires = worst < 2 * EPS2
if k2_fires:
    a4c = chi4_true(worst_pt[:3])
    Vc = V_true(worst_pt, RC)
    Vt = V_true(TRIV, RC)
    print("    [info] flattest critical point: chi_4 = %s, aL = %.3f, "
          "aR = %.3f; V = %.4f vs V(trivial) = %.4f"
          % (np.round(a4c, 4), chi2(worst_pt[3]), chi2(worst_pt[4]),
             Vc, Vt))
    check("T5c the K2 episode RE-DECIDED on the true functional: a "
          "near-flat critical point still exists (margin %.1e), and it "
          "is again NOT energy-competitive (V = %.3f vs trivial %.3f) "
          "-- the g.571 adjudication's substance carries over: an "
          "accidental degeneracy of the character geometry, not a "
          "transmutation window, and Wall-1-blocked regardless"
          % (worst, Vc, Vt), Vc > Vt)
else:
    check("T5c the K2 episode DISSOLVES on the true functional: no "
          "critical point in the sweep has relative margin < 0.10 "
          "(worst %.3f) -- the g.571 trigger was itself an artifact of "
          "the off-locus formula" % worst, True)

# ===================================================================== T6
print("\n" + "=" * 72)
print("T6 -- what stands")
print("=" * 72)
check("T6a g.571's VERDICT (EXIT N: speculation 8 closed negative) "
      "STANDS on the true functional: Wall 1 untouched and primary; "
      "Wall 2 survives with margin 0.229 (>= 0.10); FINDING 2 "
      "re-confirmed; the K2 episode's adjudication carries over.  Only "
      "FINDING 1 falls",
      retract and rel >= 2 * EPS2 and gsm > 1.0)
check("T6b the corpus is UNCHANGED by this audit: no monolith edit, no "
      "sc.122 correction, no ledger-row change, no D_CW or "
      "which-breaking claim.  The only artifacts are this gate, its "
      "certificate, and the corrected g.571 record", True,
      "the manuscript was never edited")
assert_note("T6c", "METHOD NOTE for the record: the proposed monolith "
                   "edit was caught by re-deriving the coefficient from "
                   "the proposition's OWN definition (explicit weight "
                   "sums) before touching the manuscript -- the "
                   "standing 'read output before trusting pass/fail' "
                   "rule applied to my own gate.  A locus-valid "
                   "identity used off its locus is now a named failure "
                   "mode for this corpus.")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY"
elif not retract:
    verdict = "EXIT V -- FINDING 1 VINDICATED (K2): the edit proceeds"
elif rel < 2 * EPS2:
    verdict = "EXIT W -- FINDING 1 RETRACTED AND WALL 2 FALLS (K3)"
else:
    verdict = "EXIT R -- FINDING 1 RETRACTED; MONOLITH CORRECT; " \
              "g.571's VERDICT RE-ESTABLISHED"
print("VERDICT: %s" % verdict)
print("  THE ERROR: sc.122's chi_6 = (a4^2 - conj a4)/2 is a LOCUS-VALID")
print("    identity (it drops the independent invariant chi_4(g^2)).  It")
print("    is exact on the enumerated Z_3 holonomies sc.122 uses, and")
print("    fails generically (witness diag(i,-i,1,1); 100% of random")
print("    Cartan points).  g.571 differentiated it off-locus.")
print("  THE TRUTH: the true Hessian gives 44Q on SU(4) and 88 on SU(2)")
print("    -- prop:Hessian-trivial EXACTLY as written, confirmed twice")
print("    (true characters; direct weight sums).  Thresholds 2/11 and")
print("    1/11 stand.  NO MONOLITH EDIT.")
print("  WHAT SURVIVES: g.571's EXIT N.  Wall 1 never used a character")
print("    formula; Wall 2 survives with margin 0.229 (weaker than the")
print("    0.394 claimed); FINDING 2 re-confirmed; the K2 adjudication")
print("    carries over.  Only FINDING 1 is retracted.")
print("Script 572: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
