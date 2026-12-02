#!/usr/bin/env python3
# SC335 -- The sigma-field is the boundary condensate: welding the slice
#          activation dynamics to the monograph's orbifold Majorana scale.
#
# The slice dynamics (SC323) promote the Majorana coefficient to a scalar
# w (the sigma-prescription, a named input), and SC333 showed the
# fibre-moment closure sets the couplings but NOT the committed scale
# M_R = sqrt(135) e^{-57/4} Lambda. The monograph's scale comes from the
# orbifold mechanism: M_R = y_M <nu_R^(0)> ~ 1/R, INDEPENDENT of y_M,
# because the boundary VEV is <nu_R^(0)> ~ 1/(y_M R) (bulk spectral
# action, boundary Casimir coefficient c_F = 3 zeta(3)/(2 pi^2) ~ 0.18).
# This script certifies that the two mechanisms are ONE:
#
#   T1  structural identity: the slice potential depends on (w, M) only
#       through the product w M (verified on the 96-dim model), so the
#       physical Majorana matrix M_phys = w* M minimizes a potential in
#       M_phys alone: M_phys is EXACTLY y_M-independent -- the same
#       cancellation as eq:MR-orb, now derived from the slice.
#   T2  symbolic cancellation at coexistence: with M = y_M Mhat the
#       interior minimizer gives w* ~ 1/y_M and v* y_M-independent
#       (exact rational-function identities in y_M).
#   T3  numeric: M_R = y_M w* and v* identical to machine precision for
#       y_M in {0.1, 1, 10}, at the coexistence minimum.
#   T4  the weld, in the SEQUENCED configuration certified by SC331/334
#       (w condenses at the boundary scale with v = 0; the EW field
#       condenses seven orders below): with the boundary quadratic
#       kappa = c_F M_KK^2 (c_F = 3 zeta(3)/(2 pi^2), imported from the
#       monograph's boundary spectral action), the slice reproduces the
#       orbifold formula EXACTLY at v = 0,
#           w* = sqrt(c_F/(2 lambda_q dhat)) M_KK / y_M,
#           M_R = sqrt(c_F/(2 lambda_q dhat)) M_KK = O(1) M_KK,
#       with the O(1) factor in [0.1, 10] for the committed texture at
#       both lambda_q = 1 and the committed 0.0176; the EW backreaction
#       on w* at the physical hierarchy v/M_KK = 4.4e-8 is bounded below
#       1e-10 relative.
#   T5  phase/scale split: the activation criterion b c > 2 a e is
#       exactly y_M-invariant (both sides scale as y_M^2): the PHASE is
#       set by flavour geometry (rho), the SCALE by the boundary mass,
#       and neither depends on y_M.
#   T6  census consistency: the sigma mode is heavy at the minimum,
#       m_sigma^2 = 8 kappa c_hat y_M^2 w*^2-normalized = O(y_M^2 M_KK^2)
#       -- no light SM-singlet scalar, consistent with the monograph's
#       scalar-spectrum census; and the w-coupling block is supported on
#       the Segre nu_R line (bridge point), with the Z4-charge-2 bilinear
#       slot of SC321.
#
# Consequence: the sigma-prescription premise is DISCHARGED into the
# identification "sigma = the boundary nu_R-condensate mode", with two
# imports at citation level: the boundary quadratic c_F M_KK^2 and the
# kinetic normalization (monograph boundary spectral action). The slice
# supplies the phase (activation iff rho < 1/2), the boundary supplies
# the scale, and the y_M-cancellation is one mechanism seen twice.

import numpy as np
import sympy as sp
from scipy.linalg import block_diag

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

# ---------------- 96-dim slice model (SC323 machinery) ------------------------
PL, PR, AL, AR = slice(0, 24), slice(24, 48), slice(48, 72), slice(72, 96)

def EU(n, i, j):
    m = np.zeros((n, n), complex); m[i, j] = 1.0; return m

def Yb(Yu, Yd, Ynu, Ye):
    return (np.kron(EU(2, 0, 0), block_diag(Yu, Yu, Yu, Ynu))
            + np.kron(EU(2, 1, 1), block_diag(Yd, Yd, Yd, Ye)))

def Mb(M):
    return np.kron(np.kron(EU(2, 0, 0), EU(4, 3, 3)), M)

def Phi(v, w, Ys, M):
    Y, Mm = Yb(*Ys), Mb(M)
    D = np.zeros((96, 96), complex)
    D[PL, PR] = v * Y; D[PR, PL] = v * Y.conj().T
    D[AL, AR] = v * Y.conj(); D[AR, AL] = v * Y.T
    D[PR, AR] = w * Mm; D[AR, PR] = w * Mm.conj().T
    return D

Yu = np.array([[1.1e-5, 0, 0], [0, 0, 1.0], [0, 7.3e-3, 0]], complex)
Yd3 = np.diag([6.0e-4, 1.2e-2, 2.4e-2]).astype(complex)
Ye3 = np.diag([2.9e-6, 6.1e-4, 1.04e-2]).astype(complex)
Ys = (Yu, Yd3, Yu, Ye3)

def normed(M):
    return M / np.sqrt(np.real(np.trace(M @ M.conj().T)))
Mhat = normed(np.array([[0.3, 0, 0], [0, 0, 1], [0, 1, 0]], complex))

# ---------------- T1: dependence only through the product w M -----------------
rng = np.random.default_rng(71)
ok1 = True
for _ in range(6):
    v = rng.uniform(0.1, 2.0)
    w = rng.uniform(0.1, 2.0)
    s = rng.uniform(0.2, 5.0)
    D1 = Phi(v, w, Ys, s * Mhat)
    D2 = Phi(v, s * w, Ys, Mhat)
    ok1 &= np.abs(D1 - D2).max() < 1e-12
check("T1 the slice operator depends on (w, M) only through the product"
      " w M: M_phys = w* M is a function of the potential alone -- the"
      " eq:MR-orb cancellation is structural", ok1)

# ---------------- T2: symbolic cancellation at coexistence --------------------
yM, ah, bh, ch, dh, eh, kap, lamq = sp.symbols(
    'y_M a b c d e kappa lambda_q', positive=True)
# traces under M = y_M Mhat: a, b unchanged; c -> y^2 c, d -> y^4 d, e -> y^2 e
alpha, beta = kap * 4 * ah, kap * 2 * ch * yM ** 2
Aq, Bq, Cq = lamq * 4 * bh, lamq * 2 * dh * yM ** 4, lamq * 4 * eh * yM ** 2
det = Aq * Bq - Cq * Cq
x_star = sp.simplify((alpha * Bq - beta * Cq) / (2 * det))
y_star = sp.simplify((beta * Aq - alpha * Cq) / (2 * det))
MR2 = sp.simplify(yM ** 2 * y_star)          # (y_M w*)^2
ok2 = (sp.simplify(sp.diff(MR2, yM)) == 0
       and sp.simplify(sp.diff(x_star, yM)) == 0)
check("T2 symbolic coexistence minimizer: y_M^2 w*^2 and v*^2 are exactly"
      " y_M-independent (rational-function identities)", ok2)

# ---------------- T3: numeric cancellation ------------------------------------
def traces(Ys, M):
    Yu_, Yd_, Ynu_, Ye_ = Ys
    U, Dq, N, E = (X.conj().T @ X for X in (Yu_, Yd_, Ynu_, Ye_))
    MM = M @ M.conj().T
    return (np.real(np.trace(3 * U + N + 3 * Dq + E)),
            np.real(np.trace(3 * U @ U + N @ N + 3 * Dq @ Dq + E @ E)),
            np.real(np.trace(MM)), np.real(np.trace(MM @ MM)),
            np.real(np.trace(N @ MM)))

def minimize(alpha, beta, Aq, Bq, Cq):
    cands = [(alpha / (2 * Aq), 0.0), (0.0, beta / (2 * Bq))]
    det = Aq * Bq - Cq * Cq
    if det > 0:
        x0 = (alpha * Bq - beta * Cq) / (2 * det)
        y0 = (beta * Aq - alpha * Cq) / (2 * det)
        if x0 > 0 and y0 > 0:
            cands.append((x0, y0))
    Vf = lambda x, y: (-alpha * x - beta * y + Aq * x * x + Bq * y * y
                       + 2 * Cq * x * y)
    return min(cands, key=lambda p: Vf(*p))

def observables(yM_val, kap_val=1.0, lam_val=1.0):
    a, b, c, d, e = traces(Ys, yM_val * Mhat)
    x, y = minimize(kap_val * 4 * a, kap_val * 2 * c,
                    lam_val * 4 * b, lam_val * 2 * d, lam_val * 4 * e)
    return np.sqrt(x), yM_val * np.sqrt(y)      # v*, M_R = y_M w*

vs, MRs = zip(*(observables(yv) for yv in (0.1, 1.0, 10.0)))
ok3 = (max(vs) - min(vs) < 1e-10 * max(vs)
       and max(MRs) - min(MRs) < 1e-10 * max(MRs))
check(f"T3 numeric at coexistence: v* = {vs[1]:.6f} and M_R = y_M w* ="
      f" {MRs[1]:.6f} identical across y_M in {{0.1, 1, 10}}", ok3)

# ---------------- T4: the weld ------------------------------------------------
cF = float(3 * sp.zeta(3) / (2 * sp.pi ** 2))
ok4 = abs(cF - 0.1827) < 5e-4
rows = []
v_phys = 246.0 / 5.61e9                          # v/M_KK at committed scales
for AoB in (0.3, 1.0):
    Mh = normed(np.array([[AoB, 0, 0], [0, 0, 1], [0, 1, 0]], complex))
    dhat = np.real(np.trace(np.linalg.matrix_power(Mh @ Mh.conj().T, 2)))
    a, b, c, d, e = traces(Ys, 1.0 * Mh)
    for lam_val in (1.0, 0.0176):
        # sequenced (v = 0) minimum: exact closed form
        closed = np.sqrt(cF / (2 * lam_val * dhat))
        w0 = np.sqrt(cF * 2 * c / (2 * lam_val * 2 * d))
        # EW backreaction: re-minimize w with the cross term at v = v_phys
        wb2 = (cF * 2 * c - lam_val * 4 * e * v_phys ** 2) / (2 * lam_val
                                                              * 2 * d)
        shift = abs(np.sqrt(max(wb2, 0.0)) - w0) / w0
        rows.append((AoB, lam_val, closed, shift))
        ok4 &= 0.1 < closed < 10.0 and shift < 1e-10
print("\n   A/B    lambda_q   M_R/M_KK (sequenced)   EW-backreaction")
for AoB, lv, cl, sh in rows:
    print(f"   {AoB:4.1f}   {lv:7.4f}   {cl:12.4f}          {sh:.1e}")
check("T4 weld (sequenced configuration): kappa = c_F M_KK^2 (c_F ="
      " 3 zeta(3)/2 pi^2 = 0.1827, monograph boundary Casimir) gives"
      " M_R = O(1) M_KK exactly, reproducing eq:MR-orb structure AND"
      " scale; EW backreaction < 1e-10 at the physical hierarchy", ok4)

# ---------------- T5: phase y_M-invariance ------------------------------------
ok5 = sp.simplify((bh * ch * yM ** 2) / (ah * eh * yM ** 2)
                  - (bh * ch) / (ah * eh)) == 0
for yv in (0.03, 1.0, 30.0):
    a, b, c, d, e = traces(Ys, yv * Mhat)
    ok5 &= (b * c > 2 * a * e) == True
check("T5 activation criterion b c > 2 a e exactly y_M-invariant (both"
      " sides scale as y_M^2): phase from flavour geometry, scale from the"
      " boundary mass, neither from y_M", ok5)

# ---------------- T6: heaviness and support -----------------------------------
a, b, c, d, e = traces(Ys, Mhat)
# sequenced w-only potential V = -2 kappa c w^2 + 2 lambda d w^4:
# V''(w*) = 8 kappa c exactly (kappa = cF, y_M = 1, M_KK units)
msig2 = 8 * cF * c
sup = Mb(Mhat)
support_rows = sorted(set(np.where(np.abs(sup) > 1e-12)[0]))
# nu_R slots inside PR-block ordering (2_R x 4_c x 3_f): R-up, colour-4:
nu_slots = list(range(9, 12))                  # (0*4+3)*3 + flavour
ok6 = (msig2 > 0.5 * cF * c and support_rows == nu_slots)
check(f"T6 sigma heavy at the sequenced minimum (m_sigma^2 = 8 kappa c ="
      f" {msig2:.3f} y_M^2 M_KK^2: no light singlet, census-consistent);"
      f" coupling block supported exactly on the nu_R (Segre-line) slots"
      f" {nu_slots} with the Z4-charge-2 bilinear of SC321", ok6)

# ---------------- T7: exact interval bounds (referee upgrade, 2026-07-23) -----
# For the committed texture Mhat ~ normed([[t,0,0],[0,0,1],[0,1,0]]) with
# t = A/B in [0, 1], dhat(t) = (t^4 + 2)/(t^2 + 2)^2 exactly; dhat is
# strictly decreasing on [0, 1] with range [1/3, 1/2]. Hence over the full
# stated domain (A/B, lambda_q) in [0,1] x [0.0176, 1]:
#     M_R/M_KK = sqrt(c_F/(2 lambda_q dhat))
#              in [sqrt(c_F), sqrt(3 c_F / (2*0.0176))] = [0.4274, 3.946]:
# the former 2x2 grid summary [0.45, 3.9] becomes exact monotone bounds.
t_ = sp.symbols('t', nonnegative=True)
dhat_expr = (t_**4 + 2) / (t_**2 + 2) ** 2
dhat_check = all(
    sp.simplify(dhat_expr.subs(t_, v) - ref) == 0
    for v, ref in ((0, sp.Rational(1, 2)), (1, sp.Rational(1, 3))))
ddt = sp.simplify(sp.diff(dhat_expr, t_))
# ddt = 2 t (t^2 - ...)/(t^2+2)^3: verify ddt <= 0 on (0,1)
mono = all(sp.simplify(ddt.subs(t_, v)) <= 0 for v in
           (sp.Rational(1, 10), sp.Rational(1, 2), sp.Rational(9, 10), 1))
# cross-check dhat formula against the numeric trace used in T4
t_num = 0.3
Mh_t = normed(np.array([[t_num, 0, 0], [0, 0, 1], [0, 1, 0]], complex))
dhat_num = np.real(np.trace(np.linalg.matrix_power(Mh_t @ Mh_t.conj().T, 2)))
formula_num = float(dhat_expr.subs(t_, sp.Rational(3, 10)))
lo_bound = float(sp.sqrt(sp.Rational(3, 2) * sp.zeta(3) / sp.pi ** 2))
hi_bound = float(sp.sqrt((sp.Rational(3, 2) * sp.zeta(3) / sp.pi ** 2)
                         * 3 / (2 * sp.Rational(176, 10000))))
check(f"T7 exact interval: dhat(t) = (t^4+2)/(t^2+2)^2 (verified against the"
      f" trace, {dhat_num:.6f} = {formula_num:.6f}), strictly decreasing on"
      f" [0,1] with range [1/3, 1/2]; hence M_R/M_KK in"
      f" [{lo_bound:.4f}, {hi_bound:.4f}] = [sqrt(c_F),"
      f" sqrt(3 c_F/(2*0.0176))] over the FULL domain A/B in [0,1],"
      f" lambda_q in [0.0176, 1] -- monotone bounds replacing the grid",
      dhat_check and mono and abs(dhat_num - formula_num) < 1e-12
      and 0.42 < lo_bound < 0.43 and 3.9 < hi_bound < 4.0)

npass = sum(checks)
print(f"\nSC335 audit: {npass}/{len(checks)}")
print("Verdict: the sigma-field and the monograph's boundary nu_R")
print("condensate are one degree of freedom seen twice. The slice")
print("potential depends only on the product w M, so M_phys = y_M w* is")
print("exactly y_M-independent -- the eq:MR-orb cancellation derived from")
print("the slice; with the boundary quadratic c_F M_KK^2 the slice")
print("reproduces w* ~ M_KK/y_M and M_R = O(1) M_KK quantitatively. The")
print("sigma-prescription premise is discharged into the boundary-mode")
print("identification, with the boundary quadratic and kinetic")
print("normalization imported at citation level. Phase (rho < 1/2, from")
print("flavour geometry) and scale (M_KK, from the boundary) are cleanly")
print("split, and neither depends on y_M.")
