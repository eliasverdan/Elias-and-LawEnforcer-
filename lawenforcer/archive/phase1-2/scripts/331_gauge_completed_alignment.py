#!/usr/bin/env python3
# SC331 -- Gauge-completed alignment adjudication for the PS transfer model.
#
# Post-lookup context (monolith, 2026-07-22): the monograph's Delta = 0
# "descent" is along the Majorana-carrier S-direction of a purely
# fermionic-trace potential (Hessian eigenvalue -4mu; scripts/308 there),
# with NO gauge quartics in the minimized potential and NO orientation
# co-minimization anywhere: the SU(2)_R-breaking direction is fixed
# kinematically (nu_R is the unique direction annihilated by Y alone) and
# topologically (Wilson line; no phase transition). SU(2)_R D-terms appear
# in its committed EFT only inside beta_lambda^PS (+9/4 g_{2R}^4).
# SC325's U1 saddle is therefore NOT the monograph's descent; it is a
# feature of the transfer model's simultaneous scalar-only minimization.
# This script adjudicates it: gauge-completing the transfer model with the
# actual SU(2)_R Noether charges removes the saddle and aligns the vacuum
# with the monograph's kinematic selection.
#
# Checks:
#   V1  pure-delta D-term is exactly theta-flat (SU(2) Fierz on the
#       single-doublet support): the D-term does not lift the v = 0 gauge
#       flatness of SC325/U2.
#   V2  charge consistency: the split Y1/Y2 Yukawas make the Higgs sector
#       a TWO-bidoublet structure (H_u, H_d, one per Yukawa), each with
#       column = 2bar_R. V_ferm is invariant under the JOINT rotation
#       (delta -> U_R delta, H_i -> H_i U_R^dagger) and NOT under the
#       opposite (2_R) convention. The D-term charges below are the
#       Noether charges of this joint symmetry.
#   V3  the delta-H cross term gives the alignment energy
#       V_D(theta) = const - (g^2/2) J3_delta(theta) (v_u^2 - v_d^2)/2
#       with J3_delta = (w^2/2) cos 2theta: minimized at theta = 0 (nu_R)
#       for v_u > v_d.
#   V4  kinematic anchor: the annihilator {a T_3R + b (B-L) : . delta = 0}
#       is one-dimensional exactly at theta in {0, pi/2}; at theta = 0 it
#       is proportional to hypercharge Y = (B-L)/2 + T_3R (the monograph's
#       selection); at theta = pi/2 it is the wrong U(1). The dynamical
#       (D-term) and kinematic selections coincide.
#   V5  the local cure: at the SC325 sequenced point the total
#       theta-Hessian c3_ferm + g^2 kappa_D is positive for g^2 > g2_crit,
#       with g2_crit << g^2_phys ~ 0.25 (margin reported); g2_crit is
#       invariant under v -> v/4 (both terms scale as v^2): coupling-wise,
#       not scale-wise.
#   V6  the sequenced vacuum, gauge-completed, is a TRUE local minimum in
#       all four fields (v_u, w_A, w_B, theta): the full 4x4 Hessian is
#       positive-definite at g^2 = 0.25, while the scalar-only model has
#       the negative theta-theta entry (the SC325 saddle).
#   V7  HONEST GLOBAL FINDING: under one-scale global co-minimization the
#       e_R-aligned branch is still deeper at g^2 = 0.25 -- misalignment
#       removes a top-Yukawa-sized quartic cross-repulsion (~ y_t^2-trace)
#       that dwarfs the D-term penalty (~ g^2); both scale as v^2 w^2, so
#       the global competition is coupling-wise and, in this toy with
#       kappa = lambda = 1, normalization-dependent. The branch-crossing
#       threshold g2_glob is located; the global adjudication therefore
#       belongs to the committed structure -- which, per the monolith
#       lookup, fixes the orientation kinematically/topologically and
#       never co-minimizes it. Sequencing (theta fixed at the flat
#       w-stage, per V1/V4, before the EW scale turns on) is exactly what
#       shields the SM vacuum from the one-scale artifact.

import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

rng = np.random.default_rng(61)

def EU(n, i, j):
    m = np.zeros((n, n), complex); m[i, j] = 1.0; return m

tau = [np.array([[0, 1], [1, 0]], complex),
       np.array([[0, -1j], [1j, 0]]),
       np.array([[1, 0], [0, -1]], complex)]

# ---------------- transfer model (SC325), generalized H -----------------------
Y1 = np.array([[1.1e-5, 0, 0], [0, 0, 1.0], [0, 7.3e-3, 0]], complex)
Y2 = np.array([[6.0e-4, 0, 0], [0, 0, 2.4e-2], [0, 1.2e-2, 0]], complex)
FA = np.diag([1.0, 0, 0]).astype(complex)
FB = (EU(3, 1, 2) + EU(3, 2, 1))
n8, ntot = 24, 96
PL, PR = slice(0, n8), slice(n8, 2 * n8)
AL, AR = slice(2 * n8, 3 * n8), slice(3 * n8, 4 * n8)

def Phi_general(Hu, Hd, wA, wB, dvec):
    """Hu, Hd: 2x2 bidoublet VEVs (row = L, column = R), one per Yukawa --
    the split Y1/Y2 structure is a two-bidoublet model, and only the pair
    transforms covariantly (H_i -> H_i U_R^dagger). dvec: C^8 = 2_R x 4_c.
    Majorana block uses the symmetric bilinear delta delta^T (as in SC325),
    which transforms covariantly under PR/AR rotation."""
    from scipy.linalg import block_diag
    Yblocks = [block_diag(Y1, Y1, Y1, Y1), block_diag(Y2, Y2, Y2, Y2)]
    Ym = np.kron(Hu, Yblocks[0]) + np.kron(Hd, Yblocks[1])
    # delta in 2 (x) 4 ordering: slot = 4*rrow + colour; lepton colour = 3
    d8 = dvec
    Mfl = wA * FA + wB * FB
    Mm = np.kron(np.outer(d8, d8), Mfl)
    D = np.zeros((ntot, ntot), complex)
    D[PL, PR] = Ym; D[PR, PL] = Ym.conj().T
    D[AL, AR] = Ym.conj(); D[AR, AL] = Ym.T
    D[PR, AR] = Mm; D[AR, PR] = Mm.conj().T
    return D

def V_of(P):
    P2 = P @ P
    return float(-np.real(np.trace(P2)) + np.real(np.trace(P2 @ P2)))

def dvec_theta(th):
    d = np.zeros(8, complex)
    d[3] = np.cos(th)          # (R-up, lepton)  = nu_R
    d[7] = np.sin(th)          # (R-down, lepton) = e_R
    return d

def H_vev(vu, vd):
    """the two bidoublet VEVs: H_u in the up column, H_d in the down"""
    Hu = np.zeros((2, 2), complex); Hu[0, 0] = vu
    Hd = np.zeros((2, 2), complex); Hd[1, 1] = vd
    return Hu, Hd

def V_ferm(vu, wA, wB, th, vd_ratio=0.05):
    Hu, Hd = H_vev(vu, vd_ratio * vu)
    return V_of(Phi_general(Hu, Hd, wA, wB, dvec_theta(th)))

# ---------------- gauge charges and the D-term --------------------------------
def UR_on_8(U):
    return np.kron(U, np.eye(4, dtype=complex))

def V_D(g2, vu, wA, wB, th, vd_ratio=0.05):
    """(g^2/2) sum_a (w^2 Q_delta^a + Q_H^a)^2, with the w^2 weight because
    the delta condensate magnitude is w (rank-one delta delta^T x M_fl uses
    unit dvec; the physical charge density scales with the condensate)."""
    Hu, Hd = H_vev(vu, vd_ratio * vu)
    d = dvec_theta(th)
    w2 = wA * wA + wB * wB               # overall Majorana condensate scale
    tot = 0.0
    for a in range(3):
        Qd = np.real(d.conj() @ (np.kron(tau[a] / 2, np.eye(4)) @ d))
        QH = -(np.real(np.trace(Hu.conj().T @ Hu @ tau[a]))
               + np.real(np.trace(Hd.conj().T @ Hd @ tau[a]))) / 2
        tot += (w2 * Qd + QH) ** 2
    return 0.5 * g2 * tot

# ---------------- V1: pure-delta D-term theta-flat ----------------------------
flat = max(abs(V_D(1.0, 0.0, 0.8, 0.9, th) - V_D(1.0, 0.0, 0.8, 0.9, 0.0))
           for th in np.linspace(0, np.pi / 2, 11))
check("V1 pure-delta D-term exactly theta-flat (SU(2) Fierz): v = 0 gauge"
      " flatness of SC325/U2 survives gauge completion", flat < 1e-12)

# ---------------- V2: joint-rotation invariance -> charge assignment ----------
ok2a, ok2b = True, True
for _ in range(5):
    x = rng.normal(size=3)
    U = np.eye(2, dtype=complex)
    A = 1j * (x[0] * tau[0] + x[1] * tau[1] + x[2] * tau[2]) / 2
    from scipy.linalg import expm
    U = expm(A)
    th, vu, wA, wB = 0.37, 0.7, 0.6, 0.5
    Hu, Hd = H_vev(vu, 0.05 * vu)
    d = dvec_theta(th)
    v0 = V_of(Phi_general(Hu, Hd, wA, wB, d))
    v_bar = V_of(Phi_general(Hu @ U.conj().T, Hd @ U.conj().T, wA, wB,
                             UR_on_8(U) @ d))
    v_wrong = V_of(Phi_general(U @ Hu, U @ Hd, wA, wB, UR_on_8(U) @ d))
    ok2a &= abs(v_bar - v0) < 1e-8 * max(1.0, abs(v0))
    ok2b &= abs(v_wrong - v0) > 1e-6 * max(1.0, abs(v0))
check("V2 V_ferm invariant under (delta -> U delta, H_i -> H_i U^dag),"
      " two-bidoublet structure, and NOT under the 2_R convention: columns"
      " are 2bar_R; D-term charges = Noether charges of this symmetry",
      ok2a and ok2b)

# ---------------- V3: alignment energy prefers nu_R ---------------------------
g2 = 0.25
vu, wA, wB = 0.707, 0.707, 0.007
ths = np.linspace(0, np.pi / 2, 91)
VD = np.array([V_D(g2, vu, wA, wB, th) for th in ths])
i_min = int(np.argmin(VD))
# analytic shape: VD(theta) - VD(0) = g^2/2 * [-2 w^2 (v_u^2-v_d^2)/2 *
#   (cos 2theta - 1)/2 * ...] -> monotone increase to pi/2 for v_u > v_d
mono = np.all(np.diff(VD) > -1e-12)
check("V3 D-term alignment energy minimized at theta = 0 (nu_R) and"
      " monotone toward e_R, for v_u > v_d", i_min == 0 and mono)

# ---------------- V4: kinematic anchor ----------------------------------------
T3R = np.kron(tau[2] / 2, np.eye(4))
BmL = np.kron(np.eye(2), np.diag([1 / 3, 1 / 3, 1 / 3, -1.0]))
Ychg = BmL / 2 + T3R
def ann_dim(th):
    d = dvec_theta(th)
    M = np.stack([T3R @ d, BmL @ d], axis=0)     # 2 x 8
    return 2 - np.linalg.matrix_rank(M, tol=1e-10)
ok4 = (ann_dim(0.0) == 1 and ann_dim(np.pi / 2) == 1
       and all(ann_dim(t) == 0 for t in (0.2, 0.7, 1.1)))
okY = np.linalg.norm(Ychg @ dvec_theta(0.0)) < 1e-12 \
      and np.linalg.norm(Ychg @ dvec_theta(np.pi / 2)) > 0.5
check("V4 annihilator is 1-dim exactly at theta in {0, pi/2}; at theta = 0"
      " it is hypercharge Y = (B-L)/2 + T_3R (the monograph's kinematic"
      " selection), at pi/2 the wrong U(1): dynamical = kinematic selection",
      ok4 and okY)

# ---------------- V5: the cure ------------------------------------------------
def d2th(f, e=1e-3):
    return (f(e) - 2 * f(0.0) + f(-e)) / e ** 2

c3_f = d2th(lambda t: V_ferm(vu, wA, wB, t))
kap = d2th(lambda t: V_D(1.0, vu, wA, wB, t))     # per unit g^2
g2_crit = max(0.0, -c3_f / kap)
tot_curv = c3_f + g2 * kap
vu4 = vu / 4
c3_4 = d2th(lambda t: V_ferm(vu4, wA, wB, t))
kap_4 = d2th(lambda t: V_D(1.0, vu4, wA, wB, t))
g2c_4 = max(0.0, -c3_4 / kap_4)
ok5c = (g2c_4 < 0.02) and abs(g2c_4 - g2_crit) < 0.9 * max(g2_crit, 1e-12)
check(f"V5 local cure: c3_ferm = {c3_f:.2e}, kappa_D = {kap:.3f} > 0,"
      f" g2_crit = {g2_crit:.2e} << 0.25 (margin"
      f" {0.25 / max(g2_crit, 1e-300):.0f}x); total curvature"
      f" {tot_curv:.4f} > 0; g2_crit scale-invariant"
      f" ({g2_crit:.2e} vs {g2c_4:.2e} at v/4)",
      kap > 0 and g2_crit < 0.02 and tot_curv > 0 and ok5c)

# ---------------- V6: full 4-field Hessian at the sequenced point -------------
def min1d(f, lo, hi, n=120, refine=3):
    for _ in range(refine):
        xs = np.linspace(lo, hi, n)
        vals = [f(x) for x in xs]
        i = int(np.argmin(vals))
        lo, hi = xs[max(0, i - 1)], xs[min(n - 1, i + 1)]
    return 0.5 * (lo + hi)

def V_tot(p, g2v=g2):
    vu_, wA_, wB_, th_ = p
    return V_ferm(vu_, wA_, wB_, th_) + V_D(g2v, vu_, wA_, wB_, th_)

def seq_magnitudes(th, g2v=g2):
    """coordinate-descent magnitudes at fixed orientation"""
    wA_ = min1d(lambda x: V_tot([0.0, x, 0.0, th], g2v) if False else
                V_ferm(0.0, x, 0.0, th) + V_D(g2v, 0.0, x, 0.0, th), 0, 3.0)
    wB_, vu_ = 0.0, 0.0
    for _ in range(7):
        wB_ = min1d(lambda x: V_tot([vu_, wA_, x, th], g2v), 0, 3.0)
        vu_ = min1d(lambda x: V_tot([x, wA_, wB_, th], g2v), 0, 3.0)
        wA_ = min1d(lambda x: V_tot([vu_, x, wB_, th], g2v), 0, 3.0)
    return vu_, wA_, wB_

vs, wAs, wBs = seq_magnitudes(0.0)
pt = np.array([vs, wAs, wBs, 0.0])
def hess4(Vf, p0, h=1e-3):
    H = np.zeros((4, 4))
    for i in range(4):
        for jx in range(4):
            pp = p0.copy(); pm = p0.copy(); pa = p0.copy(); pb = p0.copy()
            pp[i] += h; pp[jx] += h; pm[i] -= h; pm[jx] -= h
            pa[i] += h; pa[jx] -= h; pb[i] -= h; pb[jx] += h
            H[i, jx] = (Vf(pp) + Vf(pm) - Vf(pa) - Vf(pb)) / (4 * h * h)
    return H
H_gauge = hess4(lambda p: V_tot(p), pt)
H_scalar = hess4(lambda p: V_ferm(p[0], p[1], p[2], p[3]), pt)
ev_g = np.linalg.eigvalsh(H_gauge)
check(f"V6 gauge-completed sequenced vacuum (v*, wA*, wB*) ="
      f" ({vs:.3f}, {wAs:.3f}, {wBs:.3f}): full 4-field Hessian"
      f" positive-definite (min eig {ev_g.min():.2e}); scalar-only"
      f" theta-theta entry {H_scalar[3, 3]:.2e} < 0 (the SC325 saddle)",
      ev_g.min() > 0 and H_scalar[3, 3] < 0)

# ---------------- V7: the global one-scale competition ------------------------
def branch_energy(th, g2v):
    vu_, wA_, wB_ = seq_magnitudes(th, g2v)
    return V_tot([vu_, wA_, wB_, th], g2v)

E0_025 = branch_energy(0.0, 0.25)
E9_025 = branch_energy(np.pi / 2, 0.25)
lo_g, hi_g = 0.25, 100.0
flipped = branch_energy(0.0, hi_g) < branch_energy(np.pi / 2, hi_g)
if flipped:
    for _ in range(24):
        mid = np.sqrt(lo_g * hi_g)
        if branch_energy(0.0, mid) < branch_energy(np.pi / 2, mid):
            hi_g = mid
        else:
            lo_g = mid
g2_glob = np.sqrt(lo_g * hi_g)
check(f"V7 global one-scale competition: at g^2 = 0.25 the e_R branch is"
      f" deeper (V_0 = {E0_025:.4f} vs V_pi/2 = {E9_025:.4f}); branch"
      f" crossing at g2_glob = {g2_glob:.1f} (O(1-100), top-trace-driven):"
      f" the global adjudication is normalization-dependent in the toy and"
      f" belongs to the committed structure (orientation fixed"
      f" kinematically there, per V4 and the monolith lookup)",
      E9_025 < E0_025 and flipped and 0.25 < g2_glob < 100.0)

npass = sum(checks)
print(f"\nSC331 audit: {npass}/{len(checks)}")
print("Verdict (two-sided). LOCAL: gauge-completing the transfer model with")
print("the SU(2)_R Noether charges (bidoublet column 2bar_R, forced by the")
print("Yukawa structure) turns the SC325 alignment saddle into a genuine")
print("local minimum -- the alignment energy selects theta = 0 (nu_R) with")
print("a percent-level critical coupling, and the selected orientation")
print("coincides exactly with the monograph's kinematic hypercharge")
print("selection (V4). GLOBAL: one-scale co-minimization still prefers the")
print("e_R branch below an O(1-100) coupling threshold, because")
print("misalignment removes a top-sized quartic cross-repulsion; both")
print("terms scale as v^2 w^2, so this is normalization-dependent in the")
print("toy and cannot be settled there. The committed structure does not")
print("co-minimize the orientation at all: it is fixed kinematically")
print("(annihilated-by-Y-only) and topologically (Wilson line, no phase")
print("transition), and the w-stage is exactly orientation-flat (V1), so")
print("the sequenced treatment -- orientation frozen before the EW scale")
print("turns on -- is the one consistent with the committed structure.")
print("SC325's 'candidate identification' of the theta-saddle with the")
print("monograph's Sec. 8 descent is RETRACTED: the monograph's descent is")
print("the Majorana-carrier S-direction of a D-term-free potential, a")
print("different object.")
