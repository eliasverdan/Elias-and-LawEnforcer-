#!/usr/bin/env python3
"""Script 420 -- ITEM 1b of the phenomenology closure programme: the
m_H threshold closure with the DERIVED H15 coefficients fed into the
gate-400 chain (PHENO_CLOSURE_WORKPLAN.md; consumes sc.419's derived
objects; regression-locked to gate 400 before any new number).

THE QUESTION (gate 400, re-posed residual): the committed chain needs
Delta_req = lambda_SM(M_KK) - lambda_PS(M_KK) = +0.10..+0.12.  Do the
DERIVED H15/spectral coefficients close it, with nothing tuned to m_H?

WHAT THIS CERTIFICATE ESTABLISHES:

  A  gate-400 regression: the parameter-free PS leg is reproduced
     exactly (lambda_PS(M_KK) = -0.147 / -0.131 for boundaries
     0 / 0.0176) before anything new is computed;
  B  the DERIVED boundary forks (sc.419): lambda_ell(Lambda) in
     {0.0884 (committed-anchor scale), 0.2937 (unit-canonical lock)};
     run through the SAME displayed beta: the resulting
     lambda_PS(M_KK) values BRACKET the committed SM checkpoint
     -0.030 -- the closure question collapses onto the X1 norm fork;
  C  the exact closed-form canonical Hessian of the derived quartic at
     the ell-background: the complete heavy-scalar portal spectrum
     {c_i} (m_i^2 = c_i x^2), with the light-doublet block projected
     out and REGRESSION-LOCKED to the master identity
     beta_lambda = 4 sum c^2 / 16pi^2 (the 12 lambda^2 toy check);
  D  THE SIGN THEOREM: the scalar-portal beta-addition is a sum of
     squares (positive), and under the committed downward integration a
     positive beta-addition LOWERS lambda_PS(M_KK), i.e. WIDENS the
     positive Delta_req.  The gate-400 candidate-(b) annotation "the
     right sign automatically" is therefore corrected: the portal
     RUNNING channel anti-closes; only boundary and matching terms can
     close.  (Gate 400's magnitude arithmetic is unaffected.)
  E  the portal-running variant quantified with Lambda-frozen couplings
     (labelled upper bound of the anti-closing effect);
  F  the derived tree threshold (Z6-type, sc.419: |Z6| <= 0.01 =>
     |Delta lambda_tree| <= 3e-4, negligible) and the finite one-loop
     matching band from the DECLARED heavy-mass pattern
     (M_A in [1/2, 2] M_KK), quantified;
  G  the perturbative-b gauge fork (H15 loop content in the gauge
     running; the committed conformal reading remains primary);
  H  the VERDICT TABLE over (boundary fork) x (scheme fork) and the
     exit-criterion decision, asserted numerically.

Committed anchors (labelled, never tuned): as gate 400 + sc.419.
Dependencies: numpy only.
"""
import sys
from math import pi, sqrt, log

import numpy as np

checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name)


def dagger(M):
    return M.conj().T


# ---------------------------------------------------------------- committed data
NF = 3
I2, I4 = np.eye(2, dtype=complex), np.eye(4, dtype=complex)
epsw = np.array([[0, -1], [1, 0]], dtype=complex)
G4L = 0.664
F0 = pi * pi / (2 * G4L * G4L)
CPF = F0 / (8 * pi * pi)
LAM_DET, M_KK = 7.445e14, 5.61e9
LSPAN = log(LAM_DET / M_KK)
LOOP = 16 * pi * pi
MU0 = 172.69
LAM_SM_CHECKPOINT = -0.030
G4c, GLc, GRc = 0.664, 0.570, 0.570

print("=" * 78)
print("Script 420: the m_H threshold closure with derived H15 inputs")
print("=" * 78)

# ---------------------------------------------------------------- A: gate 400
print("\n--- A: gate-400 regression (the parameter-free PS leg) ---")
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])


def g_at(mu):
    t = log(mu / MU0)
    return 1.0 / np.sqrt(1.0 / G_LOW ** 2 - B_GAUGE * t / (8 * pi ** 2))


def sm_yukawas_at_MKK():
    yu = np.array([7.3e-6, 3.60e-3, 0.936])
    yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])

    def bb(Y, t):
        u, d, e = Y
        g1, g2, g3 = g_at(MU0 * np.exp(t))
        T = float(3 * np.sum(u ** 2) + 3 * np.sum(d ** 2) + np.sum(e ** 2))
        return (((1.5 * (u ** 2 - d ** 2) + T
                  - (17 / 20 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * u) / LOOP,
                ((1.5 * (d ** 2 - u ** 2) + T
                  - (1 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * d) / LOOP,
                ((1.5 * e ** 2 + T
                  - (9 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2)) * e) / LOOP)
    Y = (yu, yd, ye)
    t = 0.0
    h = log(M_KK / MU0) / 3000
    for _ in range(3000):
        k1 = bb(Y, t)
        k2 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k1)), t + h / 2)
        k3 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k2)), t + h / 2)
        k4 = bb(tuple(a + h * c for a, c in zip(Y, k3)), t + h)
        Y = tuple(w + h * (a + 2 * c + 2 * d_ + e_) / 6
                  for w, a, c, d_, e_ in zip(Y, k1, k2, k3, k4))
        t += h
    return Y


yu_K, yd_K, ye_K = sm_yukawas_at_MKK()
YT_MKK = float(yu_K[2])


def beta_y(y, g4=G4c, gl=GLc, gr=GRc):
    return y * (8 * y * y - 11.25 * g4 ** 2 - 2.25 * gl ** 2
                - 2.25 * gr ** 2) / LOOP


def beta_lam(lam, y, g4=G4c, gl=GLc, gr=GRc, extra=0.0):
    return (12 * lam ** 2 + 12 * y ** 2 * lam - 12 * y ** 4
            + 12 * g4 ** 4 + 2.25 * (gl ** 4 + gr ** 4) + extra) / LOOP


def run_pair(lam_at_Lambda, extra16=0.0, gauge_running=None, n=6000):
    """gate-400 integration: y up from M_KK, then lambda down from
    Lambda.  extra16 = constant addition to 16pi^2 beta_lambda.
    gauge_running = optional callable t -> (g4, gl, gr), t = ln mu/M_KK.
    |lambda| is clamped at 20 (runaway chains reported as clamped)."""
    h = LSPAN / n
    ys = [YT_MKK]
    for i in range(n):
        t = i * h

        def gg(tt):
            if gauge_running is None:
                return (G4c, GLc, GRc)
            return gauge_running(tt)
        y = ys[-1]
        k1 = beta_y(y, *gg(t))
        k2 = beta_y(y + h / 2 * k1, *gg(t + h / 2))
        k3 = beta_y(y + h / 2 * k2, *gg(t + h / 2))
        k4 = beta_y(y + h * k3, *gg(t + h))
        ys.append(y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6)
    lam = lam_at_Lambda
    for i in range(n):
        t = LSPAN - i * h

        def gg(tt):
            if gauge_running is None:
                return (G4c, GLc, GRc)
            return gauge_running(tt)
        y = ys[n - i]
        k1 = beta_lam(lam, y, *gg(t), extra=extra16)
        k2 = beta_lam(lam - h / 2 * k1, y, *gg(t - h / 2), extra=extra16)
        k3 = beta_lam(lam - h / 2 * k2, y, *gg(t - h / 2), extra=extra16)
        k4 = beta_lam(lam - h * k3, y, *gg(t - h), extra=extra16)
        lam -= h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        if abs(lam) > 20.0:
            lam = -20.0 if lam < 0 else 20.0
            break
    return lam, ys[-1]


lam0, ytL = run_pair(0.0)
lam176, _ = run_pair(0.0176)
print("    lambda_PS(M_KK) = %+.4f (zero boundary) / %+.4f (Morse); "
      "y_t(Lambda) = %.4f" % (lam0, lam176, ytL))
check("A1 gate-400 regression EXACT: lambda_PS(M_KK) = %+.3f / %+.3f "
      "(gate 400: -0.147 / -0.131) and y_t(M_KK) = %.4f (0.5639)"
      % (lam0, lam176, YT_MKK),
      abs(lam0 - (-0.147)) < 0.002 and abs(lam176 - (-0.131)) < 0.002
      and abs(YT_MKK - 0.5639) < 0.002)
d_req_0 = LAM_SM_CHECKPOINT - lam0
d_req_176 = LAM_SM_CHECKPOINT - lam176
check("A2 Delta_req regression: %+.3f / %+.3f (gate 400: +0.10..+0.12)"
      % (d_req_176, d_req_0), 0.09 < d_req_176 < 0.13 and 0.09 < d_req_0 < 0.13)

# ---------------------------------------------------------------- sc.419 core
# (self-contained rebuild of the sc.419 derived objects, with regression)
YT_LAM = ytL
RHO = YT_LAM / YT_MKK
EPS_INST = np.exp(-4.2)
ynu_K = np.array([0.2 * EPS_INST ** 2, 0.2 * EPS_INST ** 2, 3.0e-3])
YU_L = yu_K * RHO
YD_L = yd_K * RHO
YE_L = ye_K * RHO
YNU_L = ynu_K * RHO

lam_commit = (1.0 / (2 * G4L ** 2)) * float(
    3 * (YU_L ** 4).sum() + (YNU_L ** 4).sum()
    + 3 * (YD_L ** 4).sum() + (YE_L ** 4).sum())
Pv = (3 * YU_L + YNU_L) / 4.0
Qv = (3 * YD_L + YE_L) / 4.0
du = YU_L - YNU_L
dd = YD_L - YE_L
N2 = float((2 / G4L ** 2) * ((Pv ** 2).sum() + (Qv ** 2).sum())
           + (3 / (8 * G4L ** 2)) * ((du ** 2).sum() + (dd ** 2).sum()))
lam_lock = lam_commit / N2 ** 2
print("\n    [sc.419 regression] lambda band {%.4f, %.4f}, n^2 = %.4f"
      % (lam_commit, lam_lock, N2))
check("R1 sc.419 regression: derived boundary band {%.4f, %.4f} and "
      "n^2 = %.4f reproduced from the same committed chain "
      "(sc.419: {0.0884, 0.2937}, 0.5486)" % (lam_commit, lam_lock, N2),
      abs(lam_commit - 0.0884) < 0.001 and abs(lam_lock - 0.2937) < 0.002
      and abs(N2 - 0.5486) < 0.002)

# ---------------------------------------------------------------- B: boundaries
print("\n--- B: the derived boundary forks through the displayed beta ---")
lam_A, _ = run_pair(lam_commit)
lam_B, _ = run_pair(lam_lock)
print("    lambda_PS(M_KK) = %+.4f  [derived committed-scale boundary "
      "%.4f]" % (lam_A, lam_commit))
print("    lambda_PS(M_KK) = %+.4f  [derived lock-scale boundary %.4f]"
      % (lam_B, lam_lock))
print("    committed SM checkpoint: %+.3f" % LAM_SM_CHECKPOINT)
check("B1 THE BRACKETING RESULT: the two derived boundary readings map "
      "to lambda_PS(M_KK) = %+.4f and %+.4f, which BRACKET the "
      "committed SM checkpoint %+.3f: the closure question collapses "
      "onto the X1 norm fork (committed-anchor vs lock normalization), "
      "NOT onto a missing coupling"
      % (lam_A, lam_B, LAM_SM_CHECKPOINT),
      lam_A < LAM_SM_CHECKPOINT < lam_B)
# the boundary value that would exactly hit the checkpoint:
blo, bhi = lam_commit, lam_lock
for _ in range(60):
    bm = 0.5 * (blo + bhi)
    if run_pair(bm)[0] < LAM_SM_CHECKPOINT:
        blo = bm
    else:
        bhi = bm
lam_star = 0.5 * (blo + bhi)
# boundary parameterized by the Yukawa-scale factor s: lam(s) = lam_commit
# s^4, s = 1 committed-anchor reading, s = 1/n = 1.35 lock reading:
s_fit = (lam_star / lam_commit) ** 0.25
s_lock = 1.0 / sqrt(N2)
print("    exact-closure boundary: lambda*(Lambda) = %.4f "
      "(Yukawa-scale factor s* = %.3f; committed reading s = 1, lock "
      "reading s = 1/n = %.3f)" % (lam_star, s_fit, s_lock))
check("B2 the exact-closure boundary is INSIDE the derived band: "
      "lambda*(Lambda) = %.4f in (%.4f, %.4f); in fork language the "
      "Yukawa-scale factor s* = %.3f lies between the committed-anchor "
      "reading (s = 1) and the lock reading (s = 1/n = %.3f)"
      % (lam_star, lam_commit, lam_lock, s_fit, s_lock),
      lam_commit < lam_star < lam_lock and 1.0 < s_fit < s_lock)

# ---------------------------------------------------------------- C: Hessian
print("\n--- C: the exact canonical portal spectrum at the ell-background ---")


def su4_basis():
    Ts = []
    for i in range(4):
        for j in range(i + 1, 4):
            S = np.zeros((4, 4), dtype=complex)
            S[i, j] = S[j, i] = 0.5
            Ts.append(S)
            A = np.zeros((4, 4), dtype=complex)
            A[i, j] = -0.5j
            A[j, i] = 0.5j
            Ts.append(A)
    Ts.append(np.diag([1, -1, 0, 0]).astype(complex) / 2)
    Ts.append(np.diag([1, 1, -2, 0]).astype(complex) / (2 * sqrt(3)))
    Ts.append(np.diag([1, 1, 1, -3]).astype(complex) / (2 * sqrt(6)))
    return Ts


TS = su4_basis()
T15 = TS[-1]
tq = float(T15[0, 0].real)
tl = float(T15[3, 3].real)


def solve_raws(v, targets):
    cu, cd, su, sd = v
    M = np.array([[cu, cd, tq * su, tq * sd],
                  [cu, cd, tl * su, tl * sd],
                  [cd, cu, tq * sd, tq * su],
                  [cd, cu, tl * sd, tl * su]])
    R = np.zeros((3, 4))
    for f in range(3):
        rhs = np.array([targets[0][f], targets[1][f],
                        targets[2][f], targets[3][f]])
        R[f] = np.linalg.solve(M, rhs)
    return R


V_REF = np.array([0.64, 0.47, 0.37, 0.47])
TARG = (YU_L, YNU_L, YD_L, YE_L)
RAWS = solve_raws(V_REF, TARG)
Y1m = np.diag(RAWS[:, 0]).astype(complex)
Y2m = np.diag(RAWS[:, 1]).astype(complex)
G1m = np.diag(RAWS[:, 2]).astype(complex)
G2m = np.diag(RAWS[:, 3]).astype(complex)

# real-linear basis of the 128-dim (Phi + H15) field space:
# for each 2x2 slot (Phi or H_A) 4 complex entries -> 8 real directions.


def Y_of_component(kind, A, i, j, part):
    """the constant 24x24 block for one real field component."""
    E = np.zeros((2, 2), dtype=complex)
    E[i, j] = 1.0 if part == "re" else 1.0j
    Et = epsw @ E.conj() @ epsw.T
    if kind == "P":
        return np.kron(np.kron(E, I4), Y1m) + np.kron(np.kron(Et, I4), Y2m)
    return np.kron(np.kron(E, TS[A]), G1m) + np.kron(np.kron(Et, TS[A]), G2m)


CB = []          # constant blocks
LABEL = []
for i in range(2):
    for j in range(2):
        for part in ("re", "im"):
            CB.append(Y_of_component("P", None, i, j, part))
            LABEL.append(("P", None, i, j, part))
for A in range(15):
    for i in range(2):
        for j in range(2):
            for part in ("re", "im"):
                CB.append(Y_of_component("H", A, i, j, part))
                LABEL.append(("H", A, i, j, part))
CB = np.array(CB)
NDIM = len(CB)          # 128

# kinetic metric and canonical frame
Gk = np.zeros((NDIM, NDIM))
for a in range(NDIM):
    for b in range(a, NDIM):
        g = 4 * CPF * np.trace(dagger(CB[a]) @ CB[b]).real
        Gk[a, b] = Gk[b, a] = g
wG, VG = np.linalg.eigh(2 * Gk)
check("C1 the 128-dim kinetic metric is positive definite "
      "(min eig %.2e)" % wG.min(), wG.min() > 1e-10)
G12 = VG @ np.diag(np.sqrt(wG)) @ VG.T
Gm12 = VG @ np.diag(1 / np.sqrt(wG)) @ VG.T

# the ell-background in the 128 basis (uu and dd real components):
b_raw = np.zeros(NDIM)
b_raw[LABEL.index(("P", None, 0, 0, "re"))] = V_REF[0]
b_raw[LABEL.index(("P", None, 1, 1, "re"))] = V_REF[1]
b_raw[LABEL.index(("H", 14, 0, 0, "re"))] = V_REF[2]
b_raw[LABEL.index(("H", 14, 1, 1, "re"))] = V_REF[3]
nb = sqrt(float(b_raw @ (2 * Gk) @ b_raw))
b_raw = b_raw / nb                      # unit canonical background
Yb = np.tensordot(b_raw, CB, axes=1)

# light-doublet subspace: gauge-orbit of b under SU(2)_L (module right
# action) plus the phase direction: solve for the 128-vectors whose
# Y-image matches the transformed blocks.
t3 = np.diag([0.5, -0.5]).astype(complex)
t1 = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
t2 = np.array([[0, -0.5j], [0.5j, 0]], dtype=complex)
CBmat = CB.reshape(NDIM, -1)
CBls = np.concatenate([CBmat.real, CBmat.imag], axis=1)


def x_of_Y(Ytarget):
    tv = np.concatenate([Ytarget.ravel().real, Ytarget.ravel().imag])
    sol, res, rank, _ = np.linalg.lstsq(CBls.T, tv, rcond=None)
    resid = np.abs(CBls.T @ sol - tv).max()
    return sol, resid


light_vecs = [b_raw]
okl = True
for ta in (t1, t2, t3):
    dY = Yb @ np.kron(np.kron(-1j * ta, I4), np.eye(NF))
    xv, resid = x_of_Y(dY)
    okl &= resid < 1e-10
    light_vecs.append(xv)
check("C2 the light-doublet subspace (gauge orbit of the background) is "
      "inside the field space: SU(2)_L images solved with residual "
      "< 1e-10", okl)

# canonical-frame orthonormal light projector
Lc = np.array([G12 @ v for v in light_vecs]).T
Qc, _ = np.linalg.qr(Lc)
P_light = Qc @ Qc.T

# exact Hessian of V4 at the background (closed form)
K = dagger(Yb) @ Yb
Pi = np.array([dagger(CB[a]) @ Yb for a in range(NDIM)])
Si = Pi + np.transpose(Pi.conj(), (0, 2, 1))
H = np.zeros((NDIM, NDIM))
KY = [K @ dagger(CB[b]) for b in range(NDIM)]
for a in range(NDIM):
    Ca = CB[a]
    SiA = Si[a]
    for b in range(a, NDIM):
        term1 = 2 * np.trace((dagger(Ca) @ CB[b]
                              + dagger(CB[b]) @ Ca) @ K).real
        term2 = 2 * np.trace(SiA @ Si[b]).real
        H[a, b] = H[b, a] = 4 * CPF * (term1 + term2)

Hc = Gm12 @ H @ Gm12                     # canonical-frame Hessian
# regression: the background direction's quartic curvature = 12 lam/..:
bc = G12 @ b_raw
lam_from_H = float(bc @ Hc @ bc) / 12.0 * 2.0
check("C3 Hessian regression: the background-direction curvature "
      "reproduces the derived quartic (lambda from d2V/dx2 structure = "
      "%.4f vs %.4f)" % (lam_from_H, lam_lock),
      abs(lam_from_H - lam_lock) < 1e-6)

Hh = (np.eye(NDIM) - P_light) @ Hc @ (np.eye(NDIM) - P_light)
cs = np.linalg.eigvalsh(Hh) / 2.0        # m^2 = c x^2 coefficients
cs_light = np.linalg.eigvalsh(P_light @ Hc @ P_light) / 2.0
sum_c2_heavy = float((cs ** 2).sum())
sum_c2_light = float((cs_light ** 2).sum())
print("    heavy portal spectrum: %d nonzero modes, c in [%.4f, %.4f], "
      "sum c^2 = %.4f" % ((np.abs(cs) > 1e-10).sum(), cs.min(), cs.max(),
                          sum_c2_heavy))
print("    light block: sum c^2 = %.4f (12 lambda^2 = %.4f)"
      % (sum_c2_light, 12 * lam_lock ** 2))
check("C4 the master identity is regression-locked: the light-block "
      "sum c^2 = %.4f equals 12 lambda^2 = %.4f (the pure-quartic SM "
      "beta-numerator: c_h = 3 lambda, c_G = lambda x3 in |H|-"
      "normalized background units), so beta-additions read "
      "sum c^2 / 16pi^2" % (sum_c2_light, 12 * lam_lock ** 2),
      abs(sum_c2_light - 12 * lam_lock ** 2) < 1e-4)
check("C5 the complete heavy portal spectrum is computed: sum c^2 = "
      "%.4f over %d nonzero modes (all heavy H15 components + heavy "
      "doublets; Delta decouples at the SM background -- its composite "
      "block enters only through the y_nu^2-suppressed chi portal, "
      "sc.419 Q2)" % (sum_c2_heavy, int((np.abs(cs) > 1e-10).sum())),
      sum_c2_heavy > 0)

# ---------------------------------------------------------------- D: sign
print("\n--- D: the sign theorem ---")
extra = sum_c2_heavy
lam_probe, _ = run_pair(0.0176, extra16=extra)
check("D1 THE SIGN THEOREM: the scalar-portal beta-addition is a sum of "
      "squares (+%.3f in 16pi^2 units) and the committed chain "
      "integrates DOWNWARD from a fixed Lambda boundary, so the portal "
      "RUNNING channel LOWERS lambda_PS(M_KK) (%.3f -> %.3f): it "
      "ANTI-closes the positive Delta_req.  Gate-400 candidate (b)'s "
      "'right sign automatically' is CORRECTED (its magnitude "
      "arithmetic stands); closure can only come from the boundary "
      "and matching terms" % (extra, lam176, lam_probe),
      extra > 0 and lam_probe < lam176)

# ---------------------------------------------------------------- E: variant
print("\n--- E: the portal-running variant (Lambda-frozen upper bound) ---")
lam_pr_A, _ = run_pair(lam_commit, extra16=extra)
lam_pr_B, _ = run_pair(lam_lock, extra16=extra)
print("    with +sum c^2 frozen over the span: lambda_PS(M_KK) = "
      "%+.3f (committed-scale bd) / %+.3f (lock bd)"
      % (lam_pr_A, lam_pr_B))
check("E1 the Lambda-frozen portal-running variant (labelled UPPER bound "
      "of the anti-closing effect; the couplings shrink under downward "
      "running) moves lambda_PS(M_KK) to %+.3f / %+.3f: far below the "
      "checkpoint; the honest committed-scheme chain keeps the "
      "displayed beta (portal states at M_KK are threshold states, and "
      "their loop effect belongs to the matching, not the whole-span "
      "running)" % (lam_pr_A, lam_pr_B), lam_pr_A < -0.5)

# ---------------------------------------------------------------- F: matching
print("\n--- F: tree threshold and the finite matching band ---")
Z6_REF = np.array([0.0078, -0.0074, 0.0011])       # sc.419 values
dlam_tree = -float((Z6_REF ** 2).sum())
print("    derived Z6-type tree threshold: %.2e (negligible)" % dlam_tree)
check("F1 the derived tree threshold is NEGLIGIBLE: -sum Z6^2 = %.1e "
      "(|Z6| <= 0.01 on the family, sc.419) -- the O(1)-mixing tree "
      "candidate of gate 400(c) is NOT realized by the derived "
      "couplings; on the decoupling ray it is exactly this small"
      % dlam_tree, abs(dlam_tree) < 1e-3)
# finite matching: (1/16pi^2) sum_i c_i^2 * k_i with k_i = O(1) scheme
# constants + logs of the DECLARED mass pattern M_A in [1/2, 2] M_KK:
band_unit = sum_c2_heavy / LOOP
band = band_unit * log(2.0)
print("    finite matching per unit log: sum c^2/16pi^2 = %.4f; "
      "declared-pattern band (M_A in [1/2,2] M_KK): +-%.4f"
      % (band_unit, band))
check("F2 the finite matching band is QUANTIFIED: +-%.3f from the "
      "declared heavy-mass pattern alone (ln 2 units) -- comparable to "
      "a third of Delta_req: the heavy-mass pattern (declared, NOT "
      "derived -- the EW-hierarchy-class input certified irreducible in "
      "sc.409-418) is the single largest scheme uncertainty on any "
      "closure statement" % band, 0.005 < band < 0.2)

# ---------------------------------------------------------------- G: gauge fork
print("\n--- G: the perturbative-b gauge fork ---")
b4p, bLp, bRp = -31.0 / 3.0 + 16.0 / 3.0, -3.0 + 5.0, -7.0 / 3.0 + 5.0


def gauge_run(t):
    """one-loop PS running from the M_KK anchors with H15 content."""
    def run1(g0, b):
        den = 1.0 / (g0 * g0) - b * t / (8 * pi * pi)
        return 1.0 / sqrt(max(den, 1e-12))
    return (run1(G4c, b4p), run1(GLc, bLp), run1(GRc, bRp))


g4L_p, gLL_p, gRL_p = gauge_run(LSPAN)
lam176_p, _ = run_pair(0.0176, gauge_running=gauge_run)
lam_lock_p, _ = run_pair(lam_lock, gauge_running=gauge_run)
lam_commit_p, _ = run_pair(lam_commit, gauge_running=gauge_run)
print("    H15-content one-loop b's: (b4, bL, bR) = (%.2f, %.2f, %.2f); "
      "g(Lambda) = (%.3f, %.3f, %.3f)"
      % (b4p, bLp, bRp, g4L_p, gLL_p, gRL_p))
print("    lambda_PS(M_KK): Morse %+.3f; derived bd %+.3f / %+.3f"
      % (lam176_p, lam_commit_p, lam_lock_p))
check("G1 the perturbative-b fork (H15 loop content in the gauge "
      "running; committed conformal reading remains primary): "
      "lambda_PS(M_KK) shifts to %+.3f (Morse) / %+.3f / %+.3f "
      "(derived band) -- the derived band STILL brackets the "
      "checkpoint; the fork shifts the exact-closure point but not "
      "the structure" % (lam176_p, lam_commit_p, lam_lock_p),
      lam_commit_p < LAM_SM_CHECKPOINT < lam_lock_p)

# ---------------------------------------------------------------- H: verdict
print("\n--- H: the verdict table ---")
rows = [
    ("committed zero bd,  committed scheme", lam0),
    ("committed Morse bd, committed scheme", lam176),
    ("derived commit-scale bd (n-fork lo)  ", lam_A),
    ("derived lock-scale bd (n-fork hi)    ", lam_B),
    ("derived commit-scale bd, pert-b fork ", lam_commit_p),
    ("derived lock-scale bd,  pert-b fork  ", lam_lock_p),
]
print("    %-40s lambda_PS(M_KK)   miss vs -0.030" % "chain variant")
for name, lam in rows:
    print("    %-40s %+8.4f          %+.4f" % (name, lam,
                                              LAM_SM_CHECKPOINT - lam))
print("    tree threshold %.1e; matching band +-%.3f (declared masses); "
      "portal running anti-closes (D1)" % (dlam_tree, band))

miss_commit = LAM_SM_CHECKPOINT - lam176
miss_lo = LAM_SM_CHECKPOINT - lam_A
miss_hi = LAM_SM_CHECKPOINT - lam_B
miss_lo_p = LAM_SM_CHECKPOINT - lam_commit_p
check("H1 VERDICT (exit criterion decided by the numbers): outcome (c) "
      "-- the closure is BLOCKED BY ONE PRECISELY IDENTIFIED MISSING "
      "COEFFICIENT: the boundary-norm fork n of the X1 matching-norm "
      "theorem (committed-anchor reading n = %.3f vs unit-canonical "
      "lock n = 1).  The derived boundary band maps to lambda_PS(M_KK) "
      "in [%+.3f, %+.3f], BRACKETING the committed checkpoint %+.3f; "
      "the exact-closure point s* = %.3f lies INSIDE the fork (1, "
      "1.35).  On the "
      "committed-anchor branch the chain CLOSES WITHIN the declared-"
      "mass matching band (miss %+.3f vs +-%.3f; and %+.3f in the "
      "pert-b fork) -- a CONDITIONAL closure, at +-0.05-class "
      "lambda-precision, nowhere near an 0.1%% m_H postdiction -- "
      "while the lock branch FAILS outside the band (miss %+.3f).  "
      "Both improve on the committed-Morse miss %+.3f.  NOT outcome "
      "(a): the in-band closure holds only on one branch of an "
      "unresolved derived fork and its precision is the band, not "
      "0.1%%.  NOT plain (b): no fixed quantified factor -- the band "
      "brackets zero.  The named missing object: the resolution of "
      "the n-fork (equivalently, which normalization of the light-"
      "Higgs Yukawa block at Lambda is physical), plus the declared "
      "heavy-mass pattern setting the band (F2)"
      % (sqrt(N2), lam_A, lam_B, LAM_SM_CHECKPOINT, s_fit,
         miss_lo, band, miss_lo_p, miss_hi, miss_commit),
      lam_A < LAM_SM_CHECKPOINT < lam_B
      and abs(miss_lo) < band and abs(miss_hi) > band)

# ---------------------------------------------------------------- summary
npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 78)
print("Script 420: %d/%d checks passed." % (npass, len(checks)))
print("VERDICT (c): closure blocked by the X1 boundary-norm fork; "
      "derived band [%+.3f, %+.3f] brackets -0.030; committed-anchor "
      "branch closes within the +-%.3f declared-mass band (miss %+.3f; "
      "pert-b %+.3f) -- CONDITIONAL, not an 0.1%% postdiction; lock "
      "branch fails (miss %+.3f); exact closure at s* = %.3f; portal "
      "running anti-closes; tree threshold negligible."
      % (lam_A, lam_B, band, miss_lo, miss_lo_p, miss_hi, s_fit))
sys.exit(0 if npass == len(checks) else 1)
