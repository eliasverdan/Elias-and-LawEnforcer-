"""rc2_rate_and_mstar.py -- referee check (29 Oct 2026), written from scratch (imports nothing from the audit or the
record).

A. The width formula of the lattice convention, from explicit Dirac spinors:
     L = C eps_ijk (u_i^T Cc P_R d_j)(e^T Cc P_L u_k) + h.c.,  <pi0| eps (u^T Cc P_R d) P_L u |p> = P_L W0 u_p
   => Gamma = (m_p / 32 pi)(1 - m_pi^2/m_p^2)^2 |C W0|^2   (Aoki et al. PRD 96 (2017) 014506, eq. (1)).
B. The chiral form and the record's form, algebraically: with C = 2 c (c = coefficient of the vector-form operator,
   rc1) and W0 = alpha (1+D+F)/(sqrt2 f) (Aoki et al. 2017, app. A, eq. (26)), A gives Nath-Fileviez Perez's
   m_p/(16 pi f^2) (hep-ph/0601023, sec. 3.2); the record has m_p/(32 pi f^2).
C. M_* for the Super-K bound 2.4e34 yr, recomputed with independently coded running factors:
   - A_L: QCD, M_Z -> 2 GeV, two-loop alpha_s with an m_b threshold, one-loop gamma = 4 (two-loop gamma as variant,
     Nihei-Arafune coefficient);
   - A_SD: SM, M_Z -> m_R, one-loop anomalous dimensions (gamma_1, gamma_2, gamma_3) = (23/10 or 11/10, 9/2, 4)
     (re-derived in the referee report from gamma = -6 sum over same-bilinear pairs of T_i.T_j), along a two-loop SM
     gauge run from PDG MS-bar inputs at M_Z (not the record's Buttazzo inputs at M_t);
   - A_PS: m_R -> M_U, (gamma_4, gamma_L, gamma_R) = (15/2, 9/2, 9/2), one-loop PS running with b from a fresh count,
     starting from the record's couplings at m_R;
   - (M_U, alpha_U) per content from the record's table B2 (reproduced by the audit, link 2.4);
   - lattice W0 = <pi0|(ud)_R u_L|p> = -0.159/sqrt2 (Yoo et al. 2022, Table VIII, pi+ entry, isospin eq. (10)) and
     -0.131(4)(13) (Aoki et al. 2017, Table 4, pi0 entry), both MS-bar NDR at 2 GeV.
"""
import math
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.stdout.reconfigure(newline="\n")
PI = math.pi

# ============================================================================================ A. width from spinors
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
sig = [I2, np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]], dtype=complex),
       np.array([[1, 0], [0, -1]], dtype=complex)]
sigbar = [sig[0], -sig[1], -sig[2], -sig[3]]
gam = [np.block([[Z2, sig[m]], [sigbar[m], Z2]]) for m in range(4)]       # Weyl basis
g5 = 1j * gam[0] @ gam[1] @ gam[2] @ gam[3]
PL, PR = (np.eye(4) - g5) / 2, (np.eye(4) + g5) / 2
Cc = 1j * gam[2] @ gam[0]
assert np.allclose(Cc.T, -Cc) and np.allclose(Cc @ Cc, -np.eye(4))
for m in range(4):
    assert np.allclose(Cc @ gam[m] @ np.linalg.inv(Cc), -gam[m].T)
metric = np.diag([1.0, -1.0, -1.0, -1.0])


def slash(p):
    return sum(metric[m, m] * p[m] * gam[m] for m in range(4))


def spinors(p, mass, kind):
    """two independent solutions of (pslash - m) u = 0 (kind 'u') or (pslash + m) v = 0 (kind 'v'), normalised to
    the completeness relations sum u ubar = pslash + m, sum v vbar = pslash - m."""
    M = slash(p) - mass * np.eye(4) if kind == "u" else slash(p) + mass * np.eye(4)
    # projector onto the null space: (pslash + m)/(2m) for u (massive); for massless use pslash gamma^0 trick
    target = slash(p) + mass * np.eye(4) if kind == "u" else slash(p) - mass * np.eye(4)
    # columns of target span the solution space; orthonormalise w.r.t. psi^dagger psi and fix the normalisation by
    # requiring sum psi psibar = target
    U, s, Vh = np.linalg.svd(target)
    cols = U[:, :2] * np.sqrt(s[:2])
    out = [cols[:, 0], cols[:, 1]]
    # verify completeness: sum psi psibar where psibar = psi^dagger gamma^0
    comp = sum(np.outer(x, x.conj() @ gam[0]) for x in out)
    # rescale (generic: target is positive semi-definite times gamma0?): solve for a 2x2 metric if needed
    if not np.allclose(comp, target, atol=1e-10):
        # use the standard construction instead: psi = target @ xi for basis xi, then normalise
        xis = [np.array([1, 0, 0, 0], complex), np.array([0, 1, 0, 0], complex), np.array([0, 0, 1, 0], complex),
               np.array([0, 0, 0, 1], complex)]
        cand = [target @ x for x in xis]
        cand = [c for c in cand if np.linalg.norm(c) > 1e-9]
        # Gram matrix with psibar psi' = psi^dagger gamma0 psi'
        best = None
        for i in range(len(cand)):
            for j in range(i + 1, len(cand)):
                Bm = np.column_stack([cand[i], cand[j]])
                if np.linalg.matrix_rank(Bm, tol=1e-9) < 2:
                    continue
                # find 2x2 N with sum_k (Bm N)_k (Bm N)_k^bar = target -> Bm N N^dag Bm^dag gamma0 = target
                X = np.linalg.lstsq(Bm, target @ np.linalg.inv(gam[0]), rcond=None)[0]   # = N N^dag Bm^dag
                NN = np.linalg.lstsq(Bm.conj(), X.T, rcond=None)[0].T
                w, vec = np.linalg.eigh((NN + NN.conj().T) / 2)
                if np.min(w) < -1e-9:
                    continue
                Nm = vec @ np.diag(np.sqrt(np.clip(w, 0, None)))
                out = [Bm @ Nm[:, 0], Bm @ Nm[:, 1]]
                best = out
                break
            if best is not None:
                break
        out = best
        comp = sum(np.outer(x, x.conj() @ gam[0]) for x in out)
    assert np.allclose(comp, target, atol=1e-9), kind
    assert all(np.allclose(M @ x, 0, atol=1e-9) for x in out)
    return out


mp, mpi = 0.938272, 0.134977
Ee = (mp ** 2 - mpi ** 2) / (2 * mp)
k = np.array([mp, 0, 0, 0.0])
pe = np.array([Ee, 0, 0, Ee])                 # massless positron along +z
up = spinors(k, mp, "u")
ve = spinors(pe, 0.0, "v")
W0, Cw = 0.1, 1.0                             # arbitrary normalisation; the ratio is what is checked
for lab, P in (("e^T C P_L u (positron from the e_L field)", PL), ("e^T C P_R u (positron from e_R)", PR)):
    msq = 0.0
    for v in ve:
        for u in up:
            amp = Cw * W0 * (v @ Cc @ P @ u)      # v^T Cc P u ; P_L (W0) u_p is the quark-side spinor
            msq += abs(amp) ** 2
    msq_avg = msq / 2
    print(f"A  {lab}: spin-averaged |M|^2 / |C W0|^2 = {msq_avg / (Cw * W0) ** 2:.6f}; "
          f"(m_p^2 - m_pi^2)/2 = {(mp ** 2 - mpi ** 2) / 2:.6f}")
    pmag = Ee
    Gam = pmag / (8 * PI * mp ** 2) * msq_avg
    Gam_formula = mp / (32 * PI) * (1 - mpi ** 2 / mp ** 2) ** 2 * (Cw * W0) ** 2
    print(f"   Gamma (two-body phase space) / [m_p/(32 pi) (1 - m_pi^2/m_p^2)^2 |C W0|^2] = {Gam / Gam_formula:.6f}")
# the W1 term: P_L (-i qslash/m_p) W1 u_p with q = p_e drops for a massless positron
msq1 = sum(abs(v @ Cc @ PL @ slash(pe) @ u) ** 2 for v in ve for u in up)
print(f"   W1 structure v^T C P_L pslash_e u_p summed |.|^2 = {msq1:.2e} (zero for m_e = 0)")

# ============================================================================================ B. chiral / record forms
print("=" * 110)
alpha17, f17, DF17 = 0.0144, 0.131, 0.80 + 0.47       # Aoki et al. 2017 eq. (23) and app. A inputs
w_chpt17 = alpha17 * (1 + DF17) / (math.sqrt(2) * f17)
w_rec = 0.0144 * 2.267 / 0.130
print(f"B  LO ChPT pi0 amplitude alpha(1+D+F)/(sqrt2 f), 2017 inputs: {w_chpt17:.4f} GeV^2; direct lattice 0.131 "
      f"-> ChPT / direct = {w_chpt17 / 0.131:.3f}")
alpha22, f22, DF22 = 0.01257, 0.1306, 0.80 + 0.47
w_chpt22 = alpha22 * (1 + DF22) / (math.sqrt(2) * f22)
print(f"   2022 inputs (alpha = -0.01257(111)): {w_chpt22:.4f} GeV^2; direct 0.159/sqrt2 = {0.159 / math.sqrt(2):.4f} "
      f"-> ChPT / direct = {w_chpt22 / (0.159 / math.sqrt(2)):.3f}")
print(f"   record's effective amplitude alpha_H(1+D+F)/f_pi = {w_rec:.4f} = sqrt2 x {w_rec / math.sqrt(2):.4f} "
      f"(the pi+ ChPT amplitude, eq. (26) times sqrt2)")
# Gamma_lattice with C = 2c and W0 = alpha(1+D+F)/(sqrt2 f) vs Nath-FP vs record, per unit |c|^2, no phase space
G_lat = 1 / (32 * PI) * (2.0) ** 2 * (1 / 2)          # x m_p alpha^2 (1+D+F)^2 / f^2
G_nfp = 1 / (16 * PI)
G_rec = 1 / (32 * PI)
print(f"   prefactors of m_p alpha^2 (1+D+F)^2 |c|^2 / f^2: lattice-derived {G_lat:.6f}, Nath-FP 1/(16 pi) = {G_nfp:.6f}, "
      f"record 1/(32 pi) = {G_rec:.6f};  lattice/record = {G_lat / G_rec:.3f}")

# ============================================================================================ C. running factors
print("=" * 110)
MZ, MB, MU2 = 91.1876, 4.18, 2.0
AS_MZ = 0.1180


def run_as(a0, mu0, mu1, nf, loops=2):
    b0 = 11 - 2 * nf / 3
    b1 = 102 - 38 * nf / 3

    def rhs(t, y):
        a = y[0]
        return [-(b0 / (2 * PI)) * a * a - ((b1 / (8 * PI * PI)) * a ** 3 if loops == 2 else 0.0)]
    return solve_ivp(rhs, (math.log(mu0), math.log(mu1)), [a0], rtol=1e-12, atol=1e-15, dense_output=True)


def A_L(loops_as=2, gamma2=False):
    s5 = run_as(AS_MZ, MZ, MB, 5, loops_as)
    a_mb = s5.y[0, -1]
    s4 = run_as(a_mb, MB, MU2, 4, loops_as)
    tot = 0.0
    for s, nf, lo, hi in ((s5, 5, MB, MZ), (s4, 4, MU2, MB)):
        def f(t, s=s, nf=nf):
            a = s.sol(t)[0] / (4 * PI)
            g = 4 * a
            if gamma2:   # Nihei-Arafune two-loop anomalous dimension (14/3 + 4 nf/9 + Delta), Delta = 0 (NDR)
                g += (14 / 3 + 4 * nf / 9) * a * a
            return g
        tot += quad(f, math.log(lo), math.log(hi))[0]
    return math.exp(tot), s4.y[0, -1]


AL1, as2 = A_L(2, False)
AL2, _ = A_L(2, True)
AL1b, _ = A_L(1, False)
print(f"C  A_L(M_Z -> 2 GeV): one-loop gamma {AL1:.4f} (alpha_s two-loop; alpha_s(2 GeV) = {as2:.4f}); "
      f"two-loop gamma {AL2:.4f}; one-loop alpha_s {AL1b:.4f}")

# SM two-loop gauge run from PDG MS-bar inputs at M_Z (GUT-normalised g1), y_t one loop from y_t(M_Z) ~ 0.95
ainv_em, s2w = 127.951, 0.23122
a1 = 1 / ((3 / 5) * (1 - s2w) * ainv_em)
a2 = 1 / (s2w * ainv_em)
b_sm = np.array([41 / 10, -19 / 6, -7.0])
B_sm = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
Cy = np.array([17 / 10, 3 / 2, 2.0])


def sm_rhs(t, y):
    ainv = y[:3]
    yt = y[3]
    al = 1 / ainv
    d = -b_sm / (2 * PI) - (B_sm @ al) / (8 * PI * PI) + Cy * yt * yt / (32 * PI ** 3)
    g = 4 * PI * al
    dyt = yt / (16 * PI * PI) * (4.5 * yt * yt - 8 * g[2] - 2.25 * g[1] - 0.85 * g[0])
    return [*d, dyt]


y0 = [1 / a1, 1 / a2, 1 / AS_MZ, 0.95]
sm = solve_ivp(sm_rhs, (math.log(MZ), math.log(1e17)), y0, rtol=1e-11, atol=1e-12, dense_output=True)
tR = brentq(lambda t: sm.sol(t)[0] - 0.6 * sm.sol(t)[1] - 0.4 * sm.sol(t)[2], math.log(1e11), math.log(1e16))
mR_here = math.exp(tR)
print(f"   own SM run (PDG MS-bar at M_Z, two loops): m_R = {mR_here:.4e} GeV (record 4.5180e13); "
      f"1/alpha_i(m_R) = {sm.sol(tR)[0]:.3f}, {sm.sol(tR)[1]:.3f}, {sm.sol(tR)[2]:.3f} (record 41.36, 42.97, 38.94)")
mR = 4.5179895e13
tRr = math.log(mR)
Iint = [quad(lambda t, i=i: 1 / sm.sol(t)[i], math.log(MZ), tRr)[0] for i in range(3)]
ASD = {"e^c": math.exp((23 / 10 * Iint[0] + 9 / 2 * Iint[1] + 4 * Iint[2]) / (4 * PI)),
       "e": math.exp((11 / 10 * Iint[0] + 9 / 2 * Iint[1] + 4 * Iint[2]) / (4 * PI))}
# one-loop analytic cross-check with the classic exponents
ai_MZ = [1 / a1, 1 / a2, 1 / AS_MZ]
ai_R = list(sm.sol(tRr)[:3])
an_ec = (ai_MZ[2] / ai_R[2]) ** (-2 / 7) * (ai_MZ[1] / ai_R[1]) ** (-27 / 38) * (ai_MZ[0] / ai_R[0]) ** (23 / 82)
an_e = (ai_MZ[2] / ai_R[2]) ** (-2 / 7) * (ai_MZ[1] / ai_R[1]) ** (-27 / 38) * (ai_MZ[0] / ai_R[0]) ** (11 / 82)
print(f"   A_SD(M_Z -> m_R): e^c {ASD['e^c']:.4f}, e {ASD['e']:.4f} (along the run); classic exponents 2/7, 27/38, "
      f"23/82 | 11/82 with the endpoint couplings: {an_ec:.4f}, {an_e:.4f}")

# PS: one-loop b from a fresh count; scalars (r4, rL, rR, n_complex) with n = 1/2 for real
T4 = {"1": 0.0, "4": 0.5, "6": 1.0, "10": 3.0, "15": 4.0, "20p": 8.0}
D4 = {"1": 1, "4": 4, "6": 6, "10": 10, "15": 15, "20p": 20}
T2 = {"1": 0.0, "2": 0.5, "3": 2.0}
D2 = {"1": 1, "2": 2, "3": 3}


def b_ps(scalars):
    b = np.array([-11 / 3 * 4, -11 / 3 * 2, -11 / 3 * 2])
    # three families of (4,2,1) + (4b,1,2) Weyl: 2/3 T per Weyl
    for (r4, rL, rR, nW) in (("4", "2", "1", 3), ("4", "1", "2", 3)):
        b += nW * (2 / 3) * np.array([T4[r4] * D2[rL] * D2[rR], T2[rL] * D4[r4] * D2[rR], T2[rR] * D4[r4] * D2[rL]])
    for (r4, rL, rR, n) in scalars:
        b += n * (1 / 3) * np.array([T4[r4] * D2[rL] * D2[rR], T2[rL] * D4[r4] * D2[rR], T2[rR] * D4[r4] * D2[rL]])
    return b


Hd = ("1", "2", "2", 1)
S15 = ("15", "2", "2", 1)
TR = ("10", "1", "3", 1)
TL = ("10", "3", "1", 1)
SIX = ("6", "1", "1", 2)
R15 = ("15", "1", "1", 0.5)
R20 = ("20p", "1", "1", 0.5)
CONT = {"K0": [], "K1": [Hd, TR, TL], "K2": [Hd, S15, TR, TL, SIX], "K3": [Hd, TR, TL, S15],
        "K2+X3": [Hd, S15, TR, TL, SIX, R20], "K2+X6": [Hd, S15, TR, TL, SIX, R15, R20]}
REC = {"K0": (1.319e15, 44.74), "K1": (8.633e14, 40.72), "K2": (1.353e15, 37.25), "K3": (1.004e15, 37.76),
       "K2+X3": (3.318e15, 35.71), "K2+X6": (6.195e15, 34.64)}
AUDIT_MSTAR = {"K0": 5.123e15, "K1": 5.347e15, "K2": 5.645e15, "K3": 5.577e15, "K2+X3": 5.861e15, "K2+X6": 6.023e15}
AUDIT_APS = {"K0": 1.109, "K1": 1.099, "K2": 1.121, "K3": 1.109, "K2+X3": 1.159, "K2+X6": 1.187}
ai4_R, aiL_R = 38.94, 42.97          # record's couplings at m_R (alpha_4 = alpha_3, alpha_L = alpha_R = alpha_2)


def A_PS(b, MU):
    L = math.log(MU / mR)
    tot = 0.0
    for gam_, ai0, bb in ((7.5, ai4_R, b[0]), (4.5, aiL_R, b[1]), (4.5, aiL_R, b[2])):
        # integral of alpha dt with 1/alpha(t) = ai0 - bb t/(2 pi)
        if abs(bb) < 1e-12:
            I = L / ai0
        else:
            I = (2 * PI / bb) * math.log(ai0 / (ai0 - bb * L / (2 * PI)))
        tot += gam_ * I / (4 * PI)
    return math.exp(tot)


HBAR, YR = 6.582119569e-25, 3.15576e7
VUD = 0.97367
W0S = {"2022": 0.159 / math.sqrt(2), "2017": 0.131}


def gamma(M, aU, aps, w0, so10=True, AL=AL1):
    g2M2 = 4 * PI * aU / M ** 2
    ce = (1 + VUD ** 2) if so10 else 1.0
    br = (ASD["e^c"] * (1 + VUD ** 2)) ** 2 + (ASD["e"] * ce) ** 2
    return mp / (32 * PI) * (1 - mpi ** 2 / mp ** 2) ** 2 * AL ** 2 * w0 ** 2 * g2M2 ** 2 * aps ** 2 * br


def gamma_record(M, aU):
    k = 4 * PI * aU / (2 * M ** 2)
    return 0.938 / (32 * PI * 0.130 ** 2) * 0.0144 ** 2 * 2.5 ** 2 * 2.267 ** 2 * k ** 2 * (1 + (1 + 0.974 ** 2) ** 2)


def mstar(G, bound=2.4e34):
    return math.exp(brentq(lambda lnM: math.log(HBAR / G(math.exp(lnM)) / YR / bound), math.log(1e14), math.log(1e17)))


print("=" * 110)
print("C  M_* (Super-K tau/B(p -> e+ pi0) > 2.4e34 yr), referee's running factors; record (M_U, alpha_U)")
print(f"   {'content':7s} {'b4':>6s} {'bL':>6s} {'A_PS':>6s} {'(audit)':>7s} {'M*_rec':>10s} {'M*_2022':>10s} {'(audit)':>10s} "
      f"{'M*_2017':>10s} {'M_U/M*22':>9s} {'M_U/M*17':>9s} {'tau22(M_U)':>11s}")
for name, sc in CONT.items():
    MU, ainv = REC[name]
    aU = 1 / ainv
    b = b_ps(sc)
    aps = A_PS(b, MU)
    ms_rec = mstar(lambda M: gamma_record(M, aU))
    ms22 = mstar(lambda M: gamma(M, aU, aps, W0S["2022"]))
    ms17 = mstar(lambda M: gamma(M, aU, aps, W0S["2017"]))
    tau22 = HBAR / gamma(MU, aU, aps, W0S["2022"]) / YR
    print(f"   {name:7s} {b[0]:6.3f} {b[1]:6.3f} {aps:6.3f} {AUDIT_APS[name]:7.3f} {ms_rec:10.3e} {ms22:10.3e} "
          f"{AUDIT_MSTAR[name]:10.3e} {ms17:10.3e} {MU / ms22:9.3f} {MU / ms17:9.3f} {tau22:11.2e}")
name = "K2+X6"
MU, ainv = REC[name]
aU = 1 / ainv
aps = A_PS(b_ps(CONT[name]), MU)
for lab, kw in (("no X' (SU(5)-type bracket)", dict(so10=False)), ("two-loop gamma in A_L", dict(AL=AL2))):
    ms = mstar(lambda M: gamma(M, aU, aps, W0S["2022"], **kw))
    print(f"   K2+X6 variant, {lab:28s}: M_* = {ms:.3e}, M_U/M_* = {MU / ms:.3f}")
# total A against the record's 2.5
print(f"   total A = A_L A_SD A_PS for K2+X6: e^c {AL1 * ASD['e^c'] * aps:.3f}, e {AL1 * ASD['e'] * aps:.3f}; for K1: "
      f"e^c {AL1 * ASD['e^c'] * A_PS(b_ps(CONT['K1']), REC['K1'][0]):.3f}  (record A_R = 2.5)")
# what the record's rate would have been with only the factor-2 fixed (chiral alpha_H, A_R = 2.5, no X', no phase space)
ms_f2 = mstar(lambda M: 2 * gamma_record(M, aU))
print(f"   K2+X6 with only the factor 2 restored in the record's formula: M_* = {ms_f2:.3e} (x {ms_f2 / mstar(lambda M: gamma_record(M, aU)):.4f}), "
      f"M_U/M_* = {MU / ms_f2:.3f}")
# W0 uncertainty translated to M_*
for lab, w, dw in (("2022", 0.159 / math.sqrt(2), math.sqrt(0.015 ** 2 + 0.020 ** 2 + 0.025 ** 2) / math.sqrt(2)),
                   ("2017", 0.131, math.sqrt(0.004 ** 2 + 0.013 ** 2))):
    print(f"   W0 {lab}: {w:.4f} +- {dw:.4f} ({100 * dw / w:.0f} %) -> M_* +- {50 * dw / w:.1f} % from W0 alone")
