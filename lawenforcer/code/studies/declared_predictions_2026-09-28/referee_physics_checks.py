"""referee_physics_checks.py -- pre-freeze physics referee of the DIP draft (design.txt), 28 Sep 2026.

Small, independent checks of load-bearing numbers in design.txt. Nothing here is frozen; nothing outside this folder
is written. Inputs are copied from design.txt / theory_seesaw.py / theory_gauge_run1_output.txt (repo values) and
flagged where they are from memory.

 (1) B4 counterfactual proton lifetime (design sec. 2 D2 formula) at M_S = m_R, |y y'| = 1, 1e-2, 1e-4, and the
     mass-eigenstate form of the diquark-leptoquark propagator (the "maximal mixing mu^2 = M^2" case of the draft
     has a massless eigenstate).
 (2) B4 counterfactual n-nbar time (design D2 formula).
 (3) T0 lightest-mass bound WITH eta, by direct minimisation over Majorana phases (the draft scales the scoping
     Monte Carlo by eta, assuming the 1/m1 regime; the scoping table (b') shows the bound is far from 1/f_max).
 (4) Sigma(m_l) for the DESI oscillation-prior bound m_l < 0.023 eV (arXiv:2503.14744), NO and IO.
 (5) The PQ-span argument of design D1 in the reduced quaternion model: V = Y+ (x) H + Y- (x) iH (real span),
     closure under multiplication by i for one and three families.
"""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts' / '_deps'))   # scipy (run1 lacked it)
import numpy as np
from scipy.optimize import minimize

PI = math.pi
HBAR_GEV_S = 6.582119569e-25
YR = 3.15576e7

print('referee_physics_checks.py (physics referee, 28 Sep 2026)')

# ---------------------------------------------------------------------------------------------------------------
# (1) proton counterfactual
mR = 4.51803e13            # repo: jl_fits 'LR|central'
mp = 0.938272
f_pi = 0.130               # from memory (design sec. 0.4)
alpha_H = 0.0144           # GeV^3, Aoki et al. 2017 (from memory)
A_R = 1.25
DF = 1.267
def tau_p_years(C):
    G = mp / (32 * PI * f_pi ** 2) * alpha_H ** 2 * A_R ** 2 * (1 + DF) ** 2 * abs(C) ** 2
    return HBAR_GEV_S / G / YR
print('\n(1) p -> e+ pi0 counterfactual, design formula Gamma = m_p/(32 pi f_pi^2) aH^2 A_R^2 (1+D+F)^2 |C|^2')
for yy in (1.0, 1e-2, 1e-4):
    C = yy / mR ** 2
    print('    |y y\'| = %.0e, C = |yy\'|/m_R^2: tau = %.2e yr (D7: 2.4e34 yr; B4 threshold 2.4e32 yr)' % (yy, tau_p_years(C)))
yy_max = math.sqrt(tau_p_years(1.0 / mR ** 2) / 2.4e34)
print('    D7 bound on |y y\'| at M_S = m_R: %.1e' % yy_max)
# mass-eigenstate form: two states of masses M1 <= M2 mixed by angle th: C = y y' s c (1/M1^2 - 1/M2^2)
print('    mass-eigenstate form C = yy\' sin(th)cos(th)(1/M1^2 - 1/M2^2): the draft\'s "mu^2 = M^2" point has a massless')
print('    eigenstate (M^2 - mu^2 = 0). With M1 = m_R, M2 -> infinity, th = pi/4: C = yy\'/(2 m_R^2):')
print('    |y y\'| = 1e-2 -> tau = %.2e yr ; with M2 = 2 m_R: C = yy\' (3/8)/m_R^2 -> tau = %.2e yr'
      % (tau_p_years(0.5e-2 / mR ** 2), tau_p_years(0.375e-2 / mR ** 2)))
print('    single complex S_R with both Yukawas (no mixing needed in R-PS: y S (QQ) + y\' S* (u^c e^c) is PS invariant')
print('    because 6 = 6bar): C = yy\'/M_S^2 exactly; tau(1e-2) = %.2e yr' % tau_p_years(1e-2 / mR ** 2))
C_pl = 1.0 / 2.435e18 ** 2
print('    QQQL/Mbar_Pl^2: tau = %.1e yr (draft: ~1e44)' % tau_p_years(C_pl))
C_lam = 1.0 / 1.345e15 ** 2
print('    V-MIN counterfactual (S at Lambda = 1.345e15): tau(|yy\'|=1) = %.1e yr, tau(1e-2) = %.1e yr'
      % (tau_p_years(C_lam), tau_p_years(1e-2 * C_lam)))

# ---------------------------------------------------------------------------------------------------------------
# (2) n-nbar counterfactual
gR = 0.540744
w = math.sqrt(2) * mR / gR
O6 = 1e-4                  # GeV^6 (Rinaldi et al. 2019, from memory)
dm = 1.0 * w * 1.0 * O6 / mR ** 6
print('\n(2) n-nbar counterfactual: w = %.4e GeV, delta m = %.2e GeV, tau_nnbar = %.1e s (draft: ~1e47 s; D9 4.7e8 s)'
      % (w, dm, HBAR_GEV_S / dm))

# ---------------------------------------------------------------------------------------------------------------
# (3) T0 with eta: direct minimisation of sigma_max(M_R) over the Majorana phases
V = 246.22
yt_mR = 0.45848
mt_mR = yt_mR * V / math.sqrt(2)
supp = 0.9045              # repo theory_seesaw_run2
mD = np.array([1.27e-3 / 171.7 * supp * mt_mR, 0.619 / 171.7 * supp * mt_mR, mt_mR])   # from memory (XZZ 2008)
eta = 0.7821               # repo design_eta_check_run2
NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=math.radians(212), dm21=7.49e-5, dm31=2.513e-3)

def pmns(s12sq, s13sq, s23sq, delta, a21=0.0, a31=0.0):
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = np.exp(-1j * delta)
    U = np.array([[c12 * c13, s12 * c13, s13 * e],
                  [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                  [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])
    return U @ np.diag([1, np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)])

def ckm():
    return pmns(0.2250 ** 2, 0.00369 ** 2, 0.0418 ** 2, 1.14)

def smax(m1, a21, a31, MDm, et):
    m = np.array([m1, math.sqrt(m1 ** 2 + NO['dm21']), math.sqrt(m1 ** 2 + NO['dm31'])])
    U = pmns(NO['s12'], NO['s13'], NO['s23'], NO['d'], a21, a31)
    mnu_Mt = U.conj() @ np.diag(m) @ U.conj().T * 1e-9
    mnu_mR = mnu_Mt / et
    MR = -MDm.T @ np.linalg.inv(mnu_mR) @ MDm
    return np.linalg.svd(MR, compute_uv=False).max()

def min_smax(m1, MDm, et):
    grid = np.linspace(0, 2 * PI, 37)[:-1]
    best = []
    for a in grid:
        for b in grid:
            best.append((smax(m1, a, b, MDm, et), a, b))
    best.sort()
    out = best[0][0]
    for s0, a, b in best[:4]:
        r = minimize(lambda x: math.log(smax(m1, x[0], x[1], MDm, et)), [a, b], method='Nelder-Mead',
                     options=dict(xatol=1e-6, fatol=1e-10, maxiter=400))
        out = min(out, math.exp(r.fun))
    return out

def m1_bound(cap, MDm, et):
    ms = np.logspace(-4, -1.5, 60)
    vals = np.array([min_smax(m, MDm, et) for m in ms])
    ok = vals <= cap
    if not ok.any():
        return None
    i = np.argmax(ok)
    if i == 0:
        return ms[0]
    # refine by bisection in log m1 between ms[i-1] (fails) and ms[i] (passes)
    lo, hi = math.log(ms[i - 1]), math.log(ms[i])
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        if min_smax(math.exp(mid), MDm, et) <= cap:
            hi = mid
        else:
            lo = mid
    return math.exp(hi)

def Sig(m1):
    return m1 + math.sqrt(m1 ** 2 + NO['dm21']) + math.sqrt(m1 ** 2 + NO['dm31'])

w103 = math.sqrt(2) * 4.5180e13 / 0.540761
print('\n(3) T0 NO lightest-mass bound by direct phase minimisation (delta central), w = %.4e GeV' % w103)
for VLn in ('1', 'CKM'):
    VL = np.eye(3) if VLn == '1' else ckm()
    MDm = VL.conj().T @ np.diag(mD) @ VL
    for et in (1.0, eta):
        for fm in (1.0, 1.5, 1.581, 2.0):
            b = m1_bound(fm * w103, MDm, et)
            if b is None:
                print('    V_L = %-3s eta = %.4f f_max = %.3f: no accepted point up to m1 = 0.03 eV' % (VLn, et, fm))
            else:
                print('    V_L = %-3s eta = %.4f f_max = %.3f: m1_min = %.3e eV, Sigma_min = %.5f eV, 0.0642 - Sigma = %.4f eV'
                      % (VLn, et, fm, b, Sig(b), 0.0642 - Sig(b)))

# ---------------------------------------------------------------------------------------------------------------
# (4) DESI oscillation-prior bound
ml = 0.023
print('\n(4) DESI DR2 + CMB, oscillation prior (arXiv:2503.14744): m_l < 0.023 eV (95 %%) -> Sigma(NO) = %.4f eV'
      % Sig(ml))
print('    D2 (Sigma < 0.0642 eV, degenerate-mass prior Sigma >= 0) applied to NO gives m_1 < 4.25e-3 eV: a different prior,')
print('    not an inconsistency of the data sheet.')

# ---------------------------------------------------------------------------------------------------------------
# (5) PQ-span argument, reduced quaternion model (weak 2x2 blocks, family n x n)
rng = np.random.default_rng(1)
qb = [np.eye(2, dtype=complex), 1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]),
      1j * np.array([[1, 0], [0, -1]])]
def span_basis(Yp, Ym):
    vecs = []
    for q in qb:
        for M in (np.kron(Yp, q), np.kron(Ym, 1j * q)):
            vecs.append(np.concatenate([M.real.ravel(), M.imag.ravel()]))
    return np.array(vecs).T
def closure_residual(Yp, Ym):
    B = span_basis(Yp, Ym)
    Q, _ = np.linalg.qr(B)
    r = 0.0
    for q in qb:
        for M in (np.kron(Yp, q), np.kron(Ym, 1j * q)):
            iM = 1j * M
            v = np.concatenate([iM.real.ravel(), iM.imag.ravel()])
            r = max(r, np.linalg.norm(v - Q @ (Q.T @ v)) / np.linalg.norm(v))
    return r
print('\n(5) PQ span test: residual of i*V outside V (0 = closed = PQ exact on the Dirac span)')
yp, ym = 0.7, 0.3
print('    one family, real y+ = %.1f, y- = %.1f: %.2e' % (yp, ym, closure_residual(np.array([[yp]]), np.array([[ym]]))))
print('    one family, complex y+, y-: %.2e' % closure_residual(np.array([[0.7 + 0.2j]]), np.array([[0.3 - 0.5j]])))
Yu = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yu = Yu + Yu.conj().T
Yd = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yd = Yd + Yd.conj().T
print('    three families, independent Hermitian Y_u, Y_d: %.2e' % closure_residual((Yu + Yd) / 2, (Yu - Yd) / 2))
print('    three families, Y_d = 0.3 Y_u (real ratio): %.2e' % closure_residual((1.3 * Yu) / 2, (0.7 * Yu) / 2))
print('\ndone')
