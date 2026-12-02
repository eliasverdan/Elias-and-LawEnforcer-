"""verify_numbers.py -- agent "verifier", 28 Sep 2026 (pre-freeze check of protocol_v2.txt; not a frozen test).

Re-derives, by code paths independent of edit_numbers.py / edit_b4_routes.py where possible, the numbers the DIP
verdict and its expectations rest on:
  (A) SM two-loop trajectory (engine sm_rhs, the frozen engine), parity root m_R; eta to M_Z and M_t by integrating
      d ln kappa/dt as an extra ODE component (not quad); the one-loop light-quark suppression s the same way;
  (B) Lambda(MENU-LR): one loop from hand-derived b = (4/3, 26/3, 26/3) (analytic), two loops with the engine ps_rhs;
      f_max by BACKWARD integration from f(Lambda) = sqrt(4 pi) (the editor shoots forward), with a monotonicity check;
      also c_f = 4 and the sqrt(2 pi) ceiling; and a fully hand-written one-loop PS run as a cross-check;
  (C) B4 counterfactual lifetimes (route 1, route 2 at its admissible maximum), C0 and V-mu; n-nbar;
  (D) heavy-vector masses from explicit generators acting on the vevs of (10,1,3) (M2) and (4,1,2) (M3);
  (E) T0 m_1,min / m_3,min by own phase minimisation (72 x 72 grid + Powell polish) and own bisection in log m;
      primary (V_L = CKM, eta(M_Z), f_max), V_L = 1, eta(M_t), eta = 1, IO; the K8 scoping setting and its grid index;
  (F) T2 heavy ratios and ceiling; K6 numbers; IO m_bb floor; T0 m_bb maximum on the D2' accepted set (spot check).
pt_engine is imported FIRST (before numpy), so numpy 2.5.3 from SR/scripts/_deps is used. Nothing is written except
stdout.
"""
import sys, math, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import pt_engine as E  # noqa: E402  (first: puts _deps on sys.path)
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize, brentq  # noqa: E402

print('numpy', np.__version__, np.__file__)
PI = math.pi
K1 = 1 / (16 * PI ** 2)
V = 246.22


def hdr(s):
    print('\n' + '=' * 100 + '\n' + s + '\n' + '=' * 100, flush=True)


# ============================================================================================ (A)
hdr('(A) SM trajectory, parity root, eta (ODE), suppression s (ODE)')
inp = E.INPUTS
cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
tMt, tMZ = math.log(inp['Mt']), math.log(inp['MZ'])


def rhs_aug(t, y):
    d = E.sm_rhs(t, y[:5], 2, False)
    g2, yt, lam = y[1], y[3], y[4]
    dlnk = K1 * (-3 * g2 ** 2 + 4 * lam + 6 * yt ** 2)       # Antusch et al., lambda|H|^4 normalisation
    dlns = -1.5 * K1 * yt ** 2                                # d ln(y_u/y_t)/dt, one loop
    return list(d) + [dlnk, dlns]


y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam'], 0.0, 0.0]
up = solve_ivp(rhs_aug, (tMt, math.log(1e16)), y0, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
dn = solve_ivp(rhs_aug, (tMt, tMZ), y0, method='DOP853', rtol=1e-12, atol=1e-14)
lnk_MZ = dn.y[5, -1]
Gpar = lambda t: 1 / up.sol(t)[0] ** 2 - 0.6 / up.sol(t)[1] ** 2 - 0.4 / up.sol(t)[2] ** 2
tR = brentq(Gpar, math.log(1e12), math.log(1e15), xtol=1e-13)
mR = math.exp(tR)
g1R, g2R, g3R, ytR, lamR, lnkR, lnsR = up.sol(tR)
eta_Mt = math.exp(-(lnkR - 0.0))
eta_MZ = math.exp(-(lnkR - lnk_MZ))
s_sup = math.exp(lnsR)
w = math.sqrt(2) * mR / g2R
print('m_R = %.6e GeV ; g2 = %.6f ; g3 = %.6f ; y_t = %.5f ; lambda = %.5f' % (mR, g2R, g3R, ytR, lamR))
print('eta(m_R -> M_Z) = %.5f ; eta(m_R -> M_t) = %.5f ; s = %.5f ; w = %.5e GeV' % (eta_MZ, eta_Mt, s_sup, w))
print('K1-type check vs jl_fits LR|central m_R = 4.51803e13, gL = 0.540744: rel %.1e, %.1e'
      % (mR / 4.51803e13 - 1, g2R / 0.540744 - 1))
sw2 = (1 / g2R ** 2 + (2 / 3) / g3R ** 2)
print('sin^2 theta_W(m_R) = %.4f' % ((1 / sw2) / (1 / sw2 + g2R ** 2)))

# ============================================================================================ (B)
hdr('(B) Lambda(MENU-LR) and the B3 ceiling f_max')
# hand-derived one-loop b: gauge -11/3 C2(G); 3 families of 16 (Weyl); complex scalars T(R) x dims / 3
b4 = -44 / 3 + 3 * (4 * 0.5) * 2 / 3 + (4 * 4) / 3 + 2 * 1 / 3 + 3 * 3 / 3 + 3 * 3 / 3
bL = -22 / 3 + 3 * (4 * 0.5) * 2 / 3 + (2 * 0.5) / 3 + (30 * 0.5) / 3 + 0 + (10 * 2) / 3
print('hand one-loop b4 = %.6f (4/3 = %.6f) ; bL = bR = %.6f (26/3 = %.6f)' % (b4, 4 / 3, bL, 26 / 3))
MENU_LR = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('10', '1', '3', 1), ('10', '3', '1', 1)]
bE, babE = E.ps_gauge_coeffs(E.FERMIONS_PS, MENU_LR)
print('engine b =', np.round(bE, 10))
t1 = (1 / g3R ** 2 - 1 / g2R ** 2) * 8 * PI ** 2 / (b4 - bL)
gU1 = (1 / g3R ** 2 - 2 * b4 * K1 * t1) ** -0.5
print('one loop analytic: Lambda = %.5e GeV ; g(Lambda) = %.5f' % (mR * math.exp(t1), gU1))

content = dict(scalars=MENU_LR, b=bE, bab=babE, c4s=0.0, cRs=0.0, a44=0.0, a4R=0.0, aRR=0.0, hRR=0.0)
traj = {}
for gl in (1, 2):
    P = dict(gl=gl, content=content, has_s=False, has_N=True, freeze_quartics=True)
    ev = lambda t, y, *a: y[0] - y[1]
    ev.terminal = True
    sol = solve_ivp(E.ps_rhs, (tR, tR + 8), [g3R, g2R, g2R, ytR, ytR, 0, 0, 0, 0], args=(P,), method='DOP853',
                    rtol=1e-12, atol=1e-14, dense_output=True, events=ev)
    tL = sol.t_events[0][0]
    traj[gl] = (sol, tL)
    print('engine %d-loop: Lambda = %.5e GeV ; g(Lambda) = %.5f ; y_nu(Lambda) = %.4f ; gR(Lambda) = %.5f'
          % (gl, math.exp(tL), sol.sol(tL)[0], sol.sol(tL)[4], sol.sol(tL)[2]))


def fmax_backward(gl, cf, ceil):
    sol, tL = traj[gl]

    def rhs(t, y):
        g4, gL, gR, yt, yn = sol.sol(t)[:5]
        return [K1 * y[0] * (cf * y[0] ** 2 + 2 * yn ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2)]
    r = solve_ivp(rhs, (tL, tR), [ceil], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
    ts = np.linspace(tR, tL, 2001)
    fs = r.sol(ts)[0]
    mono = bool(np.all(np.diff(fs) > 0))
    return r.y[0, -1], mono


for (cf, cn, ceil) in ((8.5, 'sqrt(4 pi)', math.sqrt(4 * PI)), (8.5, 'sqrt(2 pi)', math.sqrt(2 * PI)),
                       (4.0, 'sqrt(4 pi)', math.sqrt(4 * PI))):
    for gl in (2, 1):
        fm, mono = fmax_backward(gl, cf, ceil)
        print('f_max (backward from f(Lambda) = %s), c_f = %.1f, %d-loop trajectory: %.5f ; f monotonic on [m_R, Lambda]: %s'
              % (cn, cf, gl, fm, mono))
FMAX = fmax_backward(2, 8.5, math.sqrt(4 * PI))[0]
cap = FMAX * w
print('cap = f_max w = %.5e GeV ; M3: w3 = 2 m_R/gR = %.5e, cap3 = %.5e GeV'
      % (cap, 2 * mR / g2R, fmax_backward(2, 4.0, math.sqrt(4 * PI))[0] * 2 * mR / g2R))

# fully hand-written one-loop PS run (gauge + y_t = y_nu with the one-loop betas of the engine docstring, f)
def hand_rhs(t, y):
    g4, gL, gR, yt, yn = y
    gq = 45 / 4 * g4 ** 2 + 9 / 4 * gL ** 2 + 9 / 4 * gR ** 2
    return [K1 * b4 * g4 ** 3, K1 * bL * gL ** 3, K1 * bL * gR ** 3, K1 * yt * (4.5 * yt ** 2 + yn ** 2 - gq),
            K1 * yn * (2.5 * yn ** 2 + 3 * yt ** 2 - gq)]


hs = solve_ivp(hand_rhs, (tR, tR + t1), [g3R, g2R, g2R, ytR, ytR], method='DOP853', rtol=1e-12, atol=1e-14,
               dense_output=True)


def frhs_hand(t, y):
    g4, gL, gR, yt, yn = hs.sol(t)
    return [K1 * y[0] * (8.5 * y[0] ** 2 + 2 * yn ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2)]


rr = solve_ivp(frhs_hand, (tR + t1, tR), [math.sqrt(4 * PI)], method='DOP853', rtol=1e-12, atol=1e-14)
print('hand one-loop run: g4 - gL at Lambda = %.2e ; y_nu(Lambda) = %.4f ; f_max = %.5f'
      % (hs.sol(tR + t1)[0] - hs.sol(tR + t1)[1], hs.sol(tR + t1)[4], rr.y[0, -1]))

# ============================================================================================ (C)
hdr('(C) B4 counterfactual lifetimes (protocol sec. 2 D2 formula, sec. 0.4 inputs)')
hbar = 6.582119569e-25          # GeV s
yr = 365.25 * 86400
mp, fpi, aH, AR, DpF = 0.938272088, 0.130, 0.0144, 1.25, 1.267
Lam2 = math.exp(traj[2][1])


def tau_p(C):
    G = mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DpF) ** 2 * C ** 2
    return hbar / G / yr


for lab, Ml in (('C0 (M_low = m_R)', mR), ('V-mu (M_low = 3 m_R)', 3 * mR), ('V-mu (M_low = m_R/3)', mR / 3)):
    for yy in (1e-2, 1.0):
        r1 = tau_p(yy / Ml ** 2)
        r2 = tau_p(0.5 * yy * (1 / Ml ** 2 - 1 / Lam2 ** 2))
        print('%-22s |yy\'| = %.0e: route 1 %.4e yr ; route 2 %.4e yr ; threshold 2.4e32 yr ; margin %.3g'
              % (lab, yy, r1, r2, 2.4e32 / min(r1, r2)))
# largest discriminating scale (route 1, 1e-2): tau ~ M^4
Mx = mR * (2.4e32 / tau_p(1e-2 / mR ** 2)) ** 0.25
print('largest discriminating M (route 1, 1e-2) = %.4e GeV = %.3f m_R' % (Mx, Mx / mR))
yyD7 = 1e-2 * (tau_p(1e-2 / mR ** 2) / 2.4e34) ** 0.5
print('D7 alone: |yy\'| < %.3e at M = m_R (route 1)' % yyD7)
alpha_flip = aH * (tau_p(1e-2 / (3 * mR) ** 2) / 2.4e32) ** 0.5
print('V-mu x3 flips to NON-DISCRIMINATING if alpha_H < %.5f GeV^3 (factor %.2f below 0.0144)' % (alpha_flip, aH / alpha_flip))
for lam, f in ((0.1, 0.1), (1.0, 1.0)):
    dm = lam * w * f ** 3 * 1e-4 / mR ** 6
    print('n-nbar lambda_MM = f = %.1f, M_6 = m_R: tau = %.3e s (threshold 4.7e6 s)' % (lam, hbar / dm))

# ============================================================================================ (D)
hdr('(D) heavy vectors from explicit generators')


def su_n_gens(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 0.5; G.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; G.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        for i in range(k):
            M[i, i] = 1
        M[k, k] = -k
        G.append(M / math.sqrt(2 * k * (k + 1)))
    return G


T4 = su_n_gens(4)
T2 = su_n_gens(2)
# spin-1 (triplet) generators in the spherical basis m = +1, 0, -1
Jz = np.diag([1.0, 0.0, -1.0]).astype(complex)
Jp = np.zeros((3, 3), complex); Jp[0, 1] = Jp[1, 2] = math.sqrt(2)
T3 = [(Jp + Jp.conj().T) / 2, (Jp - Jp.conj().T) / 2j, Jz]


def vec_masses(act4, actR, vev, g4, gR):
    ops = [(g4, lambda X, T=T: act4(T, X)) for T in T4] + [(gR, lambda X, T=T: actR(T, X)) for T in (T3 if vev.ndim == 3 else T2)]
    vs = [g * op(vev).ravel() for g, op in ops]
    M2 = np.array([[2 * np.real(np.vdot(a, b)) for b in vs] for a in vs])
    return np.sort(np.linalg.eigvalsh(M2))


w_ = 1.0
# M2: Delta_R in (10,1,3): tensor D[m, i, j], symmetric in (i, j); vev on m = +1, (4,4)
D0 = np.zeros((3, 4, 4), complex); D0[0, 3, 3] = w_ / math.sqrt(2)
act4 = lambda T, X: np.einsum('ik,mkj->mij', T, X) + np.einsum('jk,mik->mij', T, X)
actR = lambda T, X: np.einsum('mn,nij->mij', T, X)
ev2 = vec_masses(act4, actR, D0, g3R, g2R)
nz = ev2[ev2 > 1e-12]
print('M2: %d massless, %d massive (SU(4) x SU(2)_R only; add 3 massless SU(2)_L)' % (np.sum(ev2 <= 1e-12), len(nz)))
MWR = min(nz); print('M2 massive M^2/(w^2): %s' % np.round(nz / w_ ** 2, 6))
print('M2: M_WR/(gR w/sqrt2) = %.6f ; M_X/M_WR = %.5f (g4/gR = %.5f) ; M_Zp/M_WR = %.5f (formula %.5f)'
      % (math.sqrt(nz[0]) / (g2R * w_ / math.sqrt(2)), math.sqrt(sorted(set(np.round(nz, 9)))[1]) / math.sqrt(nz[0]),
         g3R / g2R, math.sqrt(nz[-1] / nz[0]), math.sqrt(2 + 3 * (g3R / g2R) ** 2)))
# M3: X_R in (4,1,2): vector v[a, i]; vev on (a = 2nd SU(2)_R component, i = 4)
X0 = np.zeros((2, 4), complex); X0[1, 3] = w_ / math.sqrt(2)
act4b = lambda T, X: np.einsum('ik,ak->ai', T, X)
actRb = lambda T, X: np.einsum('ab,bi->ai', T, X)
ev3 = vec_masses(act4b, actRb, X0, g3R, g2R)
nz3 = ev3[ev3 > 1e-12]
lev = sorted(set(np.round(nz3, 9)))
print('M3: %d massive ; M_WR/(gR w/2) = %.6f ; M_X/M_WR = %.5f ; M_Zp/M_WR = %.5f (formula %.5f)'
      % (len(nz3), math.sqrt(nz3[0]) / (g2R / 2), math.sqrt(lev[1] / lev[0]), math.sqrt(nz3[-1] / nz3[0]),
         math.sqrt(1 + 1.5 * (g3R / g2R) ** 2)))
print('M2 at the primary point: M_WR = %.4e, M_X = %.4e, M_Zp = %.4e GeV'
      % (g2R * w / math.sqrt(2), g3R * w / math.sqrt(2), g2R * w / math.sqrt(2) * math.sqrt(2 + 3 * (g3R / g2R) ** 2)))

# ============================================================================================ (E)
hdr('(E) T0: own phase minimisation (72 x 72 grid + Powell polish) and own bisection in log10 m')
NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=212.0, dm21=7.49e-5, dm3l=2.513e-3)
IO = dict(s12=0.308, s13=0.02231, s23=0.550, d=274.0, dm21=7.49e-5, dm32=-2.484e-3)


def spectrum(order, ml, P=None):
    if order == 'NO':
        P = P or NO
        return np.array([ml, math.sqrt(ml ** 2 + P['dm21']), math.sqrt(ml ** 2 + P['dm3l'])])
    P = P or IO
    m2 = math.sqrt(ml ** 2 - P['dm32'])
    return np.array([math.sqrt(m2 ** 2 - P['dm21']), m2, ml])


def std_mix(t12, t13, t23, dl):
    # U = R23 . U13(delta) . R12, built as a product (independent of the closed form used by the editor)
    c, s = math.cos, math.sin
    R23 = np.array([[1, 0, 0], [0, c(t23), s(t23)], [0, -s(t23), c(t23)]], complex)
    U13 = np.array([[c(t13), 0, s(t13) * np.exp(-1j * dl)], [0, 1, 0], [-s(t13) * np.exp(1j * dl), 0, c(t13)]])
    R12 = np.array([[c(t12), s(t12), 0], [-s(t12), c(t12), 0], [0, 0, 1]], complex)
    return R23 @ U13 @ R12


def U0(order):
    P = NO if order == 'NO' else IO
    return std_mix(math.asin(math.sqrt(P['s12'])), math.asin(math.sqrt(P['s13'])), math.asin(math.sqrt(P['s23'])),
                   math.radians(P['d']))


CKM = std_mix(math.asin(0.2250), math.asin(0.00369), math.asin(0.0418), 1.14)
r_u, r_c = 1.27e-3 / 171.7, 0.619 / 171.7
mtR = ytR * V / math.sqrt(2)
mdiag = np.array([r_u * s_sup * mtR, r_c * s_sup * mtR, mtR])
print('m_t(m_R) = %.4f GeV ; s = %.5f ; M_D diag = %s' % (mtR, s_sup, mdiag))


def smax(order, ml, ph, MD, eta):
    U = U0(order)
    m = spectrum(order, ml) * 1e-9 / eta
    a21, a31 = ph[..., 0], ph[..., 1]
    Pm = np.stack([np.ones_like(a21), np.exp(0.5j * a21), np.exp(0.5j * a31)], -1)
    Uf = U[None] * Pm[:, None, :]
    # m_nu(m_R) = U* diag(m) U^dag  ->  m_nu^-1 = U diag(1/m) U^T
    minv = np.einsum('nij,j,nkj->nik', Uf, 1 / m, Uf)
    MR = -np.einsum('ij,njk,kl->nil', MD.T, minv, MD)
    return np.linalg.svd(MR, compute_uv=False)[:, 0]


A = np.linspace(0, 2 * PI, 72, endpoint=False)
GRID = np.stack(np.meshgrid(A, A, indexing='ij'), -1).reshape(-1, 2)


def minphase(order, ml, MD, eta):
    s = smax(order, ml, GRID, MD, eta)
    best = np.argsort(s)[:6]
    out = s[best[0]]
    for i in best:
        r = minimize(lambda x: smax(order, ml, np.array([x]), MD, eta)[0], GRID[i], method='Powell',
                     options=dict(xtol=1e-8, ftol=1e-12, maxiter=4000))
        out = min(out, float(r.fun))
    return out


def m_min(order, MD, eta, cp, lo=1e-5, hi=0.05, nb=24):
    g = lambda lm: minphase(order, 10 ** lm, MD, eta) - cp
    a, b = math.log10(lo), math.log10(hi)
    ga, gb = g(a), g(b)
    if not (ga > 0 > gb):
        return float('nan'), (ga, gb)
    for _ in range(nb):
        c = 0.5 * (a + b)
        if g(c) > 0:
            a = c
        else:
            b = c
    return 10 ** b, None


MDc = CKM.conj().T @ np.diag(mdiag) @ CKM
MD1 = np.diag(mdiag).astype(complex)
res = {}
for lab, order, MD, eta, fm in (('NO primary (V_L = CKM, eta(M_Z), f_max)', 'NO', MDc, eta_MZ, FMAX),
                                ('NO V_L = 1', 'NO', MD1, eta_MZ, FMAX),
                                ('NO eta(M_t)', 'NO', MDc, eta_Mt, FMAX),
                                ('NO eta = 1', 'NO', MDc, 1.0, FMAX),
                                ('IO primary', 'IO', MDc, eta_MZ, FMAX)):
    t0 = time.time()
    mm, bad = m_min(order, MD, eta, fm * w)
    S = spectrum(order, mm).sum() if bad is None else float('nan')
    res[lab] = mm
    print('%-44s m_lightest,min = %.4e eV ; Sigma = %.5f eV ; D2\' margin %.2f meV ; 0.0642 - Sigma = %.2f meV [%.0f s]%s'
          % (lab, mm, S, (0.023 - mm) * 1e3, (0.0642 - S) * 1e3, time.time() - t0, '' if bad is None else ' BRACKET ' + str(bad)))
# acceptance monotonic above m_1,min? (spot check on 12 points up to 0.1 eV)
mm0 = res['NO primary (V_L = CKM, eta(M_Z), f_max)']
pts = np.logspace(math.log10(mm0 * 1.001), -1, 12)
acc = [minphase('NO', m, MDc, eta_MZ) <= cap for m in pts]
print('primary NO: accepted at 12 points in [1.001 m_min, 0.1 eV]: %s' % acc)
below = np.logspace(-6, math.log10(mm0 * 0.999), 12)
print('primary NO: accepted at 12 points in [1e-6, 0.999 m_min]: %s' % [minphase('NO', m, MDc, eta_MZ) <= cap for m in below])
# K8 scoping setting
wk8 = math.sqrt(2) * 4.5180e13 / 0.540761
t0 = time.time()
mk8, _ = m_min('NO', MD1, 1.0, 1.0 * wk8)
grid400 = [10 ** (-6 + 5 * k / 399) for k in range(400)]
k = [i for i in range(400) if grid400[i] >= mk8][0]
print('K8 setting: m_1,min = %.5e eV = %.4f x 3.69e-3 ; first grid point k = %d, %.5e eV = %.4f x 3.69e-3 ; '
      'accepted there: %s ; point k-1 accepted: %s [%.0f s]'
      % (mk8, mk8 / 3.69e-3, k, grid400[k], grid400[k] / 3.69e-3, minphase('NO', grid400[k], MD1, 1.0) <= wk8,
         minphase('NO', grid400[k - 1], MD1, 1.0) <= wk8, time.time() - t0))

# m_bb maximum on the NO accepted set with m_1 < 0.023 eV (spot check at m_1 just below 0.023 eV)
mlist = np.linspace(0.015, 0.02299, 9)
best = 0.0
Ufull = U0('NO')
for m1 in mlist:
    ms = spectrum('NO', m1)
    s = smax('NO', m1, GRID, MDc, eta_MZ)
    Pm = np.stack([np.ones(len(GRID)), np.exp(0.5j * GRID[:, 0]), np.exp(0.5j * GRID[:, 1])], -1)
    Ue = Ufull[0][None, :] * Pm
    mbb = np.abs(np.sum(Ue ** 2 * ms[None, :], 1))
    ok = s <= cap
    if ok.any():
        best = max(best, float(mbb[ok].max()))
print('max m_bb on the NO accepted set, m_1 in [0.015, 0.023) eV (72 x 72 grid): %.2f meV' % (best * 1e3))

# ============================================================================================ (F)
hdr('(F) T2 ratios and ceiling; K6; IO m_bb floor')
for lab, ml in (('m_l = 0', 0.0), ('m_l = 0.023', 0.023)):
    a = spectrum('NO', ml); b = spectrum('IO', ml)
    print('%-12s NO: m1/m3 = %.4f m2/m3 = %.4f m1/m2 = %.4f ; IO: m3/m2 = %.4f m1/m2 = %.5f ; Sigma NO %.5f IO %.5f'
          % (lab, a[0] / a[2], a[1] / a[2], a[0] / a[1], b[2] / b[1], b[0] / b[1], a.sum(), b.sum()))
    for order, mm in (('NO', a), ('IO', b)):
        mh = mm.max() / eta_MZ
        print('   %s ceiling: v_L >= %.4e eV ; w/v_L <= %.4e' % (order, mh / FMAX, FMAX * w / (mh * 1e-9)))
b0 = spectrum('IO', 0.0)
print('IO m_bb floor (m_3 = 0, phases opposite): %.3f meV' % (1e3 * (1 - IO['s13']) * (b0[0] * (1 - IO['s12']) - b0[1] * IO['s12'])))
print('v^2/w = %.4f eV' % (V ** 2 / w * 1e9))
print('\ndone')
