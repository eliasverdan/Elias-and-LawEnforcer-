"""edit_numbers.py -- agent "editor", 28 Sep 2026 (pre-freeze drafting aid for protocol_v2.txt; NOT a frozen test).

Recomputes every number that protocol_v2.txt changes relative to design.txt, with the conventions adopted in v2:
  (A) SM two-loop trajectory: parity root m_R, g2, g3, y_t, lambda at m_R; eta to M_Z (v2 primary, the engine's Test A
      convention) and to M_t (v2 U point); w = sqrt2 m_R/g_R; the parity root with V7 on (iterated, protocol-referee S6);
  (B) MENU-LR PS running (one and two loops, y_nu(m_R) = y_t(m_R), both with the engine betas, has_s = False, the
      ps_rhs content dict carrying dummy c4s = cRs = a44 = a4R = aRR = hRR = 0): Lambda, g(Lambda), the largest gauge
      coupling; B3 ceiling f_max (engine-normalised f, beta_f with y_nu(mu) from this trajectory) for c_f = 17/2, 4 and
      the ceilings sqrt(4 pi), sqrt(2 pi);
  (C) T0 at the v2 primary point (eta(M_Z), V_L = V_CKM, f_max from (B)): m_1,min (NO), m_3,min (IO), Sigma, the D2'
      margin and the D2-TENSION test; V_L = 1; eta(M_t); the K8 scoping setting (unchanged); timings;
  (D) T0 accepted-set ranges at the primary point (coarse grid, expectations only): M_N1, M_N2, M_N3, m_bb maxima with
      m_lightest < 0.023 eV (D2') and with Sigma < 0.0642 eV (D2, reported only);
  (E) card T2 (OD4): heavy-mass ratios M_Ni/M_Nj = m_i/m_j over m_lightest in [0, 0.023] eV at D1 central and at the
      3-sigma extremes of the splittings; the ceiling condition v_L >= m_heaviest(m_R)/f_max, i.e. w/v_L <= f_max w/m;
  (F) K6 numbers (Sigma_min(NO), Sigma_min(IO), Sigma at m_lightest = 0.023 eV for both orderings), the IO m_bb floor;
  (G) B4 counterfactual lifetimes for both routes (single S_R with the F-violating Yukawa; two-field mixing at
      mu^2 = M^2/2), the D7-implied coupling bounds, n-nbar at couplings 0.1 and 1, the largest discriminating M_S;
  (H) B6(a) with the v2 construction M = s cap (0.01, 0.1, 1), R = 1, s = min(1, 0.81/max_i(2 cap c_i m_i/v^2)).
pt_engine is imported read-only (startup() not called) and before scipy (it puts scripts/_deps on sys.path).
Nothing outside stdout is written.
"""
import sys, math, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import numpy as np
import pt_engine as E
from scipy.optimize import brentq, minimize
from scipy.integrate import quad, solve_ivp

PI = math.pi
K1 = 1.0 / (16 * PI * PI)
V = 246.22
HBAR, YR = 6.582119569e-25, 3.15576e7


def hdr(s):
    print('\n' + '=' * 110 + '\n' + s + '\n' + '=' * 110, flush=True)


# ------------------------------------------------------------------------------------------------ (A)
hdr('(A) SM two-loop trajectory, parity root, eta, V7 root')
inp = E.INPUTS
cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
t0, tZ = math.log(inp['Mt']), math.log(inp['MZ'])
sm = E.integrate(E.sm_rhs, tZ, math.log(1e16), E.integrate(E.sm_rhs, t0, tZ, y0, args=(2, False)).y[:, -1],
                 args=(2, False), dense=True)
G = lambda t: 1 / sm.sol(t)[0] ** 2 - 0.6 / sm.sol(t)[1] ** 2 - 0.4 / sm.sol(t)[2] ** 2
tR = brentq(G, math.log(1e12), math.log(1e15), xtol=1e-12)
mR = math.exp(tR)
g1R, g2R, g3R, ytR, lamR = sm.sol(tR)
print('m_R = %.5e GeV ; g2 = %.6f ; g3 = %.6f ; y_t = %.5f ; lambda = %.5f' % (mR, g2R, g3R, ytR, lamR))
gam = lambda t: E.sm_weinberg_gamma(sm.sol(t)[1], sm.sol(t)[3], sm.sol(t)[4])
eta_Mt = math.exp(-quad(gam, t0, tR, limit=200)[0])
eta_MZ = math.exp(-quad(gam, tZ, tR, limit=200)[0])
print('eta(m_R -> M_Z) = %.4f (v2 primary) ; eta(m_R -> M_t) = %.4f (v2 U point; design value 0.7821)' % (eta_MZ, eta_Mt))
w = math.sqrt(2) * mR / g2R
print('w (M2 carrier) = sqrt2 m_R/g_R = %.5e GeV ; M_WR = %.4e ; M_X = %.4e ; M_Zp = %.4e GeV'
      % (w, g2R * w / math.sqrt(2), g3R * w / math.sqrt(2), w * math.sqrt(g2R ** 2 + 1.5 * g3R ** 2)))


def v7_root():
    tt = tR
    for it in range(60):
        g1, g2, g3 = sm.sol(tt)[:3]
        i4 = 1 / g3 ** 2; iR = 1 / g2 ** 2
        for _ in range(50):
            d1, d2, d3 = E.v7_shifts(1 / math.sqrt(i4), 1 / math.sqrt(iR), 'composite')
            i4n, iRn = 1 / g3 ** 2 - d3, 1 / g2 ** 2 - d2
            if abs(i4n - i4) + abs(iRn - iR) < 1e-15:
                break
            i4, iR = i4n, iRn
        g4, gR = 1 / math.sqrt(i4), 1 / math.sqrt(iR)
        d1, d2, d3 = E.v7_shifts(g4, gR, 'composite')
        f = lambda t: (1 / sm.sol(t)[0] ** 2 - 0.6 / sm.sol(t)[1] ** 2 - 0.4 / sm.sol(t)[2] ** 2) - (d1 - 0.6 * d2 - 0.4 * d3)
        tn = brentq(f, math.log(1e11), math.log(1e16), xtol=1e-13)
        if abs(tn - tt) < 1e-12:
            return math.exp(tn), g4, gR
        tt = tn
    return math.exp(tt), g4, gR


mR7, g47, gR7 = v7_root()
print('parity root with V7 on (iterated to 1e-12 in ln m_R): m_R = %.5e GeV (ratio to tree %.4f) ; g4 = %.5f ; gR = %.5f'
      % (mR7, mR7 / mR, g47, gR7))

# ------------------------------------------------------------------------------------------------ (B)
hdr('(B) MENU-LR PS running; B3 ceiling')
MENU_LR = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('10', '1', '3', 1), ('10', '3', '1', 1)]
b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, MENU_LR)
print('b(MENU-LR) =', np.round(b, 9), '(expect 4/3, 26/3, 26/3)')
content = dict(scalars=MENU_LR, b=b, bab=bab, c4s=0.0, cRs=0.0, a44=0.0, a4R=0.0, aRR=0.0, hRR=0.0)
P = dict(gl=2, content=content, has_s=False, has_N=True, freeze_quartics=True)


def ev_unif(t, y, *a):
    return y[0] - y[1]
ev_unif.terminal = True
ev_unif.direction = 0

yps0 = [g3R, g2R, g2R, ytR, ytR, 0.0, 0.0, 0.0, 0.0]
res = {}
for gl in (1, 2):
    P['gl'] = gl
    s = E.integrate(E.ps_rhs, tR, tR + 8.0, yps0, args=(P,), dense=True, events=ev_unif)
    tL = s.t_events[0][0]
    tt = np.linspace(tR, tL, 400)
    gmax = float(np.max(s.sol(tt)[:3]))
    res[gl] = (s, tL)
    print('PS %d-loop gauge (MENU-LR): Lambda = %.4e GeV ; g(Lambda) = %.5f ; max gauge coupling on [m_R, Lambda] = %.5f ;'
          ' y_t(Lambda) = %.4f ; y_nu(Lambda) = %.4f' % (gl, math.exp(tL), s.sol(tL)[0], gmax, s.sol(tL)[3], s.sol(tL)[4]))
s2, tL2 = res[2]


def f_run(f0, cf, ceiling_check=True):
    def rhs(t, y):
        g4, gL, gR, yt, yn = s2.sol(t)[:5]
        return [K1 * y[0] * (cf * y[0] ** 2 + 2 * yn ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2)]
    ev = lambda t, y: y[0] - 50.0
    ev.terminal = True
    sol = solve_ivp(rhs, (tR, tL2), [f0], rtol=1e-10, atol=1e-12, events=ev, dense_output=True)
    if sol.status != 0:
        return 1e9
    return float(np.max(sol.sol(np.linspace(tR, tL2, 400))[0]))


FM = {}
for cf in (8.5, 4.0):
    for ceil_name, ceil in (('sqrt(4 pi)', math.sqrt(4 * PI)), ('sqrt(2 pi)', math.sqrt(2 * PI))):
        fm = brentq(lambda f0: f_run(f0, cf) - ceil, 0.2, 5.0, xtol=1e-10)
        FM[(cf, ceil_name)] = fm
        print('B3: c_f = %.1f, ceiling %s on the engine-normalised f: f_max(m_R) = %.4f' % (cf, ceil_name, fm))
FMAX = FM[(8.5, 'sqrt(4 pi)')]
cap = FMAX * w
print('primary cap = f_max w = %.4e GeV' % cap)
w3 = 2 * mR / g2R
print('M3 carrier: w = 2 m_R/g_R = %.4e GeV ; cap(M3) = %.4e GeV' % (w3, FM[(4.0, 'sqrt(4 pi)')] * w3))

# ------------------------------------------------------------------------------------------------ (C)
hdr('(C) T0 at the v2 primary point and variants')
NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=math.radians(212), dm21=7.49e-5, dm3l=2.513e-3)
IO = dict(s12=0.308, s13=0.02231, s23=0.550, d=math.radians(274), dm21=7.49e-5, dm3l=-2.484e-3)


def masses(order, ml, Pp=None):
    Pp = Pp or (NO if order == 'NO' else IO)
    if order == 'NO':
        return np.array([ml, math.sqrt(ml ** 2 + Pp['dm21']), math.sqrt(ml ** 2 + Pp['dm3l'])])
    m3 = ml; m2 = math.sqrt(m3 ** 2 - Pp['dm3l']); m1 = math.sqrt(m2 ** 2 - Pp['dm21'])
    return np.array([m1, m2, m3])


def pmns(s12sq, s13sq, s23sq, delta):
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = np.exp(-1j * delta)
    return np.array([[c12 * c13, s12 * c13, s13 * e],
                     [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])


r_u, r_c = 1.27e-3 / 171.7, 0.619 / 171.7
ts = np.linspace(t0, tR, 3001)
supp = math.exp(-1.5 * np.trapezoid(np.array([sm.sol(t)[3] for t in ts]) ** 2, ts) / (16 * PI * PI))
mtR = ytR * V / math.sqrt(2)
mD = np.array([r_u * supp * mtR, r_c * supp * mtR, mtR])
print('m_t(m_R) = %.3f GeV ; one-loop light-quark suppression s = %.4f ; M_D diag = %s GeV' % (mtR, supp, mD))
CKM = pmns(0.2250 ** 2, 0.00369 ** 2, 0.0418 ** 2, 1.14)
MD1 = np.diag(mD)
MDc = CKM.conj().T @ np.diag(mD) @ CKM


def mnu_inv(order, ml, a21, a31, eta_use):
    Pp = NO if order == 'NO' else IO
    U0 = pmns(Pp['s12'], Pp['s13'], Pp['s23'], Pp['d'])
    m = masses(order, ml) * 1e-9 / eta_use
    ph = np.stack([np.ones_like(a21), np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)], axis=-1)
    U = U0[None, :, :] * ph[:, None, :]
    return np.einsum('nij,j,nkj->nik', U, 1.0 / m, U), U, m


def MR_batch(order, ml, a21, a31, MD, eta_use):
    minv, U, m = mnu_inv(order, ml, a21, a31, eta_use)
    return -np.einsum('ji,njk,kl->nil', MD, minv, MD), U, m


def smax_batch(order, ml, a21, a31, MD, eta_use):
    return np.linalg.svd(MR_batch(order, ml, a21, a31, MD, eta_use)[0], compute_uv=False)[:, 0]


def min_smax(order, ml, MD, eta_use, ngrid=90, npol=5):
    a = np.linspace(0, 2 * PI, ngrid, endpoint=False)
    A21, A31 = np.meshgrid(a, a, indexing='ij')
    s = smax_batch(order, ml, A21.ravel(), A31.ravel(), MD, eta_use)
    best = np.argsort(s)[:npol]
    out = s[best[0]]
    f = lambda x: smax_batch(order, ml, np.array([x[0]]), np.array([x[1]]), MD, eta_use)[0]
    for i in best:
        r = minimize(f, [A21.ravel()[i], A31.ravel()[i]], method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-3, maxiter=2000))
        out = min(out, r.fun)
    return out


def m1_min(order, MD, eta_use, cp, lo=1e-6, hi=0.1, ngrid=90, npol=5):
    g = lambda lml: math.log(min_smax(order, 10 ** lml, MD, eta_use, ngrid, npol) / cp)
    if g(math.log10(hi)) > 0:
        return float('nan')
    if g(math.log10(lo)) < 0:
        return lo
    return 10 ** brentq(g, math.log10(lo), math.log10(hi), xtol=1e-4)


def Sig(order, ml, Pp=None):
    return masses(order, ml, Pp).sum()


w_k8 = math.sqrt(2) * 4.5180e13 / 0.540761
tt = time.time()
m_k8 = m1_min('NO', MD1, 1.0, 1.0 * w_k8)
print('K8 setting (eta = 1, V_L = 1, f_max = 1.0): refined m_1,min = %.4e eV = %.4f x 3.69e-3  [%.0f s]'
      % (m_k8, m_k8 / 3.69e-3, time.time() - tt))
first = [10 ** (-6 + 5 * k / 399) for k in range(400)]
kk = [k for k in range(400) if first[k] >= m_k8][0]
print('   first 400-grid point at or above it: k = %d, m = %.4e eV = %.4f x 3.69e-3' % (kk, first[kk], first[kk] / 3.69e-3))
T0 = {}
for (lab, MD, eu, fm) in (('primary: V_L = CKM, eta(M_Z)', MDc, eta_MZ, FMAX),
                          ('V_L = 1,   eta(M_Z)', MD1, eta_MZ, FMAX),
                          ('V_L = CKM, eta(M_t)', MDc, eta_Mt, FMAX),
                          ('V_L = CKM, eta = 1', MDc, 1.0, FMAX),
                          ('V_L = CKM, eta(M_Z), f_max(sqrt(2 pi))', MDc, eta_MZ, FM[(8.5, 'sqrt(2 pi)')]),
                          ('V_L = CKM, eta(M_Z), f_max = 1.0', MDc, eta_MZ, 1.0)):
    tt = time.time()
    mm = m1_min('NO', MD, eu, fm * w)
    S = Sig('NO', mm)
    T0[lab] = mm
    print('  NO %-42s f_max = %.4f: m_1,min = %.4e eV ; Sigma_min = %.5f eV ; D2\' margin 0.023 - m_1 = %.2f meV ;'
          ' 0.0642 - Sigma = %.2f meV (D2-TENSION iff < 3 meV)  [%.0f s]'
          % (lab, fm, mm, S, (0.023 - mm) * 1e3, (0.0642 - S) * 1e3, time.time() - tt))
tt = time.time()
mmIO = m1_min('IO', MDc, eta_MZ, FMAX * w)
print('  IO primary: m_3,min = %.4e eV ; Sigma_min = %.5f eV  [%.0f s]' % (mmIO, Sig('IO', mmIO), time.time() - tt))
tt = time.time()
mmH = m1_min('NO', MDc, eta_MZ, FMAX * w, ngrid=45, npol=3)
print('  Haar-type setting cost (45 x 45 grid, 3 polishes), primary V_L: m_1,min = %.4e eV  [%.1f s]' % (mmH, time.time() - tt))
a = np.linspace(0, 2 * PI, 90, endpoint=False)
A21, A31 = np.meshgrid(a, a, indexing='ij')
tt = time.time()
for ml in np.logspace(-6, -1, 10):
    smax_batch('NO', ml, A21.ravel(), A31.ravel(), MDc, eta_MZ)
tg = (time.time() - tt) / 10
tt = time.time()
min_smax('NO', 3e-3, MDc, eta_MZ)
tp = time.time() - tt - tg
print('  timing: grid slice (8100 SVDs) %.3f s ; 5 polishes %.2f s ; full 400-point setting ~%.0f s' % (tg, tp, 400 * (tg + tp)))

# ------------------------------------------------------------------------------------------------ (D)
hdr('(D) T0 accepted-set ranges at the primary point (coarse grid 45 x 45, 60 m_lightest values; expectations only)')
for order, mlo in (('NO', T0['primary: V_L = CKM, eta(M_Z)']), ('IO', mmIO)):
    a = np.linspace(0, 2 * PI, 45, endpoint=False)
    A21, A31 = np.meshgrid(a, a, indexing='ij')
    MN1, MN3, mbbD2p, mbbD2, n_acc, n_lep = [], [], 0.0, 0.0, 0, 0
    for ml in np.logspace(math.log10(mlo), math.log10(0.1), 60):
        MRm, U, m = MR_batch(order, ml, A21.ravel(), A31.ravel(), MDc, eta_MZ)
        sv = np.linalg.svd(MRm, compute_uv=False)
        acc = sv[:, 0] <= cap
        if not acc.any():
            continue
        mlow = masses(order, ml)
        # m_bb at low energy: |sum_i U_ei^2 m_i| with the Majorana phases of this point (m_nu = U* diag(m) U^dag)
        mbb = np.abs(np.einsum('ni,i,ni->n', U[:, 0, :], mlow, U[:, 0, :]))
        MN1 += list(sv[acc, 2]); MN3 += list(sv[acc, 0])
        n_acc += int(acc.sum()); n_lep += int((sv[acc, 2] >= 1e9).sum())
        if ml < 0.023:
            mbbD2p = max(mbbD2p, float(mbb[acc].max()))
        if Sig(order, ml) < 0.0642:
            mbbD2 = max(mbbD2, float(mbb[acc].max()))
    print('  %s: M_N1 in [%.2e, %.2e] GeV ; M_N3 in [%.2e, %.2e] GeV ; fraction of A with M_N1 >= 1e9 GeV = %.4f ;'
          ' max m_bb (m_lightest < 0.023 eV) = %.2f meV ; max m_bb (Sigma < 0.0642 eV) = %.2f meV'
          % (order, min(MN1), max(MN1), min(MN3), max(MN3), n_lep / max(n_acc, 1), mbbD2p * 1e3, mbbD2 * 1e3))

# ------------------------------------------------------------------------------------------------ (E)
hdr('(E) card T2 (type-II dominance with P): M_Ni/M_Nj = m_i/m_j; ceiling condition on w/v_L')
box = [('D1 central', NO, IO)]
for k, (lo, hi) in (('dm21', (6.92e-5, 8.05e-5)), ('dm3l', (2.451e-3, 2.578e-3))):
    for val in (lo, hi):
        n2 = dict(NO); n2[k] = val
        i2 = dict(IO)
        if k == 'dm3l':
            i2[k] = -(2.421e-3 if val == lo else 2.547e-3)
        else:
            i2[k] = val
        box.append(('%s = %.3e' % (k, val), n2, i2))
for lab, n2, i2 in box:
    m0, m1 = masses('NO', 0.0, n2), masses('NO', 0.023, n2)
    j0, j1 = masses('IO', 0.0, i2), masses('IO', 0.023, i2)
    print('  %-18s NO: M_N1/M_N3 in [%.4f, %.4f], M_N2/M_N3 in [%.4f, %.4f], M_N1/M_N2 in [%.4f, %.4f] ;'
          ' IO: M_N3/M_N2 in [%.4f, %.4f], M_N1/M_N2 in [%.5f, %.5f]'
          % (lab, m0[0] / m0[2], m1[0] / m1[2], m0[1] / m0[2], m1[1] / m1[2], m0[0] / m0[1], m1[0] / m1[1],
             j0[2] / j0[1], j1[2] / j1[1], j0[0] / j0[1], j1[0] / j1[1]))
for order in ('NO', 'IO'):
    for ml in (0.0, 0.023):
        mh = masses(order, ml).max() / eta_MZ * 1e-9          # heaviest light mass at m_R, GeV
        print('  %s m_lightest = %.3f eV: m_heaviest(m_R) = %.4e eV ; v_L >= m/f_max = %.4e eV ; w/v_L <= f_max w/m = %.3e ;'
              ' M_N(heaviest) = (w/v_L) m <= %.3e GeV' % (order, ml, mh * 1e9, mh / FMAX * 1e9, FMAX * w / mh, FMAX * w))
print('  estimate: v_L ~ (beta/rho) v^2/w = (beta/rho) x %.3f eV (v^2/w with w = %.3e GeV)' % (V ** 2 / w * 1e9, w))

# ------------------------------------------------------------------------------------------------ (F)
hdr('(F) K6 numbers and the IO m_bb floor')
print('Sigma_min(NO) = %.5f eV ; Sigma_min(IO) = %.5f eV' % (Sig('NO', 0.0), Sig('IO', 0.0)))
print('Sigma(NO, m_1 = 0.023 eV) = %.5f eV ; Sigma(IO, m_3 = 0.023 eV) = %.5f eV' % (Sig('NO', 0.023), Sig('IO', 0.023)))
print('arithmetic only: Sigma(NO) = 0.0642 eV at m_1 = %.4e eV' % brentq(lambda x: Sig('NO', x) - 0.0642, 0.0, 0.05))
mI = masses('IO', 0.0)
print('IO m_bb floor at m_3 = 0 (D1\' central): %.2f meV' % (1e3 * (1 - IO['s13']) * (mI[0] * (1 - IO['s12']) - mI[1] * IO['s12'])))

# ------------------------------------------------------------------------------------------------ (G)
hdr('(G) B4 counterfactuals (sec. 0.4 hadronic inputs)')
mp, fpi, aH, AR, DF = 0.938272, 0.130, 0.0144, 1.25, 1.267
pref = mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DF) ** 2
tau = lambda C: HBAR / (pref * C ** 2) / YR
for route, k in (('route 1 (single S_R, C = y y\'/M^2)', 1.0), ('route 2 (two-field, mu^2 = M^2/2, C = (2/3) y y\'/M^2)', 2 / 3)):
    for yy in (1.0, 1e-2):
        print('  %-58s |y y\'| = %.0e, M = m_R: tau(p -> e+ pi0) = %.3e yr' % (route, yy, tau(k * yy / mR ** 2)))
    yyb = math.sqrt(HBAR / (2.4e34 * YR * pref) ) * mR ** 2 / k
    print('  %-58s D7 implies |y y\'| < %.2e at M = m_R' % (route, yyb))
    Mmax = (1e-2 * k / math.sqrt(HBAR / (2.4e32 * YR * pref))) ** 0.5
    print('  %-58s largest M with tau(1e-2) < 2.4e32 yr: %.3e GeV (= %.2f m_R)' % (route, Mmax, Mmax / mR))
for lamMM, f in ((0.1, 0.1), (1.0, 1.0)):
    dm = lamMM * w * f ** 3 * 1e-4 / mR ** 6
    print('  n-nbar: lambda_MM = %.1f, f = %.1f, M_6 = m_R: tau_nnbar = %.2e s (D9/100 = 4.7e6 s)' % (lamMM, f, HBAR / dm))
print('  QQQL/Mbar_Pl^2: tau = %.1e yr' % tau(1.0 / 2.435e18 ** 2))

# ------------------------------------------------------------------------------------------------ (H)
hdr('(H) B6(a) with the v2 construction')
c = np.array([0.01, 0.1, 1.0])
for capname, cp in (('primary', cap), ('M3 (c_f = 4, w = 2 m_R/g_R)', FM[(4.0, 'sqrt(4 pi)')] * w3)):
    worst, smin = 0.0, 1.0
    for order in ('NO', 'IO'):
        for ml in (0.0, 1e-4, 1e-3, 1e-2, 3e-2, 0.1):
            m = masses(order, ml) / eta_MZ * 1e-9
            s = min(1.0, 0.81 / np.max(2 * cp * c * m / V ** 2))
            sv = np.sqrt(2 * s * cp * c * m) / V
            worst = max(worst, sv.max()); smin = min(smin, s)
    print('  %-30s cap = %.4e GeV: smallest s = %.4f ; largest singular value of Y_nu = %.4f (<= 0.9 by construction)'
          % (capname, cp, smin, worst))
print('\ndone')
