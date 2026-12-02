"""referee_protocol_checks.py -- pre-freeze referee (protocol-mechanics lens), 28 Sep 2026. NOT a frozen test.

Checks the load-bearing numbers and the runnability assumptions of the draft DIP protocol (design.txt, this folder):
  (A) SM trajectory: parity root, g2, g3, y_t, eta (reproduces the drafting values);
  (B) MENU-LR gauge coefficients from pt_engine.ps_gauge_coeffs; the PS two-loop run through pt_engine.ps_rhs with a
      custom content dict (runnability: which keys ps_rhs needs); two-loop Lambda for MENU-LR; the B3 ceiling f_max
      on the MENU-LR trajectory (c_f = 17/2, y_nu = y_t) versus the drafting value 1.581 (Test LR content);
  (C) B6(a) reachability with the frozen single choice M = cap (0.01, 0.1, 1), R = 1;
  (D) T0: the true minimum of m_1 (grid + Nelder-Mead polish) in the K8 scoping setting and in the primary setting;
  (E) K6 numbers and the KL1 inverted-ordering m_bb floor;
  (F) B4 counterfactual lifetimes with the frozen formulas;
  (G) CPU cost of one T0 setting;
  (H) S3(c): size of the phase-dependent part of the potential relative to double precision at physical scales.
pt_engine is imported read-only (startup() not called); it puts scripts/_deps on sys.path, so it is imported first.
"""
import sys, math, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import numpy as np
import pt_engine as E
from scipy.optimize import brentq, minimize

PI = math.pi
K1 = 1.0 / (16 * PI * PI)
V = 246.22


def hdr(s):
    print('\n' + '=' * 110 + '\n' + s + '\n' + '=' * 110, flush=True)


# ------------------------------------------------------------------------------------------------ (A)
hdr('(A) SM two-loop trajectory: parity root, couplings at m_R, eta')
inp = E.INPUTS
cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
t0 = math.log(inp['Mt'])
sm = E.integrate(E.sm_rhs, math.log(inp['MZ']), math.log(1e16), E.integrate(E.sm_rhs, t0, math.log(inp['MZ']), y0,
                 args=(2, False)).y[:, -1], args=(2, False), dense=True)
G = lambda t: 1 / sm.sol(t)[0] ** 2 - 0.6 / sm.sol(t)[1] ** 2 - 0.4 / sm.sol(t)[2] ** 2
tR = brentq(G, math.log(1e12), math.log(1e15), xtol=1e-12)
mR = math.exp(tR)
g1R, g2R, g3R, ytR, lamR = sm.sol(tR)
print('m_R = %.5e GeV ; g2 = %.6f ; g3 = %.6f ; y_t = %.5f ; lambda = %.5f' % (mR, g2R, g3R, ytR, lamR))
gam = lambda t: E.sm_weinberg_gamma(sm.sol(t)[1], sm.sol(t)[3], sm.sol(t)[4])
from scipy.integrate import quad
eta_Mt = math.exp(-quad(gam, t0, tR, limit=200)[0])
eta_MZ = math.exp(-quad(gam, math.log(inp['MZ']), tR, limit=200)[0])
print('eta(m_R -> M_t) = %.4f (design 0.7821) ; eta(m_R -> M_Z) = %.4f (the Test A engine convention runs to M_Z)'
      % (eta_Mt, eta_MZ))
w = math.sqrt(2) * mR / g2R
print('w (M2 carrier) = sqrt2 m_R/g_R = %.4e GeV' % w)

# ------------------------------------------------------------------------------------------------ (B)
hdr('(B) MENU-LR: gauge coefficients, runnability of ps_rhs with a custom content, two-loop Lambda, f_max')
MENU_LR = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('10', '1', '3', 1), ('10', '3', '1', 1)]
b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, MENU_LR)
print('b(MENU-LR) =', np.round(b, 6), '(expect 4/3, 26/3, 26/3)')
print('b4 - bL = %.6f ; Test LR content (theory_lambda) has b4 - bL = -9.333 + 2 = -7.333: identical difference,'
      ' so the one-loop Lambda coincides (1.435e15) and K7 cannot see a MENU-LR bookkeeping error' % (b[0] - b[1]))
content_min = dict(scalars=MENU_LR, b=b, bab=bab)
P = dict(gl=2, content=content_min, has_s=False, has_N=True, freeze_quartics=True)
try:
    E.ps_rhs(tR, [g3R, g2R, g2R, ytR, ytR, 0, 0, 0, 0], P)
    print('ps_rhs with content {scalars, b, bab} only: runs')
except KeyError as ex:
    print('ps_rhs with content {scalars, b, bab} only: KeyError', ex, '-> dip_common must supply c4s, cRs (dummy) keys')
content = dict(content_min, c4s=0.0, cRs=0.0, a44=0.0, a4R=0.0, aRR=0.0, hRR=0.0, cW=1 / math.sqrt(2))
P['content'] = content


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
    res[gl] = (s, tL)
    print('PS %d-loop gauge (MENU-LR, y_nu = y_t at m_R, quartics frozen): Lambda = %.4e GeV, g(Lambda) = %.5f,'
          ' Lambda/m_R = %.2f' % (gl, math.exp(tL), s.sol(tL)[0], math.exp(tL - tR)))
s2, tL2 = res[2]


def f_run(f0, cf=8.5, traj=s2, tL=tL2):
    def rhs(t, y):
        g4, gL, gR, yt, yn = traj.sol(t)[:5]
        return [K1 * y[0] * (cf * y[0] ** 2 + 2 * yt ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2)]
    ev = lambda t, y: y[0] - 50.0
    ev.terminal = True
    from scipy.integrate import solve_ivp
    sol = solve_ivp(rhs, (tR, tL), [f0], rtol=1e-10, atol=1e-12, events=ev, dense_output=True)
    if sol.status != 0:
        return 1e9
    tt = np.linspace(tR, tL, 400)
    return float(np.max(sol.sol(tt)[0]))


fmax = {}
for cf in (8.5, 4.0):
    fm = brentq(lambda f0: f_run(f0, cf) - math.sqrt(4 * PI), 0.2, 5.0, xtol=1e-10)
    fmax[cf] = fm
    print('B3 ceiling on the MENU-LR two-loop trajectory, c_f = %.1f (y_nu = y_t): f_max(m_R) = %.4f '
          '(drafting value on the Test LR content: %s)' % (cf, fm, '1.581' if cf == 8.5 else '2.116'))
fm2 = brentq(lambda f0: f_run(f0, 8.5) - math.sqrt(2 * PI), 0.2, 5.0, xtol=1e-10)
print('same, ceiling sqrt(2 pi) (= sqrt(4 pi) on f_Delta = sqrt2 f, the orthonormal-Clebsch normalisation of Test LD):'
      ' f_max = %.4f' % fm2)
FMAX = fmax[8.5]
cap = FMAX * w
print('cap = f_max w = %.4e GeV (drafting f = 1.5: %.4e)' % (cap, 1.5 * w))

# ------------------------------------------------------------------------------------------------ (C)
hdr('(C) B6(a): reachability with the frozen single choice M = cap (0.01, 0.1, 1), R = 1')
NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=math.radians(212), dm21=7.49e-5, dm3l=2.513e-3)
IO = dict(s12=0.308, s13=0.02231, s23=0.550, d=math.radians(274), dm21=7.49e-5, dm3l=-2.484e-3)


def masses(order, ml):
    Pp = NO if order == 'NO' else IO
    if order == 'NO':
        return np.array([ml, math.sqrt(ml ** 2 + Pp['dm21']), math.sqrt(ml ** 2 + Pp['dm3l'])])
    m3 = ml; m2 = math.sqrt(m3 ** 2 - Pp['dm3l']); m1 = math.sqrt(m2 ** 2 - Pp['dm21'])
    return np.array([m1, m2, m3])


for capname, cp in (('f_max = %.3f (this check)' % FMAX, cap), ('f_max = 1.581 (drafting)', 1.581 * w),
                    ('f_max = 1.0', 1.0 * w)):
    for eta_use in (1.0, eta_Mt):
        worst = 0.0
        for order in ('NO', 'IO'):
            for ml in (0.0, 1e-4, 1e-3, 1e-2, 3e-2, 0.1):
                m = masses(order, ml) / eta_use * 1e-9      # at m_R, GeV
                M = cp * np.array([0.01, 0.1, 1.0])
                sv = np.sqrt(M * m) * math.sqrt(2) / V      # R = 1: singular values of Y_nu
                worst = max(worst, sv.max())
                if ml == 0.1:
                    print('  %-26s eta = %.3f  %s m_light = 0.1 eV: max singular value of Y_nu = %.3f'
                          % (capname, eta_use, order, sv.max()))
        print('  %-26s eta = %.3f  worst over the B6(a) grid: %.3f -> %s' % (capname, eta_use, worst,
              'REACHABLE-ALL' if worst <= 1 else 'RESTRICTED (artefact of the single fixed M)'))

# ------------------------------------------------------------------------------------------------ (D)
hdr('(D) T0: true minimum of the lightest mass (grid 90 x 90 + Nelder-Mead polish), bisection in m_1')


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
CKM = pmns(0.2250 ** 2, 0.00369 ** 2, 0.0418 ** 2, 1.14)


def smax_batch(order, ml, a21, a31, MD, eta_use):
    Pp = NO if order == 'NO' else IO
    U0 = pmns(Pp['s12'], Pp['s13'], Pp['s23'], Pp['d'])
    m = masses(order, ml) * 1e-9 / eta_use
    ph = np.stack([np.ones_like(a21), np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)], axis=-1)   # (N,3)
    U = U0[None, :, :] * ph[:, None, :]
    # m_nu^{-1} = U diag(1/m) U^T  (m_nu = U* diag(m) U^dag)
    minv = np.einsum('nij,j,nkj->nik', U, 1.0 / m, U)
    MRm = -np.einsum('ji,njk,kl->nil', MD, minv, MD)
    return np.linalg.svd(MRm, compute_uv=False)[:, 0]


def min_smax(order, ml, MD, eta_use, ngrid=90):
    a = np.linspace(0, 2 * PI, ngrid, endpoint=False)
    A21, A31 = np.meshgrid(a, a, indexing='ij')
    s = smax_batch(order, ml, A21.ravel(), A31.ravel(), MD, eta_use)
    best = np.argsort(s)[:5]
    out = s[best[0]]
    f = lambda x: smax_batch(order, ml, np.array([x[0]]), np.array([x[1]]), MD, eta_use)[0]
    for i in best:
        r = minimize(f, [A21.ravel()[i], A31.ravel()[i]], method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-3, maxiter=2000))
        out = min(out, r.fun)
    return out


def m1_min(order, MD, eta_use, cp, lo=1e-6, hi=0.1):
    g = lambda lml: math.log(min_smax(order, 10 ** lml, MD, eta_use) / cp)
    if g(math.log10(hi)) > 0:
        return float('nan')
    if g(math.log10(lo)) < 0:
        return lo
    return 10 ** brentq(g, math.log10(lo), math.log10(hi), xtol=1e-4)


def Sig(order, ml):
    return masses(order, ml).sum()


w_k8 = math.sqrt(2) * 4.5180e13 / 0.540761
MD1 = np.diag(mD)
MDc = CKM.conj().T @ np.diag(mD) @ CKM
tt = time.time()
m_k8 = m1_min('NO', MD1, 1.0, 1.0 * w_k8)
print('K8 setting (eta = 1, V_L = 1, f_max = 1.0, NO, D1 central): true m_1,min = %.4e eV = %.3f x 3.69e-3 '
      '(K8 window [0.85, 1.00]) ; Sigma = %.5f eV   [%.0f s]' % (m_k8, m_k8 / 3.69e-3, Sig('NO', m_k8), time.time() - tt))
for (lab, MD, eu, fm) in (('V_L = 1,   eta = %.4f, f_max = 1.581' % eta_Mt, MD1, eta_Mt, 1.581),
                          ('V_L = CKM, eta = %.4f, f_max = 1.581' % eta_Mt, MDc, eta_Mt, 1.581),
                          ('V_L = CKM, eta = %.4f, f_max = %.3f (MENU-LR)' % (eta_Mt, FMAX), MDc, eta_Mt, FMAX),
                          ('V_L = CKM, eta = 1,     f_max = 1.581' , MDc, 1.0, 1.581)):
    tt = time.time()
    mm = m1_min('NO', MD, eu, fm * w)
    S = Sig('NO', mm)
    print('  NO %-48s m_1,min = %.4e eV ; Sigma_min = %.5f eV ; 0.0642 - Sigma = %.2f meV -> %s  [%.0f s]'
          % (lab, mm, S, (0.0642 - S) * 1e3, 'MARGINAL' if 0.0642 - S < 0.003 else 'not MARGINAL', time.time() - tt))
tt = time.time()
mmIO = m1_min('IO', MDc, eta_Mt, FMAX * w)
print('  IO V_L = CKM primary: m_3,min = %.4e eV ; Sigma_min = %.5f eV  [%.0f s]' % (mmIO, Sig('IO', mmIO), time.time() - tt))

# ------------------------------------------------------------------------------------------------ (E)
hdr('(E) K6 numbers and the KL1 IO floor')
print('Sigma_min(NO) = %.5f eV ; Sigma_min(IO) = %.5f eV' % (Sig('NO', 0.0), Sig('IO', 0.0)))
m1D2 = brentq(lambda x: Sig('NO', x) - 0.0642, 0.0, 0.05)
print('NO lightest mass allowed by 0.0642 eV: %.4e eV' % m1D2)
mI = masses('IO', 0.0)
c12sq, s12sq, c13sq = 1 - IO['s12'], IO['s12'], 1 - IO['s13']
floor = c13sq * (mI[0] * c12sq - mI[1] * s12sq)
print('IO m_bb floor at m_3 = 0 (D1\' central): %.2f meV (design KL1 quotes 18.7 meV)' % (floor * 1e3))

# ------------------------------------------------------------------------------------------------ (F)
hdr('(F) B4 counterfactual lifetimes with the frozen formulas and sec. 0.4 hadronic inputs')
HBAR = 6.582119569e-25  # GeV s
YR = 3.15576e7
mp, fpi, aH, AR, DF = 0.938272, 0.130, 0.0144, 1.25, 1.267
for yy in (1.0, 1e-2, 1e-4):
    C = yy / mR ** 2
    Gam = mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DF) ** 2 * C ** 2
    print('  |y y\'| = %.0e, M_S = m_R: tau(p -> e+ pi0) = %.2e yr (D7 2.4e34; discriminating threshold 2.4e32)'
          % (yy, HBAR / Gam / YR))
yyb = math.sqrt(1 / (2.4e34 * YR * (mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DF) ** 2 / mR ** 4) / HBAR))
print('  D7 implies |y y\'| < %.2e at M_S = m_R' % yyb)
print('  NOTE: "maximal mixing mu^2 = M^2" makes one eigenvalue of [[M^2, mu^2], [mu^2, M^2]] vanish (not admissible);'
      ' with mu^2 = M^2/2 the amplitude mu^2/(M1^2 M2^2) = (M^2/2)/((M^2/2)(3M^2/2)) = (2/3)/M^2')
for lamMM, pref in ((1.0, 1.0), (5.66, 1.0)):
    dm = lamMM * w * 1.0 * 1e-4 / mR ** 6
    print('  n-nbar: lambda_MM = %.2f, f = 1, M_6 = m_R, w = %.3e: tau = %.2e s (design ~1e47 s; D9 x 100 = 4.7e10 s)'
          % (lamMM, w, HBAR / dm))

# ------------------------------------------------------------------------------------------------ (G)
hdr('(G) CPU cost of one T0 setting (400 m_lightest x 8100 phases + 5 polishes per m_lightest)')
a = np.linspace(0, 2 * PI, 90, endpoint=False)
A21, A31 = np.meshgrid(a, a, indexing='ij')
tt = time.time()
for ml in np.logspace(-6, -1, 10):
    smax_batch('NO', ml, A21.ravel(), A31.ravel(), MDc, eta_Mt)
tg = (time.time() - tt) / 10
tt = time.time()
min_smax('NO', 3e-3, MDc, eta_Mt)
tp = time.time() - tt - tg
print('grid slice (8100 SVDs): %.3f s ; 5 polishes: %.2f s ; one setting (400 slices): ~%.0f s = %.1f min'
      % (tg, tp, 400 * (tg + tp), 400 * (tg + tp) / 60))
nset = 1 + 33 + 2 + 2 + 2 + 2 + 1 + 1       # primary, D1 box, r_u, r_c, SM loops, alpha_s, M_t, V7 (one at a time)
nC = 1 + 200 + 2 + 1 + 2 + 1 + 2            # V_L=1, Haar, f_max x2, eta=1, type II x2, M3, V-mu x2
print('settings: U one-at-a-time ~%d, C-variants %d (200 Haar draws), x 2 orderings -> ~%.1f h'
      % (nset, nC, 2 * (nset + nC) * 400 * (tg + tp) / 3600))

# ------------------------------------------------------------------------------------------------ (H)
hdr('(H) S3(c) at physical scales: phase-dependent part of the potential versus double precision')
k1, k2 = 246.0, 1.0
for lab, val in (('lambda w^4 (phase-independent)', w ** 4),
                 ('alpha_2 w^2 k1 k2 (Phi relative phase)', w ** 2 * k1 * k2),
                 ('lambda_2 k1^2 k2^2 (cos 2 alpha)', (k1 * k2) ** 2)):
    print('  %-42s ~ %.2e  (ratio to w^4: %.1e ; double eps 2.2e-16)' % (lab, val, val / w ** 4))
Vfun = lambda al: w ** 4 + 0.3 * w ** 2 * k1 * k2 * math.cos(al + 0.7)
print('  V(alpha) - V(0) evaluated in double at alpha = 0.5, 1.0, 2.0:', [Vfun(x) - Vfun(0.0) for x in (0.5, 1.0, 2.0)])
print('  minimiser phase resolution for a smooth minimum ~ sqrt(eps) ~ 1.5e-8 rad -> theta-bar resolution ~ 3 x that'
      ' = 4.5e-8, above the frozen 1e-10 tolerance')
print('\ndone')
