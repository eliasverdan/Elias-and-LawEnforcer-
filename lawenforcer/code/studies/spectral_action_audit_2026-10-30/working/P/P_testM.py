"""Auditor P: reproduce Test M (RESULTS_2026-09-25_mpp_parity_top_mass.md): content LRT (parity), quartics = 0 and
beta_lh = 0 at k_tr = reduced Planck mass, n(m_R) fitted to M_h = 125.20, m_nu3 = 0.050 eV, M_t self-consistent.
Independent engine (P_ps_engine, P_sm_rge).  Usage: python P_testM.py [ktr]   (default 2.435e18)"""
import os, sys, math, time
import numpy as np
from scipy.optimize import fsolve, brentq
from scipy.integrate import solve_ivp, quad
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import P_sm_rge as SM
import P_ps_engine as E

PI = math.pi
K = E.K
V = 246.22
KTR = float(sys.argv[1]) if len(sys.argv) > 1 else E.MPL_RED
CONTENT = sys.argv[2] if len(sys.argv) > 2 else 'LRT'
out = []
def log(s):
    print(s, flush=True); out.append(s)


PROXY = len(sys.argv) > 3 and sys.argv[3] == 'proxy2L'
_base_beta = E.ps_beta


def ps_beta_proxy(t, y, coef, gauge_loops=2, has_s=True, has_N=True):
    """ORDER-OF-MAGNITUDE PROXY ONLY: adds to beta_yt the SM two-loop top-Yukawa terms with g3 -> g4, g2 -> gL and
    the hypercharge g1 built from (gR, g4) by the tree matching relation.  Not a PS two-loop result."""
    d = _base_beta(t, y, coef, gauge_loops, has_s, has_N)
    g4, gL, gR, yt, lam = y[0], y[1], y[2], y[3], y[6]
    g1 = 1.0 / math.sqrt(0.6 / gR ** 2 + 0.4 / g4 ** 2)
    G1, G2, G3, T = g1 * g1, gL * gL, g4 * g4, yt * yt
    d[3] += K * K * yt * (T * (-12.0 * T - 12.0 * lam + 36.0 * G3 + 225.0 / 16.0 * G2 + 393.0 / 80.0 * G1)
                          + 6.0 * lam ** 2 - 108.0 * G3 * G3 - 23.0 / 4.0 * G2 * G2 + 1187.0 / 600.0 * G1 * G1
                          + 9.0 * G3 * G2 + 19.0 / 15.0 * G3 * G1 - 9.0 / 20.0 * G2 * G1)
    return d


if PROXY:
    E.ps_beta = ps_beta_proxy


def ps_up_frozen(t, y, coef):
    d = E.ps_beta(t, y, coef, 2)
    d[6] = d[7] = d[8] = 0.0
    return d


def trajectory(x, n_unused=None):
    tR, u, aU, ytL, ynL, fL, Mtp = x
    g = math.sqrt(4 * PI / aU)
    tL, tk = tR + u, math.log(KTR)
    coef = E.COEF[CONTENT]
    up = E.ivp(ps_up_frozen, tL, tk, [g, g, g, ytL, ynL, fL, 0, 0, 0], args=(coef,))
    yk = list(up.y[:, -1]); yk[6] = yk[7] = yk[8] = 0.0
    dn = E.ivp(E.ps_beta, tk, tR, yk, args=(coef, 2), dense=True)
    yps = dn.y[:, -1]
    ysm0 = E.match(yps)
    sm = solve_ivp(lambda t, y: SM.beta_sm(t, y, 2), (tR, math.log(E.MZ_IN)), ysm0, method='DOP853', rtol=1e-10,
                   atol=1e-12, dense_output=True)
    return yk, dn, yps, sm


def mnu(tR, dn, yps, sm):
    mR = math.exp(tR)
    w = 2.0 * mR / yps[2]                    # M_WR = gR w / 2 (Delta in (4,1,2))
    MN = yps[5] * w                          # f at the matching scale
    tN = math.log(MN)
    gsm = lambda t: K * (-3 * sm.sol(t)[1] ** 2 + 4 * sm.sol(t)[4] + 6 * sm.sol(t)[3] ** 2)
    Ism = quad(gsm, math.log(E.MZ_IN), tR, limit=200, epsabs=1e-12, epsrel=1e-10)[0]
    if tN >= tR:
        gps = lambda t: K * (-3 * dn.sol(t)[1] ** 2 + 4 * dn.sol(t)[6] + 6 * dn.sol(t)[3] ** 2)
        Ips = quad(gps, tR, tN, limit=200, epsabs=1e-12, epsrel=1e-10)[0]
        ynN = dn.sol(tN)[4]
    else:
        Ips, ynN = 0.0, yps[4]
    eta = math.exp(-(Ism + Ips))
    return ynN ** 2 * V ** 2 / (2 * MN) * eta * 1e9, MN, eta


def residual(x, n, mnu_target=0.050):
    tR, u, aU, ytL, ynL, fL, Mtp = x
    yk, dn, yps, sm = trajectory(x)
    gL, gR = yk[1], yk[2]
    r_mpp = (6 * yk[3] ** 4 + 2 * yk[4] ** 4 - 3.0 / 8.0 * (2 * gL ** 4 + 2 * gR ** 4 + (gL ** 2 + gR ** 2) ** 2))
    ysm = sm.sol(math.log(Mtp))
    c = SM.couplings_at_mt(Mt=Mtp, Mh=E.MH_IN, a3=E.AS_IN, MW=E.MW_IN)
    rg = 4 * PI / ysm[:3] ** 2 - 4 * PI / c[:3] ** 2
    r_n = yps[4] ** 2 / yps[3] ** 2 - n
    m, MN, eta = mnu(tR, dn, yps, sm)
    r_nu = math.log(m / mnu_target)
    Mh, Mt = E.invert(ysm[4], ysm[3])
    return [rg[0], rg[1], rg[2], r_mpp, r_n, r_nu, Mt - Mtp]


def solve(n, guess):
    x = fsolve(residual, guess, args=(n,), xtol=1e-12, epsfcn=1e-12)
    r = np.array(residual(x, n))
    if np.max(np.abs(r)) > 1e-7:
        raise RuntimeError('Test M solve failed at n=%g: %s' % (n, r))
    return x


def report(x, n):
    yk, dn, yps, sm = trajectory(x)
    ysm = sm.sol(math.log(x[6]))
    Mh, Mt = E.invert(ysm[4], ysm[3])
    m, MN, eta = mnu(x[0], dn, yps, sm)
    lam_m = yps[6] - yps[7] ** 2 / yps[8]
    # stability: min lam_h on [mR, ktr), min lam_s on PS trajectory
    tt = np.linspace(dn.t[0], dn.t[-1], 2000)[1:]
    Y = dn.sol(tt)
    return dict(n=n, Mh=Mh, Mt=Mt, mR=math.exp(x[0]), Lam=math.exp(x[0] + x[1]), g=math.sqrt(4 * PI / x[2]),
                MN=MN, eta=eta, mnu=m, yk=yk, yps=list(yps), lam_m=lam_m, min_lh=float(Y[6].min()),
                min_ls=float(Y[8].min()))


t0 = time.time()
log('Test M reproduction: content %s, k_tr = %.4e' % (CONTENT, KTR))
g0 = 0.53513
guess = np.array([math.log(4.431e13), math.log(9.766e14 / 4.431e13), 4 * PI / g0 ** 2, 0.44, 0.55, 0.89, 173.5])
x = solve(1.55834, guess)
rep = report(x, 1.55834)
log('at the record n* = 1.55834: Mh=%.4f Mt=%.4f mR=%.4e Lam=%.4e g=%.5f MN=%.4e mnu=%.4f eta=%.4f' %
    (rep['Mh'], rep['Mt'], rep['mR'], rep['Lam'], rep['g'], rep['MN'], rep['mnu'], rep['eta']))
log('  at k_tr: g4=%.5f gL=%.5f gR=%.5f yt=%.5f ynu=%.5f f=%.5f ; at m_R: yt=%.5f ynu=%.5f lh=%.5f lhs=%.5f '
    'ls=%.5f lam(mR)=%.5f ; min lh=%.2e min ls=%.2e' %
    (rep['yk'][0], rep['yk'][1], rep['yk'][2], rep['yk'][3], rep['yk'][4], rep['yk'][5], rep['yps'][3],
     rep['yps'][4], rep['yps'][6], rep['yps'][7], rep['yps'][8], rep['lam_m'], rep['min_lh'], rep['min_ls']))
log('RECORD (central): Mh=125.2000 Mt=173.5277 mR=4.431e13 Lam=9.766e14 g=0.53513 MN=1.479e14; k_tr: g4 .47196 '
    'gL=gR .52133 yt .37139 ynu .48145 f .86518; m_R: yt .46381 ynu .57899 lh .00690 lhs .05865 ls .15855 '
    'lam(mR) -.01479')
cache = {'x': x}
def fM(n):
    xx = solve(n, cache['x']); cache['x'] = xx; cache[n] = xx
    return report(xx, n)['Mh'] - E.MH_IN
# bracket by stepping from the record's n* with continuation
n0, f0 = 1.55834, rep['Mh'] - E.MH_IN       # M_h decreases with n
na, fa = n0, f0
while True:
    nb = na - 0.03 if f0 < 0 else na + 0.03
    fb = fM(nb)
    if fa * fb <= 0:
        break
    na, fa = nb, fb
lo, hi = min(na, nb), max(na, nb)
cache['x'] = cache[nb]
ns = brentq(fM, lo, hi, xtol=1e-6)
rep = report(cache[ns], ns)
log('FIT n*=%.5f  Mh=%.4f  Mt=%.4f  (record n*=1.55834, Mt=173.528)   [%.0f s]' % (ns, rep['Mh'], rep['Mt'],
                                                                          time.time() - t0))
tag = 'P_testM_output.txt' if len(sys.argv) <= 1 else 'P_testM_%s_%s%s_output.txt' % (
    sys.argv[1], CONTENT, '_proxy2L' if PROXY else '')
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), tag), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
