"""ref_07_texture_proxy.py -- referee probe of the route the report left outside the protocol (its section 11 item 7):
three-family textures of the couplings of states already in the record (no new field).

Algebra (stated in the referee report).  With three families, the spectral relations at Lambda for the light Higgs are
  3 Tr A_u + Tr A_nu = 4 g^2 (R2),  lam_h = [3 Tr A_u^2 + Tr A_nu^2]/(4 g^2),  lam_hs = 2 Tr(A_nu F)/Tr F,
  lam_s = 2 Tr F^2/Tr F,  with A = Y Y^+, F = f f^+ (Tr F = 4 g^2).
After the tree Schur complement, lam_light = lam_h - lam_hs^2/lam_s >= [3 Tr A_u^2 - Tr A_nu^2]/(4 g^2) by Cauchy-Schwarz,
with equality iff F is aligned with A_nu: Test A's aligned third-family texture is the MINIMUM of the light quartic at fixed
n = Tr A_nu / y_t^2.  A misaligned Majorana matrix raises lam_light at fixed n, which is what the fit needs (larger n,
smaller y_t).  Proxy used here: Test A's reduced model (engine ps_rhs, one-family running) with the portal at Lambda
multiplied by kappa = Tr(A_nu F)/(Tr A_nu Tr F) in (0, 1]; (n, kappa) fitted to (M_h, M_t).  The three-family running
(several nu_R thresholds, Tr A_nu^2 < (Tr A_nu)^2 for rank > 1) is NOT followed: this only tests whether a second,
texture-type parameter moving the light quartic at fixed y_t can fit both masses with the vacuum bounded.

EXPECTED OUTCOME (written before the first run): a solution exists with n* about 3.0-3.2 and kappa* about 0.8-0.9 (a
Dirac-Majorana misalignment of about 20-25 degrees), M_h = 125.20 and M_t = 172.57, PS-bounded and perturbative, with
m_nu3^min of order 0.1-0.15 eV; i.e. a texture-based SRB-FIT-ONLY route plausibly exists with no new state.
Usage: py -3.11 -u ref_07_texture_proxy.py > ref_07_texture_proxy_output.txt
"""
import math
import numpy as np
from scipy.optimize import root
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
PI = R.PI
cfg = E.default_cfg()
ainv_t, _ = E.targets_alpha_inv(cfg)
P = E.ps_params(cfg)


def down(x, n, kappa, t_end=None, dense=False):
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    y0 = list(E.boundary_at_Lambda(g, n))
    y0[7] *= kappa
    ps = R.solve_ivp(lambda t, y: E.ps_rhs(t, y, P), (tL, tR), y0, method='DOP853', rtol=1e-11, atol=1e-13,
                     dense_output=dense)
    yp = ps.y[:, -1]
    g1, g2, g3 = E.match_ps_to_sm(yp)
    lam = yp[6] - yp[7] ** 2 / yp[8]
    te = math.log(I['Mt']) if t_end is None else t_end
    sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False), (tR, te), [g1, g2, g3, yp[3], lam], method='DOP853',
                     rtol=1e-11, atol=1e-13, dense_output=dense)
    return ps, sm, yp, lam


state = {'x': np.array([math.log(3.8212e13), math.log(1.2224e15 / 3.8212e13), 4 * PI / 0.53132 ** 2])}


def evaluate(n, kappa, full=False):
    def res(x):
        return 4 * PI / down(x, n, kappa)[1].y[:3, -1] ** 2 - ainv_t
    sol = root(res, state['x'], method='hybr', options=dict(xtol=1e-13, maxfev=400))
    if np.max(np.abs(res(sol.x))) > 1e-8:
        raise RuntimeError('gauge fit failed')
    state['x'] = sol.x
    ps, sm, yp, lam = down(sol.x, n, kappa, t_end=math.log(I['MZ']), dense=True)
    Mh, Mt = R.pole_sc(sm.sol)
    out = dict(n=n, kappa=kappa, Mh=Mh, Mt=Mt, lam_mR=lam, yp=yp, x=sol.x)
    if full:
        tt = np.linspace(ps.t[0], ps.t[-1], 400)
        Y = ps.sol(tt)
        out['min_lh'] = float(Y[6].min()); out['min_ls'] = float(Y[8].min())
        out['min_copos'] = float(np.min(Y[7] + np.sqrt(np.clip(Y[6], 0, None) * np.clip(Y[8], 0, None))))
        out['max_lam'] = float(np.max(np.abs(Y[6:9]))); out['max_y'] = float(np.max(np.abs(Y[3:6])))
        mR = math.exp(sol.x[0]); gR = yp[2]; w = 2 * mR / gR
        MN = yp[5] * w / math.sqrt(2)                       # Ua-1: M_N = sqrt8 M_WR x f/(2g) = f w / sqrt2
        out['mnu_est_eV'] = yp[4] ** 2 * E.V_EW ** 2 / (2 * MN) * 0.728 * 1e9    # eta_W of Test A (0.728), y_nu(m_R)
        out['MN'] = MN
    return out


say('scan at kappa = 1 (Test A) and kappa = 0.85:')
for kap in (1.0, 0.85):
    for n in (2.0, 2.5, 3.0, 3.2):
        r = evaluate(n, kap)
        say('  kappa %.2f  n %.2f  M_h %8.3f  M_t %8.3f  lam(m_R) %+.4f' % (kap, n, r['Mh'], r['Mt'], r['lam_mR']))


def F(v):
    r = evaluate(v[0], v[1])
    return [r['Mh'] - I['Mh'], r['Mt'] - I['Mt']]


sol = root(F, [3.05, 0.85], method='hybr', options=dict(xtol=1e-10))
r = evaluate(sol.x[0], sol.x[1], full=True)
say('\nFIT (n, kappa) -> (M_h, M_t): n* = %.4f  kappa* = %.4f (misalignment angle about %.1f deg if rank-1 F)'
    % (r['n'], r['kappa'], math.degrees(math.acos(math.sqrt(min(1.0, r['kappa']))))))
say('  M_h = %.3f  M_t = %.3f  lam(m_R) = %+.5f  m_R = %.4e  Lambda = %.4e' % (r['Mh'], r['Mt'], r['lam_mR'],
                                                                           math.exp(r['x'][0]), math.exp(r['x'][0] + r['x'][1])))
say('  PS: min lam_h %.4f  min lam_s %.4f  min copositivity %.4f  max|lam| %.3f  max y %.3f -> bounded %s, perturbative %s'
    % (r['min_lh'], r['min_ls'], r['min_copos'], r['max_lam'], r['max_y'],
       r['min_lh'] > 0 and r['min_ls'] > 0 and r['min_copos'] > 0, r['max_lam'] < 4 * PI and r['max_y'] < math.sqrt(4 * PI)))
say('  m_nu3 estimate (Ua-1 M_N = %.3e GeV, eta_W 0.728, y_nu at m_R): %.3f eV' % (r['MN'], r['mnu_est_eV']))
R.save('ref_07_texture_proxy.json', {k: v for k, v in r.items() if k not in ('yp', 'x')} | dict(x=list(r['x'])))
say('DONE')
