"""ref_04b_md_exact.py -- the exact (non-linear) thresholds that close Test A's top-mass gap, by a two-dimensional root
solve (n, delta) -> (M_h = 125.20, M_t = 172.57) started from the linear estimate (ref_04 obtained the sensitivities but
its bracketing of the exact values failed twice; this replaces that search).  Same down-run as ref_04 (engine ps_rhs /
sm_rhs, my gauge residual and root, pole at mu = M_t).

EXPECTED OUTCOME (written before the first run): delta lambda(m_R) about +0.23 to +0.30 with n* about 3.0-3.2, and
delta y_t/y_t(m_R) about -0.14 to -0.16 with n* about 1.5; both far beyond one-loop size (~0.01).
Usage: py -3.11 -u ref_04b_md_exact.py > ref_04b_md_exact_output.txt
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
state = {'x': np.array([math.log(3.8212e13), math.log(1.2224e15 / 3.8212e13), 4 * PI / 0.53132 ** 2])}


def down(x, n, dlam=0.0, dyt=0.0, t_end=None, dense=False):
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    y0 = E.boundary_at_Lambda(g, n)
    ps = R.solve_ivp(lambda t, y: E.ps_rhs(t, y, P), (tL, tR), y0, method='DOP853', rtol=1e-11, atol=1e-13)
    yp = ps.y[:, -1]
    g1, g2, g3 = E.match_ps_to_sm(yp)
    lam = yp[6] - yp[7] ** 2 / yp[8] + dlam
    te = math.log(I['Mt']) if t_end is None else t_end
    sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False), (tR, te), [g1, g2, g3, yp[3] * (1 + dyt), lam],
                     method='DOP853', rtol=1e-11, atol=1e-13, dense_output=dense)
    return sm, lam


def evaluate(n, dlam=0.0, dyt=0.0):
    def res(x):
        return 4 * PI / down(x, n, dlam, dyt)[0].y[:3, -1] ** 2 - ainv_t
    sol = root(res, state['x'], method='hybr', options=dict(xtol=1e-13, maxfev=400))
    if np.max(np.abs(res(sol.x))) > 1e-8:
        raise RuntimeError('gauge fit failed at n = %g' % n)
    state['x'] = sol.x
    sm, lam = down(sol.x, n, dlam, dyt, t_end=math.log(I['MZ']), dense=True)
    return R.pole_sc(sm.sol), lam


out = {}
for nm, guess in (('dlam', [1.971 + 4.66 * 0.2326, 0.2326]), ('dyt', [1.971 - 2.93 * 0.1509, -0.1509])):
    def F(v):
        (Mh, Mt), _ = evaluate(v[0], **{nm: v[1]})
        return [Mh - I['Mh'], Mt - I['Mt']]
    sol = root(F, guess, method='hybr', options=dict(xtol=1e-10))
    (Mh, Mt), lam = evaluate(sol.x[0], **{nm: sol.x[1]})
    out[nm] = dict(n=sol.x[0], delta=sol.x[1], Mh=Mh, Mt=Mt, success=bool(sol.success))
    say('%-5s exact: delta = %+.4f with n* = %.4f  (M_h %.3f, M_t %.3f, success %s ; linear guess %+.4f)'
        % (nm, sol.x[1], sol.x[0], Mh, Mt, sol.success, guess[1]))
R.save('ref_04b_md_exact.json', out)
say('DONE')
