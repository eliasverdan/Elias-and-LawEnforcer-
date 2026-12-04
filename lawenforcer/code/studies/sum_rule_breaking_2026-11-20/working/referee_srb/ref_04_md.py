"""ref_04_md.py -- referee check of M-d: the threshold sensitivities of Test A and the size needed to close the gap.

My own down-run with threshold hooks (engine ps_rhs / sm_rhs, my own gauge residual and root, my own n fit, pole at
mu = M_t).  Hooks: delta lambda added to the matched light quartic at m_R; delta y_t/y_t at m_R.
Computed: dM_t/d(delta lambda(m_R)) and dM_t/d(delta y_t/y_t at m_R) by symmetric differences (+-0.01) with n re-fitted;
then the EXACT (non-linear) delta lambda(m_R) and delta y_t/y_t(m_R) that bring M_t to 172.57 GeV with M_h fitted.
Also a hand-level size check of the one-loop thresholds the report computed or bounded.

EXPECTED OUTCOME (written before the first run): sensitivities -37.7 and +58.1 GeV per unit (REPORT section 7) within
1 GeV; the exact closing values within 20 % of the linear ones (+0.23, -0.15); i.e. thresholds 20-40 times a typical
one-loop size are needed: "insufficient" stands.
Usage: py -3.11 -u ref_04_md.py > ref_04_md_output.txt
"""
import math
import numpy as np
from scipy.optimize import root, brentq
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
PI = R.PI
cfg = E.default_cfg()
ainv_t, _ = E.targets_alpha_inv(cfg)
P = E.ps_params(cfg)


def down(x, n, dlam=0.0, dyt=0.0, t_end=None, dense=False):
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    y0 = E.boundary_at_Lambda(g, n)
    ps = R.solve_ivp(lambda t, y: E.ps_rhs(t, y, P), (tL, tR), y0, method='DOP853', rtol=1e-11, atol=1e-13)
    yp = ps.y[:, -1]
    g1, g2, g3 = E.match_ps_to_sm(yp)
    lam = yp[6] - yp[7] ** 2 / yp[8] + dlam
    yt = yp[3] * (1 + dyt)
    te = math.log(I['Mt']) if t_end is None else t_end
    sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False), (tR, te), [g1, g2, g3, yt, lam], method='DOP853',
                     rtol=1e-11, atol=1e-13, dense_output=dense)
    return sm, lam


def evaluate(n, dlam, dyt, guess):
    def res(x):
        return 4 * PI / down(x, n, dlam, dyt)[0].y[:3, -1] ** 2 - ainv_t
    sol = root(res, guess, method='hybr', options=dict(xtol=1e-13, maxfev=400))
    if np.max(np.abs(res(sol.x))) > 1e-8:
        raise RuntimeError('gauge fit failed')
    sm, lam = down(sol.x, n, dlam, dyt, t_end=math.log(I['MZ']), dense=True)
    Mh, Mt = R.pole_sc(sm.sol)
    return dict(x=sol.x, Mh=Mh, Mt=Mt, lam=lam)


x0 = np.array([math.log(3.8212e13), math.log(1.2224e15 / 3.8212e13), 4 * PI / 0.53132 ** 2])


def fit(dlam=0.0, dyt=0.0, lo=1.0, hi=3.0):
    # run 2: the n bracket is found on a grid walked from n = 1.97 with the gauge guess continued (run 1 called brentq on
    # [0.5, 5.0] directly for the exact closing values and the gauge fit failed at the far end of the bracket)
    cache = {'x': x0}

    def f(n):
        r = evaluate(n, dlam, dyt, cache['x']); cache['x'] = r['x']
        return r['Mh'] - I['Mh']
    grid = [1.97] + [1.97 + 0.15 * k for k in range(1, 40) if 1.97 + 0.15 * k <= hi]
    grid_dn = [1.97 - 0.15 * k for k in range(1, 40) if 1.97 - 0.15 * k >= lo]
    br = None
    for gseq in (grid, [1.97] + grid_dn):
        cache['x'] = x0
        prev = None
        for n in gseq:
            v = f(n)
            if prev is not None and prev[1] * v < 0:
                br = (min(prev[0], n), max(prev[0], n)); break
            prev = (n, v)
        if br:
            break
    ns = brentq(f, br[0], br[1], xtol=1e-10)
    r = evaluate(ns, dlam, dyt, cache['x'])
    r['n'] = ns
    return r


base = fit()
say('base: n* = %.5f  M_t = %.4f  M_h = %.4f  lam(m_R) = %+.5f' % (base['n'], base['Mt'], base['Mh'], base['lam']))
out = {}
for nm, kw in (('dlam_mR', 'dlam'), ('dyt_mR', 'dyt')):
    rp = fit(**{kw: +0.01}); rm = fit(**{kw: -0.01})
    s = (rp['Mt'] - rm['Mt']) / 0.02
    out[nm] = s
    say('%-8s dM_t/d = %+8.3f GeV per unit (M_t %.3f / %.3f ; n* %.4f / %.4f)' % (nm, s, rp['Mt'], rm['Mt'], rp['n'], rm['n']))
gap = base['Mt'] - I['Mt']
say('gap %.3f GeV -> linear: delta lambda(m_R) = %+.4f, delta y_t/y_t(m_R) = %+.4f' % (gap, -gap / out['dlam_mR'],
                                                                                      -gap / out['dyt_mR']))
# exact closing values (n refitted at each trial; the n bracket is widened as needed)
def mt_of(kw, v):
    return fit(lo=0.5, hi=5.0, **{kw: v})['Mt'] - I['Mt']


try:
    dl = brentq(lambda v: mt_of('dlam', v), 0.1, 0.45, xtol=1e-6)      # run 2: bracket narrowed from [0.05, 0.6]
    say('exact: delta lambda(m_R) = %+.4f closes the gap' % dl)
except Exception as ex:
    dl = None; say('exact delta lambda: %s' % ex)
try:
    dy = brentq(lambda v: mt_of('dyt', v), -0.25, -0.08, xtol=1e-6)    # run 2: bracket narrowed from [-0.3, -0.05]
    say('exact: delta y_t/y_t(m_R) = %+.4f closes the gap' % dy)
except Exception as ex:
    dy = None; say('exact delta y_t: %s' % ex)

# size of one-loop thresholds (hand-level, referee): couplings at m_R from Test A
g4, gL, gR, yt, ynu, f = 0.56945, 0.54127, 0.53881, 0.51047, 0.70273, 1.04665
lhs, ls = 0.65568, 1.29823
L16 = 1 / (16 * PI * PI)
say('\nreferee size estimates at m_R (Test A couplings):')
say('  generic quartic threshold ~ lam_hs^2/(16 pi^2) x ln(M_s^2/m_R^2) = %.4f x %.2f = %.4f ; needed +%.3f'
    % (lhs ** 2 * L16, 2 * math.log(math.sqrt(2 * ls) * 2 / gR), lhs ** 2 * L16 * 2 * math.log(math.sqrt(2 * ls) * 2 / gR),
       dl if dl else float('nan')))
say('  generic top-Yukawa threshold ~ (sum of couplings^2)/(16 pi^2) = %.4f ; needed %.3f'
    % ((g4 ** 2 + gL ** 2 + gR ** 2 + ynu ** 2 + yt ** 2) * L16, dy if dy else float('nan')))
R.save('ref_04_md.json', dict(base=dict(n=base['n'], Mt=base['Mt']), sens=out, exact=dict(dlam=dl, dyt=dy)))
say('DONE')
