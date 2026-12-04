"""HPN follow-up (12 Nov 2026): UNREGISTERED, made after the frozen run and after reader L's report.

It is not part of Test HPN and changes no verdict. It answers one question the frozen test could not ask, because
the closed formula was not in hand when the protocol was frozen (HPN_PROTOCOL.txt s.0.3):

  what does the record's engine give when the tree-level condition lambda_SM(v_R) = 0 is replaced by the papers'
  own one-loop boundary value lambda_thres(v_R), in the papers' own conventions?

Formula: arXiv:2506.20708, Eq. (16) (the 2025 form; constants 5/6 for vector loops), as transcribed by reader L
(working/L_literature.txt l.692-694), and the 2019-2023 form (ln(e ...), ln(e^2 ...)) for comparison.
  lambda_thres = 3 yt^4/(8 pi^2) ln(yt/e) + 3 g^4/(64 pi^2) ln(e^cW sqrt2/g)
                 + 3 (g^2+g'^2)^2/(256 pi^2) ln(2 e^cZ (g^4-g'^4)/(g^4 (g^2+g'^2))),   (cW, cZ) = (2/3, 4/3) or (1, 2).
Conventions of that paper: gauge matching at mu_m = M_WR = g v_R/sqrt2; the quartic condition at mu_q = v_R.
The mediator threshold of the top (their f(t), t = 1 here) is NOT included; neither is their constant -1/(40 pi^2).
Everything else is hpn.py unchanged (imported, not copied).

usage:  python hpn_followup_threshold.py
"""
import sys, math, pathlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import hpn
pe = hpn.pe

OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def sm_state(mu, Mt, Mh, als, loops=2):
    c = pe.buttazzo_couplings(Mt, Mh, als, hpn.MW0)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    s = solve_ivp(pe.sm_rhs, (math.log(Mt), math.log(mu)), y0, args=(loops,), **hpn.OPT)
    return [float(x) for x in s.y[:, -1]]          # g1 (GUT norm.), g2, g3, yt, lambda


def lam_thres(g, gp, yt, form):
    cW, cZ = {'2025': (2.0 / 3.0, 4.0 / 3.0), '2019': (1.0, 2.0)}[form]
    p2 = math.pi ** 2
    top = 3 * yt ** 4 / (8 * p2) * math.log(yt / math.e)
    W = 3 * g ** 4 / (64 * p2) * math.log(math.exp(cW) * math.sqrt(2) / g)
    s = g * g + gp * gp
    Z = 3 * s ** 2 / (256 * p2) * math.log(2 * math.exp(cZ) * (g ** 4 - gp ** 4) / (g ** 4 * s))
    return top + W + Z, top, W, Z


def point(Mt, als, form, at_vev, Mh=hpn.MH0):
    """returns (lambda_SM(mu_q) - lambda_thres, details) for the doublet content, two loops."""
    u = hpn.unification_point(hpn.C_HP, Mt, Mh, als, 2)
    if u is None:
        return float('nan'), None
    mu_m = u['vR']
    if at_vev:
        g2m = sm_state(mu_m, Mt, Mh, als)[1]
        mu_q = math.sqrt(2) * mu_m / g2m
    else:
        mu_q = mu_m
    g1, g2, g3, yt, lam = sm_state(mu_q, Mt, Mh, als)
    gp = g1 * math.sqrt(3.0 / 5.0)
    if form is None:
        lt, top, W, Z = 0.0, 0.0, 0.0, 0.0
    else:
        lt, top, W, Z = lam_thres(g2, gp, yt, form)
    return lam - lt, dict(mu_m=mu_m, mu_q=mu_q, MC=u['MC'], g2=g2, gp=gp, yt=yt, lam=lam, lt=lt, top=top, W=W, Z=Z)


def solve_mt(form, at_vev, als=hpn.AS0):
    f = lambda m: point(m, als, form, at_vev)[0]
    grid = np.linspace(169.0, 177.0, 9)
    v = [f(m) for m in grid]
    for i in range(len(grid) - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i] * v[i + 1] <= 0:
            m = brentq(f, grid[i], grid[i + 1], xtol=1e-5)
            return m, point(m, als, form, at_vev)[1]
    return None, None


def solve_als(form, at_vev, Mt=hpn.MT0):
    f = lambda a: point(Mt, a, form, at_vev)[0]
    grid = np.linspace(0.1130, 0.1230, 6)
    v = [f(a) for a in grid]
    for i in range(len(grid) - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i] * v[i + 1] <= 0:
            return brentq(f, grid[i], grid[i + 1], xtol=1e-7)
    return None


def main():
    t0 = time.time()
    say('HPN follow-up, unregistered (see the header of hpn_followup_threshold.py). ' + time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    say('hpn.py sha256', hpn.sha(HERE / 'hpn.py'))
    say('inputs: M_t %.2f, M_h %.2f, alpha_s %.4f (the record engine, as in Test HPN)' % (hpn.MT0, hpn.MH0, hpn.AS0))
    say('')
    say('F0  the boundary value at the frozen primary point (M_t = 172.57, mu_q = mu_m):')
    d, r = point(hpn.MT0, hpn.AS0, '2025', False)
    say('    mu_m %.4e  g2 %.4f  g\' %.4f  y_t %.4f  lambda_SM %.5f' % (r['mu_m'], r['g2'], r['gp'], r['yt'], r['lam']))
    say('    2025 form: lambda_thres %.5f = top %.5f + W %.5f + Z %.5f' % (r['lt'], r['top'], r['W'], r['Z']))
    lt19 = lam_thres(r['g2'], r['gp'], r['yt'], '2019')
    say('    2019 form: lambda_thres %.5f = top %.5f + W %.5f + Z %.5f' % lt19)
    say('')
    say('F1  predicted top pole mass (doublet content, two loops both sides; measured 172.57 +- 0.29):')
    rows = [('tree-level zero, at mu_m (the frozen primary, reproduced)', None, False),
            ('tree-level zero, at mu_q = sqrt2 mu_m/g2', None, True),
            ('2025 threshold, at mu_m', '2025', False),
            ('2025 threshold, at mu_q = sqrt2 mu_m/g2 (the papers\' conventions)', '2025', True),
            ('2019 threshold, at mu_q = sqrt2 mu_m/g2', '2019', True)]
    res = {}
    for name, form, at_vev in rows:
        m, r = solve_mt(form, at_vev)
        res[name] = m
        if m is None:
            say('    %-68s no root' % name)
        else:
            say('    %-68s M_t %.3f  (%+.3f)   mu_m %.3e  mu_q %.3e  lambda_thres %+.5f'
                % (name, m, m - hpn.MT0, r['mu_m'], r['mu_q'], r['lt']))
    say('')
    say('F2  the same relation read as a prediction of alpha_s(M_Z) at M_t = 172.57 (measured 0.1180 +- 0.0009):')
    for name, form, at_vev in rows:
        a = solve_als(form, at_vev)
        say('    %-68s alpha_s %s' % (name, 'no root' if a is None else '%.5f  (%+.5f)' % (a, a - hpn.AS0)))
    say('    for comparison, arXiv:2506.20708 Eq. (2) at M_t = 172.57: 0.1175 + 0.0008 (172.57 - 172.6)/0.29 = %.5f'
        % (0.1175 + 0.0008 * (172.57 - 172.6) / 0.29))
    say('')
    say('elapsed %.0f s' % (time.time() - t0))
    (HERE / 'hpn_followup_run1_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
