"""E1 check, step 1: the record's gauge running. Imports GL-W's library READ-ONLY (as Test MP's mp_run.py does).
Usage: py -3.11 e1_couplings.py > e1_couplings_output.txt   ; writes e1_couplings.json for e1_instanton.py."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import glw_lib as L

PI = math.pi; K16 = 16 * PI * PI
MZ = 91.1876
LTOP = 3e16

# ------------------------------------------------------------------ SM below m_R (own two-loop gauge run, [L] inputs)
# [L] MS-bar inputs at M_Z: 1/alpha_em = 127.95, sin^2 = 0.2312, alpha_s = 0.1180, y_t(M_Z) = 0.98 (six flavours
# throughout; top threshold ignored). Two-loop gauge coefficients of the SM [L, Machacek-Vaughn], top Yukawa one loop.
aem, s2, a3, yt0 = 1 / 127.95, 0.2312, 0.1180, 0.98
g1 = math.sqrt(4 * PI * aem / (1 - s2) * 5 / 3); g2 = math.sqrt(4 * PI * aem / s2); g3 = math.sqrt(4 * PI * a3)
bSM = np.array([41 / 10, -19 / 6, -7.0])
BSM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
cSM = np.array([17 / 10, 3 / 2, 2.0])


def rhs_sm(t, v, two=True):
    g = v[:3]; y = v[3]
    dg = g ** 3 / K16 * (bSM + (two * (BSM @ (g * g) - cSM * y * y)) / K16)
    dy = y / K16 * (4.5 * y * y - 17 / 20 * g[0] ** 2 - 9 / 4 * g[1] ** 2 - 8 * g[2] ** 2)
    return np.concatenate([dg, [dy]])


sm = {}
for two in (False, True):
    sm[two] = solve_ivp(lambda t, v: rhs_sm(t, v, two), (math.log(MZ), math.log(L.MR)), [g1, g2, g3, yt0],
                        rtol=1e-10, atol=1e-13, dense_output=True)
print('SM run M_Z -> m_R = %.4e GeV (own code, [L] inputs):' % L.MR)
for two in (False, True):
    v = sm[two].y[:, -1]
    print('  %s loop: g2 = %.6f (1/alpha_2 = %.3f), g3 = %.6f (1/alpha_3 = %.3f), y_t = %.4f'
          % ('two' if two else 'one', v[1], 4 * PI / v[1] ** 2, v[2], 4 * PI / v[2] ** 2, v[3]))
print('  record [R gls_rg.py l.25]: g_L = g_R = %.6f (1/alpha = %.3f), g_4 = %.6f (1/alpha = %.3f), y_t = %.5f'
      % (L.G0['L'], 4 * PI / L.G0['L'] ** 2, L.G0['4'], 4 * PI / L.G0['4'] ** 2, L.YT))

out = dict(MR=L.MR, G0=L.G0, sm_grid=[], runs={})
print('\nTable S: 2 pi/alpha below m_R (own two-loop SM run; SU(2)_L and SU(3) = SU(4) below m_R)')
print('   mu [GeV]      2pi/alpha_L   2pi/alpha_3   b_L = d(2pi/alpha_L)/dln(mu)')
for lg in [math.log10(MZ), 3, 4, 6, 8, 10, 12, 13, math.log10(L.MR)]:
    t = lg * math.log(10); v = sm[True].sol(t); dv = rhs_sm(t, v)
    xL = 2 * PI * 4 * PI / v[1] ** 2; x3 = 2 * PI * 4 * PI / v[2] ** 2
    bL = -2 * (8 * PI * PI) / v[1] ** 3 * dv[1]
    print('   %.4e   %9.2f     %9.2f      %+.3f' % (10 ** lg, xL, x3, bL))
    out['sm_grid'].append(dict(mu=10 ** lg, xL=xL, x3=x3, bL=bL))

# ------------------------------------------------------------------ Pati-Salam above m_R (record's engine)
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]


def meet(sol):
    f = lambda t: sol.sol(t)[0] - sol.sol(t)[1]
    ts = np.linspace(math.log(L.MR), math.log(LTOP), 400)
    v = [f(t) for t in ts]
    for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
        if va * vb < 0:
            return math.exp(brentq(f, a, b, xtol=1e-12))
    return None


GRID = [L.MR, 6e13, 1e14, 2e14, 4e14, 6e14, 8.3e14, 1.0033e15, 1.0756e15, 1.28e15, 1.45e15, 1.5e15, 1.52e15, 2e15,
        2.52e15, 5e15, 1e16, 2.435e18]
for tag, fits in (('sigma', ['F:0.8', 'F:0.5', "F':0.5"]), ('rlp', ['W1'])):
    try:
        W = L.GLW(tag)
    except Exception as e:
        print('\nTAG %s: engine build failed: %r' % (tag, e)); continue
    b = W.S.b
    print('\n================ content tag %s (with Sigma: %s) ================' % (tag, W.with_sigma))
    print('one-loop b (convention dg/dt = -b g^3/16pi^2; d(2pi/alpha)/dln mu = b): b_4 = %.4f, b_L = %.4f, b_R = %.4f'
          % (b['4'], b['L'], b['R']))
    try:
        G2 = L.Gauge2L(W)
        print('two-loop matrix Bm (rows 4, L, R):'); print(np.array2string(np.asarray(G2.Bm), precision=3))
    except Exception as e:
        G2 = None; print('two-loop coefficients failed: %r' % (e,))
    for (fm, pat) in (R3 if tag == 'sigma' else R3[:1]):
        for flab in fits:
            fit = L.fit_by_label(flab)
            su, info = W.up(fm, pat, fit, LTOP)
            s2 = L.run_up_2L(W, G2, fm, pat, fit, LTOP) if G2 is not None else None
            key = '%s|%g|%s|%s' % (tag, fm, pat, flab)
            tmax1 = float(su.t[-1]); tmax2 = float(s2.t[-1]) if s2 is not None else None
            m1 = meet(su) if getattr(su, 'sol', None) is not None else None
            m2 = meet(s2) if s2 is not None else None
            print('\n-- case (f = %g, pattern %s), fit %s: run reaches %.3e (1L), %s (2L); g_4 = g_L at 1L %s, 2L %s'
                  % (fm, pat, flab, math.exp(tmax1), ('%.3e' % math.exp(tmax2)) if tmax2 else 'n/a',
                     ('%.4e' % m1) if m1 else 'none', ('%.4e' % m2) if m2 else 'none'))
            rec = dict(b=dict(b), meet1=m1, meet2=m2, grid=[])
            print('   mu [GeV]     | one loop: 2pi/a_4  2pi/a_L  2pi/a_R | two loop: 2pi/a_4  2pi/a_L  2pi/a_R | 1/a_L(2L)')
            for mu in GRID:
                t = math.log(mu); row = dict(mu=mu)
                # one loop: analytic continuation of the engine's one-loop gauge running (independent of Yukawas)
                x1 = [2 * PI * 4 * PI / L.G0[k] ** 2 + b[k] * (t - math.log(L.MR)) for k in ('4', 'L', 'R')]
                row['x1'] = x1
                if s2 is not None and t <= tmax2 + 1e-9:
                    g = s2.sol(t)[:3]; x2 = [2 * PI * 4 * PI / gg ** 2 for gg in g]; row['x2'] = x2
                    print('   %.4e   |          %8.2f %8.2f %8.2f |          %8.2f %8.2f %8.2f |  %.3f'
                          % (mu, *x1, *x2, x2[1] / (2 * PI)))
                else:
                    print('   %.4e   |          %8.2f %8.2f %8.2f |          (beyond the two-loop run)' % (mu, *x1))
                rec['grid'].append(row)
            # dense two-loop curve for the rho integral
            if s2 is not None:
                ts = np.linspace(math.log(L.MR), tmax2, 600)
                rec['dense_t'] = ts.tolist()
                rec['dense_x2'] = [[2 * PI * 4 * PI / gg ** 2 for gg in s2.sol(t)[:3]] for t in ts]
                # check the engine's one-loop numerical solution against the analytic line at 1.5e15
                if getattr(su, 'sol', None) is not None and math.log(1.5e15) <= tmax1:
                    gn = su.sol(math.log(1.5e15))[:3]
                    print('   engine 1L at 1.5e15: 1/alpha = %.3f %.3f %.3f ; analytic line %.3f %.3f %.3f'
                          % (*[4 * PI / q ** 2 for q in gn],
                             *[(2 * PI * 4 * PI / L.G0[k] ** 2 + b[k] * math.log(1.5e15 / L.MR)) / (2 * PI)
                               for k in ('4', 'L', 'R')]))
            out['runs'][key] = rec
json.dump(out, open(HERE / 'e1_couplings.json', 'w'), indent=0)
print('\nwritten e1_couplings.json')
