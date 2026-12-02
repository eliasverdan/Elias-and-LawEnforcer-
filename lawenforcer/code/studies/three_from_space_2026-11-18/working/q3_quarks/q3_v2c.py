# Q3 follow-up (19 Nov 2026): the variant V2c = "the missing gauge direction with real coefficients and one phase".
#   M_u = a0 g + a1 (l m + m l) + a2 l l + a3 (l n + n l)            (a real)       = [[a2, a1, cu], [a1, a0, 0], [cu, 0, 0]]
#   M_d = the same with real b, and the (1,3) entry carrying a phase   gamma         = [[b2, b1, cd e^{i gamma}], [b1, b0, 0], [..]]
# The first engine run gave chi^2 = 0.0094 at M_Z with Jacobian rank 9: my hand count of 10 in the engine header was WRONG.
# Reason (hand): the phase of the (1,3) entry of ONE sector is removed by the left rephasing diag(1, 1, e^{-i gamma}) (with a
# right rephasing), so only gamma_d - gamma_u is physical. So V2c has 9 parameters (8 real coefficients + 1 phase) for 10
# observables: ONE prediction, and it was not anticipated in the pre-registration.
#
# PRE-REGISTERED (written after seeing chi^2 = 0.0094 at M_Z for V2c, before running THIS script):
#   P1. rank 9 at generic points (confirms the count).                                     expect: holds
#   P2. the M_Z fit is a coincidence of one relation among ten observables with loose tolerances; I expect that the predicted
#       observable, when any ONE is dropped and the other nine are solved exactly, has several discrete solutions, and that
#       the propagated error on the best prediction is large (tens of per cent), i.e. the test is weak.     expect: holds
#   P3. at 2e16 GeV it also fits (chi^2 < 5).                                               expect: holds (weakly)
#   P4. applied to the leptons the same variant (a3 in each sector) leaves NO lepton prediction.   expect: holds (q3_leptons.py)
# Run: py -3.11 q3_v2c.py > q3_v2c_output.txt
import sys, numpy as np
from scipy.optimize import least_squares
from q3_engine import sets, rel, obs, EPS
E13 = np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], float)
def Tm(a0, a1, a2, c): return np.array([[a2, a1, c], [a1, a0, 0], [c, 0, 0]], dtype=complex)
def build(x):
    r = EPS * np.sinh(x[:8]); return Tm(r[0], r[1], r[2], r[3]), Tm(r[4], r[5], r[6], r[7] * np.exp(1j * x[8]))
NAMES = ['m_u', 'm_c', 'm_t', 'm_d', 'm_s', 'm_b', '|V_us|', '|V_cb|', '|V_ub|', 'J']
def allobs(x):
    m, V, J = obs(*build(x)); return np.concatenate([np.maximum(m, 1e-300), np.maximum(V, 1e-300), [abs(J)]])
def target(d): return np.concatenate([d['m'], d['V'], [d['J']]])
SIG = np.concatenate([rel['m'], rel['V'], [rel['J']]])
def resid(x, tg, keep):
    o = allobs(x); r = np.log(o[:9] / tg[:9]) / SIG[:9]; r = np.append(r, (o[9] - tg[9]) / (SIG[9] * tg[9]))
    r[~np.isfinite(r)] = 1e6; return np.clip(r[keep], -1e6, 1e6)
def start(d, rng, informed):
    x = np.concatenate([rng.uniform(-18.5, 18.5, 8), rng.uniform(0, 2 * np.pi, 1)])
    if informed:
        mu, md = d['m'][:3], d['m'][3:]
        h = np.array([(mu[0] * mu[1] * mu[2]) ** (1 / 3), np.sqrt(mu[1] * mu[2]), mu[2], (mu[0] * mu[1] * mu[2]) ** (1 / 3),
                      (md[0] * md[1] * md[2]) ** (1 / 3), np.sqrt(md[1] * md[2]), md[2], (md[0] * md[1] * md[2]) ** (1 / 3)])
        h = h * np.exp(rng.normal(scale=1.5, size=8)); x[:8] = np.arcsinh(h * rng.choice([-1, 1], size=8) / EPS)
    return x
LB = np.array([-18.5] * 8 + [-np.inf]); UB = np.array([18.5] * 8 + [np.inf])
def solve(x0, tg, keep, tight=False):
    t = 1e-14 if tight else 1e-10
    return least_squares(resid, x0, args=(tg, keep), bounds=(LB, UB), method='trf', x_scale='jac', xtol=t, ftol=t, gtol=t, max_nfev=4000 if tight else 400)
def jrank(x, tg):
    keep = np.arange(10); J = np.zeros((10, 9))
    for i in range(9):
        e = np.zeros(9); e[i] = 1e-6; J[:, i] = (resid(x + e, tg, keep) - resid(x - e, tg, keep)) / 2e-6
    sv = np.linalg.svd(J, compute_uv=False); return int((sv > 1e-7 * sv[0]).sum())
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 800
for scale, d in sets.items():
    tg = target(d); rng = np.random.default_rng(1119 + len(scale)); ALL = np.arange(10)
    print('=' * 118); print(f'V2c at {scale}')
    rk = [jrank(start(d, rng, True), tg) for _ in range(200)]
    print(f' P1. Jacobian rank of the 10 observables in the 9 parameters at 200 random informed points: {np.bincount(rk, minlength=11)[7:].tolist()} (counts of rank 7, 8, 9, 10)')
    # full fit
    pool = []
    for t in range(NST):
        try: s = solve(start(d, rng, t % 2 == 0), tg, ALL)
        except Exception: continue
        pool.append((2 * s.cost, s.x))
    pool.sort(key=lambda p: p[0]); mins = []
    for c0, x0 in pool[:40]:
        s = solve(x0, tg, ALL, tight=True); c = 2 * s.cost; o = allobs(s.x)
        if c < 30 and not any(np.allclose(np.log(o), np.log(q[1]), atol=1e-4) for q in mins): mins.append((c, o, s.x))
    mins.sort(key=lambda p: p[0])
    print(f' Full fit (10 observables, 9 parameters), {len(pool)} starts; distinct local minima with chi^2 < 30: {len(mins)}')
    for c, o, x in mins[:8]:
        r = EPS * np.sinh(x[:8])
        print(f'   chi^2 {c:8.4f}  fitted/observed {np.round(o / tg, 3)}')
        print(f'      up (a0,a1,cu)/a2 = {r[0] / r[2]:+.3e} {r[1] / r[2]:+.3e} {r[3] / r[2]:+.3e};  down (b0,b1,cd)/b2 = {r[4] / r[6]:+.3e} {r[5] / r[6]:+.3e} {r[7] / r[6]:+.3e};  gamma = {np.degrees(np.mod(x[8], 2 * np.pi)):.2f} deg;  rank {jrank(x, tg)}')
    # drop each observable in turn: 9 equations, 9 unknowns
    print(' P2. Drop ONE observable, solve the other nine exactly, read the prediction. Error: quadrature of the nine input tolerances')
    print('     (finite differences, re-solving); "pull" = ln(pred/obs) / sqrt(tolerance^2 + error^2).')
    for k in range(10):
        keep = np.array([i for i in range(10) if i != k]); sols = []
        for t in range(NST // 2):
            try: s = solve(start(d, rng, t % 2 == 0), tg, keep)
            except Exception: continue
            if 2 * s.cost < 1e-3:
                s = solve(s.x, tg, keep, tight=True)
                if 2 * s.cost < 1e-12:
                    o = allobs(s.x)
                    if not any(abs(np.log(o[k] / q[0])) < 1e-4 for q in sols): sols.append((o[k], s.x))
        sols.sort(key=lambda q: abs(np.log(q[0] / tg[k])))
        line = f'   drop {NAMES[k]:7s}: exact solutions with distinct predictions: {len(sols)};'
        if sols:
            line += ' predicted/observed: ' + ' '.join(f'{q[0] / tg[k]:.3g}' for q in sols[:10])
            p0, x0 = sols[0]; err2 = 0.0; okk = True
            for i in keep:      # shift input i by +-1 tolerance, re-solve from x0
                vals = []
                for sgn in (+1, -1):
                    tg2 = tg.copy(); tg2[i] = tg[i] * np.exp(sgn * SIG[i]) if i < 9 else tg[i] * (1 + sgn * SIG[i])
                    s = solve(x0, tg2, keep, tight=True)
                    if 2 * s.cost > 1e-10: okk = False
                    vals.append(np.log(allobs(s.x)[k] / p0))
                err2 += ((vals[0] - vals[1]) / 2) ** 2
            err = np.sqrt(err2); pull = np.log(p0 / tg[k]) / np.sqrt(SIG[k] ** 2 + err2)
            line += f'\n        closest: {p0:.4g} (observed {tg[k]:.4g}); propagated relative error {err:.3f}' + ('' if okk else ' [some shifted inputs had NO exact solution: error is a lower bound]') + f'; own tolerance {SIG[k]:.2f}; pull {pull:+.2f}'
        print(line)
