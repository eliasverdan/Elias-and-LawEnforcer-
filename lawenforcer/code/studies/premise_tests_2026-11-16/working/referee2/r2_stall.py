"""Referee 2, check B2: are the end points at chi2 6.417 / 7.78 / 12.06 / 13.00 seen in P2 (and by my fitter) separate
minima, or places where the trust-region fit stops inside the basin of the 5.93 point?"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import pta2_models as A
import numpy as np
from scipy.optimize import least_squares
T = O.T
np.set_printoptions(linewidth=200, precision=4)
ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
vals, sig, d60 = O.data('NO')
p0 = O.from_engine(ph[0]['x'])
model = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=-1.0, scales='programme')
VT = O.VT_BAND[0]


def f15(q, vt=VT):
    return O.resid(np.append(q, 0.0), vals, sig, vt_direct=vt)


def diag(tag, p):
    q = p[:15].copy()
    b = O.build(p)
    R = f15(q, b['vt'])[:18]
    J = np.zeros((18, 15))
    for k in range(15):
        hk = 1e-6 * max(1.0, abs(q[k])); a = q.copy(); c = q.copy(); a[k] += hk; c[k] -= hk
        J[:, k] = (f15(a, b['vt'])[:18] - f15(c, b['vt'])[:18]) / (2 * hk)
    g = 2 * J.T @ R
    Hm = 2 * J.T @ J
    dec = 0.5 * g @ np.linalg.solve(Hm, g)
    print(f'{tag}: chi2 {np.sum(R**2):.5f}; v_t/lo {b["vt"]/VT:.8f}; z_t {p[15]:.3f}; |grad| (15 coords) {np.linalg.norm(g):.3e}; '
          f'Gauss-Newton predicted drop {dec:.4f}')
    # unbounded Levenberg-Marquardt in the 15 coordinates, v_t at the band edge
    sol = least_squares(lambda z: f15(z), q, method='lm', x_scale='jac', max_nfev=20000, ftol=1e-13, xtol=1e-13, gtol=1e-13)
    c = float(np.sum(sol.fun[:18] ** 2))
    print(f'    LM (v_t at the edge) from there -> chi2 {c:.5f} (penalty {sol.fun[18]:.1e}); max |coordinate shift| {np.max(np.abs(sol.x-q)):.4f}; '
          f'distance of the end from the 5.93 point {np.max(np.abs(sol.x-p0[:15])):.2e}')
    return c


diag('the 5.93 point', p0)
# regenerate stall points with the ENGINE's fit (as P2): perturbations at scale 0.05 and 0.2, same generator call as P2
rng = np.random.default_rng(20261118)
xb = np.asarray(ph[0]['x'], float)
ends = {}
for sc, n in ((0.05, 30), (0.2, 30)):
    for k in range(n):
        x0 = T.perturb(model, xb, rng, sc)
        rec = T.fit_one(model, d60, x0, None, 1500)
        if T.admissible(rec) and rec['chi2'] < 20:
            key = round(rec['chi2'], 3)
            ends.setdefault(key, []).append(rec)
    if sc == 0.05:
        rng = np.random.default_rng(20261118); [T.perturb(model, xb, rng, 0.05) for _ in range(100)]   # resynchronise with P2's stream
print('\nengine fit_one (1500) end points below 20, by chi2:', {k: len(v) for k, v in sorted(ends.items())})
for key, recs in sorted(ends.items()):
    rec = recs[0]
    print(f"\nengine end point chi2 {rec['chi2']:.5f} (status {rec['status']}, nfev {rec['nfev']}, max pull {rec['max_pull']:.2f}), n = {len(recs)}")
    diag('  there', O.from_engine(rec['x']))
    r2 = T.fit_one(model, d60, rec['x'], None, 3000)
    print(f"    engine fit_one again (3000) -> chi2 {r2['chi2']:.5f}, status {r2['status']}, nfev {r2['nfev']}")
