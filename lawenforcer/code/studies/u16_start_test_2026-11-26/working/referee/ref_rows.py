"""Referee check 3: independent driver for selected rows.  usage: py -3.11 -u ref_rows.py OUT Lb lam fmax pat r [r ...]
Uses the engine's running (fo.run_up / run_down) and basis values; first-flat by own scan, own global sphere multistart
(scipy L-BFGS, own random starts incl. random rank-one S), own tangent Hessian by finite differences of the gradient."""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize, brentq
W = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(W))
import u_run as U          # (asserts protocol hash; installs library)
R = U.R; um = U.um

out = sys.argv[1]; Lb, lam, fmax = map(float, sys.argv[2:5]); pat = sys.argv[5]; rs = [float(x) for x in sys.argv[6:]]
fo = R.FG('RLPSXY'); C = fo.C; fo.sig = 1.0
F05 = R.gr.fit_F(0.5)
su = fo.run_up(R.G0, U.fam_for(fo, fmax, pat, F05), Lb)
lib = R.library(fo)
rng = np.random.default_rng(99)
extra = [um.rank_one(C, rng.normal(size=16) + 1j * rng.normal(size=16)) for _ in range(12)]
extra += [rng.normal(size=C.n) for _ in range(16)]

def V(c, x): return float(c @ fo.M.B.val(x))
def fg(x, c):
    n2 = x @ x; v = c @ fo.M.B.val(x); g = c @ fo.M.B.grad(x)
    return v / n2**2, g / n2**2 - 4 * v * x / n2**3

def gmin(c, starts):
    best = (np.inf, None)
    for s in starts:
        s = s / np.linalg.norm(s)
        r = minimize(fg, s, args=(c,), jac=True, method='L-BFGS-B', options=dict(maxiter=3000, gtol=1e-12, ftol=1e-15))
        if r.fun < best[0]: best = (r.fun, r.x / np.linalg.norm(r.x))
    return best

for r in rs:
    t0 = time.time()
    c0 = lam * (fo.NN['I1'] + r * fo.NN['I2'])
    sd = fo.run_down(su, c0, Lb)
    rec = dict(Lb=Lb, lam=lam, fmax=fmax, pat=pat, r=r)
    # own first-flat over library: per entry, first zero crossing
    cross = {}
    for nm, n in lib.items():
        vn = fo.M.B.val(n); cur = sd.y.T @ vn; k = np.where(cur <= 0)[0]
        if len(k) and k[0] > 0:
            cross[nm] = brentq(lambda t: sd.sol(t) @ vn, sd.t[k[0]], sd.t[k[0] - 1], xtol=1e-12)
    top = sorted(cross.items(), key=lambda z: -z[1])[:6]
    rec['lib_top'] = [(k, math.exp(t)) for k, t in top]
    if not top:
        rec['first'] = None; print(json.dumps(rec), flush=True); open(out, 'a').write(json.dumps(rec) + '\n'); continue
    nm, ts = top[0]; rec['first'] = nm; rec['mustar'] = math.exp(ts)
    cs = sd.sol(ts); scale = abs(c0 @ fo.M.B.val(fo.nD5))
    starts = list(lib.values()) + extra
    vg, xg = gmin(cs, starts)
    rec['global_min_rel_at_mustar'] = vg / scale
    rec['global_minimiser_overlap_with_first'] = float(abs(xg @ lib[nm]))
    rec['global_minimiser_info'] = R.orbit_info(fo, xg)
    # slightly above mu*: should be >= 0 if nothing went flat earlier
    vg2, xg2 = gmin(sd.sol(ts + 0.05), starts)
    rec['global_min_rel_at_1.05mustar'] = vg2 / scale
    # own tangent Hessian by finite differences of the sphere gradient
    n = lib[nm]; P = np.eye(C.n) - np.outer(n, n); h = 1e-5
    Hm = np.zeros((C.n, C.n))
    for a in range(C.n):
        e = np.zeros(C.n); e[a] = h
        Hm[:, a] = (fg(n + e, cs)[1] - fg(n - e, cs)[1]) / (2 * h)
    Hs = P @ (0.5 * (Hm + Hm.T)) @ P
    ev = np.sort(np.linalg.eigvalsh(Hs))
    rec['hess_lowest'] = ev[:14].tolist(); rec['hess_n_abs_lt_1e-6'] = int((np.abs(ev) < 1e-6).sum())
    gw = fo.gw_at(sd, su, ts, n); rec['A'] = gw['A']; rec['B'] = gw['B']; rec['MWR'] = gw.get('MWR')
    rec['sec'] = round(time.time() - t0, 1)
    print(json.dumps(rec, default=float), flush=True)
    open(out, 'a').write(json.dumps(rec, default=float) + '\n')
