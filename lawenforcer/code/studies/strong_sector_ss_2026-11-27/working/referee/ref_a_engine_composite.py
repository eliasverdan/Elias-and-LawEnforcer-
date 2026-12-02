"""Referee A(v): run the record's own U16 engine (gauge + Yukawa + scalar one loop; read-only import) from a
COMPOSITE-type start, c0 = u I1 + v I2 with u << v (the note's boundary condition), which the U16 test never ran
(it scanned r = v/u in [-0.5, 0.5]).  First flat direction by a library scan (engine library incl. D5_R, S8_R,
full-rank entries) + a small own global sphere check.  Output to this folder only.
usage: py -3.11 -u ref_a_engine_composite.py OUT Lb u v [u v ...]"""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, minimize
W = pathlib.Path(__file__).resolve().parents[3] / 'u16_start_test_2026-11-26' / 'working'
sys.path.insert(0, str(W))
import u_run as U          # asserts the U16 protocol hash, installs the extended library
R = U.R; um = U.um
HERE = pathlib.Path(__file__).resolve().parent
out = HERE / sys.argv[1]; Lb = float(sys.argv[2]); pairs = [float(x) for x in sys.argv[3:]]
fo = R.FG('RLPSXY'); C = fo.C; fo.sig = 1.0
F05 = R.gr.fit_F(0.5)
su = fo.run_up(R.G0, U.fam_for(fo, 0.5681, 'D', F05), Lb)
lib = R.library(fo)
rng = np.random.default_rng(5)
starts = list(lib.values()) + [um.rank_one(C, rng.normal(size=16) + 1j * rng.normal(size=16)) for _ in range(6)] \
    + [rng.normal(size=C.n) for _ in range(6)]

def fg(x, c):
    n2 = x @ x; v = c @ fo.M.B.val(x); g = c @ fo.M.B.grad(x)
    return v / n2**2, g / n2**2 - 4 * v * x / n2**3

for k in range(0, len(pairs), 2):
    u, v = pairs[k], pairs[k + 1]
    t0 = time.time()
    c0 = u * fo.NN['I1'] + v * fo.NN['I2']
    rec = dict(Lb=Lb, u=u, v=v)
    try:
        sd = fo.run_down(su, c0, Lb)
    except Exception as e:
        rec['error'] = repr(e); print(json.dumps(rec), flush=True); open(out, 'a').write(json.dumps(rec) + '\n'); continue
    cross = {}
    for nm, n in lib.items():
        vn = fo.M.B.val(n); cur = sd.y.T @ vn; kk = np.where(cur <= 0)[0]
        if len(kk) and kk[0] > 0:
            cross[nm] = brentq(lambda t: sd.sol(t) @ vn, sd.t[kk[0]], sd.t[kk[0] - 1], xtol=1e-12)
    top = sorted(cross.items(), key=lambda z: -z[1])[:6]
    rec['lib_top'] = [(nm, math.exp(t), math.log(Lb) - t) for nm, t in top]   # name, mu*, e-folds below Lb
    rec['t_range_efolds'] = float(math.log(Lb) - sd.t[-1])
    if top:
        nm, ts = top[0]; cs = sd.sol(ts)
        for key in ('D5_R', 'S8_R', 'full_id16', 'Phi_diag', 'full_offdiag'):
            if key in lib:
                rec.setdefault('values_at_mustar', {})[key] = float(cs @ fo.M.B.val(lib[key]))
        best = (np.inf, None)
        for s in starts:
            s = s / np.linalg.norm(s)
            r = minimize(fg, s, args=(cs,), jac=True, method='L-BFGS-B', options=dict(maxiter=2000, gtol=1e-11))
            if r.fun < best[0]: best = (r.fun, r.x / np.linalg.norm(r.x))
        scale = abs(c0 @ fo.M.B.val(fo.nD5))
        rec['global_min_rel_at_mustar'] = best[0] / scale
        S = um.S_of(C, best[1]) if hasattr(um, 'S_of') else None
        if S is not None:
            sv = np.linalg.svd(S, compute_uv=False); rec['global_minimiser_sv'] = (sv / sv.max()).round(3).tolist()
        rec['global_minimiser_info'] = R.orbit_info(fo, best[1])
    rec['sec'] = round(time.time() - t0, 1)
    print(json.dumps(rec, default=float), flush=True)
    open(out, 'a').write(json.dumps(rec, default=float) + '\n')
