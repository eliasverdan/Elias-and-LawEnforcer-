"""Referee LGV: the doublet-phase branch near the onset, in detail (x = 1, V_eff at constant H, case A).
Continue the branch from the H = 0 doublet point in fine H steps up to 0.37, tracking |d|, A, dV vs D5, |grad|, lowest
Hessian level; then inspect 'other' end points of random large-doublet quenches at 0.3468, 0.35, 0.355 (converged?
minima? where?)."""
import sys, pathlib, pickle, json, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
from scipy.optimize import minimize
from lgv_fast import Fast

st = pickle.load(open(HERE / 'ref_cache' / 'fast_x1.pkl', 'rb'))
F = Fast.__new__(Fast)
for k, v in st.items():
    if not k.startswith('_'):
        setattr(F, k, v)
y_fv = st['_y_fv']; ydp = st['_ydp']; s0 = float(y_fv[0]); D = len(y_fv)
xi = np.full(D, 1.0 / 6.0); xi[:2] = 0.0


def mk(H):
    R = 12 * H * H
    def f(y):
        V, g = F.VG(y[None]); return float(V[0] + 0.5 * R * (y * y) @ xi), g[0] + R * xi * y
    return f


def quench(f, y):
    r = minimize(f, y, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, maxcor=30, gtol=1e-13, ftol=1e-18))
    return r.x, float(r.fun)


def hmin(f, y, h=1e-5):
    Yp = y[None] + h * np.eye(D); Ym = y[None] - h * np.eye(D)
    M = (np.array([f(z)[1] for z in Yp]) - np.array([f(z)[1] for z in Ym])) / (2 * h)
    w = np.linalg.eigvalsh(0.5 * (M + M.T)); return w


out = dict(branch=[], others={})
yb = ydp.copy()
Hs = list(np.arange(0.0, 0.33, 0.03)) + list(np.arange(0.33, 0.3705, 0.0025))
for H in Hs:
    f = mk(H); yb, vb = quench(f, yb)
    w = hmin(f, yb); g = float(np.abs(f(yb)[1]).max())
    d = float(np.linalg.norm(yb[2:])); A = float((yb[0] ** 2 - yb[1] ** 2) / s0 ** 2)
    row = dict(H=float(H), d=d, trip=float(np.linalg.norm(yb[:2])), A=A, dV_vs_D5=vb - f(y_fv)[0], grad=g, hess_min=float(w[0]),
               hess_2=float(w[1]))
    out['branch'].append(row)
    print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    if d < 1e-3 and np.linalg.norm(yb) < 1e-3:
        print('  branch has merged into the origin'); break
rng = np.random.default_rng(99)
for H in (0.3468, 0.35, 0.355):
    f = mk(H); rows = []
    for _ in range(25):
        y = np.zeros(D); y[2:] = rng.normal(size=D - 2); y[2:] *= rng.uniform(0.5, 6.0) / np.linalg.norm(y[2:])
        y[:2] = rng.normal(size=2) * rng.uniform(0, 1.5)
        yq, vq = quench(f, y)
        d = float(np.linalg.norm(yq[2:])); A = float((yq[0] ** 2 - yq[1] ** 2) / s0 ** 2); tr = float(np.linalg.norm(yq[:2]))
        g = float(np.abs(f(yq)[1]).max())
        rows.append(dict(d=d, trip=tr, A=A, dV=vq - f(y_fv)[0], grad=g))
    # distinct
    dist = {}
    for r in rows:
        key = (round(r['d'], 2), round(r['trip'], 2), round(r['dV'], 4))
        dist.setdefault(key, dict(r, count=0))['count'] += 1
    out['others'][str(H)] = list(dist.values())
    print(f'H = {H}: distinct quench end points (d, |trip|, A, dV vs D5, |grad|, count):')
    for r in sorted(dist.values(), key=lambda r: r['dV']):
        print(f"   d {r['d']:.4f} trip {r['trip']:.4f} A {r['A']:+.3f} dV {r['dV']:+.5f} grad {r['grad']:.1e} x{r['count']}")
    # Hessian at the lowest-d non-trivial point with d > 0.05
    nt = [r for r in dist.values() if r['d'] > 0.05 and abs(r['A']) < 0.5]
    print(f'   non-trivial (d > 0.05, |A| < 0.5) end points: {len(nt)}')
(HERE / 'ref_branch_output.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
