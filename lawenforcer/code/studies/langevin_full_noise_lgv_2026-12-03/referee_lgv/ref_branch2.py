"""Referee LGV: the shallow doublet-direction stationary points found above the onset (H = 0.35: d = 0.78, 4e-5 below
the origin). Are they minima (Hessian)? Over which H do they exist (continuation up/down)? Direction vs the H = 0
doublet point."""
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


def hess(f, y, h=1e-5):
    Yp = y[None] + h * np.eye(D); Ym = y[None] - h * np.eye(D)
    M = (np.array([f(z)[1] for z in Yp]) - np.array([f(z)[1] for z in Ym])) / (2 * h)
    return np.linalg.eigvalsh(0.5 * (M + M.T))


rng = np.random.default_rng(99)
H = 0.35; f = mk(H); found = None
for _ in range(40):
    y = np.zeros(D); y[2:] = rng.normal(size=D - 2); y[2:] *= rng.uniform(0.5, 6.0) / np.linalg.norm(y[2:])
    y[:2] = rng.normal(size=2) * rng.uniform(0, 1.5)
    yq, vq = quench(f, y)
    if np.linalg.norm(yq[2:]) > 0.3 and np.linalg.norm(yq[:2]) < 1e-3:
        found = yq; break
V0 = f(np.zeros(D))[0]
w = hess(f, found)
ud = found[2:] / np.linalg.norm(found[2:]); udp = ydp[2:] / np.linalg.norm(ydp[2:])
print(f'H 0.35 point: d {np.linalg.norm(found[2:]):.4f}, V - V(origin) {f(found)[0] - V0:+.3e}; Hessian levels (lowest 8) '
      f'{np.round(w[:8], 6)}; |overlap| with the H=0 doublet-point direction {abs(ud @ udp):.3f}')
# radial profile along this direction and along the H=0 doublet-point direction
for name, u in (('found dir', ud), ('dp dir', udp)):
    prof = []
    for r in np.linspace(0, 1.6, 33):
        y = np.zeros(D); y[2:] = r * u; prof.append(f(y)[0] - V0)
    print(f'  radial V - V(0) along {name} at H 0.35 (r = 0..1.6 step 0.05): ' + ' '.join(f'{p:+.1e}' for p in prof[::2]))
res = []
for direction, Hs in (('up', np.arange(0.35, 0.3605, 0.001)), ('down', np.arange(0.35, 0.3395, -0.001))):
    y = found.copy()
    for H in Hs:
        f = mk(H); y, v = quench(f, y); V0 = f(np.zeros(D))[0]
        d = float(np.linalg.norm(y[2:])); w = hess(f, y)
        res.append(dict(H=float(H), d=d, dV_origin=v - V0, hmin=float(w[0]), nzero=int(np.sum(np.abs(w) < 1e-6))))
        print(f'{direction}: H {H:.4f} d {d:.4f} V - V(origin) {v - V0:+.3e} lowest Hessian {w[0]:+.2e} (near-zero levels {int(np.sum(np.abs(w) < 1e-6))})', flush=True)
        if d < 1e-3:
            break
(HERE / 'ref_branch2_output.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
