"""Referee LGV statics (x = 1), on the C0-checked fast V_F:
 (1) doublet-phase branch by continuation in H: quench V_eff(H) from the H = 0 doublet point, raise H in small steps
     re-quenching from the previous minimum; the H at which the branch disappears (falls to D5/mirror/origin). Also
     quenches from 40 random large-doublet starts at H = 0.3468, 0.35, 0.36.
 (2) planar D5 -> mirror barrier by a polar scan (min over radius at each angle; no string method), the doublet block's
     lowest eigenvalue along it at H, and B_planar(H).
 (3) origin -> D5 barrier on the triplet plane (min over radius impossible: scan along the D5 ray) and doublet mass at
     the origin vs H."""
import sys, pathlib, pickle, json, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from lgv_fast import Fast

st = pickle.load(open(HERE / 'ref_cache' / 'fast_x1.pkl', 'rb'))
F = Fast.__new__(Fast)
for k, v in st.items():
    if not k.startswith('_'):
        setattr(F, k, v)
y_fv = st['_y_fv']; ydp = st['_ydp']; s0 = float(y_fv[0]); D = len(y_fv)
xi = np.full(D, 1.0 / 6.0); xi[:2] = 0.0
out = {}


def mk(H):
    R = 12 * H * H
    def f(y):
        V, g = F.VG(y[None]); return float(V[0] + 0.5 * R * (y * y) @ xi), g[0] + R * xi * y
    return f


def quench(f, y):
    r = minimize(f, y, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-11, ftol=1e-16))
    return r.x, float(r.fun)


def cls(y):
    A = (y[0] ** 2 - y[1] ** 2) / s0 ** 2; d = float(np.linalg.norm(y[2:]))
    if np.linalg.norm(y) <= 0.05 * s0: return 'sym'
    if abs(A) >= 0.5 and d <= 0.25 * s0: return 'D5' if A > 0 else 'mirror'
    if d >= 0.5 * s0: return 'doublet'
    return 'other'


V_fv0 = mk(0.0)(y_fv)[0]
# (1) continuation
yb = ydp.copy(); rows = []
for H in np.arange(0.0, 0.4601, 0.005):
    f = mk(H); yb, vb = quench(f, yb); c = cls(yb)
    vfv = f(y_fv)[0]
    rows.append(dict(H=round(float(H), 4), cls=c, d=float(np.linalg.norm(yb[2:])), dV_vs_D5=vb - vfv))
    if c != 'doublet':
        break
out['doublet_branch'] = rows
print('doublet branch by continuation:')
for r in rows[-6:]:
    print('  ', r)
rng = np.random.default_rng(4242)
out['random_large_doublet'] = {}
for H in (0.3468, 0.35, 0.36):
    f = mk(H); cnt = {}
    for _ in range(40):
        y = np.zeros(D); y[2:] = rng.normal(size=D - 2); y[2:] *= rng.uniform(0.5, 6.0) / np.linalg.norm(y[2:])
        y[:2] = rng.normal(size=2) * rng.uniform(0, 1.5)
        yq, vq = quench(f, y); c = cls(yq); cnt[c] = cnt.get(c, 0) + 1
    out['random_large_doublet'][str(H)] = cnt
    print(f'H = {H}: quenches from 40 large-doublet random starts -> {cnt}')

# (2) planar barrier by polar scan (d = 0)
def Vplane(H, a, b):
    y = np.zeros(D); y[0] = a; y[1] = b; return mk(H)(y)[0]
th = np.linspace(0, math.pi / 4, 201); Vmin = []; rmin = []
for t in th:
    r = minimize_scalar(lambda rr: Vplane(0.0, rr * math.cos(t), rr * math.sin(t)), bounds=(0.3, 4.5), method='bounded',
                        options=dict(xatol=1e-9))
    Vmin.append(r.fun); rmin.append(r.x)
k = int(np.argmax(Vmin))
dVhop = Vmin[k] - V_fv0
out['planar_polar'] = dict(dV_hop=dVhop, theta=float(th[k]), r=float(rmin[k]))
print(f'planar barrier (polar scan, max over angle of min over radius): dV {dVhop:.5f} at theta {th[k]:.4f} r {rmin[k]:.4f}')
def hess(f, y, h=1e-4):
    Yp = y[None] + h * np.eye(D); Ym = y[None] - h * np.eye(D)
    gp = np.array([f(z)[1] for z in Yp]); gm = np.array([f(z)[1] for z in Ym])
    M = (gp - gm) / (2 * h); return 0.5 * (M + M.T)
out['planar_B'] = {}
for H in (0.3468, 0.36, 0.38, 0.42, 0.4515):
    f = mk(H); mins = []
    for j in range(0, 201, 10):
        y = np.zeros(D); y[0] = rmin[j] * math.cos(th[j]); y[1] = rmin[j] * math.sin(th[j])
        mins.append(float(np.linalg.eigvalsh(hess(f, y)[2:, 2:])[0]))
    B = 8 * math.pi ** 2 * dVhop / (3 * H ** 4)
    out['planar_B'][str(H)] = dict(B=B, min_doublet_m2_along_path=min(mins))
    print(f'H {H}: B_planar {B:.1f}; lowest doublet level along the planar path {min(mins):+.4f}')

# (3) origin: doublet mass and triplet profile along the D5 ray
f0 = mk(0.0); Hh = hess(f0, np.zeros(D))
m2d0 = float(np.linalg.eigvalsh(Hh[2:, 2:])[0]); m2t0 = float(np.linalg.eigvalsh(Hh[:2, :2])[0])
out['origin'] = dict(m2_d0=m2d0, m2_t0=m2t0, H_on=math.sqrt(-m2d0 / 2))
ray = [(s, Vplane(0.0, s, 0.0)) for s in np.linspace(0, s0, 61)]
kmax = int(np.argmax([v for s, v in ray])); out['origin']['ray_max'] = dict(s=ray[kmax][0], dV=ray[kmax][1] - ray[0][1])
print(f'origin: m2_d0 {m2d0:+.5f}, m2_t0 {m2t0:+.4e}, H_on {math.sqrt(-m2d0 / 2):.5f}; along the D5 ray V max at s = '
      f'{ray[kmax][0]:.3f} (dV over origin {ray[kmax][1] - ray[0][1]:+.3e})')
for H in (0.3468, 0.35, 0.36, 0.38, 0.42):
    m2 = m2d0 + 2 * H * H
    print(f'  H {H}: origin doublet m^2 {m2:+.4f} = {m2 / H / H:.3f} H^2; ALL-noise equilibrium <d^2> (16 comps, Gaussian) '
          f'{16 * 3 * H ** 4 / (8 * math.pi ** 2 * m2) if m2 > 0 else float("inf"):.3f}')
(HERE / 'ref_statics_output.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
