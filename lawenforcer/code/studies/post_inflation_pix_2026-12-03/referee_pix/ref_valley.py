"""Referee PIX, check 2: which valley is the physical one at D5 along the light 4-plet (x = 1, convention F, R = T = 0).
Own code on Check VC's engine (read-only; Hessian bilinears read from HSL's cache, as pix.py does).
 (a) gauge check: valley with the 4-plet held at a*n for n = y_light and for two random unit n in L4 (14 others minimised);
     if V depends only on |h_L4| the valleys coincide (then holding the 4-vector = holding |h|).
 (b) at the n = y_light valley point: Hessian of the 14 free coordinates (must be positive: a true constrained minimum);
     full 18 x 18 Hessian (its negative levels and their overlap with L4); V'(a)/a vs the L4-transverse levels.
 (c) HSL's construction: only y_light . y = a held (17 free), started from the 4-plet valley point with a 1e-6 nudge in
     the other three light components; where does it go, and does |h_L4| grow (= descent along the light direction)?
Output: ref_valley_output.txt, ref_valley.json
"""
import sys, os, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent.parent
HCACHE = NOTES / 'history_selection_hsl_2026-12-02' / 'cache'
os.environ['VC_CACHE'] = str(HCACHE)
sys.path.insert(0, str(NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
import numpy as np   # noqa: E402
from scipy.optimize import minimize   # noqa: E402
import vc_common as VC   # noqa: E402


def hb(self, lg):
    fs = sorted(HCACHE.glob(f'G_x{self.x:g}_*.npy'))
    assert len(fs) == 1
    return np.load(fs[0])


VC.Sub._hessian_bilinears = hb
OUT = []


def log(m):
    print(m, flush=True); OUT.append(m)


x = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
P = VC.Sub(x, log=lambda m: None)
tun = P.retune_joint('F')
DIM = VC.DIM
y0 = P.y_fv.copy(); yl = P.y_light.copy(); V0 = P.V(y0, 'F')
wd, Ud = np.linalg.eigh(P.doublet_hessian('F'))
L4 = np.zeros((DIM, 4)); L4[2:, :] = Ud[:, :4]
Q = np.linalg.qr(np.column_stack([L4, np.eye(DIM)]))[0][:, 4:DIM]
log(f'x {x}: s {y0[0]:.8f}, m_t^2 {P.mt2:+.10f}, doublet levels {np.round(wd[:6], 6).tolist()}, |P_L4 y_light| '
    f'{np.linalg.norm(L4.T @ yl):.10f}')
f = lambda y: P.V_and_grad(y, 'F')


def valley(n, a, z):
    def fz(zz):
        v, g = f(y0 + a * n + Q @ zz)
        return v, Q.T @ g
    r = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=4000))
    return r.x, float(r.fun) - V0, y0 + a * n + Q @ r.x


rng = np.random.default_rng(7)
dirs = {'y_light': yl}
for i in range(2):
    c = rng.normal(size=4); c /= np.linalg.norm(c)
    dirs[f'rand{i}'] = L4 @ c
A = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]
res = {k: [] for k in dirs}
pts = {}
for k, n in dirs.items():
    z = np.zeros(DIM - 4)
    for a in A:
        z, dv, y = valley(n, a, z)
        d2 = float(y[2:] @ y[2:])
        res[k].append(dict(a=a, dV=dv, quartic=4 * dv / a ** 4, d2_minus_a2=d2 - a * a, s=float(y[0]), sL=float(y[1])))
        if k == 'y_light':
            pts[a] = (z.copy(), y.copy())
    log(f'(a) valley along {k}: ' + '; '.join(f'a {r["a"]}: 4dV/a^4 {r["quartic"]:+.6f}, |d|^2-a^2 {r["d2_minus_a2"]:+.1e}, s {r["s"]:.4f}' for r in res[k]))
for i, a in enumerate(A):
    v = [res[k][i]['dV'] for k in dirs]
    log(f'(a) a {a}: dV spread over directions {max(v) - min(v):.2e} (|dV| {abs(v[0]):.3e})')


def hess(fun, y, idx, h=1e-4):
    n = len(idx); H = np.zeros((n, n))
    for j, b in enumerate(idx):
        e = np.zeros(DIM); e[b] = h
        H[:, j] = ((fun(y + e)[1] - fun(y - e)[1]) / (2 * h))[idx]
    return 0.5 * (H + H.T)


def hess_basis(y, B, h=1e-4):
    n = B.shape[1]; H = np.zeros((n, n))
    for j in range(n):
        H[:, j] = B.T @ ((f(y + h * B[:, j])[1] - f(y - h * B[:, j])[1]) / (2 * h))
    return 0.5 * (H + H.T)


hrows = []
for a in (0.05, 0.2, 0.5):
    z, y = pts[a]
    Hq = hess_basis(y, Q)
    wq = np.linalg.eigvalsh(Hq)
    Hf = hess_basis(y, np.eye(DIM))
    wf, Uf = np.linalg.eigh(Hf)
    g = f(y)[1]
    dVda = float(yl @ g)
    neg = [(float(wf[i]), float(np.linalg.norm(L4.T @ Uf[:, i]))) for i in range(DIM) if wf[i] < 0]
    # L4-transverse block (other three light components) at fixed heavy coords
    T3 = L4 @ np.linalg.svd(L4.T @ np.column_stack([yl, np.eye(DIM)]))[0][:, 1:4] if False else None
    Lp = L4 - np.outer(yl, yl @ L4)
    Uq, sq, _ = np.linalg.svd(Lp, full_matrices=False); T3 = Uq[:, :3]
    wt = np.linalg.eigvalsh(hess_basis(y, T3))
    hrows.append(dict(a=a, min_free14=float(wq[0]), free14_levels=wq[:4].tolist(), full_neg=neg, dVda=dVda,
                      dVda_over_a=dVda / a, transverse3=wt.tolist()))
    log(f'(b) a {a}: lowest level of the 14 free coordinates {wq[0]:+.4e} (next {wq[1]:+.4e}); full-Hessian negative levels '
        f'(level, weight in L4) {[(round(l, 6), round(wl, 4)) for l, wl in neg]}; dV/da {dVda:+.4e}, (dV/da)/a {dVda / a:+.4e}; '
        f'L4-transverse levels {np.round(wt, 6).tolist()}')

# (c) HSL's construction from the a = 0.1 valley point, nudged
z, y = pts[0.1]
Lp = L4 - np.outer(yl, yl @ L4); Uq, sq, _ = np.linalg.svd(Lp, full_matrices=False); T3 = Uq[:, :3]
Q17 = np.linalg.qr(np.column_stack([yl, np.eye(DIM)]))[0][:, 1:DIM]
crow = []
for nud in (0.0, 1e-6, 1e-3):
    yst = y + nud * T3 @ np.ones(3) / math.sqrt(3)
    zz0 = Q17.T @ (yst - y0 - 0.1 * yl)

    def fz(zz):
        v, g = f(y0 + 0.1 * yl + Q17 @ zz)
        return v, Q17.T @ g
    r = minimize(fz, zz0, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=4000))
    ye = y0 + 0.1 * yl + Q17 @ r.x
    hL = float(np.linalg.norm(L4.T @ ye))
    crow.append(dict(nudge=nud, dV=float(r.fun) - V0, hL4=hL, d=float(np.linalg.norm(ye[2:])), s=float(ye[0]), sL=float(ye[1]),
                     nit=int(r.nit)))
    log(f'(c) HSL construction (y_light . y = 0.1 held), nudge {nud:g}: end dV {float(r.fun) - V0:+.5f}, |h_L4| {hL:.4f}, '
        f'|d| {np.linalg.norm(ye[2:]):.4f}, s {ye[0]:.4f}, sL {ye[1]:+.4f} ({r.nit} its)')
(HERE / f'ref_valley_x{x:g}.json').write_text(json.dumps(dict(x=x, valleys=res, hess=hrows, hsl=crow), indent=1), encoding='utf-8')
(HERE / f'ref_valley_x{x:g}_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')
