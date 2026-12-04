import sys, pathlib, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from lgv_engine import *
from lgv_fast import Fast
P, tun = setup(1.0)
F = Fast(P, VC)
log(f"dropped max {F.g_dropped_max:.2e} cut {F.g_cut:.2e}"); log(f'blocks {F.block_sizes}; vector rows {F.Ua.shape}; families {len(F.Fa)}')
rng = np.random.default_rng(2)
Ys = np.vstack([P.y_fv, P.y_mirror, np.zeros(DIM), rng.normal(size=(5, DIM)) * 0.5, P.y_fv + rng.normal(size=(3, DIM)) * 0.3,
                rng.normal(size=(3, DIM)) * 2])
Vf, gf = F.VG(Ys)
md = 0
for i, y in enumerate(Ys):
    v, g = P.V_and_grad(y, 'F')
    md = max(md, abs(v - Vf[i]) / max(1, abs(v)), np.abs(g - gf[i]).max() / max(1, np.abs(g).max()))
log(f'max rel diff fast vs exact: {md:.2e}')
for W in (1, 16, 64, 128, 256):
    Y = rng.normal(size=(W, DIM))
    t = time.time(); n = 10
    for _ in range(n): F.VG(Y)
    dt = (time.time() - t) / n
    log(f'W={W}: {dt*1e3:.1f} ms per batch, {dt/W*1e3:.3f} ms per point')
# Hessian at D5 and origin
def hess(y, h=1e-4):
    Yp = y[None] + h * np.eye(DIM); Ym = y[None] - h * np.eye(DIM)
    _, gp = F.VG(Yp); _, gm = F.VG(Ym)
    M = (gp - gm) / (2 * h); return 0.5 * (M + M.T)
for nm, y in (('D5', P.y_fv), ('origin', np.zeros(DIM))):
    w = np.linalg.eigvalsh(hess(y))
    log(f'Hessian {nm}: {np.round(w, 5).tolist()}')
