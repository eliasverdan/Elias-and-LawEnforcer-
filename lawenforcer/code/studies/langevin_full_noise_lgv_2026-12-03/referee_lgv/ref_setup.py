"""Referee LGV, step 1: build the engine (read-only imports), independent C0 at points far from D5 / origin, block
structure check, and a light pickle of the fast engine's arrays for the referee's own Langevin (ref_cache/).
Writes only into referee_lgv/."""
import sys, pathlib, time, pickle, json, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
LGV = HERE.parent
sys.path.insert(0, str(LGV))
import numpy as np
import lgv_engine as E
from lgv_fast import Fast

x = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
VC = E.VC
P, tun = E.setup(x)
F = Fast(P, VC)
E.log(f'blocks {F.block_sizes}; dropped max {F.g_dropped_max:.2e} cut {F.g_cut:.2e}')
D = VC.DIM; N = VC.N
out = dict(x=x, s0=float(P.y_fv[0]), mt2=float(P.mt2), blocks=F.block_sizes)

# --- block structure: full (uncut) mass matrix at random far points; off-block mass relative to max
rng = np.random.default_rng(777)
lab = np.full(N, -1)
k = 0
for n, blks, *_ in F.groups:
    for I in blks:
        lab[I] = k; k += 1
assert (lab >= 0).all(), 'some scalar not in any block'
same = lab[:, None] == lab[None, :]
offmax = 0.0
for t in range(6):
    y = rng.normal(size=D) * rng.uniform(0.5, 5.0)
    M = P.Ms(y)
    offmax = max(offmax, float(np.abs(M[~same]).max() / np.abs(M).max()))
out['offblock_rel_max'] = offmax
E.log(f'off-block |M| / max|M| at 6 random far points (uncut G): {offmax:.2e}')

# --- C0 at diverse points: far from D5/origin, near the doublet point, large doublet, mixed
tF = json.loads((E.NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'out' / f'vc_t_x{x:g}_F.json').read_text(encoding='utf-8'))
ydp = np.array(tF['T1']['distinct'][0]['y'])
pts = []
for sc in (0.05, 0.5, 1.5, 3.0, 5.0, 8.0):
    for _ in range(3):
        pts.append(rng.normal(size=D) * sc / math.sqrt(D) * 3)
pts.append(ydp); pts.append(-ydp); pts.append(0.5 * ydp + 0.5 * P.y_fv)
for _ in range(3):
    y = ydp + rng.normal(size=D) * 0.3; pts.append(y)
for _ in range(3):
    y = np.zeros(D); y[2:] = rng.normal(size=D - 2); y[2:] *= 4.5 / np.linalg.norm(y[2:]); y[:2] = rng.normal(size=2) * 2; pts.append(y)
for _ in range(3):
    y = P.y_fv * rng.uniform(0.3, 1.5) + P.y_mirror * rng.uniform(0.3, 1.5); y[2:] = rng.normal(size=D - 2) * 0.8; pts.append(y)
Ys = np.array(pts)
t0 = time.time(); Vf, gf = F.VG(Ys); tf = time.time() - t0
rows = []
mdV = 0.0; mdg = 0.0
for i, y in enumerate(Ys):
    v, g = P.V_and_grad(y, 'F')
    dv = abs(v - Vf[i]) / max(1.0, abs(v)); dg = float(np.abs(g - gf[i]).max()) / max(1.0, float(np.abs(g).max()))
    # stricter: relative to |V| itself, and gradient relative to |g| (no floor at 1)
    dv2 = abs(v - Vf[i]) / max(abs(v), 1e-12); dg2 = float(np.abs(g - gf[i]).max() / max(np.abs(g).max(), 1e-12))
    rows.append(dict(norm=float(np.linalg.norm(y)), d=float(np.linalg.norm(y[2:])), V=float(v), dV_floor1=dv, dg_floor1=dg,
                     dV_rel=dv2, dg_rel=dg2))
    mdV = max(mdV, dv2); mdg = max(mdg, dg2)
out['C0_points'] = rows
out['C0_max_rel_V'] = mdV; out['C0_max_rel_g'] = mdg
E.log(f'C0 (referee) at {len(Ys)} points, |y| up to {max(r["norm"] for r in rows):.1f}: max rel dV {mdV:.2e}, max rel dg {mdg:.2e}')
# finite-difference check of the gradient of the fast engine itself (independent of the exact engine's analytic gradient)
fd = 0.0
for y in Ys[::4]:
    h = 1e-5
    Yp = y[None] + h * np.eye(D); Ym = y[None] - h * np.eye(D)
    gnum = (F.VG(Yp)[0] - F.VG(Ym)[0]) / (2 * h)
    gan = F.VG(y[None])[1][0]
    fd = max(fd, float(np.abs(gnum - gan).max() / max(1.0, np.abs(gan).max())))
out['fd_grad_rel'] = fd
E.log(f'fast-engine gradient vs central finite differences (h=1e-5): max rel {fd:.2e}')
# timing
for W in (32, 128):
    Y = rng.normal(size=(W, D)) * 0.5
    t0 = time.time()
    for _ in range(5):
        F.VG(Y)
    E.log(f'timing W={W}: {(time.time() - t0) / 5 * 1e3:.1f} ms per batch call')
# save light engine
st = {k: v for k, v in F.__dict__.items() if k != 'P'}
st['_y_fv'] = P.y_fv.copy(); st['_y_mir'] = P.y_mirror.copy(); st['_ydp'] = ydp
(HERE / 'ref_cache').mkdir(exist_ok=True)
with open(HERE / 'ref_cache' / f'fast_x{x:g}.pkl', 'wb') as f:
    pickle.dump(st, f)
(HERE / f'ref_setup_x{x:g}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
E.log('done')
