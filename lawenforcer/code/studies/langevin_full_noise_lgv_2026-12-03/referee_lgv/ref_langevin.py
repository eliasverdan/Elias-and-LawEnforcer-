"""Referee LGV: own Langevin runs on the (C0-checked) fast V_F, own integrators and seeds.

Integrators (both independent of lgv_run2.py's BAOAB code):
 OD : overdamped Starobinsky equation in e-folds, Euler-Maruyama:  dy = -V_eff'(y)/(3 H^2) dN + (H/2pi) dW_N  (per field)
 2O : second order in cosmic time, OBABO splitting (half OU, velocity Verlet, half OU), friction 3H, kT = 3H^4/(8pi^2)
Noise: ALL (all 18 fields) or TRIP (y0, y1 only). Start O (all zero). Arrival as LGV: |A| >= 0.5 and d <= 0.25 s0.
Arrived walkers are removed from the batch (passage times only). Doublet excursion d > 0.5 s0 recorded.
Usage: py -3.11 -B ref_langevin.py SCHEME H NOISE NW NMAX SEED [dN_or_dt]
Writes referee_lgv/ref_lgv_<tag>.json only."""
import sys, pathlib, time, pickle, json, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
from lgv_fast import Fast

scheme, H, noise, NW, NMAX, seed = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
step_arg = float(sys.argv[7]) if len(sys.argv) > 7 else None
x = 1.0
st = pickle.load(open(HERE / 'ref_cache' / f'fast_x{x:g}.pkl', 'rb'))
F = Fast.__new__(Fast)
for k, v in st.items():
    if not k.startswith('_'):
        setattr(F, k, v)
y_fv = st['_y_fv']; s0 = float(y_fv[0]); D = len(y_fv)
xi = np.full(D, 1.0 / 6.0); xi[:2] = 0.0
R = 12 * H * H
T0 = time.time()


def VG(Y):
    V, g = F.VG(Y)
    return V + 0.5 * R * ((Y * Y) @ xi), g + R * xi * Y


rng = np.random.default_rng(seed)
mask = np.ones(D) if noise == 'ALL' else np.r_[1.0, 1.0, np.zeros(D - 2)]
y = np.zeros((NW, D)); v = np.zeros((NW, D))
alive = np.arange(NW)
reach = np.full(NW, np.nan); sgn = np.zeros(NW); dmax = np.zeros(NW); exc = np.zeros(NW, bool)
N = 0.0
if scheme == 'OD':
    dN = step_arg or 0.04
    amp = H / (2 * math.pi) * math.sqrt(dN)
else:
    dt = step_arg or 0.1
    dN = H * dt
    kT = 3 * H ** 4 / (8 * math.pi ** 2)
    ch = math.exp(-3 * H * dt / 2); ah = math.sqrt((1 - ch * ch) * kT)
    g = VG(y)[1]
log_every = 25.0; nextlog = log_every
while alive.size and N < NMAX - 1e-9:
    ya = y[alive]
    if scheme == 'OD':
        _, ga = VG(ya)
        ya = ya - ga / (3 * H * H) * dN + amp * mask * rng.standard_normal(ya.shape)
    else:
        va = v[alive]; ga = g[alive]
        va = ch * va + ah * mask * rng.standard_normal(va.shape)          # O (half)
        va = va - 0.5 * dt * ga                                            # B
        ya = ya + dt * va                                                  # A
        _, ga = VG(ya)
        va = va - 0.5 * dt * ga                                            # B
        va = ch * va + ah * mask * rng.standard_normal(va.shape)          # O (half)
        v[alive] = va; g[alive] = ga
    y[alive] = ya
    N += dN
    A = (ya[:, 0] ** 2 - ya[:, 1] ** 2) / s0 ** 2; d = np.linalg.norm(ya[:, 2:], axis=1)
    dmax[alive] = np.maximum(dmax[alive], d)
    exc[alive] |= d > 0.5 * s0
    arr = (np.abs(A) >= 0.5) & (d <= 0.25 * s0)
    if arr.any():
        ids = alive[arr]; reach[ids] = N; sgn[ids] = np.sign(A[arr])
        alive = alive[~arr]
    if N >= nextlog:
        print(f'[{time.time() - T0:7.1f} s] N = {N:.0f}: alive {alive.size}/{NW}; max d so far {dmax.max():.3f}; '
              f'excursions {int(exc.sum())}', flush=True)
        nextlog += log_every
tag = f'{scheme}_{noise}_H{H:g}_n{NW}_s{seed}'
fin = reach[~np.isnan(reach)]
res = dict(scheme=scheme, H=H, noise=noise, NW=NW, NMAX=NMAX, seed=seed, step=dN if scheme == 'OD' else dt, N_end=N,
           n_reached=int(fin.size), median=float(np.median(fin)) if fin.size else None,
           p90=float(np.percentile(fin, 90)) if fin.size else None, p99=float(np.percentile(fin, 99)) if fin.size else None,
           max=float(fin.max()) if fin.size else None, D5_share=float(np.mean(sgn[~np.isnan(reach)] > 0)) if fin.size else None,
           n_excursion=int(exc.sum()), dmax_pre_max=float(dmax.max()), dmax_pre_median=float(np.median(dmax)),
           y_alive_end=y[alive].tolist(), passage=[None if math.isnan(z) else float(z) for z in reach], sec=time.time() - T0)
(HERE / f'ref_lgv_{tag}.json').write_text(json.dumps(res), encoding='utf-8')
print(f'{tag}: reached {fin.size}/{NW}, median {res["median"]}, p90 {res["p90"]}, p99 {res["p99"]}, max {res["max"]}, '
      f'D5 share {res["D5_share"]}, excursions {res["n_excursion"]}, max d pre {res["dmax_pre_max"]:.3f}; {res["sec"]:.0f} s')
