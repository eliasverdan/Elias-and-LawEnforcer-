"""Referee GL-HS item 8: PolyYukawa (K1) against W1's original betacore.yukawa_beta_matrices at physical couplings, and
GL-HS's InterpLocal (K7) and the referee's own Clough-Tocher interpolant against exact evaluations at off-grid points of
one decisive map (maps/1e-05H_mR_B1.npz, LO).
Usage: python r_item8.py -> printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R
P = R.Ref(fast=True); S = P.S
sys.path.insert(0, str(R.GLHS))
import glhs_lib as G
from betacore import yukawa_beta_matrices
import gls_model as gm

# (a) PolyYukawa vs the original at physical couplings: along the up-runs of two self-consistent solutions and F(0.8)
F8 = R.gr.fit_F(0.8)
cases = [((1e-5, 'H'), 0.587141, 0.004781, 1.540770e15), ((1e-5, 'H'), 0.557958, 0.707065, 1.540770e15),
         ((0.4, 'D'), F8['y'], abs(F8['s']), 1.899132e15), ((0.5681, 'D'), 0.63311, 0.45710, 2.517633e15)]
worst = 0.0
for (fm, pat), y, s, Lb in cases:
    su, adm = P.up(fm, pat, y, s, Lb)
    for t in np.linspace(math.log(R.MR), math.log(Lb) - 1e-6, 5):
        v = su.sol(t); g = {'4': v[0], 'L': v[1], 'R': v[2]}
        fams = v[3:].reshape(3, 3)
        C2 = gm.fermion_C2(S.M, g)
        bo, res = yukawa_beta_matrices(S.M.Ya, [dict(zip(S.names, f)) for f in fams], C2)
        bo = np.array([[o[k] for k in S.names] for o in bo])
        bp = P.PY.beta16(fams, (g['4'] ** 2, g['L'] ** 2, g['R'] ** 2))
        d = float(np.abs(bp - bo).max() / np.abs(bo).max()); worst = max(worst, d)
    print(f'(a) ({fm}, {pat}) y {y:.4f} s {s:.4f}: PolyYukawa vs W1 along the up-run (5 scales): max rel diff {d:.2e}, '
          f'projection residual of the original {res:.1e}', flush=True)
print(f'(a) worst {worst:.2e}')

# (b) interpolation at off-grid points of the LO map
mp = np.load(R.GLHS / 'maps' / '1e-05H_mR_B1.npz', allow_pickle=True)
mpd = {k: mp[k] for k in mp.files}
ip = G.InterpLocal(mpd, 0)
yg, sg = mpd['yg'], mpd['sg']; adm = mpd['adm'][:, :, 0]; Mu = mpd['Mu'][:, :, 0, :]; Md = mpd['Md'][:, :, 0, :]
pts, vals = [], []
for i, y in enumerate(yg):
    for j, s in enumerate(sg):
        if adm[i, j]:
            pts.append((y, math.log(s))); vals.append([Mu[i, j, 0], Mu[i, j, 1], Mu[i, j, 2] / (y * s), Md[i, j, 0], Md[i, j, 1], Md[i, j, 2] / (y * s)])
CT = CloughTocher2DInterpolator(np.array(pts), np.array(vals))
Lb = float(mpd['combos'][0][0]); c0 = P.c0(1e4, 1.0, 1.0)
rng = np.random.default_rng(2207)
test = [(0.54, 0.2), (0.5871, 0.0048), (0.558, 0.707), (1.165, 0.2423), (0.3, 1.2), (1.6, 0.01), (0.9, 0.04), (0.12, 0.6)]
test += [(float(rng.uniform(0.1, 1.6)), float(10 ** rng.uniform(-2.4, 0.1))) for _ in range(4)]
print('(b) map 1e-05H_mR LO: exact vs interpolants (largest abs entry error; S1 margin error on branch +1 at the point)')
for (y, s) in test:
    su, ok = P.up(1e-5, 'H', y, s, Lb)
    if not ok:
        print(f'   ({y:.4f}, {s:.4f}) inadmissible'); continue
    sd = P.down(su, c0, Lb, nsave=200)
    Mue, Mde, _ = P.blocks(sd.sol(math.log(R.MR)))
    ex = np.array([Mue[0, 0].real, Mue[1, 1].real, Mue[0, 1].real, Mde[0, 0].real, Mde[1, 1].real, Mde[0, 1].real])
    Mi, Mdi = ip.blocks(np.array([y]), np.array([s]))
    iv = np.array([x[0] for x in Mi + Mdi])
    v = CT(np.array([[y, math.log(s)]]))[0]
    cv = np.array([v[0], v[1], v[2] * y * s, v[3], v[4], v[5] * y * s])
    def s1m(e):
        c = G.conditions(tuple(np.array([q]) for q in e[:3]), tuple(np.array([q]) for q in e[3:]), np.array([y]), np.array([s]), 1)
        return float(c['S1_margin'][0]) if c['ok'][0] else float('nan')
    print(f'   ({y:.4f}, {s:.4f}): InterpLocal {np.abs(iv - ex).max():.2e} (S1 margin err {abs(s1m(iv) - s1m(ex)):.1e}); '
          f'referee CT {np.abs(cv - ex).max():.2e} (S1 margin err {abs(s1m(cv) - s1m(ex)):.1e}); |entries| ~ {np.abs(ex).max():.3f}', flush=True)
print('done')
