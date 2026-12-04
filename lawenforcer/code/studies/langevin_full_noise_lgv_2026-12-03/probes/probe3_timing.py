import sys, pathlib, time, cProfile, pstats
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from lgv_engine import *
from lgv_fast import Fast
P, tun = setup(1.0)
F = Fast(P, VC)
rng = np.random.default_rng(2)
Ys = np.vstack([P.y_fv, rng.normal(size=(5, DIM)) * 0.7])
Vf, gf = F.VG(Ys); md = 0
for i, y in enumerate(Ys):
    v, g = P.V_and_grad(y, 'F'); md = max(md, abs(v - Vf[i]) / max(1, abs(v)), np.abs(g - gf[i]).max() / max(1, np.abs(g).max()))
log(f'max rel diff {md:.2e}')
for W in (1, 64, 256, 2432):
    Y = rng.normal(size=(W, DIM)); t = time.time(); n = 5
    for _ in range(n): F.VG(Y)
    log(f'W={W}: {(time.time()-t)/n/W*1e3:.3f} ms per point')
Y = rng.normal(size=(256, DIM))
cProfile.run('for _ in range(5): F.VG(Y)', str(pathlib.Path(__file__).parent / 'prof.out'))
pstats.Stats(str(pathlib.Path(__file__).parent / 'prof.out')).sort_stats('tottime').print_stats(8)
