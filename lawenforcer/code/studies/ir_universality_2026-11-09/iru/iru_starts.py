"""Test IRU: the accepted starts of an ensemble, by Part B's seeded draw and acceptance test (deviation D4).
Usage: python iru_starts.py <W> <isigma> <n>   -> starts_<W>_<isigma>.json"""
import sys, json, time
import numpy as np
from iru_lib import IRU, HERE
from iru_partB import Searcher

sys.stdout.reconfigure(encoding='utf-8')
W = sys.argv[1]; isig = int(sys.argv[2]); n = int(sys.argv[3]); SIG = [0.1, 0.3, 1.0, 3.0][isig]; iW = {'E0': 0, 'E': 1}[W]
u = IRU(); seed = 20261109 + 1000 * iW + 100 * isig
rng = np.random.default_rng(seed); S = Searcher(u, np.random.default_rng(seed + 7))
Qy = u.Qy(W); dW = Qy.shape[1]; yN = u.S * u.cN; nyN = np.linalg.norm(yN)
out = []; ndraw = npre = 0; t0 = time.time()
while len(out) < n and ndraw < 3000:
    eta = rng.normal(size=dW); eta /= np.linalg.norm(eta)
    y0 = yN / nyN + SIG * (Qy @ eta); y0 *= nyN / np.linalg.norm(y0)
    c0 = u.Sinv * y0; ndraw += 1
    if (u.LibI[:4011] @ c0).min() <= 0:
        continue
    npre += 1
    v0, _ = S.glob(c0, 32, stop=0.0)
    if v0 <= 0:
        continue
    out.append(dict(draw=ndraw, c0=c0.tolist(), minV0=float(v0), ang_y_cN=u.ang_y(c0, u.cN)))
    print(f'{W} sigma {SIG}: accepted #{len(out) - 1} at draw {ndraw} (prescreen pass {npre}), min {v0:.4f}, angle to cN {out[-1]["ang_y_cN"]:.3f}, sec {time.time() - t0:.0f}', flush=True)
json.dump(dict(W=W, sigma=SIG, seed=seed, draws=ndraw, prescreen_pass=npre, starts=out), open(HERE / f'starts_{W}_{isig}.json', 'w'))
print(f'{W} sigma {SIG}: draws {ndraw}, prescreen pass {npre}, accepted {len(out)}, sec {time.time() - t0:.0f}')
