# reproduce the author's T6 with msc_lib (read-only import) and show the wrap artefact at theta-bar = pi points
import sys, math, pathlib
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np, msc_lib as L
rng = np.random.default_rng(77)
rows, rows_fix, big = [], [], 0
for _ in range(2000):
    tau = complex(rng.uniform(-0.5, 0.5), math.exp(rng.uniform(math.log(0.6), math.log(2.5))))
    Yp, Ys = L.tex(list(rng.normal(size=5)), tau), L.tex(list(rng.normal(size=5)), tau)
    t0 = L.wrap(L.theta_bar(Yp, Ys, L.H_B)); r, rf = [], []
    for j in range(4):
        h = L.H_B.astype(complex).copy(); h[j] *= np.exp(1e-7j)
        d = L.wrap(L.theta_bar(Yp, Ys, h)) - t0
        r.append(d / 1e-7); rf.append(L.wrap(d) / 1e-7)
    rows.append(r); rows_fix.append(rf); big += max(abs(v) for v in r) > 1e3
print('author\'s formula   : median |.| =', np.round(np.median(np.abs(rows), axis=0), 3), ' points with a 2 pi jump:', big, '/ 2000')
print('difference wrapped : median |.| =', np.round(np.median(np.abs(rows_fix), axis=0), 3))
