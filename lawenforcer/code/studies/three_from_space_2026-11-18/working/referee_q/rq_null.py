# Referee Q, item 2: independent null test of V2c (real extended texture + one phase, 9 parameters, 10 observables)
# at M_Z. Fake data as described in REPORT_Q3 5.4 (my own random draws): masses x log-uniform [1/3,3], moduli x
# log-uniform [1/2,2], J = s |Vus||Vcb||Vub| with s uniform (0.05,1). usage: py -3.11 rq_null.py NSETS NSTART SEED
import sys
import numpy as np
from rq_core import *

nsets, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
T0 = tgt('M_Z')
SG = np.ones(8)
T = T0.copy()


def fun(x):
    a = SG[0:4] * np.exp(x[0:4]); b = SG[4:8] * np.exp(x[4:8])
    o = obs13(V2(*a), V2(b[0], b[1], b[2], b[3] * np.exp(1j * x[8])), np.eye(3))
    return res13(o, T, QIDX)


def fit():
    global SG
    best = 1e9
    for i in range(nst):
        while True:
            a = real_v2_exact(T[0:3], rng.choice([-1, 1], 3), rng.random()); b = real_v2_exact(T[3:6], rng.choice([-1, 1], 3), rng.random())
            if a is not None and b is not None:
                break
        a = a * rng.choice([-1, 1], 4); b = b * rng.choice([-1, 1], 4)
        SG = np.sign(np.concatenate([a, b]))
        x0 = np.concatenate([np.log(np.abs(a)), np.log(np.abs(b)), [rng.uniform(0, 2 * np.pi)]])
        try:
            s = least_squares(fun, x0, method='lm', x_scale='jac', max_nfev=2000)
        except Exception:
            continue
        best = min(best, 2 * s.cost)
        if best < 1e-3:
            break
    return best


vals = []
print(f'real data through the same call: {fit():.4f}', flush=True)
for k in range(nsets):
    T = T0.copy()
    T[0:6] *= np.exp(rng.uniform(-np.log(3), np.log(3), 6))
    T[9:12] *= np.exp(rng.uniform(-np.log(2), np.log(2), 3))
    T[12] = rng.uniform(0.05, 1.0) * T[9] * T[10] * T[11]
    c = fit(); vals.append(c)
    print(f'  fake set {k+1}: chi2_min <= {c:.4f}', flush=True)
v = np.array(vals)
print(f'{nsets} fake sets, {nst} starts each: below 0.0094: {np.sum(v<=0.0094)}; below 0.1: {np.sum(v<0.1)}; below 1: {np.sum(v<1)}; '
      f'below 4: {np.sum(v<4)}')
