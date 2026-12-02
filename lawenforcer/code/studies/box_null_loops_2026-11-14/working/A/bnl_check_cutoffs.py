"""bnl_check_cutoffs.py -- check the scheme functions (f', f'', divided differences, fermion kernel) against mpmath
(50 digits) for MS-bar and BT's cutoffs P1, P3a, P4, at the mass ratios that occur (X/Lambda^2 ~ 1e-12 ... 1e-2)."""
import sys, pathlib, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L
import mpmath as mp
mp.mp.dps = 90
PI = mp.pi
def g_mp(kind, x, mu2=1, c=mp.mpf(3) / 2):
    x = mp.mpf(x)
    if kind == 'ms':
        return x ** 2 * (mp.log(x / mu2) - c) / (64 * PI ** 2) if x > 0 else mp.mpf(0)
    if kind == 'P1':
        xl = x ** 2 / 2 * mp.log(x) if x > 0 else 0
        return ((1 - x ** 2) / 2 * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * PI ** 2)
    if kind == 'P3a':
        return -mp.expint(3, x) / (32 * PI ** 2)
    if kind == 'P4':
        return g_mp('ms', x) - 2 * g_mp('ms', x + 1) + g_mp('ms', x + 2)
FP0 = {'ms': 0, 'P1': 1, 'P3a': 1, 'P4': 2 * mp.log(2)}
def fp_mp(kind, X, L2):
    X = mp.mpf(X)
    if X == 0:
        return L2 * FP0[kind] / (32 * PI ** 2) if kind != 'ms' else mp.mpf(0)
    eps = mp.mpf("1e-35")
    if kind == 'ms':
        f = lambda y: g_mp('ms', y, mu2=L2)
        return (f(X * (1 + eps)) - f(X * (1 - eps))) / (2 * X * eps)
    x = X / L2
    f = lambda y: g_mp(kind, y)
    return L2 * (f(x * (1 + eps)) - f(x * (1 - eps))) / (2 * x * eps)
worst = {}
rng = np.random.default_rng(5)
for kind in ('ms', 'P1', 'P3a', 'P4'):
    L2 = 2981.0
    sch = L.Scheme(kind, mu2=1.3, c=1.5) if kind == 'ms' else L.Scheme(kind, Lam2=L2)
    Lref = 1.3 if kind == 'ms' else L2
    errs = []
    for X in (1e-9, 3e-6, 0.01, 0.4, 2.3, 47.0):
        Y = X * (1 + 3e-7)          # just outside the 'close' threshold
        for (a, b) in ((X, Y), (X, 2.7 * X), (X, 0.0)):
            got = float(sch.fp_dd(np.array([a]), np.array([b]), 1e-24)[0])
            fa, fb = fp_mp(kind, a, Lref), fp_mp(kind, b, Lref)
            ref = (fa - fb) / (mp.mpf(a) - mp.mpf(b)) if a != b else None
            if ref is not None:
                errs.append(abs(got - float(ref)) / max(abs(float(ref)), 1e-300))
    worst[kind] = max(errs)
    # fermion kernel: random eigenvalues incl. zeros and near-degenerate pairs
    lam = np.array([0.0, 0.0, 1e-5, 1e-5 * (1 + 2e-7), 0.3, -0.3, 1.7, 1.7 * (1 + 5e-7)])
    K = L.ferm_kernel(lam, sch, 1e-24)
    def Gp(l):
        l = mp.mpf(l); return 2 * l * fp_mp(kind, l * l, Lref)
    e2 = []
    for i in range(len(lam)):
        for j in range(len(lam)):
            if lam[i] != lam[j]:
                ref = (Gp(lam[i]) - Gp(lam[j])) / (mp.mpf(lam[i]) - mp.mpf(lam[j]))
                e2.append(abs(K[i, j] - float(ref)) / max(abs(float(ref)), 1e-300))
    worst[kind + ' fermion kernel'] = max(e2)
print(worst)
