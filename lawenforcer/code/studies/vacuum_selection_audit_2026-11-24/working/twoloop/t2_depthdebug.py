"""Debug of depth2L.py: list V4, A, B and the description of the deepest non-D5 directions at one point."""
import sys, math
import numpy as np
import tl_paths
import tl_common as T
sys.stdout.reconfigure(encoding='utf-8')
sys.argv = [sys.argv[0]]
import importlib
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
lib = T.library(C)
rng = np.random.default_rng(99)
for nm, x in T.structured_starts(C, rng, 3):
    lib[f's:{nm}#{len(lib)}'] = x
names = list(lib); X = np.array([lib[k] for k in names]); IV = np.array([B.val(x) for x in X])
PI = math.pi
def AB(c, g, fam, x):
    ms = np.linalg.eigvalsh(np.tensordot(c, np.array(B.hess(x)), axes=1))
    MV = np.linalg.eigvalsh(C.mass2(x, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](x) + cp['y'] * w.M.ys['y'](x)
        mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    mf = np.array(mf)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    Kc = 1 / (64 * PI * PI)
    return Kc * (aS + aV + aF), Kc * (bS + bV + bF), float(ms.min()), Kc * np.array([aS, aV, aF]), Kc * np.array([bS, bV, bF])
Lb, lam, pat, fm = 1e16, 1.0, 'D', 0.3
tb = math.log(Lb); tlo = math.log(T.MR) - 3
gy = T.GY(m, T.fam0_of(fm, pat), loops=1, t_hi=tb + 1e-9, t_lo=tlo)
fl = T.Flow(m, gy, lam * w.cN, tb, tlo, two=False, poly=poly)
ts, name = T.first_flat(fl, IV, names)
cs = fl.c(ts); g, fam = gy.at(ts)
i5 = names.index('D5 (R rank-1)')
A5, B5, _, a5, b5 = AB(cs, g, fam, X[i5])
print('D5: A', A5, 'B', B5, 'parts A', a5, 'B', b5)
rows = []
for i in range(len(names)):
    A_, B_, msmin, a_, b_ = AB(cs, g, fam, X[i])
    v4 = IV[i] @ cs
    lnr = math.log(B_ / B5) - 2 * (v4 + A_) / B_ + 2 * A5 / B5 if B_ > 0 else -99
    rows.append((lnr, names[i], v4, A_, B_, msmin, T.fmt(C, X[i])))
rows.sort(reverse=True)
for r in rows[:14]:
    print(f'{math.exp(r[0]):9.3g} {r[1][:40]:40s} V4 {r[2]:+.4e} A {r[3]:+.4e} B {r[4]:.4e} min m2 {r[5]:+.3e} | {r[6]}')
