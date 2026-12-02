"""Reduced replacement of depth_cross.py (which was stopped unfinished: too slow on a loaded machine; its log is
empty). Depth of the one-loop radiative minimum of the deepest NAMED non-D5 direction relative to D5, at
(1e16, D 0.3), lambda_N = 0.015, 0.02, 0.025, one-loop and two-loop running. Same formula as depth2L.py.
Usage: py -3.11 depth_scan.py > depth_scan.log"""
import sys, math
import numpy as np
import tl_paths
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
lib = T.library(C)
names = list(lib); X = np.array([lib[k] for k in names]); IV = np.array([B.val(x) for x in X])
HESS = [np.array(B.hess(x)) for x in X]
PI = math.pi
def AB(c, g, fam, i):
    x = X[i]
    ms = np.linalg.eigvalsh(np.tensordot(c, HESS[i], axes=1))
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
    return Kc * (aS + aV + aF), Kc * (bS + bV + bF)
iD5 = names.index('D5 (R rank-1)')
Lb, pat, fm = 1e16, 'D', 0.3
tb = math.log(Lb); tlo = math.log(T.MR)
for mode in ('1L', '2L'):
    gy = T.GY(m, T.fam0_of(fm, pat), loops=(2 if mode == '2L' else 1), t_hi=tb + 1e-9)
    for lam in (0.015, 0.02, 0.025):
        fl = T.Flow(m, gy, lam * w.cN, tb, tb - 3.0, two=(mode == '2L'), poly=poly)
        ts, name = T.first_flat(fl, IV, names, ngrid=200)
        cs = fl.c(ts); g, fam = gy.at(ts)
        A5, B5 = AB(cs, g, fam, iD5)
        best = (-1e9, None)
        for i in range(len(names)):
            if T.is_D5(C, X[i]): continue
            A_, B_ = AB(cs, g, fam, i)
            if B_ <= 0: continue
            lnr = math.log(B_ / B5) - 2 * (IV[i] @ cs + A_) / B_ + 2 * A5 / B5
            if lnr > best[0]: best = (lnr, names[i])
        print(f'(1e16, D 0.3) {mode} lam_N {lam}: mu* {math.exp(ts):.4e} first {name}; deepest named non-D5: {best[1]} depth/depth(D5) = {math.exp(best[0]):.3f}', flush=True)
