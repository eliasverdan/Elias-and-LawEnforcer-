"""Where does D5 stop being the deepest one-loop radiative minimum among the NAMED library directions as lambda_N is
lowered (rg_report.txt weakness 7), with one-loop and with two-loop running? Same formula as depth2L.py.
Usage: py -3.11 depth_cross.py > depth_cross.log"""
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
def ratio(Lb, lam, pat, fm, mode):
    tb = math.log(Lb); tlo = math.log(T.MR) - 3
    gy = T.GY(m, T.fam0_of(fm, pat), loops=(2 if mode == '2L' else 1), t_hi=tb + 1e-9, t_lo=tlo)
    fl = T.Flow(m, gy, lam * w.cN, tb, tlo, two=(mode == '2L'), poly=poly)
    ts, name = T.first_flat(fl, IV, names)
    cs = fl.c(ts); g, fam = gy.at(ts)
    A5, B5 = AB(cs, g, fam, iD5)
    best = (-1e9, None)
    for i in range(len(names)):
        if T.is_D5(C, X[i]): continue
        A_, B_ = AB(cs, g, fam, i)
        if B_ <= 0: continue
        lnr = math.log(B_ / B5) - 2 * (IV[i] @ cs + A_) / B_ + 2 * A5 / B5
        if lnr > best[0]: best = (lnr, names[i])
    return best
for (Lb, pat, fm) in ((1e16, 'D', 0.3), (1e16, 'D', 0.5681), (1e17, 'D', 0.3)):
    for mode in ('1L', '2L'):
        row = []
        for lam in (0.01, 0.0125, 0.015, 0.0175, 0.02, 0.025, 0.03, 0.05, 0.1, 0.3, 1.0):
            lnr, nm = ratio(Lb, lam, pat, fm, mode)
            row.append((lam, math.exp(lnr), nm))
        # crossing of ln(ratio) = 0 by bisection in lambda_N
        lo, hi = 0.01, 0.03
        if ratio(Lb, lo, pat, fm, mode)[0] > 0 and ratio(Lb, hi, pat, fm, mode)[0] < 0:
            for _ in range(12):
                mid = math.sqrt(lo * hi)
                if ratio(Lb, mid, pat, fm, mode)[0] > 0: lo = mid
                else: hi = mid
            cross = f'{math.sqrt(lo * hi):.4f}'
        else:
            cross = 'not bracketed in [0.01, 0.03]'
        print(f'({Lb:.0e}, {pat} {fm:g}) {mode}: deepest named non-D5 direction, depth/depth(D5): ' +
              '; '.join(f'lam {l:g}: {r:.3g} [{n[:22]}]' for l, r, n in row) + f' || D5 deepest for lam_N > {cross}', flush=True)
