"""Referee check 2, step 1: the linearised boundary of the D5 region around B1 at a set (default W).
Coordinates a in R^20 on B1T's M-orthonormal basis: c0 = lamN (cN + |cN|_M sum_i a_i e_i), eps = |a|.
For every competitor direction y in a large set Y, G_y(a) = V_{c(f x_D5(a))}(y) / scale at f = 0.999 (B1T's test point).
G_y(0) > 0 on B1. By finite differences (40 flows) g_y = dG_y/da. Linearised tolerance against y: G_y(0) / |g_y|, reached
along a = -g_y/|g_y| (the M-normal of that face). Also the faces NO-EXIT (x_D5 = L) and UNBOUNDED-START (x = 0).
Y: IRU's library (11 special + 20000 random), B1T's 376 certificates, 6000 pure-bidoublet directions, the family
e^{i alpha} Phi_diag-like, and neighbours of D5 (D5 + small admixtures; a Hessian probe).
Usage: python r2_linear.py [set]  -> r2_linear_<set>.npz, prints the ranking."""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, load_rows, SETS, LB, STOP, RH, FastV2
sys.stdout.reconfigure(encoding='utf-8')
name = sys.argv[1] if len(sys.argv) > 1 else 'W'
lamN, fm, pat = SETS[name]
R = Ref(); b = R.b; u = R.u; w = R.w; n = u.n; K = u.K
rng = np.random.default_rng(777)


def ivals(X):
    """invariant vectors I(y) for rows of X, from 37 unit-coefficient FastV2 evaluations."""
    out = np.zeros((len(X), K))
    for k in range(K):
        c = np.zeros(K); c[k] = 1.0
        out[:, k] = FastV2(w, c).val_grad(X)[0]
    return out


# field blocks
C = w.C
blk = {}
for nm, nc in C.fields:
    o = C.off[nm]; blk[nm] = np.arange(o, o + 2 * nc)
print('fields', [(nm, nc) for nm, nc in C.fields], flush=True)
names = b.names; sp = u.spS
iP = [k for k in blk if k.upper().startswith('P')][0]
P = blk[iP]
XP = np.zeros((6000, n)); XP[:, P] = rng.normal(size=(6000, len(P))); XP /= np.linalg.norm(XP, axis=1, keepdims=True)
D5R = sp[names.index('D5_R')]
XH = []
for th in (0.03, 0.1, 0.3):
    for _ in range(700):
        v = rng.normal(size=n); kind = rng.integers(0, 4)
        if kind < 3:                      # admixture restricted to one field block
            m = np.zeros(n); key = list(blk)[kind]; m[blk[key]] = 1.0; v = v * m
        v -= (v @ D5R) * D5R; v /= np.linalg.norm(v)
        XH.append(math.cos(th) * D5R + math.sin(th) * v)
XH = np.array(XH)
t0 = time.time(); IP = ivals(XP); IH = ivals(XH)
chk = np.abs(ivals(u.LibX[:20]) - u.LibI[:20]).max()
print('ivals check against the library', chk, 'sec', round(time.time() - t0, 1), flush=True)
YX = np.vstack([u.LibX, R.cX, XP, XH]); YI = np.vstack([u.LibI, R.cI, IP, IH])
fam = np.array(['lib'] * len(u.LibX) + ['cert'] * len(R.cX) + ['phi'] * len(XP) + ['nearD5'] * len(XH))
isD5 = np.zeros(len(YX), bool); isD5[[names.index('D5_R'), names.index('D5_L')]] = True

basis = np.array(b.basis)                    # 20 x 37
def start(a):
    return lamN * (b.cN + b.nNM * (a @ basis))


def probe(a, fr=0.999):
    sol, L = R.flow(start(a), fm, pat); xD = R.xD5(sol)
    return sol, xD


t0 = time.time(); sol0, xD0 = probe(np.zeros(20)); print('base flow sec', round(time.time() - t0, 2), 'xD5', xD0, 'L', R.L, flush=True)
c999 = sol0.sol(0.999 * xD0); sc = np.abs(u.LibI @ c999).mean()
G0 = YI @ c999 / sc
print('B1: smallest G_y(0) (relative):', np.sort(G0)[:8], flush=True)
h = 2e-4 if lamN <= 3 else 2e-4 / lamN
CD = np.zeros((20, K)); XD = np.zeros(20); nonlin = 0.0
t0 = time.time()
for i in range(20):
    a = np.zeros(20); a[i] = h
    sp_, xp = probe(a); sm_, xm = probe(-a)
    cp = sp_.sol(0.999 * xp); cm = sm_.sol(0.999 * xm)
    CD[i] = (cp - cm) / (2 * h); XD[i] = (xp - xm) / (2 * h)
    nonlin = max(nonlin, np.abs(cp + cm - 2 * c999).max() / np.abs(cp - cm).max())
print('40 flows sec', round(time.time() - t0, 1), 'second-difference / first-difference (max)', nonlin, flush=True)
g = YI @ CD.T / sc                           # N x 20
gn = np.linalg.norm(g, axis=1)
elin = G0 / gn; elin[isD5] = np.inf
order = np.argsort(elin)
print(f'NO-EXIT face: (L - xD5) / |dxD5/da| = {(R.L - xD0) / np.linalg.norm(XD):.4e}; direction components', np.round(XD / np.linalg.norm(XD), 2))
# unbounded start: V_c0(y) = lamN I_y.(cN + |cN|_M a.basis) <= 0
gU = YI @ basis.T * b.nNM; eU = (YI @ b.cN) / np.linalg.norm(gU, axis=1)
jU = np.argsort(eU)[:5]
print('UNBOUNDED-START face: smallest', [(fam[j], float('%.3g' % eU[j])) for j in jU])
print('ranking of competitor directions by linearised tolerance at 0.999 x_D5:')
seen = 0
for j in order[:40]:
    lab, sig, _ = u.label(YX[j])
    print(f'  {elin[j]:.4e}  G0 {G0[j]:.3e} |g| {gn[j]:.3e}  {fam[j]:7s} {lab} {sig}   a: ' + ' '.join(f'{z:+.2f}' for z in (-g[j] / gn[j])))
for f_ in ('lib', 'cert', 'phi', 'nearD5'):
    m = fam == f_; j = np.argmin(np.where(m, elin, np.inf))
    print(f'family {f_}: min linearised tolerance {elin[j]:.4e}')
np.savez(RH / f'r2_linear_{name}.npz', YX=YX, YI=YI, fam=fam, G0=G0, g=g, CD=CD, XD=XD, xD0=xD0, c999=c999, sc=sc, elin=elin)
