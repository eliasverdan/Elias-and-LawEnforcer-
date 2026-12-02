"""GL-HE machinery (pre-freeze): one-loop beta-functional structure constants on the 191-element X-neutral basis
(glhe/basis_191.pkl). Same formulas as W1's betacore.Model.fit (as used by gls/gls_fit.py), but the scalar-loop fit is
streamed point by point (the K x n x n Hessians are not all kept: 191 x 248^2 doubles per point).
Also: parity matrix, norm expansions, Y2, C2, and the direct check of the beta functional at random points.
Usage: python glhe_fit.py -> glhe/glhe_fit_191.npz, glhe/glhe_fit_191_meta.json"""
import sys, time, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'gls'))
import gls_model as gm
from betacore import fit_onto

BF = HERE / 'basis_191.pkl'
t0 = time.time()
M = gm.build(with_sigma=True, basis_file=BF)
C = M.C; K = M.B.K
assert K == 191
npts = 2 * K + 16
rng = np.random.default_rng(101)
pts = [rng.normal(size=C.n) for _ in range(npts)]
V = np.array([M.B.val(p) for p in pts])
G = np.zeros((npts, K, K))
for i, p in enumerate(pts):
    h = np.asarray(M.B.hess(p)).reshape(K, -1)
    G[i] = h @ h.T
    if i % 50 == 0:
        print(f'  hess {i}/{npts} {time.time() - t0:.0f} s', flush=True)
c, res = fit_onto(V, G.reshape(npts, K * K)); Gm = c.reshape(K, K, K); del G
resd = {'scalar': res}
Tm = {}
fac = list(M.factors)
UU = []
for p in pts:
    U = M.t @ p; UU.append(U @ U.T)
for f1 in fac:
    for f2 in fac:
        sel1 = M.gf == f1; sel2 = M.gf == f2
        vals = np.array([np.sum(Mx[np.ix_(sel1, sel2)] ** 2) for Mx in UU])
        Tm[(f1, f2)], resd[f'gauge {f1}{f2}'] = fit_onto(V, vals)
del UU
names = list(M.ys); Fm = {}
Ys = [{s: M.ys[s](p) for s in names} for p in pts]
for s1 in names:
    for s2 in names:
        for s3 in names:
            for s4 in names:
                vals = np.array([np.real(np.trace(Y[s1] @ Y[s2].conj().T @ Y[s3] @ Y[s4].conj().T)) for Y in Ys])
                if np.abs(vals).max() < 1e-12:
                    continue
                Fm[(s1, s2, s3, s4)], resd[f'ferm {s1}{s2}{s3}{s4}'] = fit_onto(V, vals)
del Ys
Ya = {}
for s in names:
    Y = []
    for a in range(C.n):
        e = np.zeros(C.n); e[a] = 1.0; Y.append(M.ys[s](e))
    Ya[s] = np.array(Y)
Y2 = {}; C2 = {}
for g, sl in M.gs.items():
    for s in names:
        Yg = Ya[s][sl]
        Y2ab = 0.5 * np.real(np.einsum('aij,bij->ab', Yg.conj(), Yg) + np.einsum('bij,aij->ab', Yg.conj(), Yg))
        d = np.diag(Y2ab); Y2[(g, s)] = d.mean(); assert np.allclose(Y2ab, d.mean() * np.eye(len(d)), atol=1e-10)
    for f in fac:
        sel = M.gf == f
        Cab = -np.einsum('Aab,Abc->ac', M.t[sel][:, sl, :][:, :, sl], M.t[sel][:, sl, :][:, :, sl])
        d = np.diag(Cab); C2[(g, f)] = d.mean(); assert np.allclose(Cab, d.mean() * np.eye(len(d)), atol=1e-10)
print(f'fit done {time.time() - t0:.0f} s; worst residual {max(resd.values()):.2e}', flush=True)
VP = np.array([M.B.val(C.parity(p)) for p in pts])
Pm, *_ = np.linalg.lstsq(V, VP, rcond=None); Pm = Pm.T
pres = np.linalg.norm(V @ Pm.T - VP) / np.linalg.norm(VP)
mask_rlp = np.zeros(C.n, bool)
for nm in ('R', 'L', 'P'):
    mask_rlp[C.off[nm]:C.off[nm] + 2 * C.nc[nm]] = True
cN, *_ = np.linalg.lstsq(V, np.array([(p @ p) ** 2 / 4 for p in pts]), rcond=None)
cNr, *_ = np.linalg.lstsq(V, np.array([(p[mask_rlp] @ p[mask_rlp]) ** 2 / 4 for p in pts]), rcond=None)
print(f'parity residual {pres:.1e}', flush=True)
np.savez(HERE / 'glhe_fit_191.npz', Gm=Gm, Tkeys=np.array([f'{a}{b}' for (a, b) in Tm]), Tvals=np.array(list(Tm.values())),
         Fkeys=np.array([''.join(k) for k in Fm]), Fvals=np.array(list(Fm.values())), Pm=Pm, deg=M.B.deg,
         groups=np.array(M.B.groups), cN=cN, cN_RLP=cNr)
json.dump({'Y2': {f'{g}|{s}': v for (g, s), v in Y2.items()}, 'C2': {f'{g}|{f}': v for (g, f), v in C2.items()},
           'res': resd, 'K': K, 'structures': names, 'parity_res': pres, 'basis_sha256': gm.sha256(BF)},
          open(HERE / 'glhe_fit_191_meta.json', 'w'), indent=1)
print('residuals max per group:', {k: f'{v:.1e}' for k, v in resd.items() if v > 1e-12})
print('Y2:', {f'{k[0]}|{k[1]}': round(float(v), 12) for k, v in Y2.items()})


def direct_beta(c, g, fam, phi):
    H = np.tensordot(c, np.asarray(M.B.hess(phi)), axes=1)
    out = 0.5 * np.sum(H * H)
    MV = C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}); out += 1.5 * np.sum(MV * MV)
    for cp in fam:
        MF = sum(cp[s] * M.ys[s](phi) for s in names); A = MF @ MF.conj().T; out -= np.real(np.trace(A @ A))
    grad = c @ np.asarray(M.B.grad(phi))
    for i, gname in enumerate(M.B.groups):
        sl = M.gs[gname]
        y2 = sum(Y2[(gname, s)] * sum(cp[s] ** 2 for cp in fam) for s in names)
        c2 = sum(C2[(gname, f)] * g[f] ** 2 for f in ('4', 'L', 'R'))
        out += (y2 - 3 * c2) * (phi[sl] @ grad[sl])
    return out


K16 = 1.0
rs = np.random.default_rng(99); worst = 0.0
for trial in range(3):
    c = rs.normal(size=K); g = {'4': 0.6, 'L': 0.5, 'R': 0.55}
    fam = [{s: rs.normal() * 0.3 for s in names} for _ in range(3)]
    bt = 0.5 * np.einsum('mkl,k,l->m', Gm, c, c)
    for (f1, f2), T in Tm.items():
        bt += 1.5 * g[f1] ** 2 * g[f2] ** 2 * T
    for key, F in Fm.items():
        bt -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
    gam = np.array([sum(Y2[(gn, s)] * sum(cp[s] ** 2 for cp in fam) for s in names)
                    - 3 * sum(C2[(gn, f)] * g[f] ** 2 for f in ('4', 'L', 'R')) for gn in M.B.groups])
    bt += (M.B.deg @ gam) * c
    for _ in range(2):
        phi = rs.normal(size=C.n)
        a = bt @ M.B.val(phi); b = direct_beta(c, g, fam, phi); worst = max(worst, abs(a - b) / abs(b))
print(f'direct beta-functional check (6 points, random c incl. PQ-charged): worst relative difference {worst:.2e}')
print(f'total {time.time() - t0:.0f} s')
