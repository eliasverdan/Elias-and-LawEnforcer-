"""Referee check 4: the linearised minimum tolerance (minimised over ALL directions through the face normals, r2_linear)
at every ladder point and at V, with the competitor set Y of r2_linear_W.npz. Also the quartic on the B1 trajectory at
the exit (lambda(x_D5) = V_c(x) on any direction of the neutral part, here the mean over the random library times 4).
Usage: python r2_ladder.py -> r2_ladder.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, RH
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(certs=False); b = R.b; u = R.u; K = u.K
z = np.load(RH / 'r2_linear_W.npz', allow_pickle=True); YX, YI, fam = z['YX'], z['YI'], z['fam']
nP = np.linalg.norm(YX[:, 120:128], axis=1)
basis = np.array(b.basis); out = {}
A0 = 272.0 / (16 * math.pi ** 2)
print('set lamN | x_D5 | 4<V> at exit / analytic lambda(x_D5) of the pure scalar flow | linearised eps_min: vacuum faces (kind) | NO-EXIT face | min | lamN x min')
for name in ('L0.1', 'L0.3', 'W', 'L3', 'L30', 'L1e4', 'V'):
    lamN, fm, pat = SETS[name]
    def probe(a):
        sol, L = R.flow(lamN * (b.cN + b.nNM * (a @ basis)), fm, pat); return sol, R.xD5(sol)
    sol0, xD0 = probe(np.zeros(20)); c999 = sol0.sol(0.999 * xD0); sc = np.abs(u.LibI @ c999).mean()
    lam_exit = 4 * float((u.LibI[11:] @ sol0.sol(xD0)).mean()); lam_an = lamN / (1 + A0 * lamN * xD0)
    G0 = YI @ c999 / sc
    h = 0.05 * {'L0.1': 2.4e-2, 'L0.3': 1e-2, 'W': 3.2e-3, 'L3': 1e-3, 'L30': 1.3e-4, 'L1e4': 5.6e-7, 'V': 3.2e-3}[name]
    CD = np.zeros((20, K)); XD = np.zeros(20); nl = 0.0
    for i in range(20):
        a = np.zeros(20); a[i] = h
        sp_, xp = probe(a); sm_, xm = probe(-a)
        cp = sp_.sol(0.999 * xp); cm = sm_.sol(0.999 * xm)
        CD[i] = (cp - cm) / (2 * h); XD[i] = (xp - xm) / (2 * h)
        nl = max(nl, np.abs(cp + cm - 2 * c999).max() / np.abs(cp - cm).max())
    g = YI @ CD.T / sc; gn = np.linalg.norm(g, axis=1); elin = G0 / gn; elin[:2] = np.inf
    j = int(np.argmin(elin)); ne = (R.L - xD0) / np.linalg.norm(XD); mn = min(elin[j], ne)
    j2 = int(np.argmin(np.where(nP < 0.9, elin, np.inf)))
    # growth of the relative departure, measured: |dc(0.999 xD5)/da| relative to the start, in M, per unstable direction
    grow = []
    for i in range(18):
        d0 = lamN * b.nNM * basis[i]; d1 = CD[i]
        grow.append(math.sqrt(d1 @ b.M @ d1) / math.sqrt(d0 @ b.M @ d0))
    out[name] = dict(lamN=lamN, xD5=float(xD0), lam_exit=lam_exit, lam_analytic=lam_an, lin_min_vacuum=float(elin[j]), kind=f'{fam[j]} |P| {nP[j]:.2f}',
                     lin_min_nonphi=float(elin[j2]), lin_noexit=float(ne), lin_min=float(mn), nonlin_at_h=float(nl), G0_phi=float(G0[j]),
                     abs_growth_median=float(np.median(grow)), normal=[float(x) for x in (-g[j] / gn[j])])
    print(f'{name:5s} {lamN:7g} | {xD0:.4f} | {lam_exit:.5f} / {lam_an:.5f} | {elin[j]:.4e} ({fam[j]} |P| {nP[j]:.2f}; non-bidoublet {elin[j2]:.3e}) | {ne:.4e} | {mn:.4e} | {lamN * mn:.4e} '
          f'| G0 of the face {G0[j]:.3f}; absolute growth of a departure to the exit (median over e1..e18, M-norm) {np.median(grow):.4f}; linearised (lam_exit/lamN)^(24/272) = {(lam_an / lamN) ** (24 / 272):.4f}; second/first difference {nl:.3f}', flush=True)
lad = ['L0.1', 'L0.3', 'W', 'L3', 'L30', 'L1e4']
x = np.log([out[s]['lamN'] for s in lad])
for key in ('lin_min_vacuum', 'lin_noexit', 'lin_min'):
    y = np.log([out[s][key] for s in lad])
    print(f'{key}: endpoint slope {(y[-1] - y[0]) / (x[-1] - x[0]):.4f}; least squares {np.polyfit(x, y, 1)[0]:.4f}; lamN x value from {math.exp(y[0]) * 0.1:.3e} to {math.exp(y[-1]) * 1e4:.3e} (ratio {math.exp(y[-1] - y[0]) * 1e5:.2f})')
json.dump(out, open(RH / 'r2_ladder.json', 'w'))
