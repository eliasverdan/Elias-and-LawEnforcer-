"""Referee check r4b: the H-UNSTABLE D5 points of case (b) at kappa = 1.000 and 1.005 (saved t_D5 states). With the
referee's own potential: the D5 radial minimum at the rungs, the own H Hessian, its negative eigenvalues and what the
negative modes are (their (10,1,3)/(6,1,1) content and their colour structure), and whether moving along them lowers V.
Usage: python r4b_h_unstable.py > r4b_h_unstable_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
import r_search as RS  # noqa: E402

SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
P6 = np.zeros((80, 80))
for B_ in range(72):
    Hm = RO.HB[B_].reshape(4, 2, 4, 2)
    P6[:72, B_] = RO.q_of(((Hm - Hm.transpose(2, 1, 0, 3))/2).reshape(8, 8))
PH = np.zeros((80, 80))
PH[:72, :72] = np.eye(72)
P10, Pphi = PH - P6, np.eye(80) - PH
QD5 = RO.q_of(RS.unitH(RS.NAMED_H['D5']))
ND5 = np.concatenate([QD5, np.zeros(8)])/np.sqrt(2)
for kap in (1.000, 1.005):
    b = R['T2'][f'{kap:.6f}']['b']
    Z = np.load(SCR/f'bd_lam_tD5_{kap:.6f}.npz')
    yM, yD, _ = RO.couplings_of(Z['Y'])
    t, u = float(Z['t']), Z['m']
    mu = float(np.exp(t))
    L = RO.Own(Z['lam'], yM, yD, Z['g'], t).L
    for c, rg in zip((1.05, 2.0, 4.0), b['rungs']):
        mp = rg['mphi2']
        M2 = mp*(u[0]*P10 + u[1]*P6 + u[2]*Pphi)
        p = RO.Own(None, yM, yD, Z['g'], t, M2=M2, L=L)
        r = RS.radial(p, ND5, mu)
        x = r['s']*ND5
        Hh = p.hess_block(x, list(range(72)))
        e, U = np.linalg.eigh(Hh)
        tol = 1e-8*np.max(np.abs(e))
        neg = np.where(e < -tol)[0]
        log(f'kappa {kap} rung {c} (mphi2 {mp:.4e}): rho {r["s"]/np.sqrt(2):.6e} (stored {rg["radial"]["rho_eq"]:.6e}); '
            f'H eigenvalues below -tol: {len(neg)} (stored H_neg {rg["H_neg"]}), range [{e[neg].min() if len(neg) else 0:+.4e}, '
            f'{e[neg].max() if len(neg) else 0:+.4e}] (stored lowest {rg["H_eig_low"][0]:+.4e}); m10^2 {mp*u[0]:+.3e}, '
            f'm6^2 {mp*u[1]:+.3e}')
        if len(neg):
            V = U[:, neg]
            f10 = float(np.sum((P10[:72, :72] @ V)**2)/len(neg))
            f6 = float(np.sum((P6[:72, :72] @ V)**2)/len(neg))
            # colour structure: weight of the modes on entries with both colour indices in {0,1,2} (quarks), one, none
            wq = wm = wl = 0.0
            for j in range(len(neg)):
                dH = RO.H_of(V[:, j])
                A = np.abs(dH.reshape(4, 2, 4, 2))**2
                tot = A.sum()
                wq += A[:3, :, :3, :].sum()/tot
                wl += A[3, :, 3, :].sum()/tot
                wm += (tot - A[:3, :, :3, :].sum() - A[3, :, 3, :].sum())/tot
            log(f'   negative modes: (10,1,3) share {f10:.4f}, (6,1,1) share {f6:.4f}; weight on (quark, quark) entries '
                f'{wq/len(neg):.4f}, (quark, lepton) {wm/len(neg):.4f}, (lepton, lepton) {wl/len(neg):.4f}')
            # weak structure of the (quark, quark) part: R-up/R-up, mixed, R-dn/R-dn
            wuu = wud = wdd = 0.0
            for j in range(len(neg)):
                A = np.abs(RO.H_of(V[:, j]).reshape(4, 2, 4, 2))**2
                tot = A[:3, :, :3, :].sum()
                wuu += A[:3, 0, :3, 0].sum()/tot
                wdd += A[:3, 1, :3, 1].sum()/tot
                wud += (A[:3, 0, :3, 1].sum() + A[:3, 1, :3, 0].sum())/tot
            log(f'   (quark, quark) part by weak-R slots: up-up {wuu/len(neg):.4f}, up-dn {wud/len(neg):.4f}, dn-dn '
                f'{wdd/len(neg):.4f}')
            # does moving along the lowest mode lower V? (a finite step, then a polish)
            v0 = V[:, 0]
            for eps in (0.05, 0.2, 0.5):
                xe = x + eps*np.linalg.norm(x)*np.concatenate([v0, np.zeros(8)])
                log(f'   step {eps} |x| along the lowest mode: dV = {p(xe)[0] - p(x)[0]:+.4e} (depth {r["V"] - p.V0:+.4e})')
            Vp, xp, nit, gm = RS.polish(p, x + 0.2*np.linalg.norm(x)*np.concatenate([v0, np.zeros(8)]), abs(r['V'] - p.V0),
                                        p.V0)
            cp = RO.classify(xp)
            log(f'   polish from there: depth {Vp - p.V0:+.4e} ({(Vp - p.V0)/abs(r["V"] - p.V0):+.3f} x |D5 depth|), |x| '
                f'{cp["norm"]:.4e}, H sv {cp["H_sv"]}, colour {cp.get("colour_marg")}, phi share {cp["phi_share"]:.2e}')
    del Z, L
log('done')
