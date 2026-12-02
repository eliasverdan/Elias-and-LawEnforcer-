"""Referee r4d: the pure bidoublet quartic at T2's crossing (from r4c's saved phi^4 block): min over the phi 8-sphere of
R_phi = V4(phi)/|phi|^4, from 300 random starts (L-BFGS-B), at kappa_ref; and the doublet direction's value d along the
negative-portal eigenvector of K_phi(QD5).
Usage: python r4d_t2_pure_phi.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import gw_deps  # noqa: F401
import numpy as np
from scipy.optimize import minimize
import gw_common as GC
import e2e_common as EC

REF = pathlib.Path(str(_REPO / "scratch/gw_referee"))
for kap in (1.07,):
    LPP = np.load(REF/f'T2ref_{kap:.6f}_LPP.npy')
    LP = np.load(REF/f'T2ref_{kap:.6f}_LP.npy')

    def Rg(x):
        xx = np.kron(x, x)
        Lx = LPP @ xx
        V = float(xx @ Lx)/24
        g = Lx.reshape(8, 8) @ x/6
        n2 = float(x @ x)
        return V/n2**2, g/n2**2 - 4*V*x/n2**3
    rng = np.random.default_rng(44)
    best = min(Rg(minimize(Rg, rng.normal(size=8), jac=True, method='L-BFGS-B',
                           options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14)).x)[0] for _ in range(300))
    K = (LP @ np.kron(EC.QD5, EC.QD5)).reshape(8, 8)/2
    w, U = np.linalg.eigh(K)
    ds = [Rg(U[:, i])[0] for i in range(8)]
    print(f'kappa {kap} T2 at t_D5: min R_phi over the phi 8-sphere {best:+.5e}; K_phi(QD5) eigenvalues {np.round(w, 5).tolist()}; '
          f'R_phi along its eigenvectors {np.round(ds, 5).tolist()}')
    k, d = w[0], ds[0]
    print(f'  (D5, doublet) plane: Q rho^4 + (k/2) rho^2 phi^2 + d phi^4 is negative iff Q < k^2/(16 d) = {k*k/(16*d) if d > 0 else float("nan"):.4e} '
          f'(d > 0) -- compare Q_D5(0) = {4*0.036511424904750005:.4f}')
