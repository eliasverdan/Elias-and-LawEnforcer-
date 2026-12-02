"""xcheck: independent check of the weighted (T3) interface traces, including the smooth-step F^2 weight
Psi_f = Phi_f'' (which is positive but not completely monotone).  4x4 per-mode block of P_b (pL, pR, aL, aR):
D_in = nu(0, sigma), O1: D_out = nu(M, sigma), O2: nu(M, 0).  Weights: Omega_R = diag(0,1,0,1) (R states),
Omega_L = diag(1,0,1,0) (L states).  Methods: (i) strip contour h = 0.15, (ii) strip h = 0.10 finer panels,
(iii) finite-difference brute force with eigenvectors (L = 6, Richardson h = 0.02/0.01), and the M = inf bag formula.
Run:  python two_region_xcheck_t3check.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from two_region_xcheck_blocks import *
from two_region_xcheck_validate import fd_eigs

def fd_multi(Din, Dout, L, h, t, Omegas, gs):
    """interface part of Tr[Omega g(t H)] for all (Omega, g), eigen-decompositions computed once."""
    Vm = Din @ Din; Vp = Dout @ Dout; Dl = Dout - Din; n = Din.shape[0]
    out = np.zeros((len(Omegas), len(gs)))
    for s in (+1, -1):
        for (Vl, Vr, G, c) in ((Vm, Vp, s*Dl, 1.0), (Vm, Vm, 0*Dl, -0.5), (Vp, Vp, 0*Dl, -0.5)):
            e, v = fd_eigs(Vl, Vr, G, L, h, vectors=True)
            N = len(e)//n
            vr = v.reshape(N, n, -1)
            gv = [g(t, e) for g in gs]
            for i, O in enumerate(Omegas):
                wts = np.real(np.einsum('jan,ab,jbn->n', vr.conj(), O, vr))
                for k in range(len(gs)):
                    out[i, k] += c*np.sum(wts*gv[k])
    return out

if __name__ == "__main__":
    OmR = np.diag([0, 1.0, 0, 1.0]).astype(complex); OmL = np.diag([1.0, 0, 1.0, 0]).astype(complex)
    W = [np.eye(4, dtype=complex), OmR, OmL]
    t = 1.0
    psi_real = lambda tt, e: np.array([psi_smooth(tt*x).real for x in e])
    phi_real = lambda tt, e: np.array([phi_smooth(tt*x).real for x in e])
    heat = lambda tt, e: np.exp(-tt*e)
    for sigma in (1.0, 0.5):
        for var, M in (('O1', 10.0), ('O2', 10.0)):
            Din = nu(0, sigma); Dout = Din + M*PBLK['P_b'] if var == 'O1' else M*PBLK['P_b']
            obj = Interface(Din, Dout, weights=W)
            f1 = fd_multi(Din, Dout, 6.0, 0.02, t, [OmR, OmL], [psi_real, phi_real, heat])
            f2 = fd_multi(Din, Dout, 6.0, 0.01, t, [OmR, OmL], [psi_real, phi_real, heat])
            fr = (4*f2 - f1)/3
            for k, (nm, fn) in enumerate((('Psi_f (F^2 weight)', psi_smooth), ('Phi_f (potential)', phi_smooth))):
                a = strip_contour(obj, t, fn, h=0.15, panel=0.05)[0]
                b = strip_contour(obj, t, fn, h=0.10, panel=0.025, ng=20)[0]
                print(f"  sigma={sigma} {var} M={M} {nm:18s}: R-weighted contour {a[1]: .8f} | fine {b[1]: .8f} | FD {fr[0, k]: .7f};"
                      f"   L-weighted contour {a[2]: .8f} | fine {b[2]: .8f} | FD {fr[1, k]: .7f}")
            ah = heat_parabola(obj, t)[0]
            print(f"  sigma={sigma} {var} M={M} heat kernel       : R-weighted contour {ah[1]: .8f} | FD {fr[0, 2]: .7f};   "
                  f"L-weighted contour {ah[2]: .8f} | FD {fr[1, 2]: .7f}")
        objI = InterfaceInf(nu(0, sigma), PBLK['P_b'], weights=W)
        a = strip_contour(objI, t, psi_smooth, h=0.15, panel=0.05)[0]; b = strip_contour(objI, t, psi_smooth, h=0.10, panel=0.025, ng=20)[0]
        h = heat_parabola(objI, t)[0]
        print(f"  sigma={sigma} M=inf: Psi_f R-weighted {a[1]: .8f} (fine {b[1]: .8f}), L-weighted {a[2]: .8f} (fine {b[2]: .8f});"
              f"  heat R {h[1]: .8f}  L {h[2]: .8f}")
