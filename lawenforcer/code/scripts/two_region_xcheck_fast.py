"""xcheck: vectorised (batched over contour nodes) version of the exact-resolvent engine, for the smooth-step scans.
Same formulas as two_region_xcheck_engine.Interface / InterfaceInf (unweighted); validated against them in
two_region_xcheck_smoothscan.py before use.  Definitions only.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import pi
from two_region_xcheck_engine import dag, phi_smooth, EPS_SS
from two_region_xcheck_blocks import psi_smooth

def _Kmat(U, k):
    # U: (n,n), k: (Nz, n) -> (Nz, n, n) = U diag(k) U^dag
    return np.einsum('ij,zj,kj->zik', U, k, U.conj())

def T_step_batch(Din, Dout, zs):
    Din = np.asarray(Din, complex); Dout = np.asarray(Dout, complex)
    wm, Um = np.linalg.eigh(Din @ Din); wp, Up = np.linalg.eigh(Dout @ Dout)
    wm = np.clip(wm, 0, None); wp = np.clip(wp, 0, None)
    Delta = Dout - Din
    km = np.sqrt(wm[None, :] - zs[:, None] + 0j); kp = np.sqrt(wp[None, :] - zs[:, None] + 0j)
    Km = _Kmat(Um, km); Kp = _Kmat(Up, kp)
    A = _Kmat(Um, 0.5/km) + _Kmat(Up, 0.5/kp)
    out = np.zeros(len(zs), complex)
    for s in (+1, -1):
        Wm = Kp + Km + s*Delta[None, :, :]
        X = np.linalg.solve(Wm, A)
        out += np.trace(X, axis1=1, axis2=2)
    out -= 2*(np.sum(0.25/kp**2, axis=1) + np.sum(0.25/km**2, axis=1))
    return out

def T_inf_batch(Din, P, zs, tol=1e-9):
    Din = np.asarray(Din, complex); P = np.asarray(P, complex)
    e, U = np.linalg.eigh(P)
    rg = np.abs(e) > tol
    Ur = U[:, rg]; sg = np.sign(e[rg])
    D = dag(Ur) @ Din @ Ur
    w, V = np.linalg.eigh(D @ D); w = np.clip(w, 0, None)
    k = np.sqrt(w[None, :] - zs[:, None] + 0j)
    K = _Kmat(V, k); inv2 = _Kmat(V, 0.5/k)
    out = -0.5*np.sum(1.0/k**2, axis=1)
    for s in (+1, -1):
        ii = np.where(sg == s)[0]
        if len(ii) == 0:
            continue
        B = (K + s*D[None, :, :])[:, ii][:, :, ii]
        X = np.linalg.solve(B, inv2[:, ii][:, :, ii])
        out += np.trace(X, axis1=1, axis2=2)
    return out

class StripNodes:
    """clockwise strip contour in y (same geometry as engine.strip_contour); caches Phi_f and Psi_f at the nodes."""
    def __init__(self, h=0.15, c=0.5, S=6.0, panel=0.05, ng=16):
        xg, wg = np.polynomial.legendre.leggauss(ng)
        ys, ws = [], []
        for y0, y1 in ((S - 1j*h, -c - 1j*h), (-c - 1j*h, -c + 1j*h), (-c + 1j*h, S + 1j*h)):
            L = abs(y1 - y0); npan = max(1, int(np.ceil(L/panel)))
            for p in range(npan):
                a = y0 + (y1 - y0)*p/npan; b = y0 + (y1 - y0)*(p + 1)/npan
                ys.extend(0.5*(a + b) + 0.5*(b - a)*xg); ws.extend(wg*0.5*(b - a))
        self.y = np.array(ys); self.w = np.array(ws)
        self.phi = np.array([phi_smooth(y) for y in self.y])
        self.psi = np.array([psi_smooth(y) for y in self.y])

    def integrate(self, Tfun, t, which='phi'):
        g = self.phi if which == 'phi' else self.psi
        Tv = Tfun(self.y/t)
        return (np.sum(Tv*g*self.w)/t/(2j*pi)).real

def heat_batch(Tfun, t, b=1.0, nb=10, tail=40.0):
    beta = b/np.sqrt(t); U = np.sqrt((tail + b*b)/t); hu = beta/nb
    us = np.arange(-U, U + hu/2, hu)
    z = -beta*beta + us*us + 2j*beta*us; dz = 2*us + 2j*beta
    return (np.sum(Tfun(z)*np.exp(-t*z)*dz)*hu/(2j*pi)).real
