"""xcheck: independent check of the WEIGHTED interface trace (used for T3) by the eps-derivative (Duhamel) route.
For a constant finite weight Omega:  Tr_int[Omega g(tH)] = (1/t) d/d(eps) Tr_int[G(t(H + eps Omega))] with G' = g, and for the
heat kernel simply  Tr_int[Omega e^{-tH}] = -(1/t) d/d(eps) Tr_int e^{-t(H + eps Omega)} at eps = 0,
where H + eps Omega = -d^2 + (V_- + eps Omega) theta(-x) + (V_+ + eps Omega) theta(x) + s Delta delta(x).
The unweighted closed-form trace (validated against finite differences to 1e-7) is re-implemented here for general
V_-, V_+, Delta (it never uses V = D^2), and differentiated by a 4-point central difference.
This is a different route from the Sylvester/Y-matrix formula of the engine (Interface.T with weights).
Run:  python two_region_xcheck_wcheck.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import pi
from two_region_xcheck_fast import _Kmat, heat_batch
from two_region_xcheck_blocks import *

def T_V_batch(Vm, Vp, Delta, zs):
    wm, Um = np.linalg.eigh(Vm); wp, Up = np.linalg.eigh(Vp)
    km = np.sqrt(wm[None, :] - zs[:, None] + 0j); kp = np.sqrt(wp[None, :] - zs[:, None] + 0j)
    Km = _Kmat(Um, km); Kp = _Kmat(Up, kp)
    A = _Kmat(Um, 0.5/km) + _Kmat(Up, 0.5/kp)
    out = np.zeros(len(zs), complex)
    for s in (+1, -1):
        X = np.linalg.solve(Kp + Km + s*Delta[None, :, :], A)
        out += np.trace(X, axis1=1, axis2=2)
    out -= 2*(np.sum(0.25/kp**2, axis=1) + np.sum(0.25/km**2, axis=1))
    return out

def weighted_by_eps(Din, Dout, Om, t, e=1e-4):
    Vm = Din @ Din; Vp = Dout @ Dout; Dl = Dout - Din
    I = lambda eps: heat_batch(lambda z: T_V_batch(Vm + eps*Om, Vp + eps*Om, Dl, z), t, 0.6, 20)
    d = (-I(2*e) + 8*I(e) - 8*I(-e) + I(-2*e))/(12*e)
    return -d/t

if __name__ == "__main__":
    OmR = np.diag([0, 1.0, 0, 1.0]).astype(complex); OmL = np.diag([1.0, 0, 1.0, 0]).astype(complex)
    OmX = np.array([[1.0, 0.3, 0, 0], [0.3, 0.5, 0, 0], [0, 0, 0.2, 0], [0, 0, 0, 0.1]], complex)
    t = 1.0
    print("4x4 blocks, heat kernel t = 1: weighted trace by the engine (Sylvester) vs the eps-derivative route")
    for nm, Din, Dout in (("P_b block O1 M=10 sigma=1", nu(0, 1.0), nu(10.0, 1.0)), ("P_b block O2 M=10 sigma=1", nu(0, 1.0), nu(10.0, 0)),
                          ("P_b block O1 M=3 sigma=0.5", nu(0, 0.5), nu(3.0, 0.5)), ("nu(0,1) -> nu(3,1)", nu(0, 1.0), nu(3.0, 1.0))):
        obj = Interface(Din, Dout, weights=[OmR, OmL, OmX])
        a = heat_parabola(obj, t, 0.6, 20)[0]
        b = [weighted_by_eps(Din, Dout, O, t) for O in (OmR, OmL, OmX)]
        print(f"  {nm:28s}: engine R {a[0]: .10f} L {a[1]: .10f} X {a[2]: .10f} | eps-route R {b[0]: .10f} L {b[1]: .10f} X {b[2]: .10f}")
    print("\n32x32: one Q-matrix entry, (B-L)^2 weight, nu_R nu_R, P_a O1 M = 10, t = 1")
    import two_region_xcheck_phys2 as p2
    names = [g[0] for g in p2.GENS]
    T = p2.GENS[names.index('su4_D3')][1]; Om = T @ T
    Din = DE(np.zeros((2, 2)), np.outer(e8(6), e8(6))); Dout = Din + 10*P_A
    a = heat_parabola(Interface(Din, Dout, weights=[Om]), t)[0][0]
    b = weighted_by_eps(Din, Dout, Om, t)
    print(f"  engine {a: .10f}   eps-route {b: .10f}")
    T = p2.GENS[names.index('R1')][1]; Om = T @ T
    Din = DE(np.zeros((2, 2)), composite(cone_delta(0.25))); Dout = Din + 10*P_B
    a = heat_parabola(Interface(Din, Dout, weights=[Om]), t)[0][0]
    b = weighted_by_eps(Din, Dout, Om, t)
    print(f"  (R1)^2 weight, cone delta=0.25, P_b O1 M=10: engine {a: .10f}   eps-route {b: .10f}")
