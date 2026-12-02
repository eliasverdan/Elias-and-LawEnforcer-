"""xcheck validation, part 2 (V4-V7).  two_region_xcheck_validate.py run1 stopped at V4 on a print-format bug
(the log-det route returns a length-1 array); this file re-runs V4-V7 with that print fixed, importing the same
finite-difference brute force from two_region_xcheck_validate.py.  Run:  python two_region_xcheck_validate2.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from two_region_xcheck_engine import *
from two_region_xcheck_validate import fd_interface, nu_block, rel, TS

if __name__ == "__main__":
    np.set_printoptions(linewidth=160)
    print("=" * 110)
    print("V4. NON-commuting matrix formula vs brute force (FD, Richardson h = 0.01/0.005, L = 8; weighted: h = 0.02/0.01, L = 6)")
    cases = [("nu(0,1) -> nu(3,1)   [O1-type, bidoublet]", nu_block(0, 1.0), nu_block(3.0, 1.0)),
             ("nu(0,1) -> nu(3,0)   [O2-type, bidoublet]", nu_block(0, 1.0), nu_block(3.0, 0.0)),
             ("nu(0.8,0.4) -> nu(-0.5,2.0)", nu_block(0.8, 0.4), nu_block(-0.5, 2.0))]
    rng = np.random.default_rng(7)
    A1 = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); A2 = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
    cases.append(("random complex Hermitian 4x4 (seed 7)", 0.5*(A1 + dag(A1))*0.6, 0.5*(A2 + dag(A2))*0.9))
    worst = 0.0
    for nm, Din, Dout in cases:
        print(f"  {nm}: ||[D_in, D_out]|| = {np.linalg.norm(Din @ Dout - Dout @ Din):.3f}")
        f1 = fd_interface(Din, Dout, 8.0, 0.01, TS); f2 = fd_interface(Din, Dout, 8.0, 0.005, TS); fr = (4*f2 - f1)/3
        obj = Interface(Din, Dout)
        for k, t in enumerate(TS):
            a = heat_parabola(obj, t)[0][0]; b = heat_parabola(obj, t, 0.6, 16, fun='T1_logdet')[0][0]
            worst = max(worst, rel(fr[k], a))
            print(f"     t={t}: contour {a: .10f}  (log-det route {b: .10f})   FD {fr[k]: .9f}   rel {rel(fr[k], a):.1e}")
    Om = np.diag([1.0, 0.5, 0.2, 0.1]).astype(complex); Om[0, 1] = Om[1, 0] = 0.3
    for nm, Din, Dout in cases[:2]:
        f1 = fd_interface(Din, Dout, 6.0, 0.02, (0.3, 1.0), Omega=Om); f2 = fd_interface(Din, Dout, 6.0, 0.01, (0.3, 1.0), Omega=Om)
        fr = (4*f2 - f1)/3
        obj = Interface(Din, Dout, weights=[np.eye(4, dtype=complex), Om])
        for k, t in enumerate((0.3, 1.0)):
            a = heat_parabola(obj, t)[0]
            worst = max(worst, rel(fr[k], a[1]))
            print(f"  weighted Omega (non-diagonal), {nm}: t={t}: contour {a[1]: .10f}   FD {fr[k]: .9f}   rel {rel(fr[k], a[1]):.1e}")
    print(f"  V4 worst relative deviation engine vs brute force: {worst:.1e}")

    print("=" * 110)
    print("V5. M -> infinity convergence of the physical outside (32x32), heat kernel t = 1")
    for nm, H in (("rank one nu_R", np.outer(e8(6), e8(6))), ("cone delta=0.25", composite(cone_delta(0.25))),
                  ("spread 1/sqrt8", np.eye(8)/np.sqrt(8))):
        Din = DE(np.zeros((2, 2)), H)
        for Pn, P in (("P_a", P_A), ("P_b", P_B), ("P_c", P_C)):
            for var in ("O1", "O2"):
                vals = []
                for M in (10, 30, 100, 300, 1000, 10000):
                    Dout = Din + M*P if var == "O1" else M*P
                    vals.append(heat_parabola(Interface(Din, Dout), 1.0)[0][0])
                vinf = heat_parabola(InterfaceInf(Din, P), 1.0)[0][0]
                print(f"  {nm:16s} {Pn} {var}: M=10,30,1e2,3e2,1e3,1e4: {np.round(vals, 6)}   M=inf {vinf: .8f}   "
                      f"M*(I_M - I_inf) at M=1e3, 1e4: {1e3*(vals[-2] - vinf): .4f} {1e4*(vals[-1] - vinf): .4f}")

    print("=" * 110)
    print("V6. contour resolutions on a 32x32 non-commuting case (cone delta=0.2, P_b, O1, M = 10)")
    Din = DE(np.zeros((2, 2)), composite(cone_delta(0.2)))
    obj = Interface(Din, Din + 10*P_B)
    for t in TS:
        a = heat_parabola(obj, t, 1.0, 10)[0][0]; b = heat_parabola(obj, t, 0.6, 20)[0][0]
        c = strip_contour(obj, t, phi_heat, h=0.15, c=0.5, S=45.0, panel=0.05)[0][0]
        print(f"  t={t}: parabola(b=1,nb=10) {a:.13f}  parabola(b=0.6,nb=20) {b:.13f}  strip {c:.13f}  spread {max(a, b, c) - min(a, b, c):.1e}")

    print("=" * 110)
    print("V7. smooth-step cutoff f = 1/(1+e^{(x-1)/0.1}):  Phi_f vs polylog; strip contour vs FD sum of Phi_f(t E_n)")
    import mpmath as mpm
    mpm.mp.dps = 25
    for y in (0.0, 0.5 + 0.15j, -0.5 + 0.1j, 0.9999 + 0.15j, 2.0 - 0.15j):
        ref = complex(-mpm.mpf('0.1')**1.5*mpm.polylog(1.5, -mpm.e**((1 - mpm.mpc(y))/mpm.mpf('0.1'))))
        print(f"  Phi_f({y}) = {phi_smooth(y):.14f}   polylog {ref:.14f}   |diff| {abs(phi_smooth(y) - ref):.1e}")
    sys.path.insert(0, str(_REPO / "code/scripts"))
    from two_region_xcheck_blocks import psi_smooth
    for y in (0.0, 0.5 + 0.15j, -0.5 + 0.1j, 0.9999 + 0.15j, 2.0 - 0.15j):
        ref = complex(-mpm.mpf('0.1')**-0.5*mpm.polylog(0.5, -mpm.e**((1 - mpm.mpc(y))/mpm.mpf('0.1'))))
        print(f"  Psi_f = Phi_f''({y}) = {psi_smooth(y):.12f}   polylog -eps^-1/2 Li_1/2 {ref:.12f}   |diff| {abs(psi_smooth(y) - ref):.1e}")
    phi_real = lambda t, e: np.array([phi_smooth(t*x).real for x in e])
    for nm, Din, Dout in (("scalar m1=1 -> m2=-1", np.array([[0, 1.0], [1.0, 0]], complex), np.array([[0, -1.0], [-1.0, 0]], complex)),
                          ("scalar m1=0 -> m2=2", np.array([[0, 0.0], [0.0, 0]], complex), np.array([[0, 2.0], [2.0, 0]], complex)),
                          cases[0]):
        obj = Interface(Din, Dout)
        f1 = fd_interface(Din, Dout, 8.0, 0.01, TS, g=phi_real); f2 = fd_interface(Din, Dout, 8.0, 0.005, TS, g=phi_real)
        fr = (4*f2 - f1)/3
        for k, t in enumerate(TS):
            a = strip_contour(obj, t, phi_smooth, h=0.15, panel=0.05)[0][0]
            b = strip_contour(obj, t, phi_smooth, h=0.10, panel=0.025, ng=20)[0][0]
            print(f"  {nm:40s} t={t}: strip(h=.15) {a: .11f}  strip(h=.10) {b: .11f}  FD {fr[k]: .9f}  rel {rel(fr[k], a):.1e}")
