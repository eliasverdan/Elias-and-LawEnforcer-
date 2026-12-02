"""xcheck: C4 cross-check against the galerkin agent's smooth step f(x) = Q(4, 4x) = e^{-4x}(1 + 4x + 8x^2 + 32x^3/3)
(the galerkin report states this cutoff; the modes agent and this agent use the Fermi step 1/(1+e^{(x-1)/0.1})).
Phi_Q(y) = Gamma(3/2)^-1 Int_0^inf u^(1/2) f(u + y) du is entire:  e^{-4y} sum_k c_k sum_j C(k,j) y^{k-j} Gamma(j+3/2)/(4^{j+3/2} Gamma(3/2)).
Integrated on the same clockwise parabola as the heat kernel (all singularities of T on Im u = -beta).
Also prints heat-kernel values on the galerkin delta grid delta_k = sin^2(k pi/16)/4 for direct comparison.
Run:  python two_region_xcheck_c4q.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import gamma, comb, pi
from two_region_xcheck_fast import T_step_batch, T_inf_batch, heat_batch
from two_region_xcheck_engine import *

C = [1.0, 4.0, 8.0, 32.0/3.0]
def phiQ(y):
    tot = 0.0
    for k, ck in enumerate(C):
        for j in range(k + 1):
            tot = tot + ck*comb(k, j)*y**(k - j)*gamma(j + 1.5)/(4.0**(j + 1.5)*gamma(1.5))
    return np.exp(-4*y)*tot

def q_batch(Tfun, t, b=0.5, nb=12, tail=45.0):
    beta = b/np.sqrt(t); U = np.sqrt((tail/4 + b*b)/t); hu = beta/nb
    us = np.arange(-U, U + hu/2, hu)
    z = -beta*beta + us*us + 2j*beta*us; dz = 2*us + 2j*beta
    return (np.sum(Tfun(z)*phiQ(t*z)*dz)*hu/(2j*pi)).real

def val(H, P, var, M, t, cut, res=0):
    Din = DE(np.zeros((2, 2)), H)
    if np.isinf(M):
        Tf = lambda z: T_inf_batch(Din, P, z)
    else:
        Dout = Din + M*P if var == 'O1' else M*P
        Tf = lambda z: T_step_batch(Din, Dout, z)
    if cut == 'heat':
        return heat_batch(Tf, t) if res == 0 else heat_batch(Tf, t, 0.6, 20)
    return q_batch(Tf, t) if res == 0 else q_batch(Tf, t, 0.35, 20)

if __name__ == "__main__":
    print("check: Phi_Q(0) closed form vs quadrature")
    from scipy.integrate import quad
    f = lambda x: np.exp(-4*x)*(1 + 4*x + 8*x*x + 32*x**3/3)
    for y in (0.0, 0.7):
        q = quad(lambda u: u**0.5*f(u + y), 0, np.inf)[0]/gamma(1.5)
        print(f"  y={y}: closed {phiQ(y):.14f}  quad {q:.14f}")
    s2 = 1/np.sqrt(2)
    t = 1.0
    rows = [("(a) cone rank one | P_a | O1 M=10", composite(cone_X(1, 0)), P_A, 'O1', 10.0, "0.164684"),
            ("(b) cone x=y | P_a | O1 M=10", composite(cone_X(s2, s2)), P_A, 'O1', 10.0, "0.164684+0.04163 = 0.206314"),
            ("(c) (e6+e1)/sqrt2 sq | P_b | O2 M=10", np.outer((e8(6) + e8(1))*s2, (e8(6) + e8(1))*s2), P_B, 'O2', 10.0, "0.860041 (rank-one P_b O2)"),
            ("(d) cone delta=0 | P_b | O1 M=10", composite(cone_delta(0.0)), P_B, 'O1', 10.0, "0.830095"),
            ("(d) cone delta=0.25 | P_b | O1 M=10", composite(cone_delta(0.25)), P_B, 'O1', 10.0, "0.830095+0.17906 = 1.009155"),
            ("P_a M=inf rank one", composite(cone_delta(0.0)), P_A, '--', np.inf, "-0.086695"),
            ("P_b M=inf rank one", composite(cone_delta(0.0)), P_B, '--', np.inf, "0.295143"),
            ("P_c O1 M=10 rank one", composite(cone_delta(0.0)), P_C, 'O1', 10.0, "0.697344"),
            ("P_c O2 M=10 rank one", composite(cone_delta(0.0)), P_C, 'O2', 10.0, "0.708737"),
            ("P_c M=inf rank one", composite(cone_delta(0.0)), P_C, '--', np.inf, "0.076978")]
    print("\nC4 with the galerkin smooth step Q(4,4x), t = 1 (xcheck value, second resolution, galerkin printed value)")
    for nm, H, P, var, M, gal in rows:
        a = val(H, P, var, M, t, 'Q'); b = val(H, P, var, M, t, 'Q', 1)
        print(f"  {nm:40s}: I_Q = {a:.10f}  (res2 {b:.10f})   galerkin: {gal}")
    print("\nheat kernel and Q(4,4x) on the galerkin delta grid delta_k = sin^2(k pi/16)/4, P_b O1 M=10, t = 1: I(delta) - I(0)")
    for cut in ('heat', 'Q'):
        base = val(composite(cone_delta(0.0)), P_B, 'O1', 10.0, t, cut)
        diffs = [val(composite(cone_delta(np.sin(k*np.pi/16)**2/4)), P_B, 'O1', 10.0, t, cut) - base for k in range(1, 9)]
        print(f"  {cut:4s}: I(0) = {base:.8f};  diffs = {' '.join(f'{d:+.5f}' for d in diffs)}")
    print("  galerkin heat: W(0)=+1.147271 | +0.00641 +0.02408 +0.04901 +0.07616 +0.10102 +0.12041 +0.13255 +0.13666")
    print("  galerkin sstep: W(0)=+0.830095 | +0.00849 +0.03213 +0.06590 +0.10280 +0.13589 +0.16034 +0.17453 +0.17906")
