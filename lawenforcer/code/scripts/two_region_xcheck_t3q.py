"""xcheck: T3 (wall gauge kinetic matrix) with the galerkin agent's smooth step f = Q(4, 4x), for comparison with
the Fermi step used by xcheck/modes.  Tangential F^2 weight Psi_Q = Phi_Q'' = e^{-4y} (p'' - 8 p' + 16 p)(y),
Phi_Q = e^{-4y} p(y) (closed form in two_region_xcheck_c4q.py).  Same Q-matrix machinery as two_region_xcheck_phys2.py.
Run:  python two_region_xcheck_t3q.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import gamma, comb, pi
import two_region_xcheck_phys2 as p2
from two_region_xcheck_blocks import *

C = [1.0, 4.0, 8.0, 32.0/3.0]
pc = np.zeros(4)
for k, ck in enumerate(C):
    for j in range(k + 1):
        pc[k - j] += ck*comb(k, j)*gamma(j + 1.5)/(4.0**(j + 1.5)*gamma(1.5))   # coefficient of y^(k-j)
P = np.polynomial.Polynomial(pc)
PSI = P.deriv(2) - 8*P.deriv(1) + 16*P

def psiQ(y):
    return np.exp(-4*y)*PSI(y)

def parab(obj, t, g, b=0.5, nb=12, tail=45.0):
    beta = b/np.sqrt(t); U = np.sqrt((tail/4 + b*b)/t); hu = beta/nb
    acc = 0
    for u in np.arange(-U, U + hu/2, hu):
        z = -beta*beta + u*u + 2j*beta*u
        acc = acc + obj.T(z)*g(t*z)*(2*u + 2j*beta)
    return (acc*hu/(2j*pi)).real

if __name__ == "__main__":
    print("Psi_Q(y) on [0, 2]:", np.round([psiQ(y) for y in np.linspace(0, 2, 9)], 5), " (monotone decreasing? ",
          bool(np.all(np.diff([psiQ(y) for y in np.linspace(0, 3, 301)]) < 0)), ")")
    print("Gamma-even bag F^2 weight per active pair Psi_Q(0) - Psi_Q(lam^2):", {lam: round(float(psiQ(0) - psiQ(lam*lam)), 6) for lam in (0.3, 0.5, 1.0, 1.5)})
    names = [g[0] for g in p2.GENS]
    for cn, H in (("rank one nu_R", np.outer(e8(6), e8(6))), ("cone delta=0.25", composite(cone_delta(0.25)))):
        Din = DE(np.zeros((2, 2)), H)
        for Pn in ('P_b', 'P_a', 'P_c'):
            for var, M in (('O1', 10.0), ('O2', 10.0), ('--', np.inf)):
                for t in (0.3, 1.0, 3.0):
                    if np.isinf(M):
                        obj = p2.FastInterfaceInf(Din, P32[Pn], p2.WEIGHTS); Ds = [Din, P32[Pn]]
                    else:
                        Dout = Din + M*P32[Pn] if var == 'O1' else M*P32[Pn]
                        obj = p2.FastInterface(Din, Dout, p2.WEIGHTS); Ds = [Din, Dout]
                    v = parab(obj, t, psiQ)
                    Q = np.zeros((p2.NG, p2.NG))
                    for q, (a, b) in enumerate(p2.PAIRS):
                        Q[a, b] = Q[b, a] = v[q + 1]
                    k, eall, eu, eb, d, jd = p2.analyse(Q, Ds)
                    print(f"  {cn:16s} {Pn} {var} M={M:>5} t={t}: Q(4,4x) F^2 weight: I_Psi={v[0]: .6f} min eig all {eall.min(): .5f} "
                          f"unbroken {eu.min(): .5f} broken {eb.min(): .5f}  -> {'Q >= 0' if eall.min() > -1e-10 else 'NEGATIVE'}")
