"""Referee LGV: upper window edge from D5 -> mirror hops when H falls (E-model of PIX) instead of constant H_*.
ln(expected hops in our region) = ln int_0^{N_C} dN rate(N) e^{3 (N_C - N)}, rate per e-fold = 2 (lam+/2pi) sqrt(...)/H e^-B,
B(N) = 8 pi^2 dV_hop / (3 H(N)^4); Langer log-prefactor held at LGV's value near the edge (+4.24, H-dependence ignored)."""
import math
import numpy as np
from scipy.optimize import brentq
import importlib.util, pathlib, sys, io, contextlib
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'ref_hdrift.py').read_text()
ns = {}
exec(src.split("NSTAR = 51.8")[0], ns)          # model() only
model = ns['model']
dV = 0.28410
NSTAR = 51.8
lnpref = 4.24
def alphaE(Hs):  # PIX E-model alphas, linear in H^2
    Hs2 = np.array([0.3468, 0.38, 0.42, 0.4515]) ** 2; al = np.array([1.019, 1.252, 1.575, 1.865])
    return float(np.interp(Hs ** 2, Hs2, al, left=None, right=None) if Hs <= 0.4515 else
                 al[-1] + (al[-1] - al[-2]) / (Hs2[-1] - Hs2[-2]) * (Hs ** 2 - Hs2[-1]))
def lnhops(Hs, NC, falling=True):
    if falling:
        V, dVf, eps, pe, phiN = model('E', alphaE(Hs)); ps = phiN(NSTAR)
        Hn = lambda N: Hs * math.sqrt(V(phiN(N)) / V(ps))
    else:
        Hn = lambda N: Hs
    Ns = np.linspace(0, NC, 1201)
    terms = []
    for N in Ns:
        H = Hn(N)
        B = 8 * math.pi ** 2 * dV / (3 * H ** 4)
        terms.append(math.log(2) + lnpref - math.log(H) - B + 3 * (NC - N))
    t = np.array(terms); m = t.max()
    return m + math.log(np.trapz(np.exp(t - m), Ns)), Ns[int(np.argmax(t))]
for NC in (60.0, 62.0):
    for falling in (False, True):
        f = lambda Hs: lnhops(Hs, NC, falling)[0]
        edge = brentq(f, 0.40, 0.60)
        print(f'N_C {NC}, {"falling H (E-model)" if falling else "constant H_*"}: upper edge (expected hops = 1) at H_* = {edge:.4f} m_R'
              f' (dominant N {lnhops(edge, NC, falling)[1]:.1f}); ln hops at 0.4515: {lnhops(0.4515, NC, falling)[0]:+.1f}')
