"""Scoping MSC: is tau a redundant parameter of the P-and-CP texture? Map (couplings, tau) -> (couplings', tau') that
keeps a, b, g|A|, |X| and psi = arg X - 2 arg A in both sectors; compare all quark and charged-lepton observables."""
import sys, math, pathlib
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import msc_lib as L
rng = np.random.default_rng(9)
def obs(cp, cs, tau):
    Yp, Ys = L.tex(cp, tau), L.tex(cs, tau)
    Mu, Md, Me = L.quark_masses(Yp, Ys, L.H_B)
    mu, md, s12, s23, s13, J = L.ckm(Mu, Md)
    return np.array(list(mu) + list(md) + [s12, s23, s13, J] + list(np.linalg.svd(Me, compute_uv=False)))
worst = 0.0
for _ in range(200):
    t1 = complex(rng.uniform(-0.45, 0.45), rng.uniform(0.7, 2.0)); t2 = complex(rng.uniform(-0.45, 0.45), rng.uniform(0.7, 2.0))
    A1, B1, C1 = L.forms(t1); A2, B2, C2 = L.forms(t2)
    out = []
    cs1 = [rng.normal(size=5), rng.normal(size=5)]
    cs2 = []
    for c in cs1:
        a, b, g, d, e = c
        X1 = d * B1 + e * C1
        X2 = X1 * np.exp(2j * (np.angle(A2) - np.angle(A1)))            # same |X|, same psi
        de = np.linalg.solve(np.array([[B2.real, C2.real], [B2.imag, C2.imag]]), np.array([X2.real, X2.imag]))
        cs2.append(np.array([a, b, g * abs(A1) / abs(A2), de[0], de[1]]))
    o1, o2 = obs(cs1[0], cs1[1], t1), obs(cs2[0], cs2[1], t2)
    worst = max(worst, np.abs(o1 / o2 - 1).max())
print(f'200 random pairs (tau, tau\'): max relative change of the 13 quark and charged-lepton observables = {worst:.1e}')
print('=> for real couplings tau is redundant: the texture has 5 physical real numbers per Dirac matrix '
      '(a, b, g|A|, |X|, psi) and any tau off the CP-conserving lines gives the same family of matrices.')
