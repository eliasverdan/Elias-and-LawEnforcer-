"""Scoping MSC: parameter counting by Jacobian rank, no data. P and CP texture (real couplings), benchmark Yukawa form.
Quark sector: 10 couplings (Y_Phi, Y_Sigma) + tau (2) -> 10 observables (6 masses, 3 angles, J).
With the charged leptons (M_e = h2 Y_Phi - 3 kq h3 Y_Sigma, no new parameter): 13 observables.
Usage: python msc_rank.py > msc_rank_run1_output.txt"""
import sys
import math
import pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import msc_lib as L

rng = np.random.default_rng(5)


def obs(x, lept):
    tau = complex(x[10], x[11])
    Yp, Ys = L.tex(x[0:5], tau), L.tex(x[5:10], tau)
    Mu, Md, Me = L.quark_masses(Yp, Ys, L.H_B)
    mu, md, s12, s23, s13, J = L.ckm(Mu, Md)
    o = list(np.log(mu)) + list(np.log(md)) + [s12, s23, s13, J * 1e3]
    if lept:
        o += list(np.log(np.linalg.svd(Me, compute_uv=False)))
    return np.array(o)


for lept in (False, True):
    ranks = []
    for _ in range(40):
        x = np.concatenate([rng.normal(size=10), [rng.uniform(-0.45, 0.45), rng.uniform(0.7, 2.0)]])
        J = np.array([(obs(x + 1e-6 * e, lept) - obs(x - 1e-6 * e, lept)) / 2e-6 for e in np.eye(12)]).T
        sv = np.linalg.svd(J, compute_uv=False)
        ranks.append(int((sv > 1e-6 * sv[0]).sum()))
    print(f'{"quarks + charged leptons (13 observables)" if lept else "quarks (10 observables)"}: 12 parameters; '
          f'Jacobian rank at 40 random points: min {min(ranks)}, max {max(ranks)}')
print('Full benchmark form with P and CP: Y_Phi 5 + Y_Sigma 5 + Majorana 5 + v_t 1 + tau 2 = 18 real parameters for the '
      '18 flavour observables of Test Y (counted, neutrino sector not coded here).')
