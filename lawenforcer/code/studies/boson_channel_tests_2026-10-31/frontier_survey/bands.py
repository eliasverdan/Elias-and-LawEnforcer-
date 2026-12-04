"""Bands of the flavour-universal family with both singlet channels unexchanged (31 Oct 2026). [C]
c_r = a/(1 + eps C2(r)) on su(16) channels, c_Sm = c_Sp = 0 (b = 1). For each eps: the a-band passing W&O&R
(strict window margins > 1e-9), its relative width, eta_eff = c1 + c3/2 - 3/2 c13, and t = c_X10/<c_RR> - 1.
Output: bands_output.txt
"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
from fast_scan import conds, CH, Q0, LIN
MEM = json.load(open(os.path.join(HERE, 'membership.json')))
CAS = MEM['casimir']; IX = {k: i for i, k in enumerate(CH)}
cas = np.array([CAS[k] for k in CH])
out = []
a = np.linspace(0.9, 2.6, 170001)
for eps in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2):
    C = a[:, None]/(1 + eps*cas[None, :]); C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
    W, O, R, ratio, q = conds(C)
    Q, Ku, Kd, du, VE, VS, VT, dun = q.T
    Ws = (Q > 1e-9) & (VE - Q > 1e-9) & (VS - Q > 1e-9) & (VT - Q > 1e-9)
    m = W & Ws & O & R
    if not m.any():
        out.append(f'eps = {eps:5.3f}: no band'); continue
    lo, hi = a[m].min(), a[m].max()
    c1, c3, c13, x = (C[m, IX[k]] for k in ('R15', 'R3', 'R153', 'X10'))
    eta = c1 + c3/2 - 1.5*c13
    t = x/((c1 + c3 + c13)/3) - 1
    out.append(f'eps = {eps:5.3f}: a in [{lo:.4f}, {hi:.4f}] (relative width {(hi-lo)/((hi+lo)/2):.4f}); '
               f'eta_eff in [{eta.min():.4f}, {eta.max():.4f}]; t = c_X10/<c_RR> - 1 in [{t.min():.4f}, {t.max():.4f}]; '
               f'min ratio {np.nanmin(ratio[m]):.4f}')
txt = '\n'.join(out); print(txt)
open(os.path.join(HERE, 'bands_output.txt'), 'w', newline='\n').write(txt + '\n')
