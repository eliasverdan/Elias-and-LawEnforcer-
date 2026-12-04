"""Warped (RS) gauge-field KK masses: UV-Neumann (++) vs UV-Dirichlet (-+) first modes (31 Oct 2026). [C]
Conformal coordinate z in [R, R'], eps = R/R' = exp(-k pi r_c). Mode f = z[a J1(mz) + b Y1(mz)].
 (++): Neumann at both ends:  J0(x eps) Y0(x) - Y0(x eps) J0(x) = 0,  x = m R'.
 (-+): Dirichlet at UV, Neumann at IR: J1(x eps) Y0(x) - Y1(x eps) J0(x) = 0.
Prints the first root of each and the exchange-strength ratio (x_{++}/x_{-+})^2 (equal IR couplings assumed).
Output: warped_kk_output.txt
"""
import os
import numpy as np
from scipy.special import j0, j1, y0, y1
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
out = []
for kpr in (10.0, 20.0, 35.0):
    e = np.exp(-kpr)
    fpp = lambda x: j0(x*e)*y0(x) - y0(x*e)*j0(x)
    fmp = lambda x: j1(x*e)*y0(x) - y1(x*e)*j0(x)
    xs = np.linspace(0.5, 4.0, 3501)
    def first_root(f):
        v = f(xs)
        i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0][0]
        return brentq(f, xs[i], xs[i+1])
    xpp, xmp = first_root(fpp), first_root(fmp)
    out.append(f'k pi r_c = {kpr:5.1f}: x1(++) = {xpp:.5f}, x1(-+) = {xmp:.5f}, (x++/x-+)^2 = {(xpp/xmp)**2:.5f}')
txt = '\n'.join(out); print(txt)
open(os.path.join(HERE, 'warped_kk_output.txt'), 'w', newline='\n').write(txt + '\n')
