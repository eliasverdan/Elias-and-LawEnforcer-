"""Robustness re-check of the headline chi_- portal number: finer mesh, different length, different m-stencil."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from b_common import *
from b4_fem_mixed import bdy_trace
ts = (0.3, 1.0, 3.0)
Hnu = composite(cone_X(1, 0))
nu = [12, 14, 28, 30]
for (L, h, ms) in ((10.0, 0.02, (0.0, 0.1, 0.2)), (16.0, 0.04, (0.0, 0.15, 0.3))):
    for chiW, nm in (((1, -1, 1, -1), 'chi_-'), ((1, 1, 1, 1), 'chi_F=1')):
        chiF = sector_diag(chiW)[np.ix_(nu, nu)]
        bs = []
        for m in ms:
            p = np.zeros((2, 2), complex); p[0, 0] = m
            bs.append(bdy_trace(DE(p, Hnu)[np.ix_(nu, nu)], chiF, L, h, ts))
        bs = np.array(bs); d = ms[1]
        c = (16*(bs[1]-bs[0]) - (bs[2]-bs[0]))/(12*d*d)
        print(f"L={L} h={h} {nm}: up boundary mass^2 coefficient c(t) = {np.round(c, 4)}   (b4 run: chi_- [-0.1137 -0.8667 -3.2124]; chi_F=1 [0.4444 0.7355 0.3034])")
