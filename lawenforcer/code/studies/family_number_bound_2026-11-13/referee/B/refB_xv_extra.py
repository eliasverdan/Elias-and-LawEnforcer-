# Referee B, item 2: the neutral quartic V0 at the D5 flat point (point W) on the rank-4 direction on which R^4 does
# not vanish (refB_xv.py, stage C), and on a few others; engine read-only.
import sys, pathlib, math
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'b1_tolerance_2026-11-10' / 'b1t'))
from b1t_lib import B1T, LB                                       # noqa: E402
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from fastv2 import FastV2                                         # noqa: E402
from scipy.optimize import brentq                                 # noqa: E402
b = B1T(); u = b.u; w = b.w; C = w.C
sol, L = b.flow(1.0 * b.cN, 0.5, 'D')
grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, float(sol.t[-1]), 400)]))
vD = lambda x: float((b.ID5 @ sol.sol(x)).min())
vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0][0]
xD = brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)
print('x_D5 = %.6f, mu* = %.4e GeV' % (xD, LB * math.exp(-xD)))
fv = FastV2(w, sol.sol(xD))
def unit(H):
    v = C.assemble({'R': H.reshape(4, 2, 4, 2)}); return v / np.linalg.norm(v)
dirs = {
    'S8_R = 1_4 x 1_2 (rank 8), |Ihat_R4|/N = 1': (np.eye(8), 1.0),
    'diag(1,1,0,0)x diag(1,0) + diag(0,0,1,1)x diag(0,1) (rank 4), 0.666667':
        (np.kron(np.diag([1., 1, 0, 0]), np.diag([1., 0])) + np.kron(np.diag([0., 0, 1, 1]), np.diag([0., 1])), 2 / 3),
    'diag(1,1,0,0)x 1_2 + diag(0,0,1,1) x sigma_1 (rank 8), 0.333333':
        (np.kron(np.diag([1., 1, 0, 0]), np.eye(2)) + np.kron(np.diag([0., 0, 1, 1]), np.array([[0, 1.], [1, 0]])), 1 / 3),
}
for nm, (H, r) in dirs.items():
    phi = unit(H); v = fv.val_grad(phi[None, :])[0][0]; lab, sig, info = u.label(phi)
    print('%-75s V0(mu*) = %.6f ; label %s ; eps(mu*) needed on this direction alone = V0/(r/4) = %.5f' % (nm, v, sig, v / (r / 4)))
