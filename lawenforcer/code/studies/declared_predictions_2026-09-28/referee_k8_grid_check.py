"""referee_k8_grid_check.py -- pre-freeze referee, 28 Sep 2026. NOT a frozen test.

Control K8 of the draft DIP protocol defines m_1,min on the frozen 400-point log grid in [1e-6, 0.1] eV and requires
it to lie in [0.85, 1.00] x 3.69e-3 eV (scoping mode: eta = 1, V_L = 1, f_max = 1.0, w = sqrt2 x 4.5180e13/0.540761).
This script evaluates min over Majorana phases of sigma_max(M_R) at the grid points bracketing the true minimum, with
the frozen 90 x 90 grid + Nelder-Mead polish and, as a cross-check, a 360 x 360 grid + polish.
"""
import sys, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import numpy as np
import pt_engine as E
from scipy.optimize import brentq, minimize

PI = math.pi
V = 246.22
inp = E.INPUTS
cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
t0 = math.log(inp['Mt'])
sm = E.integrate(E.sm_rhs, t0, math.log(1e15), y0, args=(2, False), dense=True)
tR = brentq(lambda t: 1 / sm.sol(t)[0] ** 2 - 0.6 / sm.sol(t)[1] ** 2 - 0.4 / sm.sol(t)[2] ** 2,
            math.log(1e12), math.log(1e15), xtol=1e-12)
ytR = sm.sol(tR)[3]
ts = np.linspace(t0, tR, 3001)
supp = math.exp(-1.5 * np.trapezoid(np.array([sm.sol(t)[3] for t in ts]) ** 2, ts) / (16 * PI * PI))
mtR = ytR * V / math.sqrt(2)
mD = np.array([1.27e-3 / 171.7 * supp * mtR, 0.619 / 171.7 * supp * mtR, mtR])
MD = np.diag(mD)
cap = 1.0 * math.sqrt(2) * 4.5180e13 / 0.540761
NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=math.radians(212), dm21=7.49e-5, dm3l=2.513e-3)


def pmns(s12sq, s13sq, s23sq, delta):
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = np.exp(-1j * delta)
    return np.array([[c12 * c13, s12 * c13, s13 * e],
                     [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])


U0 = pmns(NO['s12'], NO['s13'], NO['s23'], NO['d'])


def smax(ml, a21, a31):
    m = np.array([ml, math.sqrt(ml ** 2 + NO['dm21']), math.sqrt(ml ** 2 + NO['dm3l'])]) * 1e-9
    ph = np.stack([np.ones_like(a21), np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)], axis=-1)
    U = U0[None] * ph[:, None, :]
    minv = np.einsum('nij,j,nkj->nik', U, 1.0 / m, U)
    return np.linalg.svd(-np.einsum('ji,njk,kl->nil', MD, minv, MD), compute_uv=False)[:, 0]


def minphase(ml, ng):
    a = np.linspace(0, 2 * PI, ng, endpoint=False)
    A, B = np.meshgrid(a, a, indexing='ij')
    s = smax(ml, A.ravel(), B.ravel())
    best = np.argsort(s)[:5]
    out = s[best[0]]
    f = lambda x: smax(ml, np.array([x[0]]), np.array([x[1]]))[0]
    for i in best:
        r = minimize(f, [A.ravel()[i], B.ravel()[i]], method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-4, maxiter=4000))
        out = min(out, r.fun)
    return out


grid = np.logspace(-6, -1, 400)
print('cap = %.6e GeV' % cap)
for k in (282, 283, 284, 285, 286):
    ml = grid[k]
    s90, s360 = minphase(ml, 90), minphase(ml, 360)
    print('grid k=%d  m_1 = %.5e eV (= %.4f x 3.69e-3): min sigma_max/cap = %.6f (90x90+polish), %.6f (360x360+polish) -> %s'
          % (k, ml, ml / 3.69e-3, s90 / cap, s360 / cap, 'accepted' if min(s90, s360) <= cap else 'rejected'))
print('done')
