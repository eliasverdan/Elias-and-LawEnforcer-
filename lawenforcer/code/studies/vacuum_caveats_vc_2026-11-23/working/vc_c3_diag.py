"""Check VC: diagnostic of control VC-C3's failure in run 1 (vc_controls_run1_output.txt). No label quantity.
At x = 0.5, 1, 2 with Check BV's m_t^2:
 - convention H: the 16 eigenvalues of the doublet block of the X-Hessian at y_fv (central differences of the analytic
   gradient), their multiplicities, r(x)'s Rayleigh quotient, r(x)'s weight in the lowest multiplet and in each of the
   others; the same for the tree-only block (V0's Hessian, exact);
 - convention F: the gradient components at y_fv; the stationary point of V_F over (s, s_L) at d = 0 started from
   s0(x); the gradient and the lowest doublet eigenvalue there.

Usage: py -3.11 vc_c3_diag.py    Output: stdout (vc_c3_diag_run1_output.txt).
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402
from scipy.optimize import minimize   # noqa: E402

t0 = time.time()
import vc_common as VC   # noqa: E402


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def multiplets(w, tol=1e-7):
    groups = []
    for i, x in enumerate(w):
        if groups and abs(x - w[groups[-1][-1]]) <= tol * max(1.0, abs(x)):
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


for x in (0.5, 1.0, 2.0):
    P = VC.Sub(x, log=log)
    yr = P.y_r[2:] / np.linalg.norm(P.y_r[2:])
    Hd = P.doublet_hessian('H')
    w, U = np.linalg.eigh(Hd)
    g = multiplets(w)
    log(f'x = {x}, H, BV m_t^2 {P.mt2:+.8f}: r Rayleigh {yr @ Hd @ yr:+.3e}; doublet levels ' +
        ', '.join(f'{w[k[0]]:+.4e} (x{len(k)}, r weight {float(np.sum((U[:, k].T @ yr) ** 2)):.4f})' for k in g))
    Ht = np.tensordot(np.tensordot(P.y_fv, P.T4, axes=(0, 0)), P.y_fv, axes=(0, 0))[2:, 2:] + P.mt2 * np.eye(16)
    wt, Ut = np.linalg.eigh(0.5 * (Ht + Ht.T))
    gt = multiplets(wt)
    log(f'   tree-only block: r Rayleigh {yr @ Ht @ yr:+.3e}; levels ' +
        ', '.join(f'{wt[k[0]]:+.4e} (x{len(k)}, r weight {float(np.sum((Ut[:, k].T @ yr) ** 2)):.4f})' for k in gt))
    D1 = Hd - Ht
    D1r = D1 @ yr
    log(f'   one-loop part: r.D1.r {yr @ D1r:+.3e}; |D1 r - (r.D1.r) r| {np.linalg.norm(D1r - (yr @ D1r) * yr):.3e}')
    gF = P.grad(P.y_fv, 'F')
    log(f'   F gradient at y_fv: s {gF[0]:+.3e}, s_L {gF[1]:+.3e}, doublets max {np.abs(gF[2:]).max():.1e}')

    def f2(z):
        y = np.zeros(VC.DIM); y[0], y[1] = z
        v, gg = P.V_and_grad(y, 'F')
        return v, gg[:2]
    res = minimize(f2, np.array([P.s0, 0.0]), jac=True, method='L-BFGS-B', options=dict(gtol=1e-13, ftol=1e-16))
    yF = np.zeros(VC.DIM); yF[:2] = res.x
    gF2 = P.grad(yF, 'F')
    P2 = P.y_fv.copy(); P.y_fv = yF
    HdF = P.doublet_hessian('F'); P.y_fv = P2
    wF = np.linalg.eigvalsh(HdF)
    log(f'   F stationary point (d = 0): s {res.x[0]:.8f} (BV {P.s0:.8f}), s_L {res.x[1]:+.2e}; |grad| '
        f'{np.abs(gF2).max():.1e}; V {res.fun:+.10e} (V_F at BV s0 {P.V(P.y_fv, "F"):+.10e}); lowest doublet levels '
        f'{wF[:5]}')
VC.EN.restore_setting()
log('done')
