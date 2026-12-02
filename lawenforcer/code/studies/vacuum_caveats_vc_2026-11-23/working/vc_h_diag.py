"""Check VC: diagnostic of Part H's two losses of the D5 branch (vc_h_run1_output.txt), after the run and before
scoring. No new label quantity. At x = 1, convention F, joint vacuum and tuning (D6):
 - inflation (V_F + H^2 |y|^2) at H/m_R = 0.005, 0.01, 0.02, 0.05: the D5-branch point (minimum over s, s_L at d = 0),
   the five lowest eigenvalues of its X-Hessian with each eigenvector's weight on s, s_L and the doublet block, and the
   estimate 2 H^2 (1 - K / (2 B)) of the light doublet's mass with K = (1/2) d(m_light^2)/d(s^2) and B = m_s^2 / (8 s^2)
   taken from the X potential at the false vacuum;
 - temperature at T/m_R = 0.30, 0.33, 0.335, 0.34, 0.35: the same eigen-decomposition of VT's X-Hessian.

Usage: py -3.11 vc_h_diag.py    Output: stdout (vc_h_diag_run1_output.txt).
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

DIM = VC.DIM
P = VC.Sub(1.0)
tu = P.retune_joint('F')
y_fv = P.y_fv.copy(); s0 = float(y_fv[0])
print(f'joint vacuum: s {s0:.8f}, m_t^2 {P.mt2:+.10f}, |grad| {tu["grad"]:.1e}', flush=True)


def hess(fun, y, h=1e-4):
    H = np.zeros((DIM, DIM))
    for a in range(DIM):
        e = np.zeros(DIM); e[a] = h
        H[:, a] = (fun(y + e)[1] - fun(y - e)[1]) / (2 * h)
    return 0.5 * (H + H.T)


def sym_min(fun, y0):
    def f2(z):
        y = np.zeros(DIM); y[0], y[1] = z
        v, g = fun(y)
        return v, g[:2]
    res = minimize(f2, y0[:2], jac=True, method='L-BFGS-B', options=dict(gtol=1e-13, ftol=1e-16))
    y = np.zeros(DIM); y[:2] = res.x
    return y


def report(label, fun, y):
    w, U = np.linalg.eigh(hess(fun, y))
    rows = []
    for k in range(5):
        u = U[:, k]
        rows.append(f'{w[k]:+.4e} [s {u[0] ** 2:.3f}, sL {u[1] ** 2:.3f}, d {np.sum(u[2:] ** 2):.3f}]')
    print(f'{label}: s {y[0]:.6f} (ds {y[0] - s0:+.3e}); lowest eigenvalues ' + '; '.join(rows), flush=True)
    return w, U


# K and B from the X potential at the false vacuum: light-doublet curvature at s0 +- ds, and m_s^2
fF = lambda y: P.V_and_grad(y, 'F')
H0 = hess(fF, y_fv)
ms2 = H0[0, 0]
ds = 1e-3
mlight = []
for sgn in (1, -1):
    y = y_fv.copy(); y[0] += sgn * ds
    Hd = hess(fF, y)[2:, 2:]
    mlight.append(float(np.linalg.eigvalsh(Hd)[0]))
dm2_ds2 = (mlight[0] - mlight[1]) / (2 * ds * 2 * s0)
K_eff = 0.5 * dm2_ds2
B_eff = ms2 / (8 * s0 ** 2)
print(f'at the false vacuum: m_s^2 {ms2:.6e} (B_eff {B_eff:.6e}); d(m_light^2)/d(s^2) {dm2_ds2:.6e} (K_eff {K_eff:.6e}); '
      f'K/(2B) {K_eff / (2 * B_eff):.4f}', flush=True)
for H in (0.005, 0.01, 0.02, 0.05):
    def fH(y, H=H):
        v, g = P.V_and_grad(y, 'F')
        return v + H * H * float(y @ y), g + 2 * H * H * y
    y = sym_min(fH, y_fv)
    w, U = report(f'inflation H {H}', fH, y)
    est = 2 * H * H * (1 - K_eff / (2 * B_eff))
    print(f'   estimate 2 H^2 (1 - K/2B) = {est:+.4e}; lowest doublet-dominated eigenvalue {w[0]:+.4e}', flush=True)
for T in (0.30, 0.33, 0.335, 0.34, 0.35):
    fT = lambda y, T=T: P.VT_and_grad(y, T)
    y = sym_min(fT, y_fv)
    report(f'temperature T {T}', fT, y)
VC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
