"""PRE-FREEZE EXPLORATION (disclosed): the end of the D5 valley along the light doublet (x given): doublet-block levels at
D5, lowest transverse Hessian eigenvalue along the continued valley, at R = 0 and R = 0.1 m_R^2 (case A weights). Not scored."""
import json, math, os, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
HCACHE = NOTES / 'history_selection_hsl_2026-12-02' / 'cache'
os.environ['VC_CACHE'] = str(HCACHE)
sys.path.insert(0, str(VCW))
import numpy as np
from scipy.optimize import minimize
T0 = time.time()
def log(m): print(f'[{time.time()-T0:7.1f} s] {m}', flush=True)
import vc_common as VC
def hb(self, lg):
    fs = sorted(HCACHE.glob(f'G_x{self.x:g}_*.npy')); assert len(fs) == 1, fs
    return np.load(fs[0])
VC.Sub._hessian_bilinears = hb
x = float(sys.argv[1]); agrid = [float(v) for v in sys.argv[2].split(',')]
DIM = VC.DIM
P = VC.Sub(x, log=log)
tun = P.retune_joint('F')
y0 = P.y_fv.copy(); V0 = P.V(y0, 'F'); yl = P.y_light.copy()
Hd = P.doublet_hessian('F')
log(f'x={x} doublet-block levels at D5: {np.round(np.linalg.eigvalsh(Hd), 5).tolist()}')
w = np.full(DIM, 1.0 / 6.0); w[0] = w[1] = 0.0
Q = np.linalg.qr(np.column_stack([yl, np.eye(DIM)]))[0][:, 1:DIM]
for R in (0.0, 0.1):
    z = np.zeros(DIM - 1)
    def f(y):
        v, g = P.V_and_grad(y, 'F'); return v + 0.5 * R * float(w @ (y * y)), g + R * w * y
    for a in agrid:
        def fz(zz, a=a):
            v, g = f(y0 + a * yl + Q @ zz); return v, Q.T @ g
        rz = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=3000))
        z = rz.x; yv = y0 + a * yl + Q @ z
        h = 1e-4; Hm = np.zeros((DIM - 1, DIM - 1))
        for i in range(DIM - 1):
            e = Q[:, i] * h
            Hm[:, i] = Q.T @ ((f(yv + e)[1] - f(yv - e)[1]) / (2 * h))
        ev, U = np.linalg.eigh(0.5 * (Hm + Hm.T))
        v0 = Q @ U[:, 0]
        log(f'R {R} a {a:.4f} dV {rz.fun - V0:+.4e} s {yv[0]:.5f} lowest transverse {ev[0]:+.5e} next {ev[1]:+.4e} '
            f'(its triplet weight {v0[0]**2 + v0[1]**2:.3f}, doublet {float(v0[2:] @ v0[2:]):.3f})')
log('done')
