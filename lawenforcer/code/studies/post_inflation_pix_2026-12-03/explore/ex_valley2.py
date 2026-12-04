"""PRE-FREEZE EXPLORATION (disclosed in PIX_FREEZE_WITNESS): [v2: the whole light 4-plet held at a*y_light, 14 others minimised] X-model valley along the light doublet at D5 (convention F,
fixed couplings), continued from small a, R = 0, T = 0; timing of the engine. Not scored.
Usage: py -3.11 -B ex_valley.py X   (X in 0.5, 1, 2)"""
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
x = float(sys.argv[1])
DIM = VC.DIM
P = VC.Sub(x, log=log)
tun = P.retune_joint('F')
y0 = P.y_fv.copy(); V0 = P.V(y0, 'F'); yl = P.y_light.copy()
log(f'x={x} s {tun["s"]:.6f} sL {tun["sL"]:+.2e} mt2 {P.mt2:+.8f} V_fv {V0:+.6f}')
t1 = time.time()
for _ in range(10): P.V_and_grad(y0 + 0.01 * yl, 'F')
log(f'V_and_grad {(time.time()-t1)/10*1e3:.1f} ms')
wd, Ud = np.linalg.eigh(P.doublet_hessian('F'))
L4 = np.zeros((DIM, 4)); L4[2:, :] = Ud[:, :4]
log(f'light 4-plet levels {wd[:5]}; y_light in 4-plet {np.linalg.norm(L4.T @ yl):.12f}')
Q = np.linalg.qr(np.column_stack([L4, np.eye(DIM)]))[0][:, 4:DIM]
z = np.zeros(DIM - 4); rows = []
agrid = list(np.geomspace(1e-3, 1.5, 46))
for a in agrid:
    def fz(zz, a=a):
        v, g = P.V_and_grad(y0 + a * yl + Q @ zz, 'F'); return v, Q.T @ g
    rz = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=3000))
    z = rz.x; yv = y0 + a * yl + Q @ z
    dV = float(rz.fun - V0)
    rows.append(dict(a=a, dV=dV, lam_eff=4 * dV / a ** 4, d2=float(yv[2:] @ yv[2:]), s=float(yv[0]), sL=float(yv[1]),
                     nit=int(rz.nit)))
    log(f'a {a:.4e} dV {dV:+.5e} 4dV/a^4 {4*dV/a**4:+.6e} |d|^2-a^2 {yv[2:]@yv[2:]-a*a:+.3e} s {yv[0]:.5f} sL {yv[1]:+.2e} nit {rz.nit}')
(HERE / f'ex_valley2_x{x:g}.json').write_text(json.dumps(dict(x=x, V_fv=V0, s=tun['s'], mt2=P.mt2, rows=rows), indent=1))
log('done')
