"""Referee check A3: leading-log RG-improved potential along the F1 cone directions, V(phi) = phi^4 V4(mu = phi),
phi = Lambda_b e^-tau (engine RLPSX running, lam 1, D 0.5681, F(0.5)); also the effective norm coupling's running.
Where is the minimum of e^{-4 tau} V4(tau)?  (A = 0 prescription; compare GW fixed-mu v/Lb = 1.38.)"""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar
FIB = pathlib.Path(__file__).resolve().parents[1] / 'fibre'
sys.path.insert(0, str(FIB))
import fg_rg as R
fo = R.FG('RLPSX'); C = fo.C
SIGNS = {'R': 1, 'L': 1, 'X': 1, 'S': -1}
F05 = R.gr.fit_F(0.5)
for lam in (1.0, 0.1):
    fam0 = [{'f': 0.5681, 'y': F05['y'] if i == 2 else 0.0, 's': F05['s'] if i == 2 else 0.0} for i in range(3)]
    su = fo.run_up(R.G0, fam0, 1e16)
    c0 = fo.Q2_start(lam, SIGNS, lam)
    sd = fo.run_down(su, c0, 1e16, tend=math.log(1e16) - 3.0, nsave=61)
    dirs = np.load(FIB / f'cone_dir_{lam}_D0.5681_F.npy')
    for nm, n in zip(('argmax', 'argmin', 'deepest'), dirs):
        I = fo.M.B.val(n)
        f = lambda tau: math.exp(-4 * tau) * (sd.sol(math.log(1e16) - tau) @ I)
        r = minimize_scalar(f, bounds=(0.0, 3.0), method='bounded', options=dict(xatol=1e-6))
        grid = ' '.join(f'{t:.2f}:{f(t):+.2e}' for t in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0))
        print(f'lam {lam} {nm}: min of e^-4tau V4 at tau {r.x:.3f} (phi/Lb = {math.exp(-r.x):.3f}), value {r.fun:+.3e} | {grid}', flush=True)
