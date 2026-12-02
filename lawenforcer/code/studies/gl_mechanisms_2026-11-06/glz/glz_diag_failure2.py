"""GL-Z pre-freeze diagnosis 2: the Z-F pole-ratio start (F_UV = 100, lambda_N = 1e6, Lambda_b = 1e16) ends in an RK45
step failure (status -1) below the runaway cap: where, with what quartic and Yukawa sizes."""
import sys, pathlib, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
E = Z.Engine(); S = E.S; gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
Lb = 1.0e16; tb = math.log(Lb)
traj, info = Z.solve_traj(E, gauge, Lb, 'ZF', 'S', 100.0, ratios=(1.0, 1 / math.sqrt(8), 1 / math.sqrt(2)))
for meth in ('RK45',):
    sd = solve_ivp(lambda t, c: E.FB.beta(c, traj.sol(t)), (tb, Z.TR), 1e6 * S.cN, method=meth, rtol=1e-9, atol=1e-13)
    print(meth, 'status', flush=True); print(meth, 'status', sd.status, sd.message, f'stopped at t - t_b = {sd.t[-1] - tb:.6e}; steps {len(sd.t)}')
    for k in [len(sd.t) // 4, len(sd.t) // 2, len(sd.t) - 50, len(sd.t) - 5, len(sd.t) - 1]:
        if 0 <= k < len(sd.t):
            c = sd.y[:, k]; Y = traj.Y(sd.t[k])
            print(f'  step {k}: t - t_b = {sd.t[k] - tb:+.5e}, |c| = {np.linalg.norm(c):.3e}, min c {c.min():+.3e} '
                  f'({int(c.argmin())}), max c {c.max():+.3e} ({int(c.argmax())}); f3 {Y[2,0]:.3f} y3 {Y[2,1]:.3f} s3 {Y[2,2]:.3f}')
    dt = np.diff(sd.t)
    print(f'  last steps: {dt[-5:]}')
