"""GL-Z pre-freeze diagnosis of the down-run failure (status -1) seen in glz_timing.py at Lambda_b = 1e16 GeV:
where the RK45 down-run stops, the size and sign of the quartic couplings there, and which basis elements diverge."""
import sys, time, pathlib, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
E = Z.Engine(); S = E.S; gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
F05 = Z.gr.fit_F(0.5)
Lb = 1.0e16; tb = math.log(Lb)
traj, info = Z.solve_traj(E, gauge, Lb, 'ZA', 'D', 100.0, fit=F05)
sd = solve_ivp(lambda t, c: E.FB.beta(c, traj.sol(t)), (tb, Z.TR), 1e6 * S.cN, method='RK45', rtol=1e-9, atol=1e-13)
print('status', sd.status, sd.message)
print(f'stopped at t - t_b = {sd.t[-1] - tb:.6e} e-folds (mu = {math.exp(sd.t[-1]):.4e}); steps {len(sd.t)}')
for k in [1, 2, 5, 10, 20, 50, len(sd.t) // 2, len(sd.t) - 3, len(sd.t) - 2, len(sd.t) - 1]:
    if 0 <= k < len(sd.t):
        c = sd.y[:, k]
        Y = traj.Y(sd.t[k])
        print(f'  step {k}: t - t_b = {sd.t[k] - tb:+.4e}, |c| = {np.linalg.norm(c):.3e}, min c = {c.min():+.3e} '
              f'(index {int(c.argmin())}), max c = {c.max():+.3e} (index {int(c.argmax())}), f = {Y[2,0]:.3f}')
c = sd.y[:, -1]
idx = np.argsort(c)[:5]
print('most negative elements at the stop:', [(int(i), float(c[i]), S.M.B.terms[i][:2]) for i in idx])
