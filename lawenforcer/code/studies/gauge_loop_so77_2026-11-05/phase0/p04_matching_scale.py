"""P0.4: m_R from 1/alpha1 = (3/5)/alpha2 + (2/5)/alpha3 (alpha1 GUT-normalised) under SM running.

Own implementation (hand-entered coefficients; GUT normalisation g1^2 = (5/3) g'^2):
  16pi^2 dg_i/dt = b_i g_i^3,  b = (41/10, -19/6, -7)
  (16pi^2)^2 dg_i/dt|_2loop = g_i^3 [ sum_j b_ij g_j^2 - c_i y_t^2 ]
     b_ij = [[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]],  c = (17/10, 3/2, 2)
  16pi^2 dy_t/dt = y_t [ 9/2 y_t^2 - 17/20 g1^2 - 9/4 g2^2 - 8 g3^2 ]   (one loop)
Inputs A (task): MS-bar at M_Z: 1/alpha = 127.951, sin^2 = 0.23122, alpha_s = 0.1180; y_t switched on at M_t with the
  record's y_t(M_t) (data only), zero below (decoupled top), as in the record's i9.
Inputs B (second method): the record's couplings at M_t (Buttazzo et al. fits, PDG 2024), loaded as data only from
  the proton audit's copy of pt_engine (its RGE is not used).
Integrators: scipy DOP853 (rtol 1e-12) and a hand-written fixed-step RK4 (20000 steps).
"""
import sys, math, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
REC = pathlib.Path(__file__).resolve().parents[2] / 'proton_decay_audit_2026-10-29' / 'working' / 'record_copies'
sys.path.insert(0, str(REC))
import pt_engine as E   # data only: Buttazzo couplings at M_t

PI = math.pi; K = 16 * PI * PI
b1 = np.array([41 / 10, -19 / 6, -7.0])
B2 = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
CT = np.array([17 / 10, 3 / 2, 2.0])

def rhs(t, y, loops):
    g = y[:3]; yt = y[3]
    g2 = g * g
    dg = b1 * g**3 / K
    if loops >= 2:
        dg = dg + g**3 * (B2 @ g2 - CT * yt * yt) / K**2
    dyt = yt * (4.5 * yt * yt - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2]) / K if yt != 0 else 0.0
    return np.array([*dg, dyt])

def rk4(f, y0, t0, t1, n):
    h = (t1 - t0) / n; y = np.array(y0, float); t = t0; ts = [t]; ys = [y.copy()]
    for _ in range(n):
        k1 = f(t, y); k2 = f(t + h / 2, y + h / 2 * k1); k3 = f(t + h / 2, y + h / 2 * k2); k4 = f(t + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h; ts.append(t); ys.append(y.copy())
    return np.array(ts), np.array(ys)

def mR_from(t0, y0, loops, integ):
    f = lambda t, y: rhs(t, y, loops)
    t1 = math.log(1e17)
    if integ == 'dop853':
        sol = solve_ivp(f, (t0, t1), y0, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
        ev = lambda t: sol.sol(t)
    else:
        ts, ys = rk4(f, y0, t0, t1, 20000)
        from scipy.interpolate import CubicSpline
        cs = CubicSpline(ts, ys); ev = lambda t: cs(t)
    def fn(t):
        g = ev(t)[:3]
        return 1 / g[0]**2 - (0.6 / g[1]**2 + 0.4 / g[2]**2)    # proportional to 1/alpha1 - ...
    tR = brentq(fn, math.log(1e11), math.log(1e16), xtol=1e-13)
    g = ev(tR)[:3]
    return math.exp(tR), [4 * PI / x**2 for x in g]

MZ = 91.1876
cp = E.buttazzo_couplings(E.INPUTS['Mt'], E.INPUTS['Mh'], E.INPUTS['alphas'], E.INPUTS['MW'])
Mt = E.INPUTS['Mt']
print('record inputs at M_t (data):', {k: cp[k] for k in ('g1', 'g2', 'g3', 'yt') if k in cp}, 'M_t =', Mt)
g1Mt = cp['g1'] if 'g1' in cp else None
out = {}

def inputs_A(ainv=127.951, s2w=0.23122, als=0.1180):
    a1 = 1 / ((3 / 5) * (1 - s2w) * ainv); a2 = 1 / (s2w * ainv)
    return [math.sqrt(4 * PI * a1), math.sqrt(4 * PI * a2), math.sqrt(4 * PI * als)]

for loops in (1, 2):
    for integ in ('dop853', 'rk4'):
        # A: from M_Z, gauge only up to M_t, then switch y_t on
        gZ = inputs_A()
        f0 = lambda t, y: rhs(t, np.array([*y, 0.0]), loops)[:3]
        s1 = solve_ivp(f0, (math.log(MZ), math.log(Mt)), gZ, method='DOP853', rtol=1e-12, atol=1e-14)
        yA = [*s1.y[:, -1], cp['yt']]
        mA, ainvA = mR_from(math.log(Mt), yA, loops, integ)
        # B: record couplings at M_t
        yB = [cp['g1'], cp['g2'], cp['g3'], cp['yt']]   # engine g1 is GUT-normalised (sqrt(5/3) gY)
        mB, ainvB = mR_from(math.log(Mt), yB, loops, integ)
        out[f'{loops}loop_{integ}'] = dict(A_MZ=mA, A_ainv=ainvA, B_Mt=mB, B_ainv=ainvB)
        print(f'{loops}-loop {integ:6s}: A (M_Z MS-bar inputs) m_R = {mA:.6e} GeV  1/alpha_i = '
              f'{ainvA[0]:.4f} {ainvA[1]:.4f} {ainvA[2]:.4f};   B (record M_t couplings) m_R = {mB:.6e}')
json.dump(out, open('p04_output.json', 'w'), indent=1)
