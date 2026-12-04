"""Referee A, check 1: one coupling with a source (the draft's control C3 and the claim 'the arc is exact and real').
(a) constant coefficients: 16pi^2 dlam/dt = 2(n+8) lam^2 + 4 gam lam + s, closed form (tan), flat start at t = 0.
(b) running coefficients s(t), gam(t) (gauge-like): the arc against the Riccati linearisation lam = -y'/(b y),
    y'' = d(t) y' - b s(t) y, which is the exact meromorphic continuation through the pole.
(c) the draft's C4: a linear rider da/dt = -kappa a/(t - t_p).
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
import rx_lib as rx

K16 = rx.K16
print('(a) constant coefficients')
for n, s, gam in ((128, 2.4, -5.0), (248, 3.0, -4.0), (8, 0.5, -1.0)):
    m = rx.BlockModel([n], [[s]], gam=[gam])
    b = 2 * (n + 8) / K16; d = 4 * gam / K16; s_ = s / K16
    om = math.sqrt(4 * b * s_ - d * d)
    c0 = -(2 / om) * math.atan(d / om)
    lam_exact = lambda t: (om / (2 * b)) * math.tan(om * (t - c0) / 2) - d / (2 * b)
    tp_exact = c0 - math.pi / om
    print(f'  n = {n}, s = {s}, gam = {gam}: exact pole at t_p = {tp_exact:.6f} (e-folds below the start: {-tp_exact:.4f})')
    t_cmp = tp_exact - 1.0
    ref = lam_exact(t_cmp)
    for lx in (3, 10, 30, 100):
        ent = rx.entry(m, np.zeros(1), 0.0, lx)
        X = rx.cross_arc(m, ent)
        far = rx.far_real(m, X['c_out'], X['t_out'], t_cmp - 0.5)
        print(f'    lam_x = {lx:4d}: R = {ent["R"]:.5f}, t_p(est) - t_p = {ent["t_p"] - tp_exact:+.2e}, '
              f'arc vs closed form at t_out: {abs(X["c_out"][0] - lam_exact(X["t_out"])) / abs(lam_exact(X["t_out"])):.1e}, '
              f'|Im|/|Re| = {X["chi"]:.1e}, conj {X["conj_err"]:.1e}, far side at t_p - 1: {far.sol(t_cmp)[0]:.10f} '
              f'(exact {ref:.10f})')

print('(b) running coefficients (gauge-like): arc against the linearised Riccati continued through the pole')
n = 128; b = 2 * (n + 8) / K16
g2 = lambda t: 0.30 / (1 + 0.012 * t)          # analytic near the real axis; its own pole is at t = -83
sfun = lambda t: 26.0 * g2(t) ** 2             # 16pi^2 source
gfun = lambda t: -18.0 * g2(t)                 # anomalous dimension (16pi^2 units)


class Run1(rx.BlockModel):
    def rhs(self, t, c):
        lam = np.asarray(c)[0]
        return np.array([(2 * (n + 8) * lam * lam + 4 * gfun(t) * lam + sfun(t)) / K16])


m = Run1([n], [[0.0]])
def lin(t, y):
    return [y[1], (4 * gfun(t) / K16) * y[1] - b * (sfun(t) / K16) * y[0]]
ev = lambda t, y: y[0]
ev.terminal = False
sl = solve_ivp(lin, (0.0, -30.0), [1.0, 0.0], method='DOP853', rtol=1e-13, atol=1e-16, dense_output=True, events=ev)
tp_lin = sl.t_events[0][0]
lam_lin = lambda t: -sl.sol(t)[1] / (b * sl.sol(t)[0])
print(f'  pole of the linearised solution: t_p = {tp_lin:.8f}')
for lx in (3, 10, 30, 100):
    ent = rx.entry(m, np.zeros(1), 0.0, lx)
    X = rx.cross_arc(m, ent)
    t_cmp = tp_lin - 1.0
    far = rx.far_real(m, X['c_out'], X['t_out'], t_cmp - 0.5)
    print(f'    lam_x = {lx:4d}: R = {ent["R"]:.5f}, t_p(est) - t_p = {ent["t_p"] - tp_lin:+.2e}, arc vs linearised at t_out: '
          f'{abs(X["c_out"][0] - lam_lin(X["t_out"])) / abs(lam_lin(X["t_out"])):.1e}, |Im|/|Re| = {X["chi"]:.1e}, '
          f'far side at t_p - 1: {far.sol(t_cmp)[0]:.10f} (linearised {lam_lin(t_cmp):.10f})')

print('(c) the rider of C4: da/dt = -kappa a/(t - t_p) on an arc gives a(t_out)/a(t_in) = exp(-+ i pi kappa)')
for kap in (0.047, 0.088, 0.5, 0.953, 1.03):
    tp, R = -3.0, 0.05
    def rhs(th, a, sg=1):
        z = R * np.exp(1j * sg * th)
        return (1j * sg * z) * (-kap * a / z)
    r = solve_ivp(rhs, (0, math.pi), [1 + 0j], method='DOP853', rtol=1e-13, atol=1e-15)
    a = r.y[0, -1]
    print(f'    kappa = {kap:5.3f}: Re = {a.real:+.8f} (cos(pi kappa) = {math.cos(math.pi * kap):+.8f}), Im = {a.imag:+.8f}, '
          f'|Im/Re| = {abs(a.imag / a.real) if abs(a.real) > 1e-12 else float("inf"):.3f}')
