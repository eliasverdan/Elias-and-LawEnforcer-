"""Main-session check of referee A's M1 (11 Nov 2026). Own code, own model; no record engine is used.

Claim checked: in a two-block O(n1) x O(n2) scalar model at one loop, started from zero couplings with constant
sources, the draft's crossing rule (complex arc round the pole, real part taken at t_out, real flow restarted)
gives a far-side result that depends on lambda_x, while carrying the complex continuation down and reading the
real part at each scale does not.

V = (1/4) (l11 r1^2 + 2 l12 r1 r2 + l22 r2^2), r_a = |phi_a|^2.
16 pi^2 dl11/dt = 2[(n1+8) l11^2 + n2 l12^2] + s11
16 pi^2 dl22/dt = 2[(n2+8) l22^2 + n1 l12^2] + s22
16 pi^2 dl12/dt = 2[(n1+2) l11 l12 + (n2+2) l22 l12 + 4 l12^2] + s12
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

K16 = 16 * math.pi ** 2
N1, N2 = 120, 8
S = np.array([0.5, 0.05, 0.02])          # s11, s12, s22


def beta(t, y):
    l11, l12, l22 = y
    return np.array([
        2 * ((N1 + 8) * l11 ** 2 + N2 * l12 ** 2) + S[0],
        2 * ((N1 + 2) * l11 * l12 + (N2 + 2) * l22 * l12 + 4 * l12 ** 2) + S[1],
        2 * ((N2 + 8) * l22 ** 2 + N1 * l12 ** 2) + S[2],
    ]) / K16


def real_down(y0, t0, t1, events=None):
    return solve_ivp(beta, (t0, t1), y0, method='DOP853', rtol=1e-12, atol=1e-15, events=events, dense_output=True)


def approach(lam_x):
    """from zero couplings at t = 0 down to l11 = -lam_x; returns t_in, y_in and a pole estimate."""
    ev = lambda t, y: y[0] + lam_x
    ev.terminal = True
    sol = real_down(np.zeros(3), 0.0, -400.0, events=ev)
    t_in = sol.t_events[0][0]; y_in = sol.y_events[0][0]
    # pole estimate from 1/l11 linear in t: d(1/l11)/dt = -beta11/l11^2
    d = -beta(t_in, y_in)[0] / y_in[0] ** 2
    t_p = t_in - (1.0 / y_in[0]) / d
    return t_in, y_in, t_p


def arc(t_in, y_in, t_p, sign=+1):
    """integrate along t = t_p + R exp(i sign theta), theta in [0, pi]."""
    R = t_in - t_p
    def rhs(theta, y):
        t = t_p + R * np.exp(1j * sign * theta)
        return beta(t, y) * (1j * sign * R * np.exp(1j * sign * theta))
    sol = solve_ivp(rhs, (0.0, math.pi), y_in.astype(complex), method='DOP853', rtol=1e-12, atol=1e-15)
    return t_p - R, sol.y[:, -1]


def complex_down(y0, t0, t1):
    return solve_ivp(beta, (t0, t1), y0.astype(complex), method='DOP853', rtol=1e-12, atol=1e-15).y[:, -1]


print(f'two-block model n = ({N1}, {N2}), sources {S.tolist()}; kappa = (n1+2)/(n1+8) = {(N1 + 2) / (N1 + 8):.4f}')
ref_tp = None
rows = []
for lam_x in (1, 3, 10, 30, 100, 300):
    t_in, y_in, t_p = approach(lam_x)
    t_out, y_up = arc(t_in, y_in, t_p, +1)
    _, y_lo = arc(t_in, y_in, t_p, -1)
    conj_err = np.max(np.abs(y_up - np.conj(y_lo)))
    if ref_tp is None:
        ref_tp = t_p
    t_read = t_p - 2.0
    # (i) the draft's rule: real part at t_out, real restart
    y_restart = real_down(y_up.real.copy(), t_out, t_read).y[:, -1]
    # (ii) carry the complex continuation, read the real part at t_read
    y_carry = complex_down(y_up, t_out, t_read)
    chi = np.linalg.norm(y_up.imag) / np.linalg.norm(y_up.real)
    rows.append((lam_x, t_p, conj_err, chi, y_restart, y_carry))
    print(f'lambda_x {lam_x:>4}: t_p {t_p:.6f}  arcs conjugate to {conj_err:.1e}  chi {chi:.4f}')
    print(f'     at t_p - 2:  restart  l11 {y_restart[0]:.6f}  l12 {y_restart[1]:.6f}  l22 {y_restart[2]:+.6f}')
    print(f'                  carried  l11 {y_carry[0].real:.6f}  l12 {y_carry[1].real:.6f}  l22 {y_carry[2].real:+.6f}'
          f'   (Im l22 {y_carry[2].imag:+.2e})')
l22_restart = [r[4][2] for r in rows]
l22_carry = [r[5][2].real for r in rows]
print()
print(f'l22 at t_p - 2, restart rule: spread over lambda_x = {max(l22_restart) - min(l22_restart):.3e} '
      f'(values {min(l22_restart):+.5f} to {max(l22_restart):+.5f})')
print(f'l22 at t_p - 2, carried     : spread over lambda_x = {max(l22_carry) - min(l22_carry):.3e}')
k = (N1 + 2) / (N1 + 8)
print(f'sin^2(pi kappa) = {math.sin(math.pi * k) ** 2:.4f}')
