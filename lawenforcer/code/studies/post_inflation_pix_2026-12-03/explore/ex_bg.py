"""PRE-FREEZE EXPLORATION (disclosed): plateau inflaton backgrounds (E- and T-model alpha attractors) fixed by H_*, and the
exact Bunch-Davies spread of a light field with m^2 = xi R through the end of inflation. Not scored."""
import math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hankel1
MP = 2.435e18; A_S = 2.1e-9; MR = 4.518e13; PI = math.pi
T0 = time.time()


def model(kind, alpha):
    c = math.sqrt(2 / (3 * alpha))
    if kind == 'E':
        V = lambda p: (1 - np.exp(-c * p)) ** 2
        dV = lambda p: 2 * c * np.exp(-c * p) * (1 - np.exp(-c * p))
    else:
        b = 1 / math.sqrt(6 * alpha)
        V = lambda p: np.tanh(b * p) ** 2
        dV = lambda p: 2 * b * np.tanh(b * p) / np.cosh(b * p) ** 2
    return V, dV    # V in units of V0, phi in M_P


def slowroll(kind, alpha, Nstar):
    V, dV = model(kind, alpha)
    eps = lambda p: 0.5 * (dV(p) / V(p)) ** 2
    pe = brentq(lambda p: eps(p) - 1, 1e-3, 50)
    N = lambda p: solve_ivp(lambda q, y: [V(q) / dV(q)], (pe, p), [0], rtol=1e-10).y[0, -1]
    ps = brentq(lambda p: N(p) - Nstar, pe + 1e-6, 200)
    r = 16 * eps(ps)
    Hs = PI * MP * math.sqrt(A_S * r / 2)
    return dict(phi_end=pe, phi_star=ps, r=r, H_star=Hs, V0=3 * Hs ** 2 * MP ** 2 / V(ps))


def alpha_for(kind, Hs, Nstar):
    f = lambda la: slowroll(kind, math.exp(la), Nstar)['H_star'] / Hs - 1
    return math.exp(brentq(f, math.log(0.05), math.log(200), xtol=1e-10))


def background(kind, alpha, Nstar, N_after=4.0):
    """exact background in N from N_* + 6 before the end to N_after after; returns arrays N (0 at eps = 1), H, R."""
    sr = slowroll(kind, alpha, Nstar)
    V, dV = model(kind, alpha); V0 = sr['V0'] / MP ** 2 / MP ** 2     # V0 in M_P^4
    # start on slow roll at N_* + 2 before end (CMB pivot exits at N_*)
    p0 = brentq(lambda p: solve_ivp(lambda q, y: [V(q) / dV(q)], (sr['phi_end'], p), [0], rtol=1e-10).y[0, -1] - (Nstar + 2), sr['phi_end'], 300)
    # cosmic time in units of 1/M_P; y = phi, phidot
    def rhs(t, y):
        p, pd, lna = y
        H = math.sqrt((0.5 * pd * pd + V0 * V(p)) / 3)
        return [pd, -3 * H * pd - V0 * dV(p), H]
    pd0 = -V0 * dV(p0) / (3 * math.sqrt(V0 * V(p0) / 3))
    def ev_end(t, y):
        p, pd, _ = y; H2 = (0.5 * pd * pd + V0 * V(p)) / 3
        return 0.5 * pd * pd / H2 - 1.0      # eps = phidot^2 / (2 H^2) = 1
    ev_end.terminal = True; ev_end.direction = 1
    H0 = math.sqrt(V0 * V(p0) / 3)
    s1 = solve_ivp(rhs, (0, 1e4 / H0), [p0, pd0, 0.0], method='DOP853', rtol=1e-10, atol=1e-14, events=ev_end, dense_output=True)
    te = s1.t_events[0][0]; ye = s1.y_events[0][0]; Ne = ye[2]
    Hend = math.sqrt((0.5 * ye[1] ** 2 + V0 * V(ye[0])) / 3)
    def ev_after(t, y): return y[2] - Ne - N_after
    ev_after.terminal = True
    s2 = solve_ivp(rhs, (te, te + 1e7 / Hend), ye, method='DOP853', rtol=1e-10, atol=1e-16, events=ev_after, dense_output=True, max_step=0.05 / math.sqrt(V0))
    t = np.concatenate([s1.t, s2.t[1:]]); Y = np.concatenate([s1.y, s2.y[:, 1:]], axis=1)
    p, pd, lna = Y
    H = np.sqrt((0.5 * pd * pd + V0 * V(p)) / 3)
    R = (4 * V0 * V(p) - pd * pd)          # R = (4V - phidot^2)/M_P^2 in M_P^2 units
    return dict(sr=sr, N=lna - Ne, H=H * MP, R=R * MP ** 2, t=t, Hend=Hend * MP, m_phi=None, s1=s1, s2=s2, Ne=Ne, V0=V0)


if __name__ == '__main__':
    for kind in ('E', 'T'):
        for hs in (0.3468, 0.40, 0.4515):
            Ns = 56.0
            a = alpha_for(kind, hs * MR, Ns)
            bg = background(kind, a, Ns, 3.0)
            i = np.argmin(np.abs(bg['N']))
            print(f'{kind} H*={hs} alpha {a:.3f} r {bg["sr"]["r"]:.4e} H_end/H_* {bg["Hend"] / (hs * MR):.3f} '
                  f'R/H^2 at end {bg["R"][i] / bg["H"][i] ** 2:.3f} npts {len(bg["N"])} ({time.time() - T0:.1f} s)', flush=True)
