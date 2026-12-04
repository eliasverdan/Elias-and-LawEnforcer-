"""Test QG-I: common functions. Frozen protocol: QG_I_FROZEN.txt (same folder); item labels (C, I, P, K) refer to it.

Units: GeV unless stated; the background (P1) is solved in units m = Mbar = 1 and rescaled.
Run with the system Python 3.11 (numpy, scipy); see qg_i_run.py.
"""
import hashlib
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erfcinv

HERE = os.path.dirname(os.path.abspath(__file__))
FROZEN = os.path.join(HERE, 'QG_I_FROZEN.txt')
MARKER = b'(Post-run notes follow below this line; nothing above it was changed after the freeze.)'
SHA_EXPECTED = '3df901d492de69e4eca9cee8cf0d25fa177af16dd68140ab261859d1d1b93e47'
GW_DIR = os.path.normpath(os.path.join(HERE, '..', '..', 'vacuum_gw_2026-10', 'working'))


def check_freeze():
    """Recompute the frozen prefix's sha256 and abort on a mismatch (header of QG_I_FROZEN.txt)."""
    data = open(FROZEN, 'rb').read()
    if data.count(MARKER) != 1:
        raise SystemExit('ABORT: marker count %d' % data.count(MARKER))
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest()
    if h != SHA_EXPECTED:
        raise SystemExit('ABORT: frozen prefix sha256 %s != %s' % (h, SHA_EXPECTED))
    return h


# ---------------------------------------------------------------------------------------------------------------- C1, I
MBAR = 2.435e18                      # reduced Planck mass (C1)
GSTAR = 106.75                       # g* at T_RH (I5) and g_th (P3)
A_S = 2.10e-9                        # I1
KSTAR = 0.05                         # Mpc^-1 (I1, P3)
T0_K = 2.7255                        # K (P3)
KB_GEV = 8.617333262e-14             # GeV/K
MPC_M = 3.0856775814913673e22        # m
HBARC_GEV_M = 1.973269804e-16        # GeV m
HBAR_GEV_S = 6.582119569e-25         # GeV s
GS0 = 43.0 / 11.0                    # P3

DATA = {                             # I1: (n_s mean, sigma, sigma_r)
    'P-ACT-LB-BK18': (0.9743, 0.0034, 0.038 / 1.96),
    'P-ACT-LB-BK18 (abstract rounding)': (0.974, 0.003, 0.038 / 1.96),
    'CMB-SPA (+BK18 r)': (0.9679, 0.0033, 0.036 / 1.96),
}

MU0 = 9.766e14                       # I2: matching scale Lambda (GeV)
GW_B = 0.02860248                    # I2 (T2, kappa_ref)
GW_RHO = 0.15377091                  # I2, units mu0
GW_D2 = 5.4106e-3                    # I2, units mu0^2

M_R = 4.52e13                        # I3
T_G = 3.4754e12                      # I3
H2_BAND = (5e11, 2e12)               # I3 (BAU-E)
XI_BD_WINDOW = (0.1, 1.7)            # I4

# I5: one-loop SM couplings for the anomaly channel
MZ = 91.19
ALPHA_S_MZ = 0.1180
INV_ALPHA_EM_MZ = 127.95
SIN2W = 0.2312
B_SM = (41.0 / 10.0, -19.0 / 6.0, -7.0)          # GUT-normalised U(1), SU(2), SU(3)
N_ADJ = (1, 3, 8)


# --------------------------------------------------------------------------------------------------------- P1 background
def V_units(x):
    """Starobinsky potential in units m = Mbar = 1: V = (3/4)(1 - e^{-x})^2, x = sqrt(2/3) phi."""
    return 0.75 * (1.0 - np.exp(-x))**2


def dV_dphi_units(x):
    return 1.5 * math.sqrt(2.0 / 3.0) * (1.0 - np.exp(-x)) * np.exp(-x)


def eps_V(x):
    return (4.0 / 3.0) / (np.exp(x) - 1.0)**2


def eta_V(x):
    return (4.0 / 3.0) * (2.0 - np.exp(x)) / (np.exp(x) - 1.0)**2


class Background:
    """E-frame Starobinsky background (P1), units m = Mbar = 1, cosmic time t (units 1/m)."""

    def __init__(self, x_init=7.0, extend_after_end=None):
        s23 = math.sqrt(2.0 / 3.0)
        phi0 = x_init / s23
        H0 = math.sqrt(V_units(x_init) / 3.0)
        dphi0 = -dV_dphi_units(x_init) / (3.0 * H0)          # slow-roll attractor

        def rhs(t, y):
            phi, dphi, N = y
            x = s23 * phi
            H = math.sqrt((0.5 * dphi**2 + V_units(x)) / 3.0)
            return [dphi, -3.0 * H * dphi - dV_dphi_units(x), H]

        def eps_event(t, y):
            phi, dphi, N = y
            x = s23 * phi
            H2 = (0.5 * dphi**2 + V_units(x)) / 3.0
            return 0.5 * dphi**2 / H2 - 1.0
        eps_event.terminal = True
        eps_event.direction = 1

        sol = solve_ivp(rhs, (0.0, 1e6), [phi0, dphi0, 0.0], method='DOP853', rtol=1e-11, atol=1e-13,
                        events=eps_event, dense_output=True)
        if sol.status != 1:
            raise RuntimeError('background: end of inflation not reached')
        self.sol = sol
        self.t_end = sol.t_events[0][0]
        yend = sol.y_events[0][0]
        self.N_end_total = yend[2]
        self.x_end = s23 * yend[0]
        self.H_end = math.sqrt((0.5 * yend[1]**2 + V_units(self.x_end)) / 3.0)
        self.eps_end = 0.5 * yend[1]**2 / self.H_end**2
        self.x_init = x_init
        # dense table in t
        ts = np.concatenate([np.linspace(0.0, self.t_end, 400001)])
        Y = sol.sol(ts)
        self.t = ts
        self.x = s23 * Y[0]
        self.dx = s23 * Y[1]
        self.H = np.sqrt((0.5 * Y[1]**2 + V_units(self.x)) / 3.0)
        self.Nfrom_start = Y[2]
        self.N = self.N_end_total - Y[2]                       # e-folds to the end (E frame)
        self.Omega = np.exp(self.x / 2.0)
        self.R_J = 3.0 * (np.exp(self.x) - 1.0)                 # units m^2 (C3)
        self.H_J = self.Omega * (self.H - 0.5 * self.dx)         # J-frame expansion rate, units m
        self.N_J = self.N + 0.5 * (self.x - self.x_end)          # ln(a_J,end/a_J), a_J = a_E/Omega
        self.extend = None
        if extend_after_end is not None:
            # continue past the end (no event) for dN = extend_after_end e-folds: x(t) oscillation, for check (c)
            def stop_N(t, y):
                return y[2] - (self.N_end_total + extend_after_end)
            stop_N.terminal = True
            sol2 = solve_ivp(rhs, (self.t_end, self.t_end + 1e4), list(yend), method='DOP853', rtol=1e-11, atol=1e-13,
                             events=stop_N, dense_output=True)
            tt = np.linspace(self.t_end, sol2.t[-1], 20001)
            YY = sol2.sol(tt)
            self.extend = dict(t=tt, x=s23 * YY[0], N_after=YY[2] - self.N_end_total)

    def at_N(self, N):
        """Interpolate quantities at N e-folds before the end (E frame). N must lie in the table."""
        order = np.argsort(self.N)
        Ns = self.N[order]
        out = {}
        for name in ('x', 'H', 'Omega', 'R_J', 'H_J', 'N_J', 'dx'):
            out[name] = float(np.interp(N, Ns, getattr(self, name)[order]))
        return out


# ---------------------------------------------------------------------------------------------------- P2, P3, I5, I6
def m_from_As(x_star, As=A_S):
    """P2: A_s = V/(24 pi^2 Mbar^4 eps_V) with V = (3/4) m^2 Mbar^2 (1 - e^{-x})^2; returns m in GeV."""
    m_over_M = math.sqrt(32.0 * math.pi**2 * As * eps_V(x_star)) / (1.0 - math.exp(-x_star))
    return m_over_M * MBAR


def alphas_at(mu):
    """I5: one-loop SM couplings (GUT-normalised alpha_1, alpha_2, alpha_3) at mu (GeV)."""
    inv1 = 0.6 * (1.0 - SIN2W) * INV_ALPHA_EM_MZ
    inv2 = SIN2W * INV_ALPHA_EM_MZ
    inv3 = 1.0 / ALPHA_S_MZ
    L = math.log(mu / MZ)
    invs = [inv - b / (2.0 * math.pi) * L for inv, b in zip((inv1, inv2, inv3), B_SM)]
    return [1.0 / v for v in invs]


def gamma_H(m, xi_bd):
    """I5: scalaron -> light Higgs doublet (4 real), (1 - 6 xi_BD)^2 m^3/(48 pi Mbar^2)."""
    return (1.0 - 6.0 * xi_bd)**2 * m**3 / (48.0 * math.pi * MBAR**2)


def gamma_A(m, normalisation=1536.0):
    """I5: trace anomaly, m^3 sum N b^2 alpha^2/(normalisation pi^3 Mbar^2); 1536 (derived) or 768 (GT, V-GT)."""
    al = alphas_at(m / 2.0)
    s = sum(n * b**2 * a**2 for n, b, a in zip(N_ADJ, B_SM, al))
    return m**3 * s / (normalisation * math.pi**3 * MBAR**2)


def gamma_N_opt(m):
    """I5: one Majorana neutrino at M^2 = m^2/10: M^2 m (1 - 4M^2/m^2)^{3/2}/(96 pi Mbar^2)."""
    M2 = m**2 / 10.0
    return M2 * m * (1.0 - 4.0 * M2 / m**2)**1.5 / (96.0 * math.pi * MBAR**2)


def T_from_gamma(G):
    return (90.0 / (math.pi**2 * GSTAR))**0.25 * math.sqrt(G * MBAR)


def gamma_from_T(T):
    return T**2 / (math.sqrt(90.0 / (math.pi**2 * GSTAR)) * MBAR)


def c_tmax(gstar=GSTAR):
    """I6: c = (3/8)^{2/5} (40/pi^2)^{1/8} g*^{-1/8}."""
    return (3.0 / 8.0)**0.4 * (40.0 / math.pi**2)**0.125 * gstar**-0.125


def T_max(T_RH, H_end):
    return c_tmax() * (T_RH**2 * H_end * MBAR)**0.25


def kstar_GeV(k_mpc):
    return k_mpc * HBARC_GEV_M / MPC_M


def nrule_constant(k_mpc):
    """P3's constant: ln(T_0/k_*) + (1/3) ln g_s0 - (1/4) ln(30/pi^2) - (1/2) ln 3."""
    T0 = T0_K * KB_GEV
    return (math.log(T0 / kstar_GeV(k_mpc)) + math.log(GS0) / 3.0 - 0.25 * math.log(30.0 / math.pi**2)
            - 0.5 * math.log(3.0))


def planck_constant(h=0.674):
    """K3: the same constant with ln(k_*/(a_0 H_0)) separated out: ln(T_0/H_0) + ... (Planck's '67')."""
    T0 = T0_K * KB_GEV
    H0 = 100.0 * h * 1e3 / MPC_M * HBAR_GEV_S
    return math.log(T0 / H0) + math.log(GS0) / 3.0 - 0.25 * math.log(30.0 / math.pi**2) - 0.5 * math.log(3.0)


def N_rule(V_star, rho_end, T_RH, k_mpc=KSTAR):
    """P3 (Planck 2018 X eq. 47, w_int = 0)."""
    rho_th = math.pi**2 / 30.0 * GSTAR * T_RH**4
    return (nrule_constant(k_mpc) + 0.25 * math.log(V_star**2 / (MBAR**4 * rho_end))
            + math.log(rho_th / rho_end) / 12.0 - math.log(GSTAR) / 12.0)


def solve_history(bg, T_of_m, k_mpc=KSTAR, N_start=55.0, tol=1e-6, maxit=200):
    """P3 fixed point: N_* -> x_* -> m (P2) -> T_RH = T_of_m(m) -> N_*. Returns a dict."""
    N = N_start
    for it in range(maxit):
        q = bg.at_N(N)
        m = m_from_As(q['x'])
        T_RH = T_of_m(m)
        V_star = 0.75 * m**2 * MBAR**2 * (1.0 - math.exp(-q['x']))**2
        H_end = bg.H_end * m
        rho_end = 3.0 * MBAR**2 * H_end**2
        N_new = N_rule(V_star, rho_end, T_RH, k_mpc)
        if abs(N_new - N) < tol:
            N = N_new
            break
        N = N_new
    else:
        raise RuntimeError('N rule did not converge')
    q = bg.at_N(N)
    m = m_from_As(q['x'])
    return dict(N=N, x=q['x'], m=m, T_RH=T_of_m(m), H_end=bg.H_end * m, iterations=it + 1,
                H_E=q['H'] * m, H_J=q['H_J'] * m, Omega=q['Omega'], R_J=q['R_J'] * m**2, N_J=q['N_J'])


# ------------------------------------------------------------------------------------------------------------ P4, P5
def abp(N, alpha):
    """ABP eq. 7.3: r = 24/(N^2 (2 + alpha)), n_T = -3/(N^2 (2 + alpha)), n_s - 1 = -2/N."""
    return dict(n_s=1.0 - 2.0 / N, r=24.0 / (N**2 * (2.0 + alpha)), n_T=-3.0 / (N**2 * (2.0 + alpha)))


def ns_slowroll(x):
    return 1.0 - 6.0 * eps_V(x) + 2.0 * eta_V(x)


def statistic(n_s, r, mean, sigma, sigma_r, rho=0.0):
    """P5: dchi2, CL and s for the Gaussian (n_s) x half-Gaussian (r >= 0) posterior; rho != 0 is the correlated variant,
    centred so that the n_s marginal keeps the published mean (E[n | r >= 0] = centre + rho sigma sqrt(2/pi))."""
    centre = mean - rho * sigma * math.sqrt(2.0 / math.pi)
    zn = (n_s - centre) / sigma
    zr = r / sigma_r
    dchi2 = (zn**2 - 2.0 * rho * zn * zr + zr**2) / (1.0 - rho**2)
    p = math.exp(-dchi2 / 2.0)                     # 1 - CL
    s = math.sqrt(2.0) * float(erfcinv(p))
    return dict(dchi2=dchi2, CL=1.0 - p, one_minus_CL=p, s=s)


def label_from_s(s):
    if s < 2.0:
        return 'CONSISTENT'
    if s <= 3.0:
        return 'TENSION'
    return 'EXCLUDED'


# ------------------------------------------------------------------------------------------------------------- GW (I2)
def gw_tolerance():
    """I2: tol = 2 B rho*^2/e (units mu0^2) and M_s (GeV) at kappa_ref (T2)."""
    return 2.0 * GW_B * GW_RHO**2 / math.e, math.sqrt(GW_D2) * MU0


def gw_band_tolerances():
    """I2: tol(kappa) at every T2 point with D7 true (gw_run1.json T2; gw_run2.json T2 reruns)."""
    out = {}
    d1 = json.load(open(os.path.join(GW_DIR, 'gw_run1.json')))
    for k, e in d1['T2'].items():
        if e.get('D7'):
            out[float(k)] = 2.0 * e['analytic']['B'] * e['radial']['rho']**2 / math.e
    d2 = json.load(open(os.path.join(GW_DIR, 'gw_run2.json')))
    for k, e in d2['reruns']['T2'].items():
        if e.get('D7'):
            out[float(k)] = 2.0 * e['analytic']['B'] * e['radial']['rho']**2 / math.e
    return dict(sorted(out.items()))
