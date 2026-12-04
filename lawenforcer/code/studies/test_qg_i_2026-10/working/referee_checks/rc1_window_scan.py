"""Referee check rc1(5) continued: the data label across the record's Higgs window with the exact Starobinsky n_s.
Own code (N rule as in rc1_nrule.py, exact n_s from a Mukhanov-Sasaki grid as in rc1_data.py, interpolated in N).
Reports, per xi_BD in [0.1, 1.7] and the conformal B1 ends, N_*, n_s (1 - 2/N and exact), and s on P-ACT-LB-BK18 and
CMB-SPA; and the xi_BD at which the P-ACT-LB-BK18 label changes from EXCLUDED to TENSION with the exact n_s.
"""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erfcinv

Mbar, gst, As = 2.435e18, 106.75, 2.10e-9
T0 = 2.7255 * 8.617333262e-14
GeV_per_invMpc = 1.973269804e-16 / 3.0856775814913673e22
C05 = (math.log(T0 / (0.05 * GeV_per_invMpc)) + math.log(43 / 11) / 3 - 0.25 * math.log(30 / math.pi**2)
       - 0.5 * math.log(3))


def V(x):
    return 0.75 * (1 - math.exp(-x))**2


def dV(x):
    return 1.5 * math.sqrt(2 / 3) * (1 - math.exp(-x)) * math.exp(-x)


def bg_rhs(N, y):
    phi, p = y
    x = math.sqrt(2 / 3) * phi
    return [p, -(3 - 0.5 * p * p) * (p + dV(x) / V(x))]


def ev(N, y):
    return 0.5 * y[1]**2 - 1


ev.terminal, ev.direction = True, 1
x0 = 6.0
bg = solve_ivp(bg_rhs, (0, 3000), [x0 / math.sqrt(2 / 3), -dV(x0) / V(x0)], method='DOP853', rtol=1e-13, atol=1e-15,
               events=ev, dense_output=True)
Nend = bg.t_events[0][0]
pe = bg.y_events[0][0]
He = math.sqrt(V(math.sqrt(2 / 3) * pe[0]) / (3 - 0.5 * pe[1]**2))


def bgq(N):
    phi, p = bg.sol(N)
    x = math.sqrt(2 / 3) * phi
    eps = 0.5 * p * p
    H = math.sqrt(V(x) / (3 - eps))
    return phi, p, -(3 - eps) * (p + dV(x) / V(x)), H, eps


def aH(N):
    return math.exp(N - Nend) * bgq(N)[3]


def Nexit(lnk):
    lo, hi = 0.0, Nend
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.log(aH(mid)) < lnk:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def P_of_lnk(lnk, start=300.0):
    k = math.exp(lnk)
    Ne = Nexit(lnk)
    Ni, Nf = Ne - math.log(start), min(Ne + math.log(1e3), Nend - 0.05)

    def rhs(N, y):
        phi, p, Rr, RrN, Ri, RiN = y
        x = math.sqrt(2 / 3) * phi
        eps = 0.5 * p * p
        H = math.sqrt(V(x) / (3 - eps))
        pp = -(3 - eps) * (p + dV(x) / V(x))
        fr = 3 - eps + 2 * pp / p
        kk = (k / (math.exp(N - Nend) * H))**2
        return [p, pp, RrN, -fr * RrN - kk * Rr, RiN, -fr * RiN - kk * Ri]
    phi, p, pp, H, eps = bgq(Ni)
    a = math.exp(Ni - Nend)
    z = a * abs(p)
    v = 1 / math.sqrt(2 * k)
    sol = solve_ivp(rhs, (Ni, Nf), [phi, p, v / z, -(v / z) * (1 + pp / p), 0.0, -k * v / z / (a * H)],
                    method='DOP853', rtol=1e-11, atol=1e-30)
    return k**3 * (sol.y[2, -1]**2 + sol.y[4, -1]**2) / (2 * math.pi**2)


def ns_exact(Nstar, h=0.04):
    lnk = math.log(aH(Nend - Nstar))
    return 1 + (math.log(P_of_lnk(lnk + h)) - math.log(P_of_lnk(lnk - h))) / (2 * h)


Ngrid = np.arange(49.0, 56.01, 0.5)
nsgrid = np.array([ns_exact(N) for N in Ngrid])
print('exact n_s grid (N_*: n_s):', ', '.join('%.1f: %.5f' % t for t in zip(Ngrid, nsgrid)))


def ns_of(N):
    return float(np.interp(N, Ngrid, nsgrid))


def x_at(Nb):
    return math.sqrt(2 / 3) * bg.sol(Nend - Nb)[0]


def m_of(x):
    epsV = (4 / 3) / (math.exp(x) - 1)**2
    return math.sqrt(As * 24 * math.pi**2 * epsV / 0.75) / (1 - math.exp(-x)) * Mbar


def alphas(mu):
    L = math.log(mu / 91.19)
    return (1 / (0.6 * (1 - 0.2312) * 127.95 - 4.1 / (2 * math.pi) * L), 1 / (0.2312 * 127.95 + (19 / 6) / (2 * math.pi) * L),
            1 / (1 / 0.1180 + 7 / (2 * math.pi) * L))


def GA(m):
    a1, a2, a3 = alphas(m / 2)
    return (16.81 * a1**2 + 3 * (19 / 6)**2 * a2**2 + 392 * a3**2) * m**3 / (1536 * math.pi**3 * Mbar**2)


def GH(m, xi):
    return (1 - 6 * xi)**2 * m**3 / (48 * math.pi * Mbar**2)


def GN(m):
    return (m * m / 10) * m * (0.6)**1.5 / (96 * math.pi * Mbar**2)


def TRH(G):
    return (90 / (math.pi**2 * gst))**0.25 * math.sqrt(G * Mbar)


def solveN(Tfun):
    N = 52.0
    for _ in range(100):
        x = x_at(N)
        m = m_of(x)
        Vs = 0.75 * m * m * Mbar**2 * (1 - math.exp(-x))**2
        rho_end = 3 * Mbar**2 * (He * m)**2
        T = Tfun(m)
        Nn = (C05 + 0.25 * math.log(Vs**2 / (Mbar**4 * rho_end))
              + math.log(math.pi**2 / 30 * gst * T**4 / rho_end) / 12 - math.log(gst) / 12)
        if abs(Nn - N) < 1e-9:
            break
        N = Nn
    return Nn, T


def s_stat(ns, r, mean, sig, sr):
    d = ((ns - mean) / sig)**2 + (r / sr)**2
    return math.sqrt(2) * float(erfcinv(math.exp(-d / 2)))


def lab(s):
    return 'CONSISTENT' if s < 2 else ('TENSION' if s <= 3 else 'EXCLUDED')


print('\n%-22s %-8s %-11s %-9s %-9s %-7s %-10s %-7s %-10s %-7s' % ('case', 'N_*', 'T_RH', 'ns(1-2/N)', 'ns(exact)',
                                                                   's_P(lo)', 'label', 's_P(ex)', 'label', 's_SPA(ex)'))
rows = [('B1a conformal', lambda m: TRH(GA(m))), ('B1b conformal + N', lambda m: TRH(GA(m) + GN(m)))]
for xi in (0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.3, 1.7):
    rows.append(('xi_BD = %.2f' % xi, lambda m, xi=xi: TRH(GA(m) + GH(m, xi))))
res = []
for name, f in rows:
    N, T = solveN(f)
    nl, ne = 1 - 2 / N, ns_of(N)
    sl = s_stat(nl, 8 / N**2, 0.9743, 0.0034, 0.038 / 1.96)
    se = s_stat(ne, 8 / N**2, 0.9743, 0.0034, 0.038 / 1.96)
    ss = s_stat(ne, 8 / N**2, 0.9679, 0.0033, 0.036 / 1.96)
    res.append((name, N, se))
    print('%-22s %-8.3f %-11.3e %-9.5f %-9.5f %-7.3f %-10s %-7.3f %-10s %-7.3f' % (name, N, T, nl, ne, sl, lab(sl), se,
                                                                               lab(se), ss))
# xi_BD where s_exact = 3
xs = np.linspace(0.1, 1.7, 161)
se_x = []
for xi in xs:
    N, T = solveN(lambda m, xi=xi: TRH(GA(m) + GH(m, xi)))
    se_x.append(s_stat(ns_of(N), 8 / N**2, 0.9743, 0.0034, 0.038 / 1.96))
se_x = np.array(se_x)
if se_x.min() < 3 < se_x.max():
    i = np.where(se_x < 3)[0][0]
    print('\nexact n_s: P-ACT-LB-BK18 s = 3 at xi_BD = %.3f (EXCLUDED below, TENSION above, inside the window [0.1, 1.7])'
          % float(np.interp(3.0, se_x[::-1], xs[::-1])))
print('s(exact) over the window [0.1, 1.7]: %.3f to %.3f' % (se_x.min(), se_x.max()))
