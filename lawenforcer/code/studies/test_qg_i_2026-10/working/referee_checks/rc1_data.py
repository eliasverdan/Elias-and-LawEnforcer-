"""Referee check rc1(5): the data statistic, its inputs, and the accuracy of n_s = 1 - 2/N (own code).

A. The statistic: Gaussian(n_s) x half-Gaussian(r >= 0); HPD level CL = 1 - exp(-dchi2/2) checked by Monte Carlo
   (also for the correlated, truncated variant); s = sqrt2 erfinv(CL).
B. s for every case from N_* (run 1), P-ACT-LB-BK18 and CMB-SPA, with the frozen variants applied to CMB-SPA too.
C. The exact Starobinsky scalar spectrum: Mukhanov-Sasaki integration on the exact background (E frame, eps_H = 1 end),
   n_s = dlnP/dlnk at k_* = a H at N_* e-folds before the end; second-order Hubble-flow formula; first-order SR.
   (ABP: the scalar spectrum at alpha = 1 is Starobinsky's; r and n_T are not needed to this accuracy.)
D. s with the exact n_s; other published n_s values as context (P-ACT without BAO; DESI DR2 and CMB-SPA + DESI as quoted
   by Ellis-Garcia-Olive-Verner arXiv:2510.18656 eq. 14 and text, read 20 Oct 2026).
E. Calibration (K8) and what ACT's '2 sigma boundary' implies for the posterior centre.
"""
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erfinv, erfcinv

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = json.load(open(os.path.join(HERE, '..', 'qg_i_run1.json')))
rng = np.random.default_rng(12345)

print('=' * 110)
print('rc1_data: statistic, inputs, and n_s accuracy (own code)')
print('=' * 110)
PACT = (0.9743, 0.0034, 0.038 / 1.96)
SPA = (0.9679, 0.0033, 0.036 / 1.96)


def s_stat(ns, r, mean, sig, sr, rho=0.0):
    centre = mean - rho * sig * math.sqrt(2 / math.pi)
    zn = (ns - centre) / sig
    zr = r / sr
    d = (zn * zn - 2 * rho * zn * zr + zr * zr) / (1 - rho * rho)
    p = math.exp(-d / 2)
    return math.sqrt(2) * float(erfcinv(p)), d


def lab(s):
    return 'CONSISTENT' if s < 2 else ('TENSION' if s <= 3 else 'EXCLUDED')


# ---------------------------------------------------------------------------------------------------------------- A
print('\nA. HPD level by Monte Carlo (B1b point; 2e6 samples of the truncated posterior)')
h = [c for c in RUN['cases'] if c['name'] == 'B1b'][0]
for rho in (0.0, 0.3, -0.3):
    mean, sig, sr = PACT
    centre = mean - rho * sig * math.sqrt(2 / math.pi)
    cov = np.array([[1, rho], [rho, 1]])
    z = rng.multivariate_normal([0, 0], cov, size=4000000)
    z = z[z[:, 1] >= 0][:2000000]
    ns = centre + sig * z[:, 0]
    r = sr * z[:, 1]
    inv = np.linalg.inv(cov)

    def d2(n_, r_):
        a = np.stack([(n_ - centre) / sig, r_ / sr])
        return np.einsum('i...,ij,j...->...', a, inv, a)
    dpt = float(d2(np.array(h['n_s']), np.array(h['r'])))
    frac_inside = float(np.mean(d2(ns, r) < dpt))
    s_mc = math.sqrt(2) * erfinv(frac_inside) if frac_inside < 1 else float('inf')
    s_an, _ = s_stat(h['n_s'], h['r'], *PACT, rho=rho)
    print('   rho = %+.1f: MC CL = %.6f (1 - CL = %.2e), analytic 1 - exp(-dchi2/2) = %.6f; s(MC) = %.3f, s(an) = %.3f;'
          ' n_s marginal mean of samples = %.5f' % (rho, frac_inside, 1 - frac_inside, 1 - math.exp(-dpt / 2), s_mc,
                                                   s_an, ns.mean()))

# ---------------------------------------------------------------------------------------------------------------- B
print('\nB. s per case (run-1 n_s = 1 - 2/N, r = 8/N^2); CMB-SPA with the frozen variants applied as well')
print('   %-7s %-8s %-9s | %-6s %-9s | %-6s %-11s %-7s %-7s %-7s %-22s' % ('case', 'N_*', 'n_s', 'sPACT', 'label',
                                                                         'sSPA', 'label', 'rho+.3', 'rho-.3', 'SR',
                                                                         'SPA near boundary?'))
for c in RUN['cases']:
    sP, _ = s_stat(c['n_s'], c['r'], *PACT)
    sS, _ = s_stat(c['n_s'], c['r'], *SPA)
    vp, _ = s_stat(c['n_s'], c['r'], *SPA, rho=0.3)
    vm, _ = s_stat(c['n_s'], c['r'], *SPA, rho=-0.3)
    vsr, _ = s_stat(c['ns_sr'], c['r'], *SPA)
    shift = max(abs(vp - sS), abs(vm - sS))
    near = min(abs(sS - 2), abs(sS - 3)) < shift
    print('   %-7s %-8.3f %-9.5f | %-6.3f %-9s | %-6.3f %-11s %-7.3f %-7.3f %-7.3f %-22s' % (
        c['name'], c['N'], c['n_s'], sP, lab(sP), sS, lab(sS), vp, vm, vsr,
        'yes (rho variants)' if near else 'no'))


# ---------------------------------------------------------------------------------------------------------------- C
print('\nC. Exact Starobinsky scalar spectrum (Mukhanov-Sasaki), units Mbar = m = 1')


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


def bgq(N):
    phi, p = bg.sol(N)
    x = math.sqrt(2 / 3) * phi
    eps = 0.5 * p * p
    H = math.sqrt(V(x) / (3 - eps))
    pp = -(3 - eps) * (p + dV(x) / V(x))
    return phi, p, pp, H, eps


def aH(N):
    return math.exp(N - Nend) * bgq(N)[3]       # a = exp(N - Nend)


def Nexit(lnk):
    # solve ln(aH) = lnk for N (aH increasing during inflation)
    lo, hi = 0.0, Nend
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.log(aH(mid)) < lnk:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def P_of_lnk(lnk, start=300.0, stop=1e-3):
    k = math.exp(lnk)
    Ne = Nexit(lnk)
    Ni = Ne - math.log(start)          # k/(aH) ~ start
    Nf = min(Ne + math.log(1 / stop), Nend - 0.05)

    def rhs(N, y):
        phi, p, Rr, Rr_N, Ri, Ri_N = y
        x = math.sqrt(2 / 3) * phi
        eps = 0.5 * p * p
        H = math.sqrt(V(x) / (3 - eps))
        pp = -(3 - eps) * (p + dV(x) / V(x))
        fr = 3 - eps + 2 * pp / p
        kk = (k / (math.exp(N - Nend) * H))**2
        return [p, pp, Rr_N, -fr * Rr_N - kk * Rr, Ri_N, -fr * Ri_N - kk * Ri]
    phi, p, pp, H, eps = bgq(Ni)
    a = math.exp(Ni - Nend)
    z = a * abs(p)
    v = 1 / math.sqrt(2 * k)                   # Bunch-Davies, phase 0
    dlnz = 1 + pp / p
    R0 = v / z
    # dR/dN = (1/(aH)) (-i k v)/z - R dlnz/dN
    Rr0, Ri0 = R0, 0.0
    RrN = -Rr0 * dlnz
    RiN = -k * v / z / (a * H)
    sol = solve_ivp(rhs, (Ni, Nf), [bg.sol(Ni)[0], p, Rr0, RrN, Ri0, RiN], method='DOP853', rtol=1e-11, atol=1e-30)
    Rr, Ri = sol.y[2, -1], sol.y[4, -1]
    return k**3 * (Rr * Rr + Ri * Ri) / (2 * math.pi**2)


def ns_exact(Nstar, h=0.04):
    Ne = Nend - Nstar
    lnk = math.log(aH(Ne))
    Pp = P_of_lnk(lnk + h)
    Pm = P_of_lnk(lnk - h)
    return 1 + (math.log(Pp) - math.log(Pm)) / (2 * h)


def ns_flow2(Nstar):
    """Second-order Hubble-flow formula (Stewart-Lyth / Schwarz et al.) at the exit of k_*."""
    Ne = Nend - Nstar
    dN = 1e-3

    def e1(N):
        return bgq(N)[4]

    def e2(N):
        return (math.log(e1(N + dN)) - math.log(e1(N - dN))) / (2 * dN)

    def e3(N):
        return (math.log(e2(N + dN)) - math.log(e2(N - dN))) / (2 * dN)
    C = -2 + math.log(2) + 0.5772156649
    E1, E2, E3 = e1(Ne), e2(Ne), e3(Ne)
    first = 1 - 2 * E1 - E2
    second = first - 2 * E1**2 - (2 * C + 3) * E1 * E2 - C * E2 * E3
    return first, second


def ns_SRpot(Nstar):
    x = math.sqrt(2 / 3) * bg.sol(Nend - Nstar)[0]
    e = math.exp(x)
    return 1 - 6 * (4 / 3) / (e - 1)**2 + 2 * (4 / 3) * (2 - e) / (e - 1)**2


# convergence of the MS numerics
for st, hh in ((300.0, 0.04), (600.0, 0.04), (300.0, 0.02)):
    print('   convergence: start k/aH = %g, h = %g: n_s(N_* = 55) = %.6f' % (st, hh,
                                                                        1 + (math.log(P_of_lnk(math.log(aH(Nend - 55)) + hh, start=st)) - math.log(P_of_lnk(math.log(aH(Nend - 55)) - hh, start=st))) / (2 * hh)))
print('   %-7s %-8s %-10s %-10s %-11s %-11s %-11s %-11s' % ('', 'N_*', '1-2/N', 'SR(pot)', 'flow 1st', 'flow 2nd',
                                                         'MS exact', 'exact-(1-2/N)'))
exact = {}
for name, Ns in [('ref', 50.0), ('ref', 55.0), ('ref', 60.0)] + [(c['name'], c['N']) for c in RUN['cases']]:
    ne = ns_exact(Ns)
    f1, f2 = ns_flow2(Ns)
    if name != 'ref':
        exact[name] = ne
    print('   %-7s %-8.3f %-10.5f %-10.5f %-11.5f %-11.5f %-11.5f %+.5f' % (name, Ns, 1 - 2 / Ns, ns_SRpot(Ns), f1, f2, ne,
                                                                          ne - (1 - 2 / Ns)))

# ---------------------------------------------------------------------------------------------------------------- D
print('\nD. s with the exact Starobinsky n_s (r = 8/N^2 kept), and other published n_s values as context')
other = [('P-ACT (no BAO) 0.9709+-0.0038 [2503.14452 VIII.3]', (0.9709, 0.0038, 0.038 / 1.96)),
         ('P-ACT-LB2 (DESI DR2) 0.9752+-0.0030 [EGOV eq.14]', (0.9752, 0.0030, 0.038 / 1.96)),
         ('CMB-SPA+DESI 0.9728+-0.0027 [EGOV text]', (0.9728, 0.0027, 0.036 / 1.96))]
print('   %-7s %-9s | %-7s %-9s %-7s | %-7s %-9s | %s' % ('case', 'n_s(MS)', 'sPACT', 'label', 'vs run', 'sSPA', 'label',
                                                        ' | '.join(o[0].split(' ')[0] for o in other)))
for c in RUN['cases']:
    ne = exact[c['name']]
    sP, _ = s_stat(ne, c['r'], *PACT)
    sS, _ = s_stat(ne, c['r'], *SPA)
    ot = []
    for _, d in other:
        so, _ = s_stat(ne, c['r'], *d)
        ot.append('%.2f %s' % (so, lab(so)[:4]))
    print('   %-7s %-9.5f | %-7.3f %-9s %+7.3f | %-7.3f %-9s | %s' % (c['name'], ne, sP, lab(sP),
                                                                  sP - c['data']['P-ACT-LB-BK18']['s'], sS, lab(sS),
                                                                  ' | '.join(ot)))
# label-change thresholds in N with the exact n_s (P-ACT-LB-BK18)
Ngrid = np.linspace(48, 60, 49)
sgrid = [s_stat(ns_exact(N), 8 / N**2, *PACT)[0] for N in Ngrid]
N3 = float(np.interp(-3.0, -np.array(sgrid), Ngrid))
N2 = float(np.interp(-2.0, -np.array(sgrid), Ngrid))
print('   exact n_s: P-ACT-LB-BK18 s = 3 at N_* = %.2f, s = 2 at N_* = %.2f (run-1 rule: 53.50, 58.58)' % (N3, N2))

# ---------------------------------------------------------------------------------------------------------------- E
print('\nE. Calibration (K8) and the posterior centre implied by ACT\'s "on the 2 sigma boundary"')
for N in (50, 55, 60):
    s_lo, _ = s_stat(1 - 2 / N, 12 / N**2, *PACT)
    s_ex, _ = s_stat(ns_exact(N), 12 / N**2, *PACT)
    print('   Starobinsky N = %d: s(1 - 2/N) = %.3f; s(exact n_s) = %.3f' % (N, s_lo, s_ex))
# mean that puts the N = 60 leading-order point at s = 2
lo, hi = 0.970, 0.980
for _ in range(100):
    mid = 0.5 * (lo + hi)
    if s_stat(1 - 2 / 60, 12 / 3600, mid, 0.0034, 0.038 / 1.96)[0] < 2:
        lo = mid
    else:
        hi = mid
print('   n_s mean that puts Starobinsky N = 60 (1 - 2/N) exactly at s = 2 with sigma 0.0034: %.5f (P-ACT-LB 0.9743)'
      % lo)
c = [cc for cc in RUN['cases'] if cc['name'] == 'B1b'][0]
for mean in (0.9743, lo):
    print('   B1b with mean %.5f: s(1 - 2/N) = %.3f, s(exact n_s) = %.3f' % (mean, s_stat(c['n_s'], c['r'], mean, 0.0034,
                                                                                   0.038 / 1.96)[0],
                                                                       s_stat(exact['B1b'], c['r'], mean, 0.0034,
                                                                              0.038 / 1.96)[0]))
