"""Referee check rc1(1),(2): the frame argument of check (a), from first principles, with own code.
Does NOT import qg_i_common. Reads only qg_i_run1.json in the parent folder (to take each case's N_* and m)
and the GW numbers quoted in the frozen protocol I2 (typed in here by hand).

A. sympy: a conformally coupled scalar in FRW is a flat-space field u = a chi (Weyl invariance), and a CW/GW
   potential with a constant renormalisation scale mu in frame J becomes, in frame E (a_E = Omega a_J), the same
   potential with mu_E = mu/Omega.
B. The Starobinsky background solved DIRECTLY in the Jordan (matter) frame, f(R) = R + R^2/(6 m^2), in vacuum,
   independent of the Einstein-frame solution; the E-frame quantities are reconstructed from it
   (Omega^2 = F = 1 + R_J/(3 m^2), a_E = Omega a_J, dt_E = Omega dt_J), and compared with an E-frame solve in e-folds.
C. X_J(N_*) = R_J/(6 tol) per case, and the E-frame 'proper' ratio Omega^2 R_E/(6 tol) (same physics in E with
   rho*_E = rho*/Omega), to quantify 'the same in both frames'.
D. The tolerance: the largest m^2 in V += m^2 rho^2 with a local minimum on the D5 ray is 2 B rho*^2/e; the minimum is
   below the origin only for m^2 < B rho*^2/sqrt(e) = 0.824 tol.  Canonical normalisation (E2E D1).
E. RG-improved reading: the D5 quartic at mu ~ sqrt(R_J) from the GW identity dQ/dt = 2B at the crossing.
F. TCS's H < M_s/2 in J; tracking argument (conformal field u = a chi: adiabatic tracking needs H_J << M_s).
"""
import json
import math
import os

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = json.load(open(os.path.join(HERE, '..', 'qg_i_run1.json')))

print('=' * 110)
print('rc1_frame: the frame argument of check (a), own code')
print('=' * 110)

# ---------------------------------------------------------------------------------------------------------------- A
print('\nA. Weyl invariance of a conformally coupled scalar in FRW (conformal time eta), sympy')
eta = sp.symbols('eta', real=True)
xi, B, mu, Om = sp.symbols('xi B mu Omega', positive=True)
a = sp.Function('a')(eta)
chi = sp.Function('chi')(eta)
u = sp.Function('u')(eta)
# homogeneous mode; L = sqrt(-g) [ -(1/2) g^{mn} d chi d chi - (1/2) xi R chi^2 ] with g = a^2 eta_{mn}, R = 6 a''/a^3
R = 6 * sp.diff(a, eta, 2) / a**3
L_chi = a**4 * (sp.Rational(1, 2) * sp.diff(chi, eta)**2 / a**2 - sp.Rational(1, 2) * xi * R * chi**2)
L_u = L_chi.subs(chi, u / a).doit()
L_u = sp.expand(L_u)
# subtract the total derivative d/deta [ -(1/2) (a'/a) u^2 ]
tot = sp.diff(-sp.Rational(1, 2) * sp.diff(a, eta) / a * u**2, eta)
resid = sp.simplify(sp.expand(L_u - tot - sp.Rational(1, 2) * sp.diff(u, eta)**2))
print('   L(chi = u/a) - d/deta[-(a\'/a) u^2/2] - u\'^2/2 =', sp.factor(resid))
print('   -> vanishes iff xi = 1/6:', sp.simplify(resid.subs(xi, sp.Rational(1, 6))) == 0)
# the potential: sqrt(-g) V(chi) = a^4 B chi^4 (ln(chi^2/mu^2) - 1/2) = B u^4 (ln(u^2/(a^2 mu^2)) - 1/2)
uu, aJ = sp.symbols('u a_J', positive=True)
VJ = aJ**4 * B * (uu / aJ)**4 * (sp.log((uu / aJ)**2 / mu**2) - sp.Rational(1, 2))
aE = Om * aJ
muE = sp.symbols('mu_E', positive=True)
VE = aE**4 * B * (uu / aE)**4 * (sp.log((uu / aE)**2 / muE**2) - sp.Rational(1, 2))
sol = sp.solve(sp.Eq(sp.expand_log(VJ, force=True), sp.expand_log(VE, force=True)), muE)
print('   a^4 V(u/a) with constant mu in J equals the E-frame form (a_E = Omega a_J) iff mu_E =', sol)

# ---------------------------------------------------------------------------------------------------------------- B
print('\nB. Starobinsky background solved directly in the Jordan frame (units m = 1)')
# f(R) = R + R^2/6, F = 1 + R/3.  00 equation: 3 F H^2 = (F R - f)/2 - 3 H dF/dt = R^2/12 - H dR/dt.
# R = 6 (dH/dt + 2 H^2).  First-order system in (H, R, lnaJ).


def rhsJ(t, y):
    H, Rj, lna = y
    dR = (Rj**2 / 12.0 - 3.0 * H**2 * (1.0 + Rj / 3.0)) / H
    dH = Rj / 6.0 - 2.0 * H**2
    return [dH, dR, H]


def eps_E_of(y):
    """E-frame epsilon_H reconstructed from J-frame (H, R)."""
    H, Rj, lna = y
    F = 1.0 + Rj / 3.0
    dR = (Rj**2 / 12.0 - 3.0 * H**2 * F) / H
    Om_ = math.sqrt(F)
    dlnOm_dtJ = dR / (6.0 * F)
    HE = (H + dlnOm_dtJ) / Om_
    dx_dtE = (dR / (3.0 * F)) / Om_           # x = ln F
    dphi_dtE = math.sqrt(1.5) * dx_dtE        # phi = sqrt(3/2) x (Mbar = 1)
    return 0.5 * dphi_dtE**2 / HE**2, HE


x0 = 7.5
R0 = 3.0 * (math.exp(x0) - 1.0)
H0 = math.sqrt((R0 + 1.0) / 12.0)             # J-frame slow roll: R ~ 12 H^2 + 6 dH/dt, dH/dt ~ -1/6


def ev_end(t, y):
    return eps_E_of(y)[0] - 1.0


ev_end.terminal = True
ev_end.direction = 1
solJ = solve_ivp(rhsJ, (0.0, 1e5), [H0, R0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, events=ev_end,
                 dense_output=True)
tJe = solJ.t_events[0][0]
yJe = solJ.y_events[0][0]
FJe = 1.0 + yJe[1] / 3.0
print('   J-frame end (E-frame eps_H = 1): x_end = ln F = %.6f; H_E(end) = %.6f m; J-frame dH/dt on the plateau ~ %.5f'
      % (math.log(FJe), eps_E_of(yJe)[1], rhsJ(0, [H0, R0, 0])[0]))
tt = np.linspace(0.0, tJe, 600001)
YY = solJ.sol(tt)
HJ, RJ, lnaJ = YY
F = 1.0 + RJ / 3.0
xJ = np.log(F)
lnaE = lnaJ + 0.5 * xJ
NE = (lnaJ[-1] + 0.5 * math.log(FJe)) - lnaE       # E-frame e-folds before the end
NJ = lnaJ[-1] - lnaJ                               # J-frame e-folds to the same instant
HE_arr = np.array([eps_E_of(Y)[1] for Y in YY.T[::50]])
NE_s = NE[::50]


# own E-frame solve in e-folds (independent formulation), Mbar = 1, m = 1
def V(x):
    return 0.75 * (1.0 - math.exp(-x))**2


def dVdphi(x):
    return 1.5 * math.sqrt(2.0 / 3.0) * (1.0 - math.exp(-x)) * math.exp(-x)


def rhsE(N, y):
    phi, p = y
    x = math.sqrt(2.0 / 3.0) * phi
    e = 0.5 * p * p
    return [p, -(3.0 - e) * (p + dVdphi(x) / V(x))]


def evE(N, y):
    return 0.5 * y[1]**2 - 1.0


evE.terminal = True
evE.direction = 1
xi0 = 7.5
phi0 = xi0 / math.sqrt(2.0 / 3.0)
p0 = -dVdphi(xi0) / V(xi0)
solE = solve_ivp(rhsE, (0.0, 5000.0), [phi0, p0], method='DOP853', rtol=1e-12, atol=1e-14, events=evE,
                 dense_output=True)
NEend = solE.t_events[0][0]
xEend = math.sqrt(2.0 / 3.0) * solE.y_events[0][0][0]


def E_at(Nbefore):
    phi, p = solE.sol(NEend - Nbefore)
    x = math.sqrt(2.0 / 3.0) * phi
    H = math.sqrt(V(x) / (3.0 - 0.5 * p * p))
    return x, H, p


print('   own E-frame solve: x_end = %.6f (J-frame reconstruction %.6f); total E e-folds from x = 7.5: %.3f'
      % (xEend, math.log(FJe), NEend))
print('   comparison at fixed E-frame N (J-frame solve vs E-frame solve):')
print('     %-6s %-12s %-12s %-12s %-12s %-12s %-12s' % ('N_E', 'x(J solve)', 'x(E solve)', 'H_E(J)', 'H_E(E)',
                                                         'H_J', 'm sqrt(N_J/3)'))
order = np.argsort(NE)
for Nq in (0.5, 5.0, 20.0, 50.0, 55.0, 60.0):
    xq = float(np.interp(Nq, NE[order], xJ[order]))
    HJq = float(np.interp(Nq, NE[order], HJ[order]))
    NJq = float(np.interp(Nq, NE[order], NJ[order]))
    oo = np.argsort(NE_s)
    HEq = float(np.interp(Nq, NE_s[oo], HE_arr[oo]))
    xe, He, pe = E_at(Nq)
    print('     %-6.1f %-12.6f %-12.6f %-12.6f %-12.6f %-12.6f %-12.6f' % (Nq, xq, xe, HEq, He, HJq,
                                                                         math.sqrt(NJq / 3.0)))

# ---------------------------------------------------------------------------------------------------------------- C
print('\nC. X_J = R_J/(6 tol) per case (J-frame solve, m and N_* from the run JSON) and the E-frame proper ratio')
MU0 = 9.766e14
GW_B, GW_RHO, GW_D2 = 0.02860248, 0.15377091, 5.4106e-3
tol = 2.0 * GW_B * GW_RHO**2 / math.e
tol_GeV2 = tol * MU0**2
Ms = math.sqrt(GW_D2) * MU0
tol_bandmax = 9.8961e-3
print('   tol = 2 B rho*^2/e = %.5e mu0^2 = %.4e GeV^2; M_s = %.4e GeV; rho* = %.4e GeV' % (tol, tol_GeV2, Ms,
                                                                                        GW_RHO * MU0))


def E_frame_RE(Nbefore):
    """E-frame R_E = 6 (dH/dt + 2 H^2) = 6 H^2 (2 - eps) from the E solve."""
    x, H, p = E_at(Nbefore)
    eps = 0.5 * p * p
    return 6.0 * H * H * (2.0 - eps), x, H


print('   %-7s %-9s %-10s %-9s %-9s %-10s %-10s %-11s %-9s %-9s' % ('case', 'N_*', 'm (GeV)', 'X_J(run)', 'X_J(own)',
                                                                  'X_E,prop', 'own/prop', 'X_J bandmax', 'HJ/(Ms/2)',
                                                                  'Om*^2'))
rows = []
for h in RUN['cases']:
    Ns, m = h['N'], h['m']
    RJq = float(np.interp(Ns, NE[order], RJ[order]))      # units m^2
    XJ_own = RJq * m * m / 6.0 / tol_GeV2
    RE, x, H = E_frame_RE(Ns)
    Om2 = math.exp(x)
    XE_prop = RE * Om2 * m * m / 6.0 / tol_GeV2
    HJq = float(np.interp(Ns, NE[order], HJ[order])) * m
    rows.append((h['name'], XJ_own))
    print('   %-7s %-9.4f %-10.4g %-9.2f %-9.2f %-10.2f %-10.4f %-11.3f %-9.3f %-9.3f' % (
        h['name'], Ns, m, h['a']['X_J'], XJ_own, XE_prop, XJ_own / XE_prop, XJ_own * tol / tol_bandmax,
        HJq / (Ms / 2.0), Om2))

# where X_J = 1 (B1b) and X_J at the end
h = [c for c in RUN['cases'] if c['name'] == 'B1b'][0]
m = h['m']
XJ_arr = RJ * m * m / 6.0 / tol_GeV2
srt = np.argsort(XJ_arr)
print('   B1b: X_J at the E-frame end = %.3f; N_E where X_J = 1: %.3f; where X_J(band max tol) = 1: %.2f'
      % (XJ_arr[-1], float(np.interp(1.0, XJ_arr[srt], NE[srt])),
         float(np.interp(1.0, XJ_arr[srt] * tol / tol_bandmax, NE[srt]))))
print('   B1b: R_J(N_*)/6 = %.4f mu0^2 = %.3f rho*^2 = %.2f M_s^2; sqrt(R_J) = %.3e GeV'
      % (rows[1][1] * tol, rows[1][1] * tol / GW_RHO**2, rows[1][1] * tol / GW_D2,
         math.sqrt(6.0 * rows[1][1] * tol_GeV2)))

# ---------------------------------------------------------------------------------------------------------------- D
print('\nD. The tolerance on the D5 ray: V = B rho^4 (ln(rho^2/rho*^2) - 1/2) + m^2 rho^2 (units mu0, rho* = 1 here)')
rho = np.exp(np.linspace(np.log(1e-4), np.log(5.0), 200001))
Bt = 1.0


def has_min(m2):
    dV = 4 * Bt * rho**3 * np.log(rho**2) + 2 * m2 * rho
    s = np.sign(dV)
    idx = np.where((s[:-1] < 0) & (s[1:] > 0))[0]
    if len(idx) == 0:
        return None
    i = idx[-1]
    r0 = rho[i]
    return r0, Bt * r0**4 * (np.log(r0**2) - 0.5) + m2 * r0**2


lo, hi = 0.0, 2.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if has_min(mid) is not None:
        lo = mid
    else:
        hi = mid
print('   largest m^2 with a local minimum: %.8f B rho*^2 (2/e = %.8f)' % (lo, 2 / math.e))
lo2, hi2 = 0.0, 2.0 / math.e
for _ in range(80):
    mid = 0.5 * (lo2 + hi2)
    r = has_min(mid)
    if r is not None and r[1] < 0:
        lo2 = mid
    else:
        hi2 = mid
print('   minimum below the origin (V < 0) only for m^2 < %.8f B rho*^2 (1/sqrt(e) = %.8f) = %.4f x tol'
      % (lo2, 1 / math.sqrt(math.e), lo2 / (2 / math.e)))
print('   canonical normalisation (E2E D1): tr H_c H_c^dag = |q|^2/2 = T; on the D5 ray |q|^2 = 2 rho^2, so T = rho^2;')
print('   a curvature coupling (1/2) xi_BD R |q|^2 = xi_BD R T = xi_BD R rho^2, i.e. m^2 = xi_BD R in "V += m^2 rho^2";')
print('   for each canonical real component the mass^2 is xi_BD R (= R/6 conformal, = 2 H^2 in de Sitter). Consistent.')

# ---------------------------------------------------------------------------------------------------------------- E
print('\nE. RG-improved reading at mu^2 ~ R_J: D5 quartic Q(t) ~ 2B (t - t*) near the crossing (GW identity)')
mustar = 0.0741 * MU0
for nm in ('B1b', 'B6ag+'):
    hh = [c for c in RUN['cases'] if c['name'] == nm][0]
    sqrtRJ = math.sqrt(6.0 * hh['a']['X_J'] * tol_GeV2)
    dt = math.log(sqrtRJ / mustar)
    print('   %-6s sqrt(R_J(N_*)) = %.3e GeV = %.2f mu*: t - t* = %.3f, Q ~ 2B (t - t*) = %+.3f > 0 (no D5 breaking at that'
          ' scale)' % (nm, sqrtRJ, sqrtRJ / mustar, dt, 2 * GW_B * dt))

# ---------------------------------------------------------------------------------------------------------------- F
print('\nF. Tracking: for a conformal field u = a chi the GW minimum in conformal units moves as u* = a rho*;')
print('   adiabatic tracking needs H << M_s in the frame whose units fix rho* (J with constant mu):')
for nm in ('B1a', 'B1b', 'B3', 'B6ag+'):
    hh = [c for c in RUN['cases'] if c['name'] == nm][0]
    print('   %-6s H_J(N_*)/M_s = %.2f (J, constant mu)   H_E(N_*)/M_s = %.3f (E, constant mu_E: the scoping\'s picture)'
          % (nm, hh['H_J'] / Ms, hh['H_E'] / Ms))
print('   A conformal field displaced from the origin decays as 1/a_J in the J frame once the minimum is gone: e^-1 per')
print('   J-frame e-fold, so a pre-inflation D5 vev is erased within a few e-folds; no slow relaxation loophole.')
