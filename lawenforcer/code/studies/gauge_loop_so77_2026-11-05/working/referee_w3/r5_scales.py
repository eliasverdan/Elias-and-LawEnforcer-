"""Referee check of W3 C5 (R5): own two-loop gauge RGE coefficients for SU(4) x SU(2)_L x SU(2)_R with 3 x [(4,2,1) +
(4b,1,2)] Weyl fermions and complex scalars (10,1,3) + (10,3,1) + (1,2,2); Machacek-Vaughn with the Yukawa term
written out from Y_4(F) = (1/d(G)) sum_F C_2(F) (Y Y^dag)_F for y (4,2,1)(4b,1,2)(1,2,2) on one family.
Convention: d g_a/dt = -b_a g_a^3/(16 pi^2) + g_a^3/(16 pi^2)^2 [sum_b B_ab g_b^2 - Y_a y^2], t = ln mu."""
import sys, math, json
import numpy as np
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')
K16 = 16 * math.pi ** 2
# group data: (C2(G), dim G); reps: dimension, Dynkin index T, Casimir C2
CG = {'4': 4.0, 'L': 2.0, 'R': 2.0}
SU4 = {'1': (1, 0., 0.), '4': (4, 0.5, 15 / 8), '10': (10, 3.0, 9 / 2)}
SU2 = {'1': (1, 0., 0.), '2': (2, 0.5, 3 / 4), '3': (3, 2.0, 2.0)}
fermions = [(('4', '2', '1'), 3), (('4', '1', '2'), 3)]                     # Weyl, multiplicity
scalars = [(('10', '1', '3'), 1), (('10', '3', '1'), 1), (('1', '2', '2'), 1)]  # complex
grp = ['4', 'L', 'R']
def data(rep):
    r4, rL, rR = SU4[rep[0]], SU2[rep[1]], SU2[rep[2]]
    return {'4': r4, 'L': rL, 'R': rR}
def S2(rep, a):
    d = data(rep); prod = 1
    for b in grp:
        if b != a: prod *= d[b][0]
    return d[a][1] * prod
b = {}; B = {a: {} for a in grp}
for a in grp:
    b[a] = 11 / 3 * CG[a] - 2 / 3 * sum(m * S2(r, a) for r, m in fermions) - 1 / 3 * sum(m * S2(r, a) for r, m in scalars)
    for c in grp:
        if a == c:
            v = -34 / 3 * CG[a] ** 2
            v += sum(m * S2(r, a) * (10 / 3 * CG[a] + 2 * data(r)[a][2]) for r, m in fermions)
            v += sum(m * S2(r, a) * (2 / 3 * CG[a] + 4 * data(r)[a][2]) for r, m in scalars)
        else:
            v = sum(m * S2(r, a) * 2 * data(r)[c][2] for r, m in fermions) + sum(m * S2(r, a) * 4 * data(r)[c][2] for r, m in scalars)
        B[a][c] = v
# Yukawa: y psi_L(4,2,1) psi_R^c(4b,1,2) Phi(1,2,2): (Y Y^dag) = 2 y^2 on every component of psi_L and psi_R^c
Ya = {}
for a in grp:
    tot = 0.0
    for rep in (('4', '2', '1'), ('4', '1', '2')):
        d = data(rep); dim = d['4'][0] * d['L'][0] * d['R'][0]
        tot += d[a][2] * dim * 2.0
    Ya[a] = tot / {'4': 15, 'L': 3, 'R': 3}[a]
print('one-loop b:', {a: round(b[a], 6) for a in grp}, ' (expect 14/3, -11/3, -11/3)')
print('two-loop B:', {a: {c: round(B[a][c], 4) for c in grp} for a in grp})
print('Yukawa coefficients Y_a (coefficient of y^2):', Ya)
bv = np.array([b[a] for a in grp]); Bm = np.array([[B[a][c] for c in grp] for a in grp]); Yv = np.array([Ya[a] for a in grp])
MR, G0, YT = 4.518e13, np.array([0.568090, 0.540755, 0.540755]), 0.458480
def rhs(t, y, loops):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -bv * g ** 3 / K16
    if loops == 2: dg = dg + g ** 3 * (Bm @ g2 - Yv * yt ** 2) / K16 ** 2
    dyt = yt * (4.5 * yt ** 2 - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / K16
    return np.concatenate([dg, [dyt]])
def run(mu, loops):
    s = solve_ivp(rhs, (math.log(MR), math.log(mu)), np.concatenate([G0, [YT]]), args=(loops,), method='LSODA', rtol=1e-12, atol=1e-14)
    return s.y[:, -1]
def MU(loops):
    f = lambda lt: run(math.exp(lt), loops)[0] - run(math.exp(lt), loops)[1]
    from scipy.optimize import brentq
    lt = brentq(f, math.log(1e14), math.log(1e16), xtol=1e-12)
    return math.exp(lt), run(math.exp(lt), loops)[0]
out = {}
for loops in (1, 2):
    mu, gU = MU(loops); out[f'MU{loops}'] = (mu, gU)
    print(f'M_U ({loops} loop) = {mu:.5e} GeV, g_U = {gU:.5f}, 1/alpha_U = {4 * math.pi / gU ** 2:.3f}')
# one-loop analytic cross-check
a4, aL = 4 * math.pi / G0[0] ** 2, 4 * math.pi / G0[1] ** 2
Lan = (aL - a4) / ((b['4'] - b['L']) / (2 * math.pi))
print(f'   one-loop analytic: 1/alpha_4 = {a4:.4f}, 1/alpha_L = {aL:.4f} at m_R; M_U = {MR * math.exp(Lan):.5e} GeV')
mu2, gU2 = out['MU2']
f = mu2 / gU2
print(f'\nScenario A: f = M_U/g_U = {f:.4e} GeV; 4 pi f = {4 * math.pi * f:.4e}; 4 pi f/sqrt(24) = {4 * math.pi * f / math.sqrt(24):.4e}; '
      f'Mbar_Pl/(4 pi f) = {2.435e18 / (4 * math.pi * f):.1f}')
print(f'   with m_b = g f/sqrt(2) instead (other generator normalisation): f = {math.sqrt(2) * f:.3e}, 4 pi f = {4 * math.pi * math.sqrt(2) * f:.3e}, '
      f'ratio to Mbar_Pl {2.435e18 / (4 * math.pi * math.sqrt(2) * f):.0f}')
print(f'   axial bound r < M_b/M_* = {mu2 / 6.5e15:.4f} - {mu2 / 5.1e15:.4f}')
print(f'   mixed (6,1,1) estimate: 2.4e34 yr x (2.435e18/5.5e15)^4 = {2.4e34 * (2.435e18 / 5.5e15) ** 4:.2e} yr; '
      f'with effective mass g_U Mbar_Pl/sqrt(2): {2.4e34 * (gU2 * 2.435e18 / math.sqrt(2) / 5.5e15) ** 4:.2e} yr')
print('\nScenario B (two loops):')
rows = []
for M in (1e17, 3e17, 1e18, 2.435e18):
    g = run(M, 2)[:3]
    a4i, aLi, aRi = (4 * math.pi / x ** 2 for x in g)
    k6, k4 = 1 / g[0] ** 2, 1 / g[1] ** 2
    rows.append((M, a4i, aLi, k6, k4, k6 / k4, math.sqrt(k6 / k4)))
    print(f'   M = {M:.3e}: 1/alpha_4 = {a4i:.3f}, 1/alpha_L = {aLi:.3f} (R {aRi:.3f}); kappa_6 = {k6:.4f}, kappa_4 = {k4:.4f}; '
          f'ratio {k6 / k4:.4f}; |b/c| = {math.sqrt(k6 / k4):.4f}')
out['B'] = rows
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1)
print('done')
