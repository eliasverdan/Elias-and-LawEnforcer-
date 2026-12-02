"""Referee W4, item 5: N2d and N3 numbers.
Two-loop PS running below M_b: standard Machacek-Vaughn coefficients computed here from the representation data
(Weyl 3 x [(4,2,1) + (4b,1,2)], complex (10,1,3) + (10,3,1) + (1,2,2)); the top-Yukawa terms and the boundary values
at m_R are reused from w3/w3_scales.py (allowed by the brief). Above M_b: one loop, coefficients rebuilt by hand from
the SO(10) branching 45 -> (15,1,1)+(1,3,1)+(1,1,3)+(6,2,2), with the 24 eaten Goldstones as real (6,2,2)."""
import sys, math, json
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; KK = 16 * PI ** 2
# representation data: (dim, T, C2) with T(fund SU(N)) = 1/2
SU4 = {'1': (1, Fr(0), Fr(0)), '4': (4, Fr(1, 2), Fr(15, 8)), '4b': (4, Fr(1, 2), Fr(15, 8)), '6': (6, Fr(1), Fr(5, 2)),
       '10': (10, Fr(3), Fr(9, 2)), '15': (15, Fr(4), Fr(4))}
SU2 = {'1': (1, Fr(0), Fr(0)), '2': (2, Fr(1, 2), Fr(3, 4)), '3': (3, Fr(2), Fr(2))}
CA = [Fr(4), Fr(2), Fr(2)]
def rep(r4, rL, rR): return [SU4[r4], SU2[rL], SU2[rR]]
fermions = [(rep('4', '2', '1'), 3), (rep('4b', '1', '2'), 3)]
scalars = [(rep('10', '1', '3'), 1), (rep('10', '3', '1'), 1), (rep('1', '2', '2'), 1)]
def S2(r, a):
    p = Fr(1)
    for b in range(3):
        if b != a: p *= r[b][0]
    return r[a][1] * p
b1 = [Fr(11, 3) * CA[a] - Fr(2, 3) * sum(m * S2(r, a) for r, m in fermions) - Fr(1, 3) * sum(m * S2(r, a) for r, m in scalars) for a in range(3)]
B2 = [[None] * 3 for _ in range(3)]
for a in range(3):
    for c in range(3):
        if a == c:
            B2[a][c] = -Fr(34, 3) * CA[a] ** 2 + sum(m * S2(r, a) * (Fr(10, 3) * CA[a] + 2 * r[a][2]) for r, m in fermions) \
                       + sum(m * S2(r, a) * (Fr(2, 3) * CA[a] + 4 * r[a][2]) for r, m in scalars)
        else:
            B2[a][c] = sum(m * S2(r, a) * 2 * r[c][2] for r, m in fermions) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in scalars)
print('one-loop b (convention d(1/alpha)/dln mu = b/2pi):', [str(x) for x in b1], '(w3: 14/3, -11/3, -11/3)')
print('two-loop B:', [[str(x) for x in row] for row in B2])
bv = np.array([float(x) for x in b1]); Bm = np.array([[float(x) for x in row] for row in B2])
MR, G0, YT = 4.518000e13, (0.568090, 0.540755, 0.540755), 0.458480           # reused from w3_scales.py
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -bv * g ** 3 / KK + g ** 3 * (Bm @ g2 - 4.0 * yt * yt) / KK ** 2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
def at(mu):
    s = solve_ivp(rhs, (math.log(MR), math.log(mu)), [*G0, YT], method='DOP853', rtol=1e-11, atol=1e-13)
    return s.y[:3, -1]
fU = lambda lm: (lambda g: 4 * PI / g[0] ** 2 - 4 * PI / g[1] ** 2)(at(math.exp(lm)))
lMU = brentq(fU, math.log(1e14), math.log(1e16), xtol=1e-13); MU = math.exp(lMU); gU = at(MU)[0]
print(f'control: two-loop M_U = {MU:.5e} GeV (W3/W4 8.6312e14), g_U = {gU:.5f}')
# above M_b, one loop, by hand
b_gauge = {'SU4': Fr(11, 3) * (4 + 1 * 4), 'SU2': Fr(11, 3) * (2 + Fr(1, 2) * 6 * 2)}      # C2(adj) + T(6,2,2)
b_gold = {'SU4': -Fr(1, 6) * (1 * 4), 'SU2': -Fr(1, 6) * (Fr(1, 2) * 6 * 2)}              # real (6,2,2)
b_ferm = {'SU4': -Fr(2, 3) * 3 * 2, 'SU2': -Fr(2, 3) * 3 * 2}
b_sc_W1 = {'SU4': -Fr(1, 3) * (3 * 3 + 3 * 3), 'SU2': -Fr(1, 3) * (2 * 10 + Fr(1, 2) * 2)}
print('above M_b, one loop: gauge+boosts', {k: str(v) for k, v in b_gauge.items()}, '; Goldstones', {k: str(v) for k, v in b_gold.items()},
      '; fermions', {k: str(v) for k, v in b_ferm.items()}, '; W1 scalars', {k: str(v) for k, v in b_sc_W1.items()})
bA = {'W1 scalars': (b_gauge['SU4'] + b_gold['SU4'] + b_ferm['SU4'] + b_sc_W1['SU4'], b_gauge['SU2'] + b_gold['SU2'] + b_ferm['SU2'] + b_sc_W1['SU2']),
      'complete multiplets': (b_gauge['SU4'] + b_gold['SU4'] + b_ferm['SU4'] + b_sc_W1['SU4'], b_gauge['SU2'] + b_gold['SU2'] + b_ferm['SU2'] + b_sc_W1['SU4'])}
for k, v in bA.items():
    print(f'   {k}: b_4 = {v[0]} = {float(v[0]):.4f}, b_L = {v[1]} = {float(v[1]):.4f}, b_4 - b_L = {v[0] - v[1]}')
Mbar = 2.435e18
def mismatch(lMb, ba, nda, gdef):
    Mb = math.exp(lMb); g4, gL, gR = at(Mb)
    g = {'rms': math.sqrt(0.5 * (g4 ** 2 + gL ** 2)), 'g4': g4, 'gL': gL}[gdef]
    f = math.sqrt(2) * Mb / g; Lam = 4 * PI * f / (math.sqrt(24) if nda else 1)
    L = math.log(Lam / Mb)
    return (4 * PI / g4 ** 2 + float(ba[0]) / (2 * PI) * L) - (4 * PI / gL ** 2 + float(ba[1]) / (2 * PI) * L), (Mb, f, Lam)
rows = {}
for gdef in ('rms', 'g4', 'gL'):
    for name, ba in bA.items():
        for nda in (False, True):
            r = brentq(lambda x: mismatch(x, ba, nda, gdef)[0], math.log(1e13), math.log(MU * 1.0000001), xtol=1e-13)
            _, (Mb, f, Lam) = mismatch(r, ba, nda, gdef)
            key = f'{name}, {"NDA 4 pi f/sqrt24" if nda else "4 pi f"}, g = {gdef}'
            rows[key] = dict(Mb=Mb, shift=Mb / MU, f=f, Lam=Lam, gap=Mbar / Lam, hier=(f / (Mbar / (4 * PI))) ** 2)
            if gdef == 'rms' or True:
                print(f'   {key:52s}: M_b = {Mb:.4e} (x{Mb / MU:.3f}), f = {f:.3e}, Lambda = {Lam:.3e}, Mbar/Lambda = {Mbar / Lam:.0f}, (f/(Mbar/4pi))^2 = {(f / (Mbar / (4 * PI))) ** 2:.2e}')
worst = max(max(v['shift'], 1 / v['shift']) for v in rows.values())
print(f'largest shift factor over all variants (incl. g definition): {worst:.3f} -> {"STABLE" if worst < 2 else "SHIFTED"}')
# baseline
f0 = math.sqrt(2) * MU / gU
print(f'baseline: f = {f0:.4e}, 4 pi f = {4 * PI * f0:.4e}, gap {Mbar / (4 * PI * f0):.1f}, (f/(Mbar/4pi))^2 = {(f0 / (Mbar / (4 * PI))) ** 2:.3e}')
# N2d
gR = G0[2]; vR = math.sqrt(2) * MR / gR; LamA = 4 * PI * f0
est = {'(v_R/Lambda_A)^2 [A]': (vR / LamA) ** 2, '(v_R/Mbar)^2 [B]': (vR / Mbar) ** 2, '(1/16pi^2)(m_R/M_b)^2': (MR / MU) ** 2 / KK}
rmax = MU / 6.5e15
print(f'\nN2d: v_R = {vR:.4e} GeV; r_max = M_b/M_* = {rmax:.4f} (M_* = 6.5e15) .. {MU / 5.1e15:.4f} (M_* = 5.1e15)')
for k, v in est.items():
    print(f'   {k:26s}: r = {v:.2e}; tau_p ~ 2.4e34 (r_max/r)^4 = {2.4e34 * (rmax / v) ** 4:.1e} yr')
# scenario B statement in R9: order-one coupling at M_b >= 1e17 GeV -> tau_p >= ? (tau ~ M_b^4 scaling from the W3 bound)
for Mb in (1e17, 3e17):
    tau = 2.4e34 * (Mb / 6.5e15) ** 4 * (1 / 1.0) ** 4 * (MU / MU) ** 0
    print(f'   scenario B, r = 1 at M_b = {Mb:.0e}: tau_p ~ 2.4e34 (M_b/M_*)^4 = {tau:.1e} yr (alpha_U fixed; W4 R9: >= 1e39)')
json.dump({k: v for k, v in rows.items()}, open('r5_scales_output.json', 'w'), indent=1)
print('done')
