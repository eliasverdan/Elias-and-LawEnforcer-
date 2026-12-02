"""Referee check C2: matching scale and couplings at m_R from SM running, with coefficients DERIVED here from the general
one/two-loop gauge formulas (no hand-entered SM numbers), fixed-step RK4 with a different step count from the author's.
  one loop:  b_a = -11/3 C2(G_a) + 2/3 sum_Weyl S2_a + 1/3 sum_cplx-scalar S2_a      (16pi^2 dg/dt = b g^3, SM sign)
  two loop:  B_aa = -34/3 C2(G)^2 + sum_Weyl S2_a (10/3 C2(G_a) + 2 C2_a) + sum_cs S2_a (2/3 C2(G_a) + 4 C2_a),
             B_ac = sum_Weyl S2_a 2 C2_c + sum_cs S2_a 4 C2_c ;  Yukawa: -Tr[C2_a(F) Y^b Y^b dag]/d(G_a)
  (the same general formulas reproduce SM b = (41/10, -19/6, -7) and B_33 = -26: printed below as a check).
  y_t one loop: 16pi^2 beta = y_t [ (1/2)(Y2(q)+Y2(t^c)) + Y2(H) - 3 (C2(q)+C2(t^c)) ] with Y2 from the Yukawa structure.
Inputs at M_t = 172.57 GeV: the record's couplings as used in w1_controls.py (data only)."""
import sys, math
from fractions import Fraction as F
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
# SM content: (SU3 rep, SU2 rep, Y) per Weyl; data (dim, T, C2) per rep
R3 = {'1': (1, F(0), F(0)), '3': (3, F(1, 2), F(4, 3))}
R2 = {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4))}
weyl = [('3', '2', F(1, 6)), ('3', '1', F(-2, 3)), ('3', '1', F(1, 3)), ('1', '2', F(-1, 2)), ('1', '1', F(1))] * 3
cs = [('1', '2', F(1, 2))]
gut = F(3, 5)          # g1^2 = 5/3 g'^2 -> Y_GUT^2 = 3/5 Y^2
def data(rep):
    r3, r2, Y = rep
    d = R3[r3][0] * R2[r2][0]
    S = [gut * Y * Y * d, R2[r2][1] * R3[r3][0], R3[r3][1] * R2[r2][0]]           # S2 per factor (U1, SU2, SU3) order
    C = [gut * Y * Y, R2[r2][2], R3[r3][2]]
    return S, C
CG = [F(0), F(2), F(3)]
b = []; Bm = [[F(0)] * 3 for _ in range(3)]
for a in range(3):
    bw = sum(data(r)[0][a] for r in weyl); bs = sum(data(r)[0][a] for r in cs)
    b.append(-F(11, 3) * CG[a] + F(2, 3) * bw + F(1, 3) * bs)
    for c in range(3):
        if a == c:
            v = -F(34, 3) * CG[a]**2 + sum(data(r)[0][a] * (F(10, 3) * CG[a] + 2 * data(r)[1][a]) for r in weyl) \
                + sum(data(r)[0][a] * (F(2, 3) * CG[a] + 4 * data(r)[1][a]) for r in cs)
        else:
            v = sum(data(r)[0][a] * 2 * data(r)[1][c] for r in weyl) + sum(data(r)[0][a] * 4 * data(r)[1][c] for r in cs)
        Bm[a][c] = v
# top Yukawa contribution: Tr[C2_a(F) Y^b Y^b dag]/d(G_a): q (3,2,1/6) components each get y^2, t^c (3,1,-2/3) gets 2 y^2
dG = [1, 3, 8]
q = data(('3', '2', F(1, 6))); tc = data(('3', '1', F(-2, 3)))
cy = [(q[1][a] * 6 * 1 + tc[1][a] * 3 * 2) / dG[a] for a in range(3)]
print('derived one-loop b (U1 GUT, SU2, SU3):', [str(x) for x in b])
print('derived two-loop B:', [[str(x) for x in row] for row in Bm])
print('derived Yukawa coefficients:', [str(x) for x in cy])
# y_t: (1/2)(Y2(q) + Y2(t^c)) + Y2(H) with Y2(q)=y^2, Y2(t^c)=2y^2, Y2(H)=3y^2 ; gauge -3(C2(q)+C2(t^c)) per factor
cyt = F(1, 2) * (1 + 2) + 3
cg = [3 * (q[1][a] + tc[1][a]) for a in range(3)]
print('y_t one loop: y^2 coefficient', cyt, ', gauge coefficients', [str(x) for x in cg])
b = np.array([float(x) for x in b]); B2 = np.array([[float(x) for x in r] for r in Bm]); cy = np.array([float(x) for x in cy])
cg = np.array([float(x) for x in cg]); cyt = float(cyt)
K = 16 * math.pi**2
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = b * g**3 / K + g**3 * (B2 @ g2 - cy * yt * yt) / K**2
    dyt = yt * (cyt * yt * yt - cg @ g2) / K
    return np.array([*dg, dyt])
def rk4(y0, t0, t1, n):
    h = (t1 - t0) / n; y = np.array(y0, float); t = t0; out = [(t, y.copy())]
    for _ in range(n):
        k1 = rhs(t, y); k2 = rhs(t + h / 2, y + h / 2 * k1); k3 = rhs(t + h / 2, y + h / 2 * k2); k4 = rhs(t + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h; out.append((t, y.copy()))
    return out
y0 = [0.46272691686424955, 0.6476429142857143, 1.1651599142857143, 0.9328587999999999]
Mt = 172.57
traj = rk4(y0, math.log(Mt), math.log(1e15), 37000)
def fn(y):
    g = y[:3]; return 1 / g[0]**2 - (0.6 / g[1]**2 + 0.4 / g[2]**2)
for k in range(1, len(traj)):
    if fn(traj[k - 1][1]) * fn(traj[k][1]) <= 0:
        # refine by bisection with RK4 substeps from traj[k-1]
        ta, ya = traj[k - 1]; tb = traj[k][0]
        lo, hi = ta, tb
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            ym = rk4(ya, ta, mid, 20)[-1][1]
            if fn(ya) * fn(ym) <= 0: hi = mid
            else: lo = mid
        ym = rk4(ya, ta, 0.5 * (lo + hi), 20)[-1][1]
        print(f'm_R = {math.exp(0.5 * (lo + hi)):.6e} GeV; g3 = g4 = {ym[2]:.6f}, g2 = gL = gR = {ym[1]:.6f}, g1 = {ym[0]:.6f}, '
              f'y_t (one loop) = {ym[3]:.6f}')
        break
# couplings at exactly 4.518e13
ta, ya = traj[0]
y = rk4(ya, ta, math.log(4.518e13), 30000)[-1][1]
print(f'at 4.518e13 GeV: g3 = {y[2]:.6f}, g2 = {y[1]:.6f}, y_t = {y[3]:.6f}; matching residual 1/g1^2 - (0.6/g2^2 + 0.4/g3^2) = {fn(y):+.2e}')
