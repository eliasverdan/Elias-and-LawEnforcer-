"""W2 step 4: Pati-Salam unification scale M_U (g4 = gL = gR) for the W1 content, one and two loops.
General product-group gauge RGE (own implementation), t = ln mu:
  16pi^2 dg_a/dt = -b_a g_a^3,  b_a = 11/3 C2(G_a) - 2/3 sum_Weyl S2_a - 1/3 sum_complexS S2_a
  (16pi^2)^2 dg_a/dt|_2 = g_a^3 [ sum_b B_ab g_b^2 - Y_a ]
  B_aa = -34/3 C2(G_a)^2 + sum_Weyl S2_a (10/3 C2(G_a) + 2 C2_a) + sum_complexS S2_a (2/3 C2(G_a) + 4 C2_a)
  B_ab = sum_Weyl S2_a 2 C2_b + sum_complexS S2_a 4 C2_b      (a != b)
  (kappa = 1/2 for Weyl fermions; a complex scalar = two real scalars), S2_a(R) = T_a(R) x dim of R under the others.
  Y_a = (1/d(G_a)) Tr_Weyl[C2_a(F) Y^b Y^b dag]  (two-component, summed over real scalars b): top Yukawa only here,
  computed from the explicit structure for the SM test; for PS: y_t from the bidoublet (all colours, Dirac).
Test on the SM (GUT-normalised U(1)): b = (-41/10, 19/6, 7) in this sign convention, B_ij, and c_t = (17/10, 3/2, 2).
"""
import sys, math
import numpy as np
from fractions import Fraction as F
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')

def coefficients(groups, weyl, cscal):
    """groups: list of (name, C2adj, dim); weyl/cscal: list of reps, each a list over groups of (dim, T, C2) and a
    multiplicity. Returns b (dict), B (matrix as dict of dict) as Fractions."""
    names = [g[0] for g in groups]
    def S2(rep, a):
        prod = F(1)
        for b, (d, T, C) in enumerate(rep):
            if b != a: prod *= d
        return rep[a][1] * prod
    b = {}; B = {}
    for a, (na, CG, dG) in enumerate(groups):
        b[na] = F(11, 3) * CG - F(2, 3) * sum(m * S2(r, a) for r, m in weyl) - F(1, 3) * sum(m * S2(r, a) for r, m in cscal)
        B[na] = {}
        for c, (nc, CGc, dGc) in enumerate(groups):
            if c == a:
                val = -F(34, 3) * CG * CG
                val += sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl)
                val += sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in cscal)
            else:
                val = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[na][nc] = val
    return b, B

# ---------------- SM test (GUT normalisation: Y -> sqrt(3/5) Y; "T" and "C2" of U(1) = 3/5 Y^2) ----------------
def u1(Y):
    return (1, F(3, 5) * Y * Y, F(3, 5) * Y * Y)
def su(n, rep):
    tab = {(3, 1): (1, 0, 0), (3, 3): (3, F(1, 2), F(4, 3)), (2, 1): (1, 0, 0), (2, 2): (2, F(1, 2), F(3, 4))}
    return tab[(n, rep)]
SMg = [('1', F(0), 1), ('2', F(2), 3), ('3', F(3), 8)]
fam = [([u1(F(1, 6)), su(2, 2), su(3, 3)], 1), ([u1(F(-2, 3)), su(2, 1), su(3, 3)], 1), ([u1(F(1, 3)), su(2, 1), su(3, 3)], 1),
       ([u1(F(-1, 2)), su(2, 2), su(3, 1)], 1), ([u1(F(1)), su(2, 1), su(3, 1)], 1)]
SMweyl = [(r, 3 * m) for r, m in fam]
SMsc = [([u1(F(1, 2)), su(2, 2), su(3, 1)], 1)]
b, B = coefficients(SMg, SMweyl, SMsc)
print('SM one-loop -b (expect 41/10, -19/6, -7):', [-b[x] for x in '123'])
print('SM two-loop B_ab (expect [[199/50,27/10,44/5],[9/10,35/6,12],[11/10,9/2,-26]]):',
      [[B[x][y] for y in '123'] for x in '123'])

# ---------------- PS content ----------------
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '6': (6, F(1), F(5, 2)), '10': (10, F(3), F(9, 2)), '15': (15, F(4), F(4))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
PSg = [('4', F(4), 15), ('L', F(2), 3), ('R', F(2), 3)]
PSweyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
K1sc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
K3sc = K1sc + [([rep4('15'), rep2('2'), rep2('2')], 1)]
PI = math.pi; KK = 16 * PI * PI
def run(content, loops, yt0, f0=0.0, mR=4.518000e13, g0=(0.568090, 0.540755, 0.540755)):
    b, B = coefficients(PSg, PSweyl, content)
    bv = np.array([float(b[x]) for x in '4LR']); Bm = np.array([[float(B[x][y]) for y in '4LR'] for x in '4LR'])
    # Yukawa two-loop: Dirac top via the colour-singlet bidoublet couples psi_L (4,2,1) and psi^c (4bar,1,2) of family 3.
    # Y_a = (1/d(G_a)) Tr[C2_a(F) Y Y^dag]: Tr over the 16 Weyl of family 3 of C2_a Y^b Y^b dag with Y^b the bidoublet
    # Yukawa matrices; per Dirac pair with coupling y and 4 colours x 2 weak: computed from the structure below.
    # psi_L: C2_4 = 15/8, C2_L = 3/4, C2_R = 0; psi^c: C2_4 = 15/8, C2_L = 0, C2_R = 3/4.
    # sum_b Y^b Y^b dag restricted to psi_L = 2 y^2 x 1 (two real components per complex Phi entry, two Phi entries per
    # psi_L component) and likewise on psi^c; Tr over psi_L (8) and psi^c (8).
    def Ya(yt, f):
        # (1/d(G_a)) sum_F C2_a(F) (sum_b Y^b Y^b dag)_FF for the bidoublet Dirac coupling of family 3:
        # each psi_L (8 comps) and psi^c (8 comps) couples through two complex Phi entries -> (Y Y^dag) = 2 y^2.
        # SU(4): (15/8)(16 + 16) y^2 / 15 = 4 y^2; SU(2)_L: (3/4)(16) y^2 / 3 = 4 y^2; SU(2)_R likewise.
        # (The SM analogue of this formula gives c_t = (17/10, 3/2, 2).)  Majorana couplings f are neglected here.
        return np.array([4.0, 4.0, 4.0]) * yt * yt
    def rhs(t, y):
        g = y[:3]; yt = y[3]
        g2 = g * g
        dg = -bv * g**3 / KK
        if loops == 2:
            dg = dg + g**3 * (Bm @ g2 - Ya(yt, f0)) / KK**2
        dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
        return np.array([*dg, dyt])
    def ev(t, y): return y[0] - y[1]
    ev.terminal = True
    sol = solve_ivp(rhs, (math.log(mR), math.log(1e19)), [*g0, yt0], method='DOP853', rtol=1e-11, atol=1e-13, events=[ev])
    tU = sol.t_events[0][0]; gU = sol.y_events[0][0][0]
    return math.exp(tU), 4 * PI / gU**2, bv, Bm

for name, content in (('K1 = W1 content', K1sc), ('K3 = K1 + (15,2,2)', K3sc)):
    for loops in (1, 2):
        MU, aU, bv, Bm = run(content, loops, 0.458480)
        print(f'{name:22s} {loops}-loop: M_U = {MU:.4e} GeV, 1/alpha_U = {aU:.3f}; b = {bv}')
    MU0, aU0, *_ = run(content, 2, 0.0)
    print(f'{name:22s} 2-loop without y_t: M_U = {MU0:.4e}')
print('record (proton audit R4, two loops): K1 8.6331e14 (1/a_U 40.717), K3 1.0036e15 (37.760)')
# where would gL and g4 be at the reduced Planck mass (one loop, K1)?
b, B = coefficients(PSg, PSweyl, K1sc)
for mu in (2.435e18,):
    L = math.log(mu / 4.518e13)
    a4 = 4 * PI / 0.568090**2 + float(b['4']) / (2 * PI) * L
    aL = 4 * PI / 0.540755**2 + float(b['L']) / (2 * PI) * L
    print(f'one loop at {mu:.3e}: 1/alpha_4 = {a4:.2f}, 1/alpha_L = 1/alpha_R = {aL:.2f}')
