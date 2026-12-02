"""Referee, CONE.md section 1: independent symbolic derivation.

(1) sqrt(g) R for ds^2 = N^2 dtau^2 + h^2 dr^2 + rho^2 dOmega^2 from the Riemann tensor (no 3+1 formula assumed);
    compare with N*H0 - 2 (rho^2 N'/h)',  H0 = -4 rho rho''/h + 4 h' rho rho'/h^2 - 2 rho'^2/h + 2 h.
(2) the reduced action, its first and second variation about f = 1 + s r^2 - m/r, the a-linear part against
    the constraint, the absence of an a^2 term, the pure-b block, the wall terms.
(3) the smooth (no cone term) action differs from the cone-inclusive one by (A/4)(1 - Theta/2pi): its second-order
    part, to locate the earlier referee's bolt term.
Writes the jets matrices to cone_ref_sym_cache.pkl for cone_ref_lib.py.
"""
import os
import pickle
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
r, th, tau = sp.symbols('r theta tau', real=True)
s, m, eps = sp.symbols('s m epsilon', positive=True)

# ---------------------------------------------------------------- (1) curvature
Nf, hf, rhof = sp.Function('N')(r), sp.Function('h')(r), sp.Function('rho')(r)
ph = sp.symbols('phi')
X = [tau, r, th, ph]
g = sp.diag(Nf ** 2, hf ** 2, rhof ** 2, rhof ** 2 * sp.sin(th) ** 2)
gi = g.inv()
Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(4)) / 2
         for k in range(4)] for j in range(4)] for i in range(4)]


def ricci(j, k):
    e = 0
    for i in range(4):
        e += sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
        for l in range(4):
            e += Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i]
    return e


Rs = sp.simplify(sum(gi[j, j] * ricci(j, j) for j in range(4)))
sqrtg_R = sp.simplify(Nf * hf * rhof ** 2 * Rs)            # per sin(theta)
H0 = -4 * rhof * sp.diff(rhof, r, 2) / hf + 4 * sp.diff(hf, r) * rhof * sp.diff(rhof, r) / hf ** 2 - 2 * sp.diff(rhof, r) ** 2 / hf + 2 * hf
claim = Nf * H0 - 2 * sp.diff(rhof ** 2 * sp.diff(Nf, r) / hf, r)
print('(1) sqrt(g) R - [N H0 - 2 (rho^2 N\'/h)\'] =', sp.simplify(sqrtg_R - claim))
# K of the wall r = const, outward normal d/dr / h, induced metric N^2 dtau^2 + rho^2 dOmega:
K = sp.diff(Nf * rhof ** 2, r) / (hf * Nf * rhof ** 2)
print('    sqrt(gamma) K = (N rho^2)\'/h:', sp.simplify(Nf * rhof ** 2 * K - sp.diff(Nf * rhof ** 2, r) / hf))
print('    I = -(1/16pi) int sqrt(g)(R - 2 Lambda) - (1/8pi) int sqrt(gamma) K, Lambda = -3 s, int dtau dOmega = 4 pi P:')
print('    bulk: -(P/4) int N (H0 + 6 s h rho^2) dr + (P/2)[rho^2 N\'/h]_R - (P/2)[rho^2 N\'/h]_rh')
print('    GHY : -(P/2)[(N\' rho^2 + 2 N rho rho\')/h]_R ; sum at R: -P [N rho rho\'/h]_R')
print('    bolt: -(P/2) rho^2 N\'/h = -Theta A/(8 pi), Theta = P N\'/h, A = 4 pi rho^2; cone: -(1/16pi) 2 (2pi - Theta) A')
print('    bolt + cone = -A/4 = -pi rho(r_h)^2 for every Theta.')

# ---------------------------------------------------------------- (2) expansion
fa, fb, fc = sp.Function('a')(r), sp.Function('b')(r), sp.Function('c')(r)
A, B, B1, C, C1, C2 = sp.symbols('A B B1 C C1 C2')
f = 1 + s * r ** 2 - m / r
Nn = sp.sqrt(f * (1 + eps * fa))
hh = sp.sqrt((1 + eps * fb) / f)
rho = r * sp.sqrt(1 + eps * fc)
Hd = (-4 * rho * sp.diff(rho, r, 2) / hh + 4 * sp.diff(hh, r) * rho * sp.diff(rho, r) / hh ** 2
      - 2 * sp.diff(rho, r) ** 2 / hh + 2 * hh + 6 * s * hh * rho ** 2)
Lden = -Nn * Hd / 4                                        # times P


def jets(e):
    e = e.doit()
    e = e.subs(sp.Derivative(fc, (r, 2)), C2).subs(sp.Derivative(fc, r), C1).subs(sp.Derivative(fb, r), B1)
    return e.subs({fa: A, fb: B, fc: C})


L0 = sp.simplify(jets(Lden.subs(eps, 0)))
L1 = sp.simplify(jets(sp.diff(Lden, eps).subs(eps, 0)))
L2 = sp.simplify(jets(sp.diff(Lden, eps, 2).subs(eps, 0) / 2))
JET = [A, B, B1, C, C1, C2]
print('(2) background density:', L0)
print('    d2 L2/dA2 =', sp.simplify(sp.diff(L2, A, 2)))
rf = r * f
con = -(sp.diff(rf, r) * B + rf * B1) + C + r ** 2 * f * C2 + (3 * r * f + r ** 2 * sp.diff(f, r) / 2) * C1   # r^2 Constraint
print('    (coefficient of A in L2) - (1/4) r^2 Constraint =', sp.simplify(sp.diff(L2, A) - con / 4))
Lt = sp.expand(L2.subs(A, 0))
print('    Q~ density (times P), a = 0:')
for i, u in enumerate(JET[1:]):
    for v in JET[1 + i:]:
        co = sp.factor(sp.simplify(sp.diff(Lt, u, v) / (2 if u == v else 1)))
        if co != 0:
            print('        %s*%s : %s' % (u, v, co))
# wall term -P N rho rho'/h at R with a = c = 0 there
wall = -sp.sqrt(f) * r * (1 + r * eps * C1 / 2) * sp.sqrt(f) / sp.sqrt(1 + eps * B)
w1 = sp.simplify(sp.diff(wall, eps).subs(eps, 0))
w2 = sp.simplify(sp.diff(wall, eps, 2).subs(eps, 0) / 2)
print('    wall, first order (times P):', w1, '; second order:', sp.factor(w2))
# pure-b block: bulk B^2 and B*B1 terms plus wall B^2
cBB = sp.simplify(sp.diff(Lt, B, 2) / 2)
cBB1 = sp.simplify(sp.diff(Lt, B, B1))
# int cBB1 B B' = [cBB1 B^2/2] - int (cBB1)' B^2/2 ; at r_h cBB1 ~ r f = 0
tot_bulk = sp.simplify(cBB - sp.diff(cBB1, r) / 2)
tot_wall = sp.simplify(cBB1 / 2 + sp.diff(w2, B, 2) / 2)
print('    pure-b block: bulk coefficient of b^2 (times P) =', sp.factor(tot_bulk), ' [claim -(1+3 s r^2)/8];  wall coefficient of b(R)^2 =', tot_wall,
      '; b b\' coefficient at the bolt:', sp.simplify(cBB1.subs(m, r + s * r ** 3)))
# first-order: Euler-Lagrange check is numerical in cone_ref_lib (C1b analogue)

# ---------------------------------------------------------------- (3) smooth action minus cone-inclusive action
a_, b_, c_ = sp.symbols('a_h b_h c_h')
rh = sp.symbols('r_h', positive=True)
diff_ = sp.pi * rh ** 2 * (1 + eps * c_) * (1 - sp.sqrt((1 + eps * a_) / (1 + eps * b_)))
d2 = sp.expand(sp.series(diff_, eps, 0, 3).removeO().coeff(eps, 2))
d1 = sp.expand(sp.series(diff_, eps, 0, 3).removeO().coeff(eps, 1))
print('(3) I_smooth - I_cone = (A/4)(1 - Theta/2pi): first order', d1, '; second order', sp.factor(d2))
print('    on a_h = b_h both vanish; times 16/P = 4(1+3 s r_h^2)/(pi r_h): a_h c_h coefficient -> -2 r_h (1+3 s r_h^2)')

K6 = sp.Matrix(6, 6, lambda i, j: sp.simplify(sp.diff(L2, JET[i], JET[j]) / 2))
g1 = [sp.simplify(sp.diff(L1, v)) for v in JET]
W2 = sp.Matrix(2, 2, lambda i, j: sp.simplify(sp.diff(w2, [B, C1][i], [B, C1][j]) / 2))
wg = [sp.simplify(sp.diff(w1, v)) for v in (B, C1)]
with open(os.path.join(HERE, 'cone_ref_sym_cache.pkl'), 'wb') as fh:
    pickle.dump(dict(K6=sp.srepr(K6), g1=sp.srepr(g1), W2=sp.srepr(W2), wg=sp.srepr(wg), con=sp.srepr(con)), fh)
print('cache written')
