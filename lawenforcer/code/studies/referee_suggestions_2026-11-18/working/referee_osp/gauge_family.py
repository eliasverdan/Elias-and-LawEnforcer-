# Referee script (18 Nov 2026): is "the ghost-extended field space carries an osp-invariant form" the same premise as
# "Feynman-de Donder gauge"?  Symbolic (sympy), n = 4.
#  (1) Fierz-Pauli symbol + gauge fixing (1/alpha) (k.h - beta k tr h)^2: for which (alpha, beta) is the symbol
#      <k,k> times a k-independent form, and which form?
#  (2) BRST operator Q_beta: delta h = k (.) c, delta cbar = -(k.h - beta k tr h), delta c = 0. For which ultralocal
#      Lorentz-invariant even forms  a G_lam (+) b (c, cbar pairing)  is Q_beta graded-skew for all k?  When is
#      Q_beta^2 = 0 on the null cone?
# Run: py -3.11 gauge_family.py > gauge_family_output.txt
import sympy as sp, itertools
eta = sp.diag(-1, 1, 1, 1)
k = sp.Matrix(sp.symbols('k0:4'))                       # k^mu
kl = eta * k
k2 = (k.T * eta * k)[0]
al, be, lam, a, b = sp.symbols('alpha beta lambda a b')
idx = [(i, j) for i in range(4) for j in range(i, 4)]
hs = sp.symbols('h0:10'); xs = sp.symbols('xi0:4')
def Hmat(v):
    H = sp.zeros(4, 4)
    for c, (i, j) in zip(v, idx): H[i, j] = c; H[j, i] = c
    return H
h = Hmat(hs)
def tr(H): return (eta * H).trace()
def FP(H):
    kh = H * kl                                         # (k.h)^mu
    return sp.Rational(1, 2) * k2 * (eta * H * eta * H).trace() - (kh.T * eta * kh)[0] + (kl.T * H * kl)[0] * tr(H) - sp.Rational(1, 2) * k2 * tr(H) ** 2
xi = sp.Matrix(xs); gauge = k * xi.T + xi * k.T
print('(1) Fierz-Pauli symbol K(h) is invariant under h -> h + k (.) xi:', sp.expand(FP(h + gauge) - FP(h)) == 0)
kh = h * kl; F = kh - be * tr(h) * k
tot = sp.expand(FP(h) + (1 / al) * (F.T * eta * F)[0])
# is tot = <k,k> * B(h) with B independent of k?  B must then be c1 tr(hh) + c2 (tr h)^2 by Lorentz invariance
c1, c2 = sp.symbols('c1 c2')
diff = sp.expand(tot - k2 * (c1 * (eta * h * eta * h).trace() + c2 * tr(h) ** 2))
eqs = sp.Poly(diff, *hs, *k).coeffs()
sol = sp.solve(eqs, [al, be, c1, c2], dict=True)
print('    K + (1/alpha)(k.h - beta k tr h)^2 = <k,k> (c1 tr hh + c2 (tr h)^2)  has the solutions:', sol)
for s_ in sol: print('    => the form is c1 (tr hh + lambda (tr h)^2) with lambda =', sp.nsimplify(s_[c2] / s_[c1]))
# (2) BRST on (h (10), c (4), cbar (4))
def e(i, n=18): v = sp.zeros(n, 1); v[i] = 1; return v
Q = sp.zeros(18, 18)
for m in range(4):                                      # delta h = k (.) c : column of c^m
    G = sp.zeros(4, 4)
    for n_ in range(4): G[m, n_] += k[n_]; G[n_, m] += k[n_]
    for r, (i, j) in enumerate(idx): Q[r, 10 + m] = G[i, j]
for r, (i, j) in enumerate(idx):                         # delta cbar^mu = -(h^{mu nu} k_nu - beta tr h k^mu): column of h_r
    E = sp.zeros(4, 4); E[i, j] = 1; E[j, i] = 1
    v = -(E * kl - be * tr(E) * k)
    for m in range(4): Q[14 + m, r] = v[m]
G0 = sp.zeros(10, 10); T = sp.zeros(10, 10)
for r, (i, j) in enumerate(idx):
    Ei = sp.zeros(4, 4); Ei[i, j] = 1; Ei[j, i] = 1
    for s_, (p, q) in enumerate(idx):
        Ej = sp.zeros(4, 4); Ej[p, q] = 1; Ej[q, p] = 1
        G0[r, s_] = (eta * Ei * eta * Ej).trace(); T[r, s_] = tr(Ei) * tr(Ej)
u1, u2, u3 = sp.symbols('u1 u2 u3')                      # form = u1 G0 + u2 T on h, u3 * (c, cbar) pairing
B = sp.zeros(18, 18); B[:10, :10] = u1 * G0 + u2 * T
B[10:14, 14:18] = u3 * eta; B[14:18, 10:14] = -u3 * eta
S = sp.diag(*([1] * 10 + [-1] * 8))
cond = sp.expand(Q.T * B + S * B * Q)                    # beta(Qx, y) + (-1)^{|x|} beta(x, Qy)
eqs = set()
for entry in cond:
    if entry != 0: eqs |= set(sp.Poly(entry, *k).coeffs())
sol = sp.solve(list(eqs), [u2, u3], dict=True)
print('(2) Q_beta is graded-skew for u1 G_0 + u2 (tr tr) + u3 (ghost pairing), for all k, exactly when:', sol)
print('    i.e. lambda = u2/u1 =', sp.simplify(sol[0][u2] / u1), ': the invariant form of Q_beta is G_(-beta) with the ghost pairing eta (x) eps.')
Q2 = sp.expand(Q * Q)
nz = sorted({sp.factor(x) for x in Q2 if x != 0}, key=str)
print('    nonzero entries of Q_beta^2 (factored), a sample:', nz[:6])
onc = {sp.factor(sp.expand(x.subs(k[0], sp.sqrt(k[1]**2 + k[2]**2 + k[3]**2)))) for x in Q2 if x != 0}
print('    Q_beta^2 restricted to the null cone, distinct entries (factored):', sorted(onc, key=str)[:8])
print('    Q_beta^2 = 0 on the null cone exactly when:', sp.solve([x for x in onc], [be], dict=True))
# nullness of the gauge plane for the Q_beta-invariant form G_(-beta)
z = sp.Matrix(sp.symbols('z0:4')); g2 = k * z.T + z * k.T
val = sp.expand((eta * gauge * eta * g2).trace() - be * tr(gauge) * tr(g2))
print('    G_(-beta)(k(.)xi, k(.)zeta) - 2 <k,k> <xi,zeta> =', sp.factor(sp.expand(val - 2 * k2 * (xi.T * eta * z)[0])), ' (so N_k is null for G_(-beta) exactly when beta = 1/2)')
