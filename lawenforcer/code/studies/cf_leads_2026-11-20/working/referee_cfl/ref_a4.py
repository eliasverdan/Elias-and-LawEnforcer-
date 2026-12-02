# ref_a4.py (referee, A-4). Exact rational linear algebra (sympy). Own construction.
# EXPECTATIONS before running (hand: Sym^2 = (1,1)+(0,0) under so(3,1); Lambda^2(9+1) = (1,0)+(0,1)+(2,1)+(1,2)+(1,1)):
#  X1 DeWitt form on Sym^2 R^{1,3} has signature (6,4); dim so(6,4) = 45.
#  X2 centraliser of the Lorentz image in so(6,4): 0.
#  X3 centraliser of the rotations in so(6,4): 1 (hand: 10 = 5+3+1+1 gives one invariant in Lambda^2); it is non-compact.
#  X4 on the negative 4-space rotations act as 3+1, so each rotation generator has equal self-dual and anti-self-dual
#     parts in so(4): the rotation su(2) is the diagonal; neither ideal of so(4) commutes with the rotations.
import sympy as sp
from itertools import combinations_with_replacement
eta = sp.diag(-1, 1, 1, 1)
idx = list(combinations_with_replacement(range(4), 2))          # 10 components h_ab, a<=b
def vec(h): return sp.Matrix([h[a, b] for a, b in idx])
def mat(i):
    a, b = idx[i]; h = sp.zeros(4, 4); h[a, b] = 1; h[b, a] = 1; return h
def Gform(h, k):
    return (eta*h*eta*k).trace() - sp.Rational(1, 2)*(eta*h).trace()*(eta*k).trace()
G = sp.Matrix(10, 10, lambda i, j: Gform(mat(i), mat(j)))
ev = G.eigenvals()
print("X1 eigenvalue signs of G:", sum(m for e, m in ev.items() if e > 0), "positive,", sum(m for e, m in ev.items() if e < 0), "negative")
def lor(a, b):                                                    # generator w with (eta w) antisymmetric
    w = sp.zeros(4, 4); w[a, b] = 1; w[b, a] = -1
    return eta*w                                                  # w^mu_nu
def act(w):                                                       # delta h = -(w^T h + h w) on covariant h
    return sp.Matrix.hstack(*[vec(-(w.T*mat(i) + mat(i)*w)) for i in range(10)])
rots = [act(lor(1, 2)), act(lor(2, 3)), act(lor(1, 3))]
boosts = [act(lor(0, i)) for i in (1, 2, 3)]
print("   Lorentz image preserves G:", all((X.T*G + G*X) == sp.zeros(10, 10) for X in rots + boosts))
# so(6,4) basis: X = G^{-1} A, A antisymmetric
Gi = G.inv()
basis = []
for i in range(10):
    for j in range(i+1, 10):
        A = sp.zeros(10, 10); A[i, j] = 1; A[j, i] = -1
        basis.append(Gi*A)
print("   dim so(6,4):", len(basis))
def centraliser(gens, bas):
    rows = []
    for X in bas:
        col = []
        for g in gens:
            C = g*X - X*g
            col += list(C)
        rows.append(col)
    M = sp.Matrix(rows).T
    ns = M.nullspace()
    return [sum((c*b for c, b in zip(v, bas)), sp.zeros(10, 10)) for v in ns]
c_lor = centraliser(rots + boosts, basis)
c_rot = centraliser(rots, basis)
print("X2 centraliser of Lorentz in so(6,4): dim", len(c_lor))
print("X3 centraliser of rotations in so(6,4): dim", len(c_rot))
for Z in c_rot:
    # compact iff Z is G-antisymmetric AND antisymmetric for a positive form commuting ... test: eigenvalues real non-zero => non-compact
    print("   eigenvalues of the centralising generator:", Z.eigenvals())
# X4: negative 4-space
P, D = G.diagonalize()
neg = [P[:, i] for i in range(10) if D[i, i] < 0]
N = sp.Matrix.hstack(*neg)
# G-orthonormalise (negative definite on this space): Gram
gram = -(N.T*G*N)
L = gram.cholesky()
Nn = N*L.T.inv()
for k, R in enumerate(rots):
    r = sp.simplify(-(Nn.T*G*R*Nn))                               # 4x4 matrix of R in an orthonormal basis
    assert sp.simplify(r + r.T) == sp.zeros(4, 4)
    dual = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    e = sp.LeviCivita(a, b, c, d)
                    if e: dual[a, b] += sp.Rational(1, 2)*e*r[c, d]
    sd = (r + dual)/2; asd = (r - dual)/2
    print(f"X4 rotation {k}: |r|^2 = {sp.simplify((r.T*r).trace())}, |SD|^2 = {sp.simplify((sd.T*sd).trace())}, |ASD|^2 = {sp.simplify((asd.T*asd).trace())}")
