"""Unweighted versus sqrt|det q|-weighted DeWitt fibre metric: scalar curvature and shape-volume growth.

Audit K1, 25 Oct 2026. Exact sympy computation on the space of 2x2 symmetric forms (3-dim fibre), used to test the
conformal-change argument that is then applied to the 4x4 case (10-dim fibre, R_F = -9 from the record's F1-CURV).

  G_q(h,k)  = tr(q^-1 h q^-1 k) + lam tr(q^-1 h) tr(q^-1 k)          (GL(n)-invariant; the programme's metric)
  Gw_q(h,k) = sqrt|det q| * G_q(h,k)                                   (DeWitt's density-weighted supermetric)

Prediction from g~ = e^{2 phi} g with phi linear along the flat trace factor (Laplacian zero):
  R~ = e^{-2 phi} [ R - (N-2)(N-1) |d phi|^2 ],   N = dim fibre = n(n+1)/2.
"""
import sympy as sp

def scalar_curvature(g, X):
    N = len(X)
    ginv = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                            for d in range(N)) / 2) for c in range(N)] for b in range(N)] for a in range(N)]
    def Ric(b, c):
        return sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                   + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(N))
                   for a in range(N))
    return sp.simplify(sum(ginv[b, c] * Ric(b, c) for b in range(N) for c in range(N)))

a, b, c, lam = sp.symbols('a b c lam', real=True)
X = [a, b, c]
q = sp.Matrix([[a, b], [b, c]])
qi = q.inv()
basis = [sp.Matrix([[1, 0], [0, 0]]), sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, 0], [0, 1]])]
def G(h, k):
    return sp.simplify((qi * h * qi * k).trace() + lam * (qi * h).trace() * (qi * k).trace())
g = sp.Matrix(3, 3, lambda i, j: G(basis[i], basis[j]))
R = scalar_curvature(g, X)
print('unweighted 2x2 fibre: R =', sp.simplify(R))

# Lorentzian point region: det q = a c - b^2 < 0. Use weight w = sqrt(b^2 - a c).
w = sp.sqrt(b**2 - a * c)
gw = sp.simplify(w * g)
Rw = scalar_curvature(gw, X)
# predicted: e^{2phi} = w, i.e. phi = (1/2) log w ; |d phi|^2 computed with the unweighted metric
phi = sp.log(w) / 2
grad = sp.Matrix([sp.diff(phi, x) for x in X])
dphi2 = sp.simplify((grad.T * g.inv() * grad)[0, 0])
N = 3
lap = sp.simplify(sum(sp.diff(sp.sqrt(sp.Abs(g.det())) * (g.inv() * grad)[i], X[i]) for i in range(N)) / sp.sqrt(sp.Abs(g.det())))
pred = sp.simplify((R - 2 * (N - 1) * lap - (N - 2) * (N - 1) * dphi2) / w)
pt = {a: -sp.Rational(3, 2), b: sp.Rational(1, 3), c: sp.Rational(5, 7), lam: -sp.Rational(1, 2)}
print('weighted 2x2 fibre at a Lorentzian point, lam=-1/2: Rw =', sp.nsimplify(sp.simplify(Rw.subs(pt))),
      '; conformal-formula prediction =', sp.nsimplify(sp.simplify(pred.subs(pt))),
      '; Laplacian of phi =', sp.simplify(lap.subs(pt)), '; |dphi|^2 =', sp.simplify(dphi2.subs(pt)))
for lv in (-sp.Rational(1, 2), -2, sp.Rational(1, 3)):
    pt[lam] = lv
    print('  lam = %s: Rw = %s, predicted %s' % (lv, sp.nsimplify(sp.simplify(Rw.subs(pt))), sp.nsimplify(sp.simplify(pred.subs(pt)))))

# 4x4 case by the same formula (record: R_F = -9 for every nondegenerate member, F1-CURV)
l4 = sp.symbols('l4')
N4 = 10
Gss = 16 * (1 + 4 * l4)          # G(2q,2q) with q = e^{2s} qhat
dphi2_4 = 4 / Gss                # phi = 2s
Rw4 = sp.simplify(-9 - (N4 - 2) * (N4 - 1) * dphi2_4)
print('\n4x4 fibre, weighted by sqrt|det q| (= e^{4s} for q = e^{2s} qhat): R~ * sqrt|det q| =', Rw4,
      '; at lam=-1/2:', Rw4.subs(l4, -sp.Rational(1, 2)))
print('shape (9-dim slice) volume growth under the weighted metric: (e^{4s})^{9/2} = e^{18 s} = phi^9 with phi = (det q)^{1/4}')
