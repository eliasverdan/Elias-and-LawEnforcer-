import sympy as sp, pickle
import secular as sc
r, s, m, mu = sc.r, sc.s_, sc.m_, sc.mu_
M = pickle.load(open('riccati_M.pkl', 'rb'))
F = sc.F
p = r * sp.diff(F, r)
# (a, c) = T (A, zeta):  a = A + zeta p/r, c = A + 2 zeta F/r
T = sp.Matrix([[1, p / r], [1, 2 * F / r]])
Mn = sp.simplify(T.inv() * (M * T - sp.diff(T, r)))
f = sp.Symbol('f')
def tidy(e):
    return sp.factor(sp.simplify(e.subs(m, r * (1 + s * r**2 - f))))
names = ['A', 'zeta']
for i in range(2):
    for j in range(2):
        print("d%s/dr coefficient of %s:" % (names[i], names[j]), tidy(Mn[i, j]))
pickle.dump(Mn, open('riccati_Mn.pkl', 'wb'))
