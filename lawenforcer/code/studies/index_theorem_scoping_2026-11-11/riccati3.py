"""The regular 2x2 TT system in (b, c), its mu-structure and the Green identity (n = 4)."""
import sympy as sp, pickle
import secular as sc
r, s, m, mu = sc.r, sc.s_, sc.m_, sc.mu_
A_, B_, C_ = sc.A_, sc.B_, sc.C_
eqb = sc.EQ_b.subs({A_: -B_ - 2 * C_}).doit()
bp = sc.bp
bpp = sp.diff(bp, r).subs(sp.diff(B_, r), bp)
eqb = sp.simplify(eqb.subs(sp.diff(B_, r, 2), bpp).subs(sp.diff(B_, r), bp))
c1 = sp.Symbol('c1')
cp = sp.simplify(sp.solve(eqb.subs(sp.diff(C_, r), c1), c1)[0])
b, c, f = sp.symbols('b c f')
rep = {B_: b, C_: c}
bp_, cp_ = bp.subs(rep), cp.subs(rep)
M = sp.Matrix([[sp.diff(bp_, b), sp.diff(bp_, c)], [sp.diff(cp_, b), sp.diff(cp_, c)]])
tid = lambda e: sp.factor(sp.simplify(e.subs(m, r * (1 + s * r**2 - f))))
for i in range(2):
    for j in range(2):
        print('M_bc[%d,%d] =' % (i, j), tid(M[i, j]))
M0 = M.subs(mu, 0); M1 = sp.simplify(sp.diff(M, mu))
print('M1 =', M1.applyfunc(tid))
print('tr M0 =', tid(M0.trace()), '  tr M1 =', tid(M1.trace()))
J = sp.Matrix([[0, 1], [-1, 0]])
print('J M1 =', (J * M1).applyfunc(tid))
pickle.dump(M, open('riccati_Mbc.pkl', 'wb'))
