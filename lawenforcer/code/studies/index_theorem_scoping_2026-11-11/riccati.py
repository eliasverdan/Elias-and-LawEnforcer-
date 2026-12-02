"""Derive the 2x2 first-order TT system in (a, c) and the Riccati equation for W (n = 4)."""
import sympy as sp
import secular as sc
r, s, m, mu = sc.r, sc.s_, sc.m_, sc.mu_
A_, B_, C_ = sc.A_, sc.B_, sc.C_
F = sc.F
# rr equation with a = -b - 2c
eqb = sc.EQ_b.subs({A_: -B_ - 2 * C_}).doit()
bp = sc.bp                                    # b' from div = 0 (function of b, c)
bpp = sp.diff(bp, r).subs(sp.diff(B_, r), bp)  # b'' (contains c')
eqb = eqb.subs(sp.diff(B_, r, 2), bpp).subs(sp.diff(B_, r), bp)
eqb = sp.simplify(eqb)
c1 = sp.Symbol('c1')
eqb_s = eqb.subs(sp.diff(C_, r), c1)
print('order of c in rr eq:', sp.degree(sp.numer(sp.together(eqb_s)), c1), ' has c\'\':', eqb.has(sp.diff(C_, r, 2)))
cp = sp.simplify(sp.solve(eqb_s, c1)[0])       # c' = lin(b, c)
a, c = sp.symbols('a c')
rep = {B_: -a - 2 * c, C_: c}
cp_ac = sp.simplify(cp.subs(rep))
bp_ac = sp.simplify(bp.subs(rep))
ap_ac = sp.simplify(-bp_ac - 2 * cp_ac)
M = sp.Matrix([[sp.simplify(sp.diff(ap_ac, a)), sp.simplify(sp.diff(ap_ac, c))],
               [sp.simplify(sp.diff(cp_ac, a)), sp.simplify(sp.diff(cp_ac, c))]])
f, f1 = sp.symbols('f f1')
# express through f and f' : m = r(1 + s r^2 - f) ; then f1 = 2 s r + m/r^2
def tidy(e):
    e = sp.simplify(e.subs(m, r * (1 + s * r**2 - f)))
    return sp.factor(e)
for i in range(2):
    for j in range(2):
        print('M[%d,%d] =' % (i, j), tidy(M[i, j]))
import pickle
pickle.dump(M, open('riccati_M.pkl', 'wb'))
