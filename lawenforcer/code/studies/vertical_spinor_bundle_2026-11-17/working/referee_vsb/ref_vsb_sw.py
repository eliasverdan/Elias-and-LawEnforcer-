"""Referee check (18 Nov 2026) of the Stiefel-Whitney claims in vertical_spinor_bundle_2026-11-17/NOTE.md.
Independent of vsb_check.py: no orientation or time orientation is assumed at the start.
TX = L + W, L the timelike line (root l), W spatial rank 3 (roots y1,y2,y3). All arithmetic mod 2.
E = Sym^2 T*X;  E+ = Sym^2_0 W + R,  E- = (L tensor W) + R  (lapse-like and conformal lines are L^2 = trivial).
Run: py -3.11 ref_vsb_sw.py > ref_vsb_sw_output.txt
"""
import itertools
import sympy as sp

l, y1, y2, y3 = sp.symbols('l y1 y2 y3')
x = sp.symbols('x1:5')
GENS = (l, y1, y2, y3) + x


def mod2(expr):
    return sp.Poly(sp.expand(expr), *GENS, modulus=2).as_expr()


def sw(roots, deg):
    """degree-`deg` elementary symmetric polynomial of the roots, mod 2"""
    return mod2(sum(sp.prod(c) for c in itertools.combinations(roots, deg))) if deg else sp.Integer(1)


print("(A) E = Sym^2 T, T of rank 4 with roots x1..x4, no assumption")
T = list(x)
sym2T = [2 * a for a in T] + [T[i] + T[j] for i in range(4) for j in range(i + 1, 4)]
print("    w1(E) + w1(T)        =", mod2(sw(sym2T, 1) + sw(T, 1)))
print("    w2(E) + w1(T)^2      =", mod2(sw(sym2T, 2) + sw(T, 1) ** 2))

print("(B) T = L + W, general (X not assumed orientable or time-orientable)")
W = [y1, y2, y3]
TX = [l] + W
Eplus = [W[i] + W[j] for i in range(3) for j in range(i + 1, 3)] + [0, 0, 0]   # Sym^2 W = Sym^2_0 W + R
Eminus = [l + w for w in W] + [0]
w1T, w2T = sw(TX, 1), sw(TX, 2)
print("    w1(E+)               =", sw(Eplus, 1))
print("    w1(E-) + w1(TX)      =", mod2(sw(Eminus, 1) + w1T))
print("    => blocks reduce to SO(6) x SO(4) iff w1(TX) = 0; time orientation plays no role")
print("    w2(E+) + w2(TX)      =", mod2(sw(Eplus, 2) + w2T), "  (general)")
print("    w2(E-) + w2(TX)      =", mod2(sw(Eminus, 2) + w2T), "  (general)")
print("    check E+ + E- = E: w(E+)w(E-) vs w(Sym^2(L+W)) in degrees 1,2:",
      mod2(sw(Eplus + Eminus, 1) + sw([2 * a for a in TX] + [TX[i] + TX[j] for i in range(4) for j in range(i + 1, 4)], 1)),
      mod2(sw(Eplus + Eminus, 2) + sw([2 * a for a in TX] + [TX[i] + TX[j] for i in range(4) for j in range(i + 1, 4)], 2)))

print("(C) X oriented (y3 = l + y1 + y2), L arbitrary (X need not be time-orientable)")
sub = {y3: l + y1 + y2}
o = lambda e: mod2(sp.expand(e).subs(sub))
print("    w1(E+), w1(E-)       =", o(sw(Eplus, 1)), ",", o(sw(Eminus, 1)))
print("    w2(E+) + w2(TX)      =", o(sw(Eplus, 2) + w2T))
print("    w2(E-) + w2(TX)      =", o(sw(Eminus, 2) + w2T))
print("    w2(E+) + w2(E-)      =", o(sw(Eplus, 2) + sw(Eminus, 2)), "  => Spin_0(6,4)-structure on every ORIENTED X")
print("    w2(W) + w2(TX)       =", o(sw(W, 2) + w2T), "  (= l^2: W is not oriented unless l = 0)")

print("(D) X oriented and time-oriented (l = 0, y3 = y1 + y2): the note's premise")
sub2 = {l: 0, y3: y1 + y2}
t = lambda e: mod2(sp.expand(e).subs(sub2))
print("    w2(E+) + w2(W), w2(E-) + w2(W), w2(W) + w2(TX) =",
      t(sw(Eplus, 2) + sw(W, 2)), ",", t(sw(Eminus, 2) + sw(W, 2)), ",", t(sw(W, 2) + w2T))

print("(E) twisting a block by a real line bundle with w1 = a (centre -1 of SO(6), SO(4))")
a = sp.Symbol('a')
z = sp.symbols('z1:7')
G2 = (a,) + z
m2 = lambda e: sp.Poly(sp.expand(e), *G2, modulus=2).as_expr()
e2 = lambda roots: sum(sp.prod(c) for c in itertools.combinations(roots, 2))
for n in (6, 4):
    V = list(z[:n])
    d = m2(e2([a + r for r in V]) + e2(V))
    print(f"    rank {n}: w2(V tensor l) + w2(V) =", d, "  (with w1(V) = z1+...; for w1(V) = 0 this is a^2 for rank 6, 0 for rank 4)" if n == 6 else
          "  (for w1(V) = 0 this is 0)")
print("    rank 6, w1(V)=0: shift =", m2((e2([a + r for r in z[:6]]) + e2(list(z[:6]))).subs({z[5]: sum(z[:5])})))
print("    rank 4, w1(V)=0: shift =", m2((e2([a + r for r in z[:4]]) + e2(list(z[:4]))).subs({z[3]: sum(z[:3])})))
