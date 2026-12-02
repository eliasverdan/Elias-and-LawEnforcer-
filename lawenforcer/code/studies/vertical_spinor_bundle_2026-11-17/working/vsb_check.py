"""Checks of the reviewer's note on the vertical spinor bundle (17 Nov 2026). Exploratory, not pre-registered.
(1) Stiefel-Whitney classes of Sym^2 of a rank-4 bundle and of the DeWitt blocks, by the splitting principle (mod 2).
(2) The 2*pi rotation loop: parity of the total winding in each block (class in pi_1(SO(6)), pi_1(SO(4))).
(3) The half-spin modules of Spin(6,4) restricted to the observer's SO(3): which spins occur.
Run: py -3.11 vsb_check.py > vsb_check_output.txt
"""
import itertools, sympy as sp
from collections import Counter

def sw(roots, deg):
    """total Stiefel-Whitney class prod(1 + r), reduced mod 2, as a polynomial; return its degree-`deg` part"""
    t = sp.Symbol('t')
    p = sp.Poly(sp.expand(sp.prod([1 + t * r for r in roots])), t)
    c = p.coeff_monomial(t**deg)
    return sp.Poly(sp.expand(c), *sorted(c.free_symbols, key=str), modulus=2) if c.free_symbols else sp.Integer(c) % 2

x = sp.symbols('x1:5')
sym2 = [2 * xi for xi in x] + [x[i] + x[j] for i in range(4) for j in range(i + 1, 4)]
w1T = sum(x)
print("(1) rank-4 bundle T with roots x1..x4; E = Sym^2 T")
d1 = sp.Poly(sp.expand(sw(sym2, 1).as_expr() - w1T), *x, modulus=2)
d2 = sp.Poly(sp.expand(sw(sym2, 2).as_expr() - w1T**2), *x, modulus=2)
print("   w1(E) - w1(T)   mod 2:", d1.as_expr())
print("   w2(E) - w1(T)^2 mod 2:", d2.as_expr())

y = sp.symbols('y1:3')                       # W oriented rank 3: roots y1, y2, y1+y2 (sum zero mod 2)
W = [y[0], y[1], y[0] + y[1]]
sym20 = [W[0] + W[1], W[0] + W[2], W[1] + W[2], 0, 0]      # Sym^2_0 W: off-diagonal roots, two zero roots
w2W = sw(W, 2).as_expr()
Eplus = sym20 + [0]; Eminus = W + [0]
for name, roots in [("E+ = Sym^2_0 W + R", Eplus), ("E- = W + R", Eminus)]:
    d = sp.Poly(sp.expand(sw(roots, 2).as_expr() - w2W), *y, modulus=2)
    print(f"   w2({name}) - w2(W) mod 2:", d.as_expr(), "  w1:", sw(roots, 1))

print("(2) rotation by 2*pi about an axis: weights (windings) of the rotation planes")
planes_plus = [2, 1, 0]      # Sym^2_0 W (weights +-2, +-1, 0) + R: three planes of SO(6)
planes_minus = [1, 0]        # W (+-1, 0) + R: two planes of SO(4)
print("   total winding in V+:", sum(planes_plus), "-> class", sum(planes_plus) % 2, " in pi_1(SO(6))")
print("   total winding in V-:", sum(planes_minus), "-> class", sum(planes_minus) % 2, " in pi_1(SO(4))")
print("   image in pi_1(SO(6) x SO(4)) = (1,1): lifts to (Spin(6) x Spin(4))/<(-1,-1)> = G_PS:",
      (sum(planes_plus) % 2, sum(planes_minus) % 2) == (1, 1))

print("(3) weights of J on the spinors of Cl(6,4): (1/2) sum eps_i w_i over the five planes")
planes = planes_plus + planes_minus
def spins(weights):
    c = Counter(weights); out = []
    while c:
        m = max(c)
        out.append(m)
        for k in [m - i for i in range(int(2 * m) + 1)]:
            c[k] -= 1
            if c[k] == 0:
                del c[k]
    return Counter(out)
for parity, label in [(0, "half-spin module, even number of minus signs"), (1, "half-spin module, odd number")]:
    ws = []
    for eps in itertools.product([1, -1], repeat=5):
        if sum(1 for e in eps if e == -1) % 2 == parity:
            ws.append(sp.Rational(sum(e * w for e, w in zip(eps, planes)), 2))
    print(f"   {label}: dim {len(ws)}, all weights integers: {all(w.is_integer for w in ws)},"
          f" SO(3) content (spin: multiplicity): {dict(sorted(spins(ws).items()))}")
