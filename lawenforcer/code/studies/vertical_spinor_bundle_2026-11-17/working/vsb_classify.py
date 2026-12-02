"""Observer-associated Pati-Salam structures: classification, flux, and the spin of the internal index (17 Nov 2026).
Exploratory, not pre-registered. Follows vsb_check.py.

An observer reduces the frame bundle to SO(3). A Pati-Salam structure associated to it is a pair of real
representations (R6, R4) of SO(3), of dimensions 6 and 4, i.e. a homomorphism SO(3) -> SO(6) x SO(4).
For each pair:
  class (a, b)   = classes of the 2*pi rotation loop in pi_1(SO(6)), pi_1(SO(4)) (total winding mod 2);
  lifts to G_PS  iff a = b            (G_PS = (Spin(6) x Spin(4)) / <(-1,-1)>);
  flux           = w2(V6) + w2(V4) = (a + b) w2(TX)   [w2 of the bundle of a spin-j representation is
                   (winding parity) x w2(W), checked below by the splitting principle];
  G_F-structure on every oriented time-oriented X iff a + b = 1 (BIG Prop. 7.2: w2(TX) = w2(V6) + w2(V4));
  spin content of the half-spin 16 under SO(3), and of (spacetime spinor) x 16.
Run: py -3.11 vsb_classify.py > vsb_classify_output.txt
"""
import itertools
from collections import Counter
from fractions import Fraction as Fr
import sympy as sp

def partitions(n, parts=(5, 3, 1)):
    if n == 0:
        yield (); return
    for p in parts:
        if p <= n:
            for rest in partitions(n - p, tuple(q for q in parts if q <= p)):
                yield (p,) + rest

def planes(rep):
    """rotation-plane weights of a real SO(3) representation given by irreducible dimensions; pad zero weights"""
    w = []
    for d in rep:
        j = (d - 1) // 2
        w += list(range(1, j + 1))
    return w

def spin_content(weights):
    c = Counter(weights); out = Counter()
    while c:
        m = max(c)
        out[m] += 1
        k = m
        while k >= -m:
            c[k] -= 1
            if c[k] == 0:
                del c[k]
            k -= 1
    return dict(sorted(out.items()))

def half_spinor(w6, w4, parity):
    ws = []
    w = (w6 + [0, 0, 0])[:3] + (w4 + [0, 0])[:2]
    for eps in itertools.product([1, -1], repeat=5):
        if sum(1 for e in eps if e == -1) % 2 == parity:
            ws.append(Fr(sum(e * x for e, x in zip(eps, w)), 2))
    return ws

def tensor_with_spin_half(content):
    out = Counter()
    for j, m in content.items():
        for jj in ([j + Fr(1, 2)] + ([j - Fr(1, 2)] if j > 0 else [])):
            out[jj] += m
    return dict(sorted(out.items()))

# w2 of the bundle of the spin-j representation of an oriented rank-3 bundle W: (winding parity) x w2(W)
y1, y2, t = sp.symbols('y1 y2 t')
def w2_spin_j(j):
    roots = []
    for m in range(1, j + 1):
        # the weight-m plane has Euler root m*x for the rotation axis root; with W's roots (y1, y2, y1+y2) the
        # splitting-principle roots of the spin-j bundle are the degree-j "weights" m1*y1 + m2*y2; use Sym^j_0 directly
        pass
    # explicit: spin 1 = W; spin 2 = Sym^2_0 W
    W = [y1, y2, y1 + y2]
    if j == 0:
        r = [0]
    elif j == 1:
        r = W
    elif j == 2:
        r = [W[0] + W[1], W[0] + W[2], W[1] + W[2], 0, 0]
    p = sp.Poly(sp.expand(sp.prod([1 + t * x for x in r])), t)
    c2 = sp.Poly(sp.expand(p.coeff_monomial(t**2)), y1, y2, modulus=2).as_expr()
    w2W = sp.Poly(sp.expand(y1 * y2 + y1 * (y1 + y2) + y2 * (y1 + y2)), y1, y2, modulus=2).as_expr()
    return sp.simplify(c2 - w2W) == 0 if c2 != 0 else None
print("w2(spin-j bundle) = (winding parity) x w2(W):  j=0 -> 0;  j=1 equals w2(W):", w2_spin_j(1),
      ";  j=2 equals w2(W):", w2_spin_j(2), " (winding parities 0, 1, 1)")
print()
print(f"{'R6':12s} {'R4':8s} (a,b)  lifts to G_PS  flux   G_F on all X   16 under SO(3)            (spin 1/2) x 16")
rows = []
for r6 in partitions(6):
    for r4 in partitions(4, (3, 1)):
        w6, w4 = planes(r6), planes(r4)
        a, b = sum(w6) % 2, sum(w4) % 2
        c16 = spin_content(half_spinor(w6, w4, 0))
        c16b = spin_content(half_spinor(w6, w4, 1))
        tot = tensor_with_spin_half({Fr(k): v for k, v in c16.items()})
        fmt = lambda d: '{' + ', '.join(f"{k}: {v}" for k, v in d.items()) + '}'
        rows.append((r6, r4, a, b, c16, c16b, tot))
        print(f"{'+'.join(map(str, r6)):12s} {'+'.join(map(str, r4)):8s} ({a},{b})  {'yes' if a == b else 'no ':13s}"
              f"  {'0' if (a + b) % 2 == 0 else 'w2(TX)':6s} {'yes' if (a + b) % 2 == 1 else 'only if spin':13s}"
              f"  {fmt(c16):24s} {fmt(tot)}")
print()
# the lemma: flux nonzero <=> the 16 has half-integer spins <=> (spinor) x 16 has integer spins
ok = all(((a + b) % 2 == 1) == all(k.denominator == 2 for k in c16) for (_r6, _r4, a, b, c16, _c, _t) in rows)
ok2 = all(((a + b) % 2 == 0) == all(k.denominator == 1 for k in c16) for (_r6, _r4, a, b, c16, _c, _t) in rows)
print("flux nonzero  <=>  every spin in the 16 is half-integer:", ok)
print("flux zero     <=>  every spin in the 16 is integer:     ", ok2)
triv = [(r6, r4) for (r6, r4, a, b, c16, _c, _t) in rows if set(c16) == {Fr(0)}]
print("structures whose 16 is rotation-invariant (sixteen spin-1/2 fields):", triv, "-> flux", 0)
same = all(c16 == c16b for (_r6, _r4, _a, _b, c16, c16b, _t) in rows)
print("the two half-spin modules have the same SO(3) content in every case (no net chirality from the twist):", same)
