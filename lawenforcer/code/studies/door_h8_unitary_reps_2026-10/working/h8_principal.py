"""Door H8: the minimal-parabolic principal series of SO_0(6,4) (../NOTE.md section 3.4; 16 Oct 2026).

Exact arithmetic: SymPy matrices for the Lie algebra, fractions for weights. Model: so(6,4) in its 10-dimensional
representation, X^T eta + eta X = 0 with eta = diag(1_6, -1_4); coordinates 0..5 span V+ and 6..9 span V-. The torus
planes are (0,1), (2,3), (4,5) for e1, e2, e3 (so(6)) and (6,7), (8,9) for e4, e5 (so(4)). Checks:
  P1  a = span of the four boosts pairing coordinate i with 6+i (i = 0..3) is abelian and lies in p, and is maximal
      abelian in p (real rank 4); the centraliser of a in k is one-dimensional, the rotation of the plane (4,5).
  P2  M = Z_K(a) = SO(2) x F, F = {diag(e1..e4, 1, 1, e1..e4) : e1 e2 e3 e4 = 1} (order 8): each element of F lies in
      K = SO(6) x SO(4) and commutes with a; the sign matrices with product -1 do not lie in K.
  P3  Frobenius reciprocity: the K-types of Ind_P^G(sigma (x) e^nu) are the tau with Hom_M(tau, sigma) != 0, with that
      multiplicity, for every nu. Here sigma = (character of F) (x) (SO(2) charge n). Computed from the weights:
      a K-type's character at (f, theta) is that of the torus element conjugate to it.
      - sigma = eps_i (x) charge 0: (1,2,2) occurs once and is the K-type of smallest C_K; (6,1,1) occurs once,
        Delta C_K = 2 above; the trivial K-type does not occur.
      - the spherical sigma: the trivial K-type occurs (control).
  P4  (S+ - S-) restricted to M vanishes identically, so the Dirac index of every minimal-parabolic principal series
      is zero (S+ - S- times Ind_M^K(sigma) is Ind_M^K(sigma (x) (S+ - S-)|_M) = 0).
"""
import pathlib
import sys
from fractions import Fraction as Fr
from itertools import combinations, product

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import sympy as sp  # noqa: E402

from h8_common import (V, casimir_k, chambers, is_k_dominant, k_weights, kdim, ps_label, sub)  # noqa: E402

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


N = 10
eta = sp.diag(*([1] * 6 + [-1] * 4))


def gen(A, B):
    M = sp.zeros(N, N)
    M[A, B], M[B, A] = 1, -1
    return M * eta


def is_in_so64(X):
    return (X.T * eta + eta * X) == sp.zeros(N, N)


def comm(X, Y):
    return X * Y - Y * X


k_basis = [gen(A, B) for A in range(N) for B in range(A + 1, N) if (A < 6) == (B < 6)]
p_basis = [gen(A, B) for A in range(6) for B in range(6, N)]

print("P1  The maximal abelian subspace a of p and its centraliser in k")
a = [gen(i, 6 + i) for i in range(4)]
check(all(is_in_so64(X) for X in a) and all(X in p_basis for X in a), "the four boosts B(i, 6+i) lie in p")
check(all(comm(X, Y) == sp.zeros(N, N) for X, Y in combinations(a, 2)), "they commute: a is abelian, dim 4")
# maximality: the centraliser of a in p is a itself
cs = sp.symbols("c0:24")
Xp = sum((c * B for c, B in zip(cs, p_basis)), sp.zeros(N, N))
eqs = []
for X in a:
    eqs += list(comm(Xp, X))
sol = sp.linsolve(eqs, cs)
dim_zp = len(sp.Matrix(list(sol)[0]).free_symbols)
check(dim_zp == 4, f"the centraliser of a in p has dimension {dim_zp}: a is maximal abelian (real rank 4)")
ck = sp.symbols("k0:21")
Xk = sum((c * B for c, B in zip(ck, k_basis)), sp.zeros(N, N))
eqs = []
for X in a:
    eqs += list(comm(Xk, X))
solk = list(sp.linsolve(eqs, ck))[0]
dim_zk = len(sp.Matrix(solk).free_symbols)
gen45 = gen(4, 5)
check(dim_zk == 1 and all(comm(gen45, X) == sp.zeros(N, N) for X in a),
      f"the centraliser of a in k has dimension {dim_zk}, spanned by the rotation of the plane (4,5) (the e3 plane)")

print("\nP2  M = Z_K(a) = SO(2) x F")
F = []
for eps in product((1, -1), repeat=4):
    D = sp.diag(*(list(eps) + [1, 1] + list(eps)))
    inK = (D[:6, :6].det() == 1) and (D[6:, 6:].det() == 1) and (D.T * eta * D == eta)
    commutes = all(D * X * D.inv() == X for X in a)
    if eps[0] * eps[1] * eps[2] * eps[3] == 1:
        F.append(eps)
        check(inK and commutes, f"diag{eps} with product +1 lies in K and commutes with a", quiet=True)
    else:
        check(not inK, f"diag{eps} with product -1 is not in K = SO(6) x SO(4)", quiet=True)
check(len(F) == 8, "F has order 8 (eps_i = +-1 with product +1); its elements lie in K and commute with a; the sign "
      "patterns with product -1 do not lie in K")


def torus_H(eps):
    """Torus parameter (h1, h2, *, h4, h5) of the K-conjugacy class of the F-element eps: k pairs of -1's give rotations
    by pi in k planes of each block. The e3 slot carries the SO(2) angle separately."""
    k = sum(1 for t in eps if t == -1) // 2
    h = [Fr(1, 2) if j < k else Fr(0) for j in range(2)]
    return (h[0], h[1], h[0], h[1])


def char_coeffs(weights, eps):
    """Character of a K-type at (f, theta) as {SO(2) charge n: coefficient}; f = eps, theta the (4,5)-plane angle."""
    h1, h2, h4, h5 = torus_H(eps)
    out = {}
    for w, m in weights.items():
        ph = w[0] * h1 + w[1] * h2 + w[3] * h4 + w[4] * h5           # exp(2 pi i ph)
        val = sp.exp(2 * sp.pi * sp.I * sp.Rational(ph.numerator, ph.denominator))
        n = w[2]
        out[n] = out.get(n, 0) + m * val
    return {n: sp.nsimplify(sp.expand(v)) for n, v in out.items()}


def hom_M(weights, chi_f, n):
    """dim Hom_M(tau, chi_f (x) charge n) = (1/8) sum_f chi_f(f) [z^n-coefficient of the character at f]."""
    tot = 0
    for eps in F:
        tot += chi_f(eps) * char_coeffs(weights, eps).get(Fr(n), 0)
    return sp.nsimplify(sp.Rational(1, 8) * tot)


print("\nP3  Frobenius reciprocity: K-types of the principal series Ind(sigma (x) e^nu), every nu")
small = []
for xs in product([Fr(k, 1) for k in range(0, 4)], repeat=3):
    for ys in product([Fr(k, 1) for k in range(0, 4)], [Fr(k, 1) for k in range(-3, 4)]):
        x = (xs[0], xs[1], xs[2], ys[0], ys[1])
        if is_k_dominant(x) and casimir_k(x) <= 13:
            small.append(x)
# also third so(6) coordinate negative
for xs in product([Fr(k, 1) for k in range(0, 4)], [Fr(k, 1) for k in range(0, 4)], [Fr(k, 1) for k in range(-3, 0)]):
    for ys in product([Fr(k, 1) for k in range(0, 4)], [Fr(k, 1) for k in range(-3, 4)]):
        x = (xs[0], xs[1], xs[2], ys[0], ys[1])
        if is_k_dominant(x) and casimir_k(x) <= 13 and x not in small:
            small.append(x)
small.sort(key=lambda x: (casimir_k(x), ps_label(x)))
eps1 = lambda e: e[0]                                       # noqa: E731  the character eps_1
triv = lambda e: 1                                          # noqa: E731
print("  K-types with C_K <= 13 (integral weights) and their multiplicity in Ind(eps_1 (x) charge 0) and in the")
print("  spherical Ind(1 (x) charge 0):")
rows = []
for x in small:
    w = k_weights(x)
    m1 = hom_M(w, eps1, 0)
    m0 = hom_M(w, triv, 0)
    rows.append((x, m1, m0))
    print(f"     {ps_label(x):12s} C_K = {casimir_k(x)!s:>3}  dim {kdim(x)!s:>3}   in Ind(eps_1): {m1}   in Ind(1): {m0}")
lowest = [r for r in rows if r[1] != 0]
check(lowest and lowest[0][0] == V(0, 0, 0, 1, 0) and lowest[0][1] == 1,
      "in Ind(eps_1 (x) charge 0) the K-type of smallest C_K is (1,2,2), with multiplicity one")
check(any(r[0] == V(1, 0, 0, 0, 0) and r[1] == 1 for r in rows) and
      casimir_k(V(1, 0, 0, 0, 0)) - casimir_k(V(0, 0, 0, 1, 0)) == 2,
      "(6,1,1) also occurs once, Delta C_K = 2 above (1,2,2): no ladder gap")
check(next(r for r in rows if r[0] == V(0, 0, 0, 0, 0))[1] == 0, "the trivial K-type does not occur in Ind(eps_1)")
check(next(r for r in rows if r[0] == V(0, 0, 0, 0, 0))[2] == 1, "control: the spherical principal series contains "
      "the trivial K-type once")
for i in range(4):
    chi = lambda e, i=i: e[i]                               # noqa: E731
    check(hom_M(k_weights(V(0, 0, 0, 1, 0)), chi, 0) == 1, f"(1,2,2) contains eps_{i + 1} (x) charge 0 once",
          quiet=True)
print("  [ok] (1,2,2) restricted to M contains each eps_i (x) charge 0 exactly once (i = 1..4)")

print("\nP4  (S+ - S-) restricted to M")
C0 = chambers()[0]
posn0 = list(C0["posn"])
SmS = {}
for r in range(13):
    for A in combinations(range(12), r):
        w = C0["rho_n"]
        for k in A:
            w = sub(w, posn0[k])
        SmS[w] = SmS.get(w, 0) + (1 if r % 2 == 0 else -1)
SmS = {k: v for k, v in SmS.items() if v}
zero = all(all(v == 0 for v in char_coeffs(SmS, eps).values()) for eps in F)
check(zero, "the character of S+ - S- vanishes at every (f, theta) in M, coefficient by coefficient in e^{i theta}")
print("  So the Dirac index of every minimal-parabolic principal series is zero, as the Clifford argument says.")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
