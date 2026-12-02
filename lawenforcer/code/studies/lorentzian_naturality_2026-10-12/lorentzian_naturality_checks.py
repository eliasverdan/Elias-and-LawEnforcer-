"""Exact checks for "What can a Lorentzian metric generate?" (12 Oct 2026; NOTE.md beside this file).

The claims: a connection built naturally from a Lorentzian metric, with structure algebra of compact type (it admits a
positive-definite invariant inner product: compact semisimple plus abelian, u(1) included), is trivial on Minkowski,
de Sitter and anti-de Sitter space, flat on FRW, and has zero field strength at linear order around Minkowski. In
Euclidean signature the compact so(4) is reached: the self-dual spin connection, which on S^4 is the BPST instanton.

"Gauge" for an internal algebra means a principal-bundle connection; diffeomorphisms are called diffeomorphisms.
Conventions: Lorentzian eta = diag(1,-1,...,-1); Euclidean delta = 1. Lie algebra elements are matrices acting on vectors;
on covectors X acts as -X^T.

Exact (SymPy rationals) for every identity; ranks of large integer systems are computed modulo the prime 2^31 - 1, which
bounds the rank over Q from below, so a nullity found this way is an upper bound; K5a pairs it with an exact lower
bound (explicit equivariant maps, checked exactly). Checks marked "consistency" only confirm an identity used in a proof.
Each check prints PASS or FAIL.
"""
import itertools
import sys

import numpy as np
import sympy as sp

RES = []
P = 2_147_483_647


def report(name, ok, detail=""):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def gens(n, lorentzian=True):
    """basis of so(eta) for eta = diag(1,-1,...) (lorentzian) or so(n) (euclidean)."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = sp.zeros(n)
            if lorentzian and i == 0:
                m[0, j] = 1
                m[j, 0] = 1          # boost
            else:
                m[i, j] = -1
                m[j, i] = 1          # rotation
            out.append(m)
    eta = sp.diag(*([1] + [-1] * (n - 1))) if lorentzian else sp.eye(n)
    assert all(X.T * eta + eta * X == sp.zeros(n) for X in out)
    return out, eta


def ad_matrices(basis):
    B = sp.Matrix.hstack(*[sp.Matrix(list(Y)) for Y in basis])
    zs = sp.symbols(f"z0:{len(basis)}")
    mats = []
    for X in basis:
        cols = []
        for Y in basis:
            Z = X * Y - Y * X
            sol = sp.linsolve((B, sp.Matrix(list(Z))), zs)
            cols.append(sp.Matrix(list(sol)[0]))
        mats.append(sp.Matrix.hstack(*cols))
    return mats


def invariant_forms(basis):
    m = len(basis)
    cs = sp.symbols(f"q0:{m * (m + 1) // 2}")
    Bm = sp.zeros(m)
    k = 0
    for i in range(m):
        for j in range(i, m):
            Bm[i, j] = Bm[j, i] = cs[k]
            k += 1
    eqs = []
    for A in ad_matrices(basis):
        eqs += list(A.T * Bm + Bm * A)
    sol = list(sp.linsolve(eqs, cs))[0]
    Bg = Bm.subs(dict(zip(cs, sol)))
    return Bg, sorted(Bg.free_symbols, key=str)


def inertia(M):
    ev = np.linalg.eigvalsh(np.array(M, dtype=float))
    return int((ev > 1e-12).sum()), int((ev < -1e-12).sum())


# ---------------------------------------------------------------- K1: no Lorentz algebra inside a compact one
ok_dims, ok_indef, ok_euc = True, True, True
dims = {}
for n in (3, 4, 5, 6):
    L, _ = gens(n, True)
    Bg, pars = invariant_forms(L)
    dims[n] = len(pars)
    if n == 4:
        # two parameters: every nonzero invariant form is indefinite on span{rotation, boost in one plane}
        J = [i for i, X in enumerate(L) if X[0, 1] == 0 and X[2, 3] != 0][0]       # rotation in the 2-3 plane
        K = [i for i, X in enumerate(L) if X[0, 1] != 0][0]                         # boost along 1
        sub = Bg.extract([J, K], [J, K])
        ok_indef &= sp.expand(sub.det() + pars[0] ** 2 + pars[1] ** 2) == 0
        d2 = sp.factor(sub.det())
    else:
        G1 = Bg.subs(pars[0], 1)
        p_, q_ = inertia(G1)
        ok_indef &= p_ > 0 and q_ > 0
    E, _ = gens(n, False)
    BE, parsE = invariant_forms(E)
    if len(parsE) == 1:
        p_, q_ = inertia(BE.subs(parsE[0], 1))
        ok_euc &= (p_ == len(E) or q_ == len(E))
    else:   # so(4): two parameters; the trace form is one of them and is definite
        tr_form = sp.Matrix(len(E), len(E), lambda i, j: (E[i] * E[j]).trace())
        ok_euc &= inertia(tr_form) == (0, len(E))
ok_dims = dims == {3: 1, 4: 2, 5: 1, 6: 1}
report("K1a the invariant symmetric forms on so(1,n-1) have dimension 1, 2, 1, 1 for n = 3, 4, 5, 6 [exact]", ok_dims,
       f"{dims}")
report("K1b every nonzero invariant form on so(1,n-1) is indefinite (n = 4: det on a rotation-boost plane is "
       "-(p^2+q^2)); so no nonzero homomorphism so(1,n-1) -> compact-type algebra exists [exact; inertia numerical]",
       ok_indef, f"n=4 det {d2}")
report("K1c control: so(n) (Euclidean) carries a nondegenerate definite invariant form, n = 3..6 [exact; inertia "
       "numerical]", ok_euc)

# ---------------------------------------------------------------- K2: Euclidean contrast, the self-dual projection
E4, delta = gens(4, False)
eps = sp.LeviCivita


def star(F, metric):
    gi = metric.inv()
    Fu = gi * F * gi
    return sp.Matrix(4, 4, lambda a, b: sum(sp.Rational(1, 2) * eps(a, b, c, d) * Fu[c, d]
                                             for c in range(4) for d in range(4)))


Pplus = lambda F: (F + star(F, delta)) / 2
hom_ok = all(sp.simplify(Pplus(X * Y - Y * X) - (Pplus(X) * Pplus(Y) - Pplus(Y) * Pplus(X))) == sp.zeros(4)
             for X, Y in itertools.combinations(E4, 2))
img_rank = sp.Matrix.hstack(*[sp.Matrix(list(Pplus(X))) for X in E4]).rank()
report("K2a Euclidean: the self-dual projection P_+ : so(4) -> so(4) is a Lie homomorphism with 3-dimensional image "
       "su(2)_+ [exact]", hom_ok and img_rank == 3)
eta4 = sp.diag(1, -1, -1, -1)
ok = True
for i, j in itertools.combinations(range(4), 2):
    F = sp.zeros(4)
    F[i, j], F[j, i] = 1, -1
    ok &= star(star(F, eta4), eta4) == -F and star(star(F, delta), delta) == F
report("K2b ** = +1 on Euclidean two-forms and -1 on Lorentzian ones: the self-dual split is real only in Euclidean "
       "signature [exact]", ok)
# curvature operator of a constant-curvature space is a multiple of the identity on Lambda^2; its self-dual part is
# P_+ itself, nonzero and self-dual: on S^4 the self-dual spin connection has curvature (BPST instanton)
basis2 = []
for i, j in itertools.combinations(range(4), 2):
    F = sp.zeros(4)
    F[i, j], F[j, i] = 1, -1
    basis2.append(F)
Pm = sp.Matrix.hstack(*[sp.Matrix(list(Pplus(F))) for F in basis2])
selfdual = all(star(Pplus(F), delta) == Pplus(F) for F in basis2)
report("K2c consistency: P_+ is a rank-3 self-dual projector on Lambda^2, so for constant curvature (curvature operator "
       "a multiple of 1) the self-dual curvature is a nonzero self-dual multiple of P_+ [exact]", Pm.rank() == 3 and selfdual)

# ---------------------------------------------------------------- K3: no invariant covector (Wang's Lambda on m is zero)
ok = True
for n in (3, 4, 5, 6):
    L, _ = gens(n, True)
    M = sp.Matrix.vstack(*[-X.T for X in L])
    ok &= M.nullspace() == []
    Mv = sp.Matrix.vstack(*L)
    ok &= Mv.nullspace() == []
report("K3a SO_0(1,n-1) fixes no nonzero vector or covector, n = 3..6 (Wang's map vanishes on m = R^{1,n-1}) "
       "[exact]", ok)


def two_form_invariants(Xs, n):
    basis = []
    for i, j in itertools.combinations(range(n), 2):
        F = sp.zeros(n)
        F[i, j], F[j, i] = 1, -1
        basis.append(F)
    cols = []
    rows = []
    for X in Xs:
        M = sp.Matrix.hstack(*[sp.Matrix([(-(X.T * F + F * X))[a, b] for a, b in itertools.combinations(range(n), 2)])
                               for F in basis])
        rows.append(M)
    return sp.Matrix.vstack(*rows).nullspace()


ok = True
for n in (3, 4, 5, 6):
    L, _ = gens(n, True)
    ok &= two_form_invariants(L, n) == []
report("K3b SO_0(1,n-1) fixes no nonzero two-form, n = 3..6 (no centre), so a K-invariant curvature vanishes [exact]", ok)

# ---------------------------------------------------------------- K4: FRW
L4, _ = gens(4, True)
rots = [X for X in L4 if X[0, 1] == 0 and X[0, 2] == 0 and X[0, 3] == 0]
fixed = sp.Matrix.vstack(*[-X.T for X in rots]).nullspace()
ok_fix = len(fixed) == 1 and fixed[0][1:, 0] == sp.zeros(3, 1)
F_ok = two_form_invariants(rots, 4) == []
report("K4 FRW: the isotropy SO(3) fixes exactly the covector dt and no nonzero two-form, so an SO(3)-invariant "
       "curvature vanishes [exact]", ok_fix and F_ok)

# ---------------------------------------------------------------- K5: linear order around Minkowski


def sym_rep(X, deg):
    """matrix of X acting on Sym^deg(V*) (V* covectors, X acts as -X^T), in the monomial basis."""
    n = X.shape[0]
    Xc = -X.T
    mons = list(itertools.combinations_with_replacement(range(n), deg))
    idx = {m: i for i, m in enumerate(mons)}
    M = np.zeros((len(mons), len(mons)), dtype=np.int64)
    for c, mon in enumerate(mons):
        # X acts as a derivation on the monomial e_{i1}...e_{id}
        for pos in range(deg):
            i = mon[pos]
            for r in range(n):
                coef = int(Xc[r, i])
                if coef:
                    new = tuple(sorted(mon[:pos] + (r,) + mon[pos + 1:]))
                    M[idx[new], c] += coef
    return M, mons


def rank_mod_p(A):
    A = np.array(A, dtype=np.int64) % P
    r = 0
    rows, cols = A.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] % P:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), P - 2, P)
        A[r] = (A[r] * inv) % P
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % P
        r += 1
        if r == rows:
            break
    return r


def equivariant_dim(d, n=4):
    """upper bound (rank mod p) for the dim of SO_0(1,n-1)-equivariant linear maps Sym^2(V*) (x) Sym^d(V*) -> V*."""
    Ln, _ = gens(n, True)
    blocks = []
    for X in Ln:
        Sh, _ = sym_rep(X, 2)
        Sk, _ = sym_rep(X, d) if d > 0 else (np.zeros((1, 1), dtype=np.int64), None)
        Sin = np.kron(Sh, np.eye(Sk.shape[0], dtype=np.int64)) + np.kron(np.eye(Sh.shape[0], dtype=np.int64), Sk)
        Sout = np.array(-X.T, dtype=np.int64)
        nin, nout = Sin.shape[0], n
        # T (nout x nin) with T Sin - Sout T = 0, vec(T) column-major: (Sin^T kron I) - (I kron Sout)
        blocks.append(np.kron(Sin.T, np.eye(nout, dtype=np.int64)) - np.kron(np.eye(nin, dtype=np.int64), Sout))
    big = np.vstack(blocks)
    return big.shape[1] - rank_mod_p(big)


eq_dims = {d: equivariant_dim(d) for d in range(4)}


def ansatz_lower_bound(n, d):
    """exact lower bound: the parity-even ansatz maps of degree d are equivariant and independent."""
    eta_ = sp.diag(*([1] + [-1] * (n - 1)))
    ei = eta_.inv()
    kv_ = sp.Matrix(sp.symbols(f"q0:{n}"))
    Hs = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"H{min(i, j)}{max(i, j)}"))
    k2 = (kv_.T * ei * kv_)[0]
    tr_ = (ei * Hs).trace()
    hk_ = Hs * ei * kv_
    khk_ = (kv_.T * ei * Hs * ei * kv_)[0]
    if d == 1:
        maps = [kv_ * tr_, hk_]
    elif d == 3:
        maps = [k2 * kv_ * tr_, kv_ * khk_, k2 * hk_]
    else:
        return 0
    Ln, _ = gens(n, True)
    ok_eq = True
    for X in Ln:
        dH = -(X.T * Hs + Hs * X)
        dk = -X.T * kv_
        for T in maps:
            var = sp.zeros(n, 1)
            for i in range(n):
                for j in range(i, n):
                    var += sp.diff(T, Hs[i, j]) * dH[i, j]
            for i in range(n):
                var += sp.diff(T, kv_[i]) * dk[i]
            ok_eq &= sp.expand(var - (-X.T) * T) == sp.zeros(n, 1)
    pts = [({kv_[i]: (i + 2) * (-1) ** i for i in range(n)}, {Hs[i, j]: (i + 3 * j + 1) % 5 - 2 for i in range(n)
                                                              for j in range(i, n)}),
           ({kv_[i]: 1 + i * i for i in range(n)}, {Hs[i, j]: (2 * i + j) % 7 - 3 for i in range(n)
                                                    for j in range(i, n)})]
    rows = []
    for kk_, HH in pts:
        rows.append(sp.Matrix.hstack(*[T.subs(kk_).subs(HH) for T in maps]))
    rank = sp.Matrix.vstack(*rows).rank()
    return len(maps) if ok_eq and rank == len(maps) else -1


lower = {d: ansatz_lower_bound(4, d) for d in range(4)}
report("K5a n = 4: equivariant linear maps (h, k^d) -> covector have dimension exactly 0, 2, 0, 3 for d = 0..3: upper "
       "bound by rank mod p, lower bound by the explicit ansatz c1 k_a tr h + c2 k_a(khk) + c3 (hk)_a (checked "
       "equivariant and independent exactly)",
       eq_dims == {0: 0, 1: 2, 2: 0, 3: 3} and lower == {0: 0, 1: 2, 2: 0, 3: 3}, f"upper {eq_dims}, lower {lower}")
s = sp.Symbol("s")                      # s = k^2
c1, c2, c3 = sp.symbols("c1 c2 c3")     # coefficient polynomials in s, treated as independent symbols
kv = sp.Matrix(sp.symbols("k0:4"))
xi = sp.Matrix(sp.symbols("x0:4"))
etai = eta4.inv()
kk = (kv.T * etai * kv)[0]
h = kv * xi.T + xi * kv.T                # pure gauge h = k.xi
trh = (etai * h).trace()
hk = h * etai * kv
khk = (kv.T * etai * h * etai * kv)[0]
alpha = c1 * kv * trh + c2 * kv * khk + c3 * hk
alpha = alpha.subs(s, kk)
sol = sp.solve([sp.expand(e) for comp in alpha for e in sp.Poly(sp.expand(comp), *xi).coeffs()], [c1, c3], dict=True)
gauge_ok = (len(sol) == 1 and sp.expand(sol[0][c1] + kk * c2) == 0 and sol[0][c3] == 0)
H = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"h{min(i, j)}{max(i, j)}"))
trH = (etai * H).trace()
alphaH = (-kk * c2) * kv * trH + c2 * kv * (kv.T * etai * H * etai * kv)[0]
Flin = sp.Matrix(4, 4, lambda a, b: sp.expand(kv[a] * alphaH[b] - kv[b] * alphaH[a]))
report("K5b diffeomorphism invariance (alpha(k.xi) = 0 for all xi) forces c3 = 0, c1 = -k^2 c2, so "
       "alpha = c2 k_a (khk - k^2 tr h), a multiple of k: the linear field strength k^alpha vanishes [exact]",
       gauge_ok and Flin == sp.zeros(4), f"solution {sol}")
# Euclidean contrast at linear order: the self-dual part of linearised Riemann is generically nonzero
kE = sp.Matrix([1, 2, 0, 0])
hE = sp.zeros(4)
hE[2, 3] = hE[3, 2] = 1
Rlin = lambda a, b, c, d: sp.Rational(1, 2) * (kE[b] * kE[c] * hE[a, d] + kE[a] * kE[d] * hE[b, c]
                                                - kE[a] * kE[c] * hE[b, d] - kE[b] * kE[d] * hE[a, c])
pairs = list(itertools.combinations(range(4), 2))
Rop = sp.Matrix(6, 6, lambda I, J: Rlin(pairs[I][0], pairs[I][1], pairs[J][0], pairs[J][1]))
Sp = sp.Matrix(6, 6, lambda I, J: Pplus(basis2[J])[pairs[I][0], pairs[I][1]])
report("K5c control: in Euclidean signature the self-dual part of the linearised curvature is nonzero for a sample "
       "plane wave, so the compact su(2)_+ connection does carry a linear field strength there [exact]",
       (Sp * Rop * Sp) != sp.zeros(6))

# K5d: n = 3, where a parity-odd covariant exists
dims3 = {d: equivariant_dim(d, 3) for d in range(4)}
eta3 = sp.diag(1, -1, -1)
e3i = eta3.inv()
k3 = sp.Matrix(sp.symbols("p0:3"))
x3 = sp.Matrix(sp.symbols("y0:3"))
d1, d2, d3, d4 = sp.symbols("d1 d2 d3 d4")
kk3 = (k3.T * e3i * k3)[0]


def odd_term(hm, kvec):
    hkv = hm * e3i * kvec
    up = e3i * kvec
    hup = e3i * hkv
    return sp.Matrix([sum(sp.LeviCivita(a, b, c) * up[b] * hup[c] for b in range(3) for c in range(3)) for a in range(3)])


def alpha3(hm):
    tr_ = (e3i * hm).trace()
    hk_ = hm * e3i * k3
    khk_ = (k3.T * e3i * hm * e3i * k3)[0]
    return d1 * k3 * tr_ + d2 * k3 * khk_ + d3 * hk_ + d4 * odd_term(hm, k3)


h3 = k3 * x3.T + x3 * k3.T
eqs3 = [e for comp in alpha3(h3) for e in sp.Poly(sp.expand(comp), *x3).coeffs()]
sol3 = sp.solve(eqs3, [d1, d3, d4], dict=True)
ok3 = len(sol3) == 1 and sol3[0][d3] == 0 and sol3[0][d4] == 0 and sp.expand(sol3[0][d1] + kk3 * d2) == 0
H3 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"g{min(i, j)}{max(i, j)}"))
al = alpha3(H3).subs(sol3[0]) if ok3 else sp.zeros(3, 1)
F3 = sp.Matrix(3, 3, lambda a, b: sp.expand(k3[a] * al[b] - k3[b] * al[a]))
report("K5d n = 3: equivariant dimensions 0, 2, 1, 3 for d = 0..3 (one parity-odd term eps_abc k^b (hk)^c at d = 2); "
       "diffeomorphism invariance kills it and again forces alpha proportional to k, so F_lin = 0 [rank mod p; exact]",
       dims3 == {0: 0, 1: 2, 2: 1, 3: 3} and ok3 and F3 == sp.zeros(3), f"dims {dims3}; solution {sol3}")

print(f"\n{sum(RES)}/{len(RES)} checks passed")
sys.exit(0 if all(RES) else 1)
