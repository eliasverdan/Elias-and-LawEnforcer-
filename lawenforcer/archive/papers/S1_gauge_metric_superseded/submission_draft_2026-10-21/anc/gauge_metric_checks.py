"""Computer checks for "Which metric on the space of metrics? One gauge principle, and what follows from it"
by L. McCurrach: the ancillary file of the paper. Appendix A of the paper lists what each check covers; the check
names below use the paper's numbering.

Self-contained: Python 3.9+, numpy and sympy. Run
    python gauge_metric_checks.py
Every check prints PASS or FAIL, followed by a summary line. The full run takes under half an hour on a desktop
computer.

Conventions. g is a diagonal metric diag(+1 (p times), -1 (q times)) on R^n unless stated otherwise; covectors are
column vectors, <k,l> = k^T g^{-1} l. V = Sym^2(R^n)^* is identified with symmetric n x n matrices h; the basis E_ab
(a <= b) has 1 in positions (a,b) and (b,a), so h = sum_{a<=b} h_ab E_ab. k.x denotes k x^T + x k^T. The DeWitt form
built from a form M on covectors is G^M_lam(h,h') = tr(M h M h') + lam tr(M h) tr(M h'); G_lam = G^{g^{-1}}_lam.

Exactness. "Exact (mod p + witness)" means: the linear system was reduced modulo the prime p = 2^31 - 1, which gives
a lower bound for its rank over Q, and an explicit integer solution (the witness) was checked against every equation in
exact integer arithmetic. Rank_p = N - 1 together with a nonzero exact witness proves that the rational solution space
is spanned by the witness. "Exact" means rational or symbolic arithmetic throughout. "Numerical" means floating point.
Where the equations come from sampled covectors k, the sampled system is part of the full one, so the same bound
applies to the full system; the witness is then also verified symbolically, as a polynomial identity in k. Systems
over the Gaussian integers are reduced modulo a prime p = 1 (mod 4), with i sent to a square root of -1 mod p ("mod p
over Z[i]"). "Exact at random rational points" means an identity evaluated exactly at sample points, which checks but
does not prove it.
"""
import itertools
import math
import random
import sys
import time
from fractions import Fraction

import numpy as np
import sympy as sp

P = 2_147_483_647
RESULTS = []


def report(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


# ---------------------------------------------------------------- linear algebra helpers

def pairs(n):
    return [(a, b) for a in range(n) for b in range(a, n)]


def coords(h, n):
    return [h[a][b] for (a, b) in pairs(n)]


def basis_matrix(n, ab):
    a, b = ab
    E = [[0] * n for _ in range(n)]
    E[a][b] = 1
    E[b][a] = 1
    return E


def sym_prod(k, x):
    n = len(k)
    return [[k[i] * x[j] + x[i] * k[j] for j in range(n)] for i in range(n)]


def matmul(A, B):
    n, m, r = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(m)) for j in range(r)] for i in range(n)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def dewitt_matrix_scaled(M, n, lam_num, lam_den):
    """lam_den * G^M_lam on the basis E_ab, as integers (M an integer matrix on covectors)."""
    P_ = pairs(n)
    E = [basis_matrix(n, ab) for ab in P_]
    ME = [matmul(M, e) for e in E]
    G = [[lam_den * trace(matmul(ME[I], ME[J])) + lam_num * trace(ME[I]) * trace(ME[J]) for J in range(len(P_))]
         for I in range(len(P_))]
    return G


def to_mod(x, p=P):
    """x mod p for an int, a Fraction or a sympy Rational whose denominator is prime to p."""
    if isinstance(x, Fraction):
        num, den = x.numerator, x.denominator
    elif isinstance(x, sp.Rational):
        num, den = int(x.p), int(x.q)
    else:
        num, den = int(x), 1
    assert den % p != 0
    return (num % p) * pow(den % p, p - 2, p) % p


def rank_mod_p(rows, ncols, p=P):
    if not rows:
        return 0
    A = np.array([[to_mod(x, p) for x in r] for r in rows], dtype=np.int64)
    return rank_mod_p_array(A, ncols, p)


def rank_mod_p_array(A, ncols, p=P):
    """Rank over F_p of an integer array whose entries are already reduced mod p."""
    A = A.copy() % p
    m = A.shape[0]
    rank = 0
    for col in range(ncols):
        nz = np.nonzero(A[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), p - 2, p)
        A[rank] = (A[rank] * inv) % p
        below = A[rank + 1:, col].copy()
        idx = np.nonzero(below)[0]
        if len(idx):
            rows_ = rank + 1 + idx
            A[rows_] = (A[rows_] - (below[idx, None] * A[rank]) % p) % p
        rank += 1
        if rank == m:
            break
    return rank


def lcm(a, b):
    from math import gcd
    return a * b // gcd(a, b)


def sphere_point(m, rng, scale=None, centre=None):
    """A rational point on S^{m-1} in R^m (stereographic); near the pole if scale is given."""
    if m == 1:
        return [Fraction(rng.choice([1, -1]))]
    if scale is None:
        u = [Fraction(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(m - 1)]
    else:
        u = [Fraction(rng.randint(-5, 5), scale) for _ in range(m - 1)]
    s = sum(x * x for x in u)
    return [2 * x / (s + 1) for x in u] + [(s - 1) / (s + 1)]


def integer_null(p, q, rng, cap=None):
    """An integer null covector for diag(+1^p, -1^q): k = (x, y) with |x| = |y|."""
    x = sphere_point(p, rng, scale=cap)
    y = sphere_point(q, rng, scale=cap)
    if cap is not None and q == 1:
        y = [Fraction(1)]
    if cap is not None and p == 1:
        x = [Fraction(1)]
    k = x + y
    den = 1
    for c in k:
        den = lcm(den, c.denominator)
    return [int(c * den) for c in k]


def ip(k, l, signs):
    return sum(s * a * b for s, a, b in zip(signs, k, l))


# ---------------------------------------------------------------- the equations of the theorem

def rows_case_a(signs, ks, symmetric):
    """Rows of B(k.e_a, k.e_b) = 0 for k in ks, all a, b; unknowns B_IJ (all I,J or I<=J)."""
    n = len(signs)
    d = len(pairs(n))
    rows = []
    for k in ks:
        cs = []
        for a in range(n):
            e = [0] * n
            e[a] = 1
            cs.append(coords(sym_prod(k, e), n))
        for a in range(n):
            for b in range(n):
                ca, cb = cs[a], cs[b]
                if symmetric:
                    row = []
                    for I in range(d):
                        for J in range(I, d):
                            row.append(ca[I] * cb[J] + (ca[J] * cb[I] if J != I else 0))
                else:
                    row = [ca[I] * cb[J] for I in range(d) for J in range(d)]
                rows.append(row)
    return rows


def witness_vector(Gm, symmetric):
    d = len(Gm)
    if symmetric:
        return [Gm[I][J] for I in range(d) for J in range(I, d)]
    return [Gm[I][J] for I in range(d) for J in range(d)]


def check_rows(rows, w):
    return all(sum(r * x for r, x in zip(row, w)) == 0 for row in rows)


def solution_dim(rows, nunk):
    return nunk - rank_mod_p(rows, nunk)


# ---------------------------------------------------------------- 1. identity (*)

def check_identity():
    for signs in [(1, -1, -1), (1, -1, -1, -1), (1, 1, -1, -1), (1, -1, -1, -1, -1), (1, 1, -1, -1, -1),
                  (1, 1, 1), (1, 1, 1, 1)]:
        n = len(signs)
        lam = sp.Symbol("lam")
        k = sp.symbols(f"k0:{n}")
        x = sp.symbols(f"x0:{n}")
        y = sp.symbols(f"y0:{n}")
        ginv = sp.diag(*signs)
        K, X, Y = sp.Matrix(k), sp.Matrix(x), sp.Matrix(y)
        h1 = K * X.T + X * K.T
        h2 = K * Y.T + Y * K.T
        G = (ginv * h1 * ginv * h2).trace() + lam * (ginv * h1).trace() * (ginv * h2).trace()
        kk = (K.T * ginv * K)[0]
        xy = (X.T * ginv * Y)[0]
        kx = (K.T * ginv * X)[0]
        ky = (K.T * ginv * Y)[0]
        ok = sp.expand(G - (2 * kk * xy + (2 + 4 * lam) * kx * ky)) == 0
        report(f"identity (*) G_lam(k.x,k.y) = 2<k,k><x,y> + (2+4lam)<k,x><k,y>, signature {signs} [exact]", ok)


def check_plane_wave():
    n = 4
    xs = sp.symbols("x0:4")
    k = sp.symbols("k0:4")
    eps = sp.symbols("e0:4")
    phase = sp.exp(sp.I * sum(k[i] * xs[i] for i in range(n)))
    xi = [eps[i] * phase for i in range(n)]
    ok = all(sp.simplify(sp.diff(xi[nu], xs[mu]) + sp.diff(xi[mu], xs[nu])
                         - sp.I * (k[mu] * eps[nu] + k[nu] * eps[mu]) * phase) == 0
             for mu in range(n) for nu in range(n))
    report("plane-wave Lie derivative: L_xi eta = i (k.eps) e^{ik.x} for xi = eps e^{ik.x} [exact]", ok)


# ---------------------------------------------------------------- 2. the lemma

def check_lemma(rng):
    for (p, q) in [(1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (1, 4)]:
        n = p + q
        signs = [1] * p + [-1] * q
        ks = [integer_null(p, q, rng) for _ in range(4 * n * n)]
        if n == 2:
            ks = [[1, 1], [1, -1], [2, 2], [3, -3]]
        unk = pairs(n)
        rows = [[k[a] * k[b] * (1 if a == b else 2) for (a, b) in unk] for k in ks]
        w = [signs[a] if a == b else 0 for (a, b) in unk]
        ok = check_rows(rows, w) and solution_dim(rows, len(unk)) == 1
        report(f"lemma: quadratic forms vanishing on the null cone are multiples of <,>, signature ({p},{q}) "
               f"[exact (mod p + witness)]", ok)
    for (p, q) in [(1, 2), (1, 3), (2, 2), (2, 3)]:
        n = p + q
        signs = [1] * p + [-1] * q
        ks = [integer_null(p, q, rng, cap=400) for _ in range(4 * n * n)]
        unk = pairs(n)
        rows = [[k[a] * k[b] * (1 if a == b else 2) for (a, b) in unk] for k in ks]
        w = [signs[a] if a == b else 0 for (a, b) in unk]
        ok = check_rows(rows, w) and solution_dim(rows, len(unk)) == 1
        report(f"lemma, open cap: null covectors from a small cap suffice, signature ({p},{q}) "
               f"[exact (mod p + witness)]", ok, f"cap: entries of u in [-5,5]/400")
    ks = [[1, 1], [2, 2], [3, 3]]
    rows = [[k[a] * k[b] * (1 if a == b else 2) for (a, b) in pairs(2)] for k in ks]
    report("lemma at n = 2 needs both null lines: one line leaves a 2-dimensional space", solution_dim(rows, 3) == 2)


# ---------------------------------------------------------------- 3. theorem (a)

def check_theorem_a(rng):
    cases = [((1, 2), False), ((1, 3), False), ((2, 2), False), ((1, 4), False), ((2, 3), False),
             ((1, 3), True), ((2, 2), True)]
    for (p, q), symmetric in cases:
        n = p + q
        signs = [1] * p + [-1] * q
        d = len(pairs(n))
        nunk = d * (d + 1) // 2 if symmetric else d * d
        ks = [integer_null(p, q, rng) for _ in range(3 * d + 6)]
        rows = rows_case_a(signs, ks, symmetric)
        G = dewitt_matrix_scaled([[signs[i] if i == j else 0 for j in range(n)] for i in range(n)], n, -1, 2)
        w = witness_vector(G, symmetric)
        ok = check_rows(rows, w) and solution_dim(rows, nunk) == 1
        kind = "symmetric" if symmetric else "arbitrary (not symmetric)"
        report(f"theorem (a): {kind} B vanishing on N_k x N_k for null k is c G_-1/2, signature ({p},{q}), "
               f"{nunk} unknowns [exact (mod p + witness)]", ok)
    for (p, q) in [(1, 3), (2, 2), (1, 4)]:
        n = p + q
        signs = [1] * p + [-1] * q
        d = len(pairs(n))
        ks = [integer_null(p, q, rng, cap=400) for _ in range(3 * d + 6)]
        rows = rows_case_a(signs, ks, False)
        G = dewitt_matrix_scaled([[signs[i] if i == j else 0 for j in range(n)] for i in range(n)], n, -1, 2)
        ok = check_rows(rows, witness_vector(G, False)) and solution_dim(rows, d * d) == 1
        report(f"theorem (a), open cap: arbitrary B, null covectors from a small cap, signature ({p},{q}) "
               f"[exact (mod p + witness)]", ok)
    # n = 2: symmetric solutions span(G_-1/2) (degenerate); an antisymmetric solution appears
    signs = [1, -1]
    ks = [[1, 1], [1, -1], [2, 2], [3, -3], [5, 5], [4, -4]]
    rows_s = rows_case_a(signs, ks, True)
    rows_n = rows_case_a(signs, ks, False)
    G = dewitt_matrix_scaled([[1, 0], [0, -1]], 2, -1, 2)
    Gm = sp.Matrix(G)
    ds, dn = solution_dim(rows_s, 6), solution_dim(rows_n, 9)
    report("n = 2: symmetric solutions are span(G_-1/2), arbitrary B has one more (antisymmetric) solution",
           check_rows(rows_s, witness_vector(G, True)) and ds == 1 and dn == 2, f"dims {ds}, {dn}")
    report("n = 2: G_-1/2 is degenerate (the conformal mode g is in its radical) [exact]",
           Gm.det() == 0 and all(v == 0 for v in Gm * sp.Matrix(coords([[1, 0], [0, -1]], 2))))


# ---------------------------------------------------------------- 4. theorem (b), any M

def check_theorem_b(rng):
    Ms = {
        "Lorentzian n=4": [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]],
        "Euclidean n=4": [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        "split n=4": [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]],
        "non-diagonal n=3": [[2, 1, 0], [1, -3, 1], [0, 1, 1]],
        "non-diagonal n=4": [[1, 2, 0, 1], [2, 0, 1, 0], [0, 1, -2, 1], [1, 0, 1, 3]],
        "Lorentzian n=2": [[1, 0], [0, -1]],
        "Euclidean n=3": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    }
    for name, M in Ms.items():
        n = len(M)
        assert sp.Matrix(M).det() != 0
        d = len(pairs(n))
        qp = pairs(n)
        nunk = d * d + len(qp)
        ks = [[rng.randint(-6, 6) for _ in range(n)] for _ in range(2 * d + 6)]
        rows = []
        for k in ks:
            cs = []
            for a in range(n):
                e = [0] * n
                e[a] = 1
                cs.append(coords(sym_prod(k, e), n))
            for a in range(n):
                for b in range(n):
                    row = [cs[a][I] * cs[b][J] for I in range(d) for J in range(d)]
                    row += [-(k[i] * k[j] * (1 if i == j else 2)) * M[a][b] for (i, j) in qp]
                    rows.append(row)
        G = dewitt_matrix_scaled(M, n, -1, 2)          # 2 G^M_{-1/2}
        w = [G[I][J] for I in range(d) for J in range(d)] + [4 * M[i][j] for (i, j) in qp]   # Phi = 2 c M, c = 2
        ok = check_rows(rows, w) and solution_dim(rows, nunk) == 1
        report(f"theorem (b): B(k.x,k.y) = Phi(k) M(x,y) forces B = c G^M_-1/2 and Phi = 2c M(k,k), M {name}, "
               f"B arbitrary [exact (mod p + witness)]", ok)


# ---------------------------------------------------------------- 5. the conformal sign

def gram(n, signs, lam):
    ginv = np.diag(signs).astype(float)
    E = [np.array(basis_matrix(n, ab), dtype=float) for ab in pairs(n)]
    return np.array([[np.trace(ginv @ A @ ginv @ B) + lam * np.trace(ginv @ A) * np.trace(ginv @ B) for B in E]
                     for A in E])


def inertia(S):
    ev = np.linalg.eigvalsh(S)
    assert np.min(np.abs(ev)) > 1e-9
    return int((ev > 0).sum()), int((ev < 0).sum())


def check_conformal_sign():
    ok_all = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        for lam in [-1.0, -0.5, -1.0 / n - 0.01, -1.0 / n + 0.01, 0.0, 1.0]:
            pq = inertia(gram(n, signs, lam))
            want = (n * (n - 1) // 2, n) if lam < -1.0 / n else (n * (n - 1) // 2 + 1, n - 1)
            ok_all &= pq == want
    report("inertia of G_lam, Lorentzian n = 3..6: (n(n-1)/2, n) below -1/n, (n(n-1)/2+1, n-1) above [numerical]",
           ok_all)
    ok_all = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        S = gram(n, signs, 0.0)
        cg = np.array(coords(np.diag(signs).tolist(), n), dtype=float)
        # basis of V_0 = traceless forms (tr g^-1 h = 0) = G_0-orthogonal complement of g
        u, s, vt = np.linalg.svd((S @ cg)[None, :])
        V0 = vt[1:].T
        pq = inertia(V0.T @ S @ V0)
        ok_all &= pq == (n * (n - 1) // 2, n - 1)
    report("the traceless sector V_0 has inertia (n(n-1)/2, n-1) for every lam: n-1 negative directions, the shifts "
           "[numerical]", ok_all)
    ok_all = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        for a in (1.0, -1.0):
            for lam in [-1.0, -0.5, -0.3, -0.2, 0.0, 0.5]:
                if abs(1 + n * lam) < 1e-9:
                    continue
                pp, qq = inertia(a * gram(n, signs, lam))
                ok_all &= (min(pp, qq) >= n) == (1 + n * lam < 0)
    report("a nondegenerate a G_lam (a = +-1) has a totally null n-plane (Witt index >= n) iff 1 + n lam < 0 "
           "[numerical]", ok_all)
    lam = sp.Rational(-1, 2)
    ok_all = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        ginv = sp.diag(*signs)
        g = ginv
        Gconf = (ginv * g * ginv * g).trace() + lam * (ginv * g).trace() ** 2
        ok_all &= sp.simplify(Gconf - n * (1 - sp.Rational(n, 2))) == 0
        hs = sp.symbols(f"s0:{(n - 1) * n // 2}")
        H = sp.zeros(n, n)
        it = iter(hs)
        for i in range(1, n):
            for j in range(i, n):
                v = next(it)
                H[i, j] = v
                H[j, i] = v
        H = H.subs(H[n - 1, n - 1], -sum(H[i, i] for i in range(1, n - 1)))   # spatial traceless
        Gh = (ginv * H * ginv * H).trace() + lam * (ginv * H).trace() ** 2
        ok_all &= sp.expand(Gh - sum(H[i, j] ** 2 for i in range(n) for j in range(n))) == 0
    report("G_-1/2(g,g) = n(1 - n/2) < 0 and G_-1/2(h,h) = sum h_ij^2 > 0 for spatial traceless h, n = 3..6 [exact]",
           ok_all)
    ok_all = True
    for n in range(3, 7):
        S = gram(n, [1] * n, -0.5)
        pq = inertia(S)
        ev, vec = np.linalg.eigh(S)
        neg = vec[:, ev < 0][:, 0]
        cg = np.array(coords(np.eye(n).tolist(), n), dtype=float)
        ok_all &= pq == (n * (n + 1) // 2 - 1, 1) and abs(abs(neg @ cg) / np.linalg.norm(cg) - 1) < 1e-9
    report("Euclidean base: G_-1/2 has inertia (n(n+1)/2 - 1, 1) and its negative direction is g [numerical]", ok_all)


# ---------------------------------------------------------------- 6. the volume element

def rand_rat(rng, lo=-5, hi=5, den=4):
    return sp.Rational(rng.randint(lo, hi), rng.randint(1, den))


def rand_metric(n, rng, signs):
    while True:
        L = sp.Matrix(n, n, lambda i, j: rand_rat(rng))
        if L.det() != 0:
            return L.T * sp.diag(*signs) * L


def check_volume(rng):
    t, pp = sp.symbols("t p")
    ok1 = ok2 = ok3 = True
    for n in range(3, 7):
        for signs in ([1] + [-1] * (n - 1), [1] * n):
            g = rand_metric(n, rng, signs)
            gi = g.inv()
            h = sp.Matrix(n, n, lambda i, j: 0)
            for i in range(n):
                for j in range(i, n):
                    v = rand_rat(rng)
                    h[i, j] = v
                    h[j, i] = v
            H = gi * h
            D = sp.expand((g + t * h).det())
            D0, D1, D2 = D.subs(t, 0), sp.diff(D, t).subs(t, 0), sp.diff(D, t, 2).subs(t, 0)
            ok1 &= sp.simplify(D1 / D0 - H.trace()) == 0
            ok1 &= sp.simplify(D2 / D0 - (H.trace() ** 2 - (H * H).trace())) == 0
            k = sp.Matrix([rand_rat(rng) for _ in range(n)])
            x = sp.Matrix([rand_rat(rng) for _ in range(n)])
            kd = k * x.T + x * k.T
            lhs = sp.expand((g + t * kd).det())
            kk, kx, xx = (k.T * gi * k)[0], (k.T * gi * x)[0], (x.T * gi * x)[0]
            ok2 &= sp.expand(lhs - g.det() * ((1 + t * kx) ** 2 - t ** 2 * kk * xx)) == 0
            # rank-one shear A_t = 1 + t eps (x) k (eps a vector): A^T g A = g + t k.(g eps) + t^2 g(eps,eps) k (x) k
            eps = sp.Matrix([rand_rat(rng) for _ in range(n)])
            A = sp.eye(n) + t * eps * k.T
            ge = g * eps
            ok3 &= sp.expand(A.T * g * A - (g + t * (k * ge.T + ge * k.T) + t ** 2 * (eps.T * g * eps)[0] * k * k.T)) \
                == sp.zeros(n, n)
            ok3 &= sp.expand(A.det() - (1 + t * (k.T * eps)[0])) == 0
    report("d/dt log det(g+th) = tr H and second derivative (tr H)^2 - tr H^2 at t = 0, so the Hessian of |det|^p is "
           "-p|det|^p G_-p (n = 3..6, Lorentzian and Euclidean) [exact]", ok1)
    report("det(g + t k.x) = det g [(1 + t<k,x>)^2 - t^2 <k,k><x,x>] for random rational g, k, x [exact]", ok2)
    report("rank-one shear: (1+t eps k^T)^T g (1+t eps k^T) = g + t k.(g eps) + t^2 g(eps,eps) k k^T, and its "
           "determinant is 1 + t k(eps) [exact]", ok3)
    f = (1 + t * sp.Symbol("P")) ** (2 * pp)
    second = sp.simplify(sp.diff(f, t, 2).subs(t, 0))
    sols = sp.solve(sp.Eq(sp.factor(second / sp.Symbol("P") ** 2), 0), pp)
    report("|det|^p along a null gauge line is |1+tP|^{2p}; it is affine only for p = 0 and p = 1/2 [exact]",
           sorted(sols) == [0, sp.Rational(1, 2)], f"second derivative {sp.factor(second)}")
    ok = True
    for n in range(3, 6):
        signs = [1] + [-1] * (n - 1)
        g = sp.diag(*signs)
        k = sp.Matrix([1, 1] + [0] * (n - 2))          # null for g^-1 = g
        eps = sp.Matrix([rand_rat(rng) for _ in range(n)])
        A = sp.eye(n) + t * eps * k.T
        ge = g * eps
        straight = sp.expand((g + t * (k * ge.T + ge * k.T)).det())
        orbit = sp.expand((A.T * g * A).det())
        ok &= sp.expand(straight - orbit) == 0 and sp.expand(orbit - g.det() * (1 + t * (k.T * eps)[0]) ** 2) == 0
    report("for null k the straight gauge line and the shear orbit have the same determinant, "
           "det g (1 + t k(eps))^2 [exact]", ok)
    # the gothic map
    ok_inv = True
    for n in range(2, 8):
        signs = [1] + [-1] * (n - 1)
        L = sp.eye(n)
        for _ in range(3 * n):                        # a product of elementary matrices: det L = 1
            i, j = rng.sample(range(n), 2)
            L[i, :] = L[i, :] + rng.choice([-1, 1]) * L[j, :]
        Dm = sp.diag(*[s * rng.choice([1, 16, 81]) for s in signs])
        g = L.T * Dm * L
        vol = sp.sqrt(abs(g.det()))
        Gam = vol * g.inv()
        GG = sp.sqrt(abs(Gam.det())) * Gam.inv()
        ok_inv &= sp.simplify(GG - abs(g.det()) ** sp.Rational(n - 4, 4) * g) == sp.zeros(n, n)
    report("Gamma(g) = vol(g) g^-1 satisfies Gamma(Gamma(g)) = |det g|^{(n-4)/4} g, n = 2..7 [exact]", ok_inv)
    ok = True
    for n in range(3, 6):
        signs = [1] + [-1] * (n - 1)
        Dm = sp.diag(*[s * rng.choice([1, 4, 9]) for s in signs])
        g = Dm
        gi = g.inv()
        h = sp.Matrix(n, n, lambda i, j: 0)
        for i in range(n):
            for j in range(i, n):
                v = rand_rat(rng)
                h[i, j] = v
                h[j, i] = v
        sgn = 1 if g.det() > 0 else -1
        volt = sp.sqrt(sgn * (g + t * h).det())          # |det| near t = 0
        vol0 = sp.sqrt(abs(g.det()))
        dvol = sp.simplify(sp.diff(volt, t).subs(t, 0))
        Gam = vol0 * gi
        ok &= sp.simplify(dvol - sp.Rational(1, 2) * sum(Gam[i, j] * h[i, j] for i in range(n) for j in range(n))) == 0
        Th = h - sp.Rational(1, 2) * g * (gi * h).trace()
        dGam = sp.simplify(sp.diff(volt * (g + t * h).inv(), t).subs(t, 0))
        ok &= sp.simplify(dGam + vol0 * gi * Th * gi) == sp.zeros(n, n)
        grad = vol0 / (2 - n) * g
        Gm = (gi * grad * gi * h).trace() - sp.Rational(1, 2) * (gi * grad).trace() * (gi * h).trace()
        ok &= sp.simplify(Gm - dvol) == 0
    report("dvol_g(h) = (1/2) sum Gamma^{mu nu} h_{mu nu} (Gamma is twice the differential), d Gamma_g(h) = "
           "-vol g^-1 (T_g h) g^-1, and the G_-1/2-gradient of vol is vol/(2-n) g [exact]", ok)
    ok = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        g = sp.diag(*signs)
        gi = g
        hs = sp.symbols(f"a0:{n * n}")
        ks = sp.symbols(f"b0:{n * n}")
        h = sp.Matrix(n, n, lambda i, j: hs[min(i, j) * n + max(i, j)])
        kk = sp.Matrix(n, n, lambda i, j: ks[min(i, j) * n + max(i, j)])

        def T(m):
            return m - sp.Rational(1, 2) * g * (gi * m).trace()
        ok &= sp.expand(T(T(h)) - h - sp.Rational(n - 4, 4) * (gi * h).trace() * g) == sp.zeros(n, n)
        G = lambda a, b: (gi * a * gi * b).trace() - sp.Rational(1, 2) * (gi * a).trace() * (gi * b).trace()
        ok &= sp.expand(G(h, T(kk)) - (gi * h * gi * kk).trace()
                        - sp.Rational(n - 4, 4) * (gi * h).trace() * (gi * kk).trace()) == 0
    report("T_g^2 h - h = (n-4)/4 tr(g^-1 h) g and G_-1/2(h, T_g k) - tr(g^-1 h g^-1 k) = (n-4)/4 tr tr, n = 3..6 "
           "[exact]", ok)


# ---------------------------------------------------------------- 7. the observer splitting (n = 4)

def check_observer():
    results = {}
    for n in (3, 4, 5):
        signs = [1] + [-1] * (n - 1)
        g = sp.diag(*signs)
        P_ = pairs(n)
        d = len(P_)
        E = [sp.Matrix(basis_matrix(n, ab)) for ab in P_]

        def vec(m):
            return sp.Matrix([m[a, b] for (a, b) in P_])

        def mat(v):
            m = sp.zeros(n, n)
            for c, (a, b) in zip(v, P_):
                m[a, b] = c
                m[b, a] = c
            return m
        tau = sp.diag(*([-1] + [1] * (n - 1)))
        R = sp.Matrix.hstack(*[vec(tau * (e - sp.Rational(1, 2) * g * (g * e).trace()) * tau) for e in E])
        Gm = sp.Matrix(d, d, lambda I, J: (g * E[I] * g * E[J]).trace()
                       - sp.Rational(1, 2) * (g * E[I]).trace() * (g * E[J]).trace())
        frob = sp.Matrix(d, d, lambda I, J: sum(E[I][a, b] * E[J][a, b] for a in range(n) for b in range(n)))
        results[n] = (R * R == sp.eye(d), R.T * Gm * R == Gm, Gm * R == frob)
        if n == 4:
            R4, G4 = R, Gm
            Vplus = (R - sp.eye(d)).nullspace()
            Vminus = (R + sp.eye(d)).nullspace()
            shifts_conf = [vec(sp.Matrix(basis_matrix(4, (0, i)))) for i in (1, 2, 3)] + [vec(g)]
            span_ok = sp.Matrix.hstack(*Vminus, *shifts_conf).rank() == 4 and len(Vminus) == 4
            plus_ok = len(Vplus) == 6 and all(mat(v)[0, i] == 0 for v in Vplus for i in (1, 2, 3)) and all(
                mat(v)[0, 0] == sum(mat(v)[i, i] for i in (1, 2, 3)) for v in Vplus)
            # stabiliser of R in so(V, G): X^T G + G X = 0, X R = R X
            Xs = sp.symbols(f"x0:{d * d}")
            X = sp.Matrix(d, d, Xs)
            eqs = list(X.T * G4 + G4 * X) + list(X * R4 - R4 * X)
            sol = sp.linsolve(eqs, Xs)
            free = len(next(iter(sol)).free_symbols)
            # spatial rotations acting on V: delta h = -(J^T h + h J)
            Js = []
            for (i, j) in [(1, 2), (2, 3), (1, 3)]:
                J = sp.zeros(4, 4)
                J[i, j] = 1
                J[j, i] = -1
                Js.append(sp.Matrix.hstack(*[vec(-(J.T * e + e * J)) for e in E]))
            C = sum((Jm * Jm for Jm in Js), sp.zeros(d, d))
            Bp = sp.Matrix.hstack(*Vplus)
            Bm = sp.Matrix.hstack(*Vminus)
            Cp = (Bp.T * Bp).inv() * Bp.T * C * Bp
            Cm = (Bm.T * Bm).inv() * Bm.T * C * Bm
            evp = sorted(sp.Matrix(Cp).eigenvals().items())
            evm = sorted(sp.Matrix(Cm).eigenvals().items())
    ok4 = all(results[4])
    report("n = 4: R_u = tau_u T is an involution, an isometry of G_-1/2, and G_-1/2(h, R_u h) = sum_{mu,nu} h_mu_nu^2 "
           "[exact]", ok4)
    report("n = 3 and n = 5: the same construction fails (not an involution, not an isometry, or not sum h^2) [exact]",
           not all(results[3]) and not all(results[5]), f"n=3 {results[3]}, n=5 {results[5]}")
    report("n = 4: the (-1)-eigenspace of R_u is spanned by the shifts and g; the (+1)-eigenspace is "
           "{h_0i = 0, h_00 = sum_i h_ii} [exact]", span_ok and plus_ok)
    report("n = 4: the stabiliser of R_u in so(V, G_-1/2) has dimension 21 = dim so(6) + dim so(4) [exact]",
           free == 21, f"dimension {free}")
    report("n = 4: spatial rotations act on V_+ as 1 + 5 (Casimir 0 once, -6 five times) and on V_- as 3 + 1 "
           "(Casimir -2 three times, 0 once) [exact]",
           evp == [(-6, 5), (0, 1)] and evm == [(-2, 3), (0, 1)], f"V+ {evp}, V- {evm}")


# ---------------------------------------------------------------- 8. gauge structure

def check_structure():
    ok_id = ok_dim = ok_quot = ok_in = True
    for n in range(3, 7):
        signs = [1] + [-1] * (n - 1)
        g = sp.diag(*signs)
        gi = g
        P_ = pairs(n)
        d = len(P_)
        E = [sp.Matrix(basis_matrix(n, ab)) for ab in P_]
        Gm = sp.Matrix(d, d, lambda I, J: (gi * E[I] * gi * E[J]).trace()
                       - sp.Rational(1, 2) * (gi * E[I]).trace() * (gi * E[J]).trace())
        k = sp.Matrix([1, 1] + [0] * (n - 2))
        xs = sp.symbols(f"x0:{n}")
        hs = sp.symbols(f"h0:{d}")
        X = sp.Matrix(xs)
        H = sp.zeros(n, n)
        for c, (a, b) in zip(hs, P_):
            H[a, b] = c
            H[b, a] = c
        lhs = (gi * (k * X.T + X * k.T) * gi * H).trace() - sp.Rational(1, 2) * (gi * (k * X.T + X * k.T)).trace() \
            * (gi * H).trace()
        TH = H - sp.Rational(1, 2) * g * (gi * H).trace()
        rhs = 2 * ((gi * X).T * TH * (gi * k))[0]
        ok_id &= sp.expand(lhs - rhs) == 0
        Nk = [sp.Matrix([((k * e.T + e * k.T))[a, b] for (a, b) in P_]) for e in sp.eye(n).columnspace()]
        NkM = sp.Matrix.hstack(*Nk)
        perp = (NkM.T * Gm).nullspace()
        ok_dim &= len(perp) == d - n and (NkM.T * Gm * NkM) == sp.zeros(n, n)
        Pm = sp.Matrix.hstack(*perp)
        Q = Pm.T * Gm * Pm
        rank = Q.rank()
        evq = np.linalg.eigvalsh(np.array(Q, dtype=float))
        ok_quot &= rank == n * (n - 3) // 2 and evq.min() > -1e-9
        ev = np.linalg.eigvalsh(np.array(Gm, dtype=float))
        ok_in &= (int((ev > 0).sum()), int((ev < 0).sum())) == (n * (n - 1) // 2, n)
    report("G_-1/2(k.x, h) = 2 x^nu k^mu (T_g h)_mu_nu, so N_k^perp is the harmonic condition, n = 3..6 [exact]", ok_id)
    report("N_k is totally null and N_k^perp has dimension dim V - n, n = 3..6 [exact]", ok_dim)
    report("the form on N_k^perp has rank n(n-3)/2 = 0, 2, 5, 9 [exact] and is positive semidefinite [numerical], "
           "so N_k^perp/N_k is positive definite", ok_quot)
    report("G_-1/2 has inertia (n(n-1)/2, n), n = 3..6 [numerical]", ok_in)


# ---------------------------------------------------------------- 9. Schur reduction over the lapse

def check_schur():
    lam = sp.Symbol("lam")
    s = sp.Symbol("s")
    ks = sp.symbols("k0:6")
    K = sp.Matrix([[ks[0], ks[1], ks[2]], [ks[1], ks[3], ks[4]], [ks[2], ks[4], ks[5]]])
    trk = K.trace()
    Gfull = s ** 2 + (K * K).trace() + lam * (s - trk) ** 2
    smin = sp.solve(sp.diff(Gfull, s), s)[0]
    red = sp.simplify(Gfull.subs(s, smin))
    ok = sp.simplify(red - ((K * K).trace() + lam / (1 + lam) * trk ** 2)) == 0
    report("eliminating h_00 from G_lam (h_0i = 0, eta = diag(1,-1,-1,-1)) leaves tr k^2 + lam/(1+lam) (tr k)^2 "
           "[exact]", ok, f"h_00 = {smin}")
    m = lambda x: x / (1 + x)
    report("lam/(1+lam) sends -1/2 to -1 and -1/4 to -1/3 [exact]",
           m(sp.Rational(-1, 2)) == -1 and m(sp.Rational(-1, 4)) == sp.Rational(-1, 3))
    ok = True
    for lv in [-0.9, -0.5, -0.3, -0.2, 0.0, 1.0]:
        full = inertia(gram(4, [1, -1, -1, -1], lv))
        l3 = lv / (1 + lv)
        S3 = gram(3, [1, 1, 1], l3)
        p3, q3 = inertia(S3)
        ok &= full == (1 + p3, 3 + q3)
    report("inertia is additive: In(G_lam, n=4) = (1,0) [h_00] + (0,3) [shifts] + In(spatial form), lam > -1 "
           "[numerical]", ok)


# ---------------------------------------------------------------- shared exact helpers for sections 10-12

def sp_basis(n):
    return [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]


def sp_eta(n):
    return sp.diag(*([1] + [-1] * (n - 1)))


def sp_dewitt_fit(F, g, n):
    """(a, b) with F(h,h') = a tr(XX') + b trX trX' on the basis E_ab (X = g^-1 h), exactly; None if no such pair."""
    gi = g.inv()
    a, b = sp.symbols("a_fit b_fit")
    E = sp_basis(n)
    eqs = []
    for i in range(len(E)):
        for j in range(i, len(E)):
            X, Y = gi * E[i], gi * E[j]
            eqs.append(sp.nsimplify(F(E[i], E[j])) - a * (X * Y).trace() - b * X.trace() * Y.trace())
    sol = sp.solve(eqs, [a, b], dict=True)
    if len(sol) != 1:
        return None
    s = sol[0]
    if a not in s or b not in s:
        return None
    if any(sp.simplify(e.subs(s)) != 0 for e in eqs):
        return None
    return sp.simplify(s[a]), sp.simplify(s[b])


def boost(n, gam, gb, ax=1):
    L = sp.eye(n)
    L[0, 0] = gam
    L[ax, ax] = gam
    L[0, ax] = gb
    L[ax, 0] = gb
    return L


# ---------------------------------------------------------------- 10. the kinetic symbol (Proposition 4.2)

def check_kinetic():
    n = 4
    g = sp_eta(n)
    gi = g.inv()
    E = sp_basis(n)
    al_inv, be = sp.symbols("alpha_inv beta")

    def parts(k):
        kk = (k.T * gi * k)[0]
        ku = gi * k

        def kh(h):
            return h * ku                      # (kh)_nu = h_{mu nu} k^mu

        def hkk(h):
            return (ku.T * h * ku)[0]

        def Q(h, hp):
            H, Hp = gi * h, gi * hp
            return (-sp.Rational(1, 2) * kk * ((H * Hp).trace() - H.trace() * Hp.trace())
                    + (kh(h).T * gi * kh(hp))[0]
                    - sp.Rational(1, 2) * (H.trace() * hkk(hp) + Hp.trace() * hkk(h)))

        def T(h, hp, ai, b):
            Fh = kh(h) - b * (gi * h).trace() * k
            Fp = kh(hp) - b * (gi * hp).trace() * k
            return Q(h, hp) - ai * (Fh.T * gi * Fp)[0]
        return kk, Q, T

    ks = [sp.Matrix([2, 1, 0, 0]), sp.Matrix([1, 2, 1, 0]), sp.Matrix([3, 1, 1, 1]), sp.Matrix([1, 1, 0, 0])]
    ok = True
    for k in ks:
        kk, Q, T = parts(k)
        for xi in [sp.Matrix([1, 0, 0, 0]), sp.Matrix([0, 1, 2, -1]), sp.Matrix([1, 3, -2, 5])]:
            gx = k * xi.T + xi * k.T
            ok &= all(sp.simplify(Q(h, gx)) == 0 for h in E)
    report("Fierz-Pauli symbol Q_k(h) = -1/2<k,k>(tr H^2 - t^2) + <kh,kh> - t h(k,k) is gauge invariant, "
           "Q_k(h, k.xi) = 0, for timelike, spacelike, generic and null k [exact]", ok)

    a, b = sp.symbols("a b")
    sols_all = None
    for k in ks[:3]:
        kk, Q, T = parts(k)
        eqs = []
        for i in range(len(E)):
            for j in range(i, len(E)):
                X, Y = gi * E[i], gi * E[j]
                eqs.append(sp.expand(T(E[i], E[j], al_inv, be) - kk * (a * (X * Y).trace() + b * X.trace() * Y.trace())))
        sols = sp.solve(eqs, [a, b, al_inv, be], dict=True)
        sols = {(s[a], s[b], s[al_inv], s[be]) for s in sols}
        sols_all = sols if sols_all is None else sols_all & sols
    want = {(sp.Rational(-1, 2), sp.Rational(1, 4), 1, sp.Rational(1, 2))}
    report("T^{alpha,beta}_k = <k,k> x (a tr H^2 + b t^2) for three non-null k only at 1/alpha = 1, beta = 1/2, "
           "with a = -1/2, b = 1/4, i.e. T = -1/2 <k,k> G_{-1/2} [exact, symbolic in alpha, beta]", sols_all == want,
           f"solutions {sols_all}")
    ok = True
    for k in ks:
        ku = gi * k
        for h in E:
            Th = h - sp.Rational(1, 2) * g * (gi * h).trace()
            ok &= sp.simplify(Th * ku - (h * ku - sp.Rational(1, 2) * (gi * h).trace() * k)) == sp.zeros(n, 1)
    report("k^mu (T_g h)_{mu nu} = (kh)_nu - 1/2 t k_nu: the beta = 1/2 condition is N_k^perp [exact]", ok)


# ---------------------------------------------------------------- exact Fraction helpers for sections 11-12

def fz(r, c):
    return [[Fraction(0)] * c for _ in range(r)]


def feye(n):
    m = fz(n, n)
    for i in range(n):
        m[i][i] = Fraction(1)
    return m


def fmul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt] for row in a]


def ftr(a):
    return [list(r) for r in zip(*a)]


def ftrace(a):
    return sum((a[i][i] for i in range(len(a))), Fraction(0))


def fadd(a, b, c=Fraction(1)):
    return [[x + c * y for x, y in zip(r, s)] for r, s in zip(a, b)]


def finv(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, feye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def fdet(a):
    m = [list(r) for r in a]
    n = len(m)
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f:
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return d


def fsym_units(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            e = fz(n, n)
            e[i][j] = e[j][i] = Fraction(1)
            out.append(e)
    return out


def feta(n):
    m = feye(n)
    for i in range(1, n):
        m[i][i] = Fraction(-1)
    return m


def fline(base, H, n):
    """c0, c1, c2 of det(base + t H), exactly (Lagrange interpolation at t = 0..n)."""
    xs = [Fraction(i) for i in range(n + 1)]
    coef = [fdet(fadd(base, H, x)) for x in xs]
    for j in range(1, n + 1):
        for i in range(n, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = [Fraction(0)] * (n + 1)
    for i in range(n, -1, -1):
        new = [Fraction(0)] * (n + 1)
        for d in range(n):
            new[d + 1] += poly[d]
            new[d] -= xs[i] * poly[d]
        new[0] += coef[i]
        poly = new
    return poly[0], poly[1], poly[2]


def fpow_derivs(base, H, n, p):
    """first and second t-derivatives at 0 of |det(base + t H)|^p, for |det base| = 1."""
    c0, c1, c2 = fline(base, H, n)
    assert abs(c0) == 1
    u1, u2 = c1 / c0, c2 / c0
    return p * u1, 2 * (p * u2 + p * (p - 1) / 2 * u1 * u1)


def fhess(base, n, p, H, K):
    return (fpow_derivs(base, fadd(H, K), n, p)[1] - fpow_derivs(base, H, n, p)[1]
            - fpow_derivs(base, K, n, p)[1]) / 2


def fdewitt_fit(F, g, n):
    gi = finv(g)
    rows = []
    U = fsym_units(n)
    for i, h in enumerate(U):
        for k in U[i:]:
            X, Y = fmul(gi, h), fmul(gi, k)
            rows.append((ftrace(fmul(X, Y)), ftrace(X) * ftrace(Y), F(h, k)))
    sol = None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a1, b1, f1 = rows[i]
            a2, b2, f2 = rows[j]
            dt = a1 * b2 - a2 * b1
            if dt != 0:
                sol = ((f1 * b2 - f2 * b1) / dt, (a1 * f2 - a2 * f1) / dt)
                break
        if sol:
            break
    if sol is None or any(t1 * sol[0] + t2 * sol[1] != f for t1, t2, f in rows):
        return None
    return sol


def famat(n):
    vals = [Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(-3, 7), Fraction(1, 4), Fraction(5, 6)]
    m = feye(n)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            m[i][j] = vals[k % len(vals)]
            k += 1
    return m


def fboost(n, gam, gb):
    m = feye(n)
    m[0][0] = m[1][1] = gam
    m[0][1] = m[1][0] = gb
    return m


# ---------------------------------------------------------------- 11. the canonical reduction (Proposition 6.1)

LAMS = [Fraction(x) for x in ['-3', '-2', '-3/2', '-5/4', '-4/5', '-3/4', '-2/3', '-3/5', '-1/2', '-2/5', '-1/3',
                              '-1/4', '-1/5', '-1/6', '-1/8', '0', '1/7', '1/2', '1', '2', '5']]


def check_canonical():
    ok_schur = ok_co = ok_gr = ok_win = True
    for n in range(3, 7):
        d = n - 1
        g = feta(n)
        gi = finv(g)
        U = fsym_units(d)
        coord = fsym_units(n)
        model = lambda c: [[ftrace(fmul(a, b)) + c * ftrace(a) * ftrace(b) for b in U] for a in U]
        adm = [l for l in LAMS if l != Fraction(-1, n) and l != -1]
        ok_schur &= len(adm) >= n + 3
        for L in [feye(n), fboost(n, Fraction(5, 3), Fraction(4, 3))]:
            assert fmul(fmul(ftr(L), g), L) == g
            e = [[L[i][mu] for i in range(n)] for mu in range(n)]
            ef = [[sum(g[i][j] * v[j] for j in range(n)) for i in range(n)] for v in e]
            Fm = [[ef[1 + j][i] for j in range(d)] for i in range(n)]
            Em = [[e[1 + j][i] for j in range(d)] for i in range(n)]
            Nb = [[[ef[0][i] * ef[mu][j] + ef[mu][i] * ef[0][j] for j in range(n)] for i in range(n)] for mu in range(n)]
            Sb = [fmul(fmul(Fm, s), ftr(Fm)) for s in U]
            Wb = [fmul(fmul(Em, s), ftr(Em)) for s in U]
            pair_ = lambda p, h: sum((p[i][j] * h[i][j] for i in range(n) for j in range(n)), Fraction(0))
            fW = [[pair_(p, c) for c in coord] for p in Wb]
            D = [[pair_(Wb[b], Sb[a]) for b in range(len(U))] for a in range(len(U))]
            for lv in adm:
                G = lambda h, k: (ftrace(fmul(fmul(gi, h), fmul(gi, k)))
                                  + lv * ftrace(fmul(gi, h)) * ftrace(fmul(gi, k)))
                B = Nb + Sb
                GB = [[G(a, b) for b in B] for a in B]
                C = [row[:n] for row in GB[:n]]
                Bm = [row[:n] for row in GB[n:]]
                schur = fadd([row[n:] for row in GB[n:]], fmul(fmul(Bm, finv(C)), ftr(Bm)), Fraction(-1))
                ok_schur &= schur == model(lv / (1 + lv))
                Gc = finv([[G(a, b) for b in coord] for a in coord])
                MW = [[sum((fa[x] * Gc[x][y] * fb[y] for x in range(len(coord)) for y in range(len(coord))),
                           Fraction(0)) for fb in fW] for fa in fW]
                ok_co &= schur == fmul(fmul(D, finv(MW)), ftr(D))
                ok_co &= MW == model(-lv / (1 + n * lv))
                hit = schur == model(Fraction(-1))
                ok_gr &= hit == (lv == Fraction(-1, 2))
                if lv == Fraction(-1, 2):
                    ok_gr &= MW == model(Fraction(-1, n - 2))
                ok_win &= (lv / (1 + lv) < Fraction(-1, d)) == (-1 < lv < Fraction(-1, n))
    report("Schur complement of G_lam over N_u (lapse and shifts) = tr ss' + lam/(1+lam) tr s tr s', n = 3..6, "
           "observers at rest and boosted, at >= n+3 values of lam (which proves it for all lam by a degree bound) "
           "[exact]", ok_schur)
    report("the inverse of the co-metric restricted to W_u (pi^{0 mu} = 0) equals that Schur complement, and the "
           "constrained co-metric is tr pp' - lam/(1+n lam) tr p tr p' [exact, same values]", ok_co)
    report("the GR forms K.K - K^2 and pi.pi - pi^2/(n-2) are reached only at lam = -1/2, n = 3..6 [exact]", ok_gr)
    report("the reduced form is indefinite (trace eigenvalue (1+n lam)/(1+lam) < 0) iff -1 < lam < -1/n [exact]",
           ok_win)


# ---------------------------------------------------------------- 12. field variables (Proposition 7.4)

def check_variables():
    ok_inv = ok_fr = ok_lor = ok_den = ok_conn = True
    H = Fraction(1, 2)
    for n in [3, 4, 5]:
        eta = feta(n)
        A = famat(n)
        for e0, g in [(feye(n), eta), (A, fmul(fmul(ftr(A), eta), A))]:
            gi = finv(g)
            # inverse variables
            dpsi = lambda h: [[-x for x in r] for r in fmul(fmul(gi, h), gi)]
            fit = fdewitt_fit(lambda h, k: fhess(gi, n, -H, dpsi(h), dpsi(k)), g, n)
            ok_inv &= fit is not None and fit[1] / fit[0] == H
            # frames, symmetric variation
            e0iT = ftr(finv(e0))
            etai = finv(eta)
            Es = lambda h: [[H * x for x in r] for r in fmul(fmul(etai, e0iT), h)]
            dg = lambda Em: fadd(fmul(fmul(ftr(Em), eta), e0), fmul(fmul(ftr(e0), eta), Em))
            hv = fsym_units(n)[1]
            assert dg(Es(hv)) == hv
            fit = fdewitt_fit(lambda h, k: fhess(e0, n, Fraction(1), Es(h), Es(k)), g, n)
            ok_fr &= fit is not None and fit[1] / fit[0] == -1
            M = fz(n, n)
            M[0][1] = Fraction(1)
            El = lambda h: fadd(Es(h), fmul(fmul(etai, fadd(fmul(M, h), fmul(h, ftr(M)), Fraction(-1))), e0))
            assert dg(El(hv)) == hv
            ok_lor &= fdewitt_fit(lambda h, k: fhess(e0, n, Fraction(1), El(h), El(k)), g, n) is None
            # densitised variables (|det g| = 1)
            for r in [Fraction(-1, 4), Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(3, 2)]:
                if 1 + n * r == 0:
                    continue
                p = 1 / (2 * (1 + n * r))
                dphi = lambda h, r=r: fadd(h, g, r * ftrace(fmul(gi, h)))
                fit = fdewitt_fit(lambda h, k: fhess(g, n, p, dphi(h), dphi(k)), g, n)
                ok_den &= fit is not None and fit[1] / fit[0] == 2 * r + n * r * r - (1 + n * r) / 2
            # invariant connection

            def nab(h, k):
                acc = [[H * x for x in r] for r in fadd(fmul(fmul(h, gi), k), fmul(fmul(k, gi), h))]
                return fhess(g, n, H, h, k) + fpow_derivs(g, acc, n, H)[0]
            fit = fdewitt_fit(nab, g, n)
            ok_conn &= fit == (Fraction(0), Fraction(1, 4))
    report("Hessian of vol in the inverse metric g^{mu nu}, pulled back to V: DeWitt with lam = +1/2, n = 3, 4, 5, "
           "diagonal and non-diagonal g [exact]", ok_inv)
    report("Hessian of vol = |det e| in frame variables with symmetric variation: DeWitt with lam = -1 [exact]", ok_fr)
    report("with a Lorentz part of the frame variation the Hessian leaves the DeWitt family [exact]", ok_lor)
    report("densitised variables |det g|^r g: lam(r) = 2r + n r^2 - (1+nr)/2 at six values of r [exact]", ok_den)
    report("covariant Hessian of vol for the GL-invariant connection (geodesics g e^{tX}) is 1/4 vol tr X tr X', "
           "rank one [exact]", ok_conn)
    # the affinity selector and the self-dual co-metric
    ok_aff = ok_sd = True
    for n in [3, 4, 5]:
        g = feta(n)
        gi = finv(g)
        k = [Fraction(1), Fraction(1)] + [Fraction(0)] * (n - 2)          # null covector
        xi = [Fraction(j + 1, j + 2) for j in range(n)]
        kxi = [[k[i] * xi[j] + xi[i] * k[j] for j in range(n)] for i in range(n)]
        for r in [Fraction(0), Fraction(-1, 4), Fraction(1, 8), Fraction(1, 2), Fraction(n - 4, 2 * n)]:
            if 1 + n * r == 0:
                continue
            p = 1 / (2 * (1 + n * r))
            affine = fpow_derivs(g, kxi, n, p)[1] == 0
            ok_aff &= affine == (r == 0)
        ksh = [sum(gi[i][j] * k[j] for j in range(n)) for i in range(n)]
        zeta = [Fraction(2 * j + 1, j + 3) for j in range(n)]
        kz = [[ksh[i] * zeta[j] + zeta[i] * ksh[j] for j in range(n)] for i in range(n)]
        ok_aff &= fpow_derivs(gi, kz, n, -H)[1] != 0                      # inverse metric: not affine
        coord = fsym_units(n)
        for lv in [Fraction(-1, 2), Fraction(-2, n), Fraction(1, 3), Fraction(-3, 2)]:
            Gm = [[ftrace(fmul(fmul(gi, a_), fmul(gi, b_))) + lv * ftrace(fmul(gi, a_)) * ftrace(fmul(gi, b_))
                   for b_ in coord] for a_ in coord]
            Gc = finv(Gm)
            # co-metric on contravariant tensors p: functionals f_a = p(E_a); compare with tr(g p g p') + c tr(gp)tr(gp')
            c = -lv / (1 + n * lv)
            pa = [fmul(fmul(gi, e), gi) for e in coord]
            fpa = [[sum(P_[i][j] * E_[i][j] for i in range(n) for j in range(n)) for E_ in coord] for P_ in pa]
            for i in range(len(pa)):
                for j in range(len(pa)):
                    val = sum(fpa[i][x] * Gc[x][y] * fpa[j][y] for x in range(len(coord)) for y in range(len(coord)))
                    gp, gq = fmul(g, pa[i]), fmul(g, pa[j])
                    ok_sd &= val == ftrace(fmul(gp, gq)) + c * ftrace(gp) * ftrace(gq)
            ok_sd &= (c == lv) == (lv == Fraction(-2, n) or lv == 0)
    report("the volume is affine along the straight null gauge lines Phi + t k.xi only for r = 0 among densitised "
           "variables (incl. r = (n-4)/(2n), which also gives lam = -1/2 for n != 4), and not along the null gauge "
           "lines of the inverse metric, n = 3, 4, 5 [exact]", ok_aff)
    report("the co-metric of G_lam is tr(gpgp') - lam/(1+n lam) tr(gp)tr(gp'); it has parameter lam (self-dual) "
           "only for lam = 0 or -2/n, n = 3, 4, 5 [exact]", ok_sd)


# ---------------------------------------------------------------- 13. the so(4) factor and the diffeomorphism gauge (Remark 9.1)

def check_so4():
    n = 4
    eta = sp.diag(1, -1, -1, -1)
    etai = eta.inv()
    E = sp_basis(n)

    def G(h, k):
        return sp.expand((etai * h * etai * k).trace() - sp.Rational(1, 2) * (etai * h).trace() * (etai * k).trace())

    def co(h):
        return sp.Matrix([h[a_, b_] for a_, b_ in pairs(n)])
    Vm = [sp.Matrix(basis_matrix(n, (0, i))) for i in range(1, 4)] + [eta]
    Gram = sp.Matrix(4, 4, lambda i, j: G(Vm[i], Vm[j]))
    Gi = Gram.inv()

    def P(h):
        return Gi * sp.Matrix([G(b, h) for b in Vm])

    def odot(k, x):
        return k * x.T + x * k.T

    # V_- is the (-1)-eigenspace of R_u = tau_u T_g at u = e_0, and P is G-orthogonal onto it
    r = sp.diag(-1, 1, 1, 1)
    Rm = sp.Matrix.hstack(*[co(r.T * (b - sp.Rational(1, 2) * eta * (etai * b).trace()) * r) for b in E])
    Vminus = (Rm + sp.eye(10)).nullspace()
    ok_split = sp.Matrix.hstack(*Vminus, *[co(v) for v in Vm]).rank() == 4
    ok_P = all(list(P(b)) == [b[0, 1], b[0, 2], b[0, 3], (etai * b).trace() / 4] for b in E)
    report("V_- = span{shifts, g} is the (-1)-eigenspace of R_u, and P_-(h) = (h_0i ; tr(g^-1 h)/4) [exact]",
           ok_split and ok_P)
    a, b = sp.symbols("a b", real=True)
    D = 1 + a ** 2 + b ** 2
    nh = [2 * a / D, 2 * b / D, (1 - a ** 2 - b ** 2) / D]
    k = sp.Matrix([1] + nh)
    x = sp.Matrix(sp.symbols("x0:4"))
    Sk = P(odot(k, x))
    want = sp.Matrix([x[1] + nh[0] * x[0], x[2] + nh[1] * x[0], x[3] + nh[2] * x[0],
                      (x[0] - nh[0] * x[1] - nh[1] * x[2] - nh[2] * x[3]) / 2])
    Smat = sp.Matrix.hstack(*[P(odot(k, sp.eye(4)[:, j])) for j in range(4)])
    report("for every null k = (1,n): P_-(k.xi) = (xi_i + n_i xi_0 ; (xi_0 - n.xi)/2), an isomorphism N_k -> V_- "
           "(det -1) [exact, symbolic on the light cone]",
           sp.simplify(Sk - want) == sp.zeros(4, 1) and sp.simplify(Smat.det()) == -1)
    J = lambda i, j: sp.Matrix(4, 4, lambda p, q: (-1 if (p, q) == (i, j) else (1 if (p, q) == (j, i) else 0)))
    K = lambda i: sp.Matrix(4, 4, lambda p, q: 1 if (p, q) in [(0, i), (i, 0)] else 0)
    GENS = [J(2, 3), J(3, 1), J(1, 2), K(1), K(2), K(3)]
    Mv = sp.Matrix(10, 4, sp.symbols("m0:40"))
    eqs = []
    for X in GENS:
        rs = sp.Matrix.hstack(*[co(-(X.T * bb + bb * X)) for bb in E])
        eqs += list(rs * Mv - Mv * (-X.T))
    sol = sp.linsolve(eqs, list(Mv))
    report("there is no nonzero Lorentz-equivariant linear map T* -> Sym^2 T* [exact]",
           len(list(sol)[0].free_symbols) == 0)

    def meet_dim(S):
        ls = sp.symbols("c0:6")
        X = sum((l * Y for l, Y in zip(ls, GENS)), sp.zeros(4))
        Y = S * (-X.T) * S.inv()
        return len(list(sp.linsolve(list(Y.T * Gram + Gram * Y), ls))[0].free_symbols)
    Sz = sp.Matrix.hstack(*[P(odot(sp.Matrix([1, 0, 0, 1]), sp.eye(4)[:, j])) for j in range(4)])
    Su = sp.Matrix.hstack(*[P(odot(eta * sp.Matrix([1, 0, 0, 0]), sp.eye(4)[:, j])) for j in range(4)])
    avg = sum((sp.Matrix.hstack(*[P(odot(sp.Matrix([1] + [s * (1 if t == i else 0) for t in range(3)]),
                                          sp.eye(4)[:, j])) for j in range(4)])
               for i in range(3) for s in (1, -1)), sp.zeros(4)) / 6
    report("the Lorentz algebra transported along P_-|N_k meets so(V_-) in dimension 1 (rotations about k); averaged "
           "over light-like directions it becomes the lapse/shift soldering P_-(u.xi), which meets so(V_-) in the "
           "observer's so(3) [exact]", meet_dim(Sz) == 1 and avg == Su and meet_dim(Su) == 3)
    # no nonzero real homomorphism so(1,3) -> so(4): invariant symmetric forms on so(1,3) are all indefinite
    basisM = sp.Matrix.hstack(*[sp.Matrix(list(Y)) for Y in GENS])
    zs = sp.symbols("z0:6")

    def ad(X):
        return sp.Matrix.hstack(*[sp.Matrix(sp.linsolve((basisM, sp.Matrix(list(X * Y - Y * X))), zs).args[0])
                                  for Y in GENS])
    cs = sp.symbols("q0:21")
    B = sp.zeros(6)
    for (i, j), c in zip([(i, j) for i in range(6) for j in range(i, 6)], cs):
        B[i, j] = B[j, i] = c
    inv_eqs = []
    for X in GENS:
        A_ = ad(X)
        inv_eqs += list(A_.T * B + B * A_)
    Bg = B.subs(dict(zip(cs, list(sp.linsolve(inv_eqs, cs))[0])))
    pars = sorted(Bg.free_symbols, key=str)
    d2 = sp.expand(Bg.extract([0, 3], [0, 3]).det())
    report("the invariant symmetric forms on so(1,3) are 2-dimensional and every nonzero one is indefinite "
           "(det on span{J_x,K_x} = -(p^2+q^2)): no nonzero real homomorphism so(1,3) -> so(4) [exact]",
           len(pars) == 2 and sp.expand(d2 + pars[0] ** 2 + pars[1] ** 2) == 0)
    def phi(X):
        Y = Su * (-X.T) * Su.inv()
        return (Y - Gram.inv() * Y.T * Gram) / 2
    br = lambda A_, B_: A_ * B_ - B_ * A_
    rank6 = sp.Matrix.hstack(*[sp.Matrix(list(phi(X))) for X in GENS]).rank() == 6
    hom_rot = all(phi(br(X, Y)) == br(phi(X), phi(Y)) for X, Y in [(GENS[0], GENS[1]), (GENS[1], GENS[2]), (GENS[0], GENS[2])])
    defect_boost = all(phi(br(X, Y)) != br(phi(X), phi(Y)) for X, Y in [(GENS[3], GENS[4]), (GENS[4], GENS[5]), (GENS[3], GENS[5])])
    report("the G-skew part of the lapse/shift transport is a linear bijection so(1,3) -> so(V_-) that preserves the "
           "rotation brackets and fails on every boost-boost bracket (Weyl's unitary trick, not a homomorphism) [exact]",
           rank6 and hom_rot and defect_boost)
    eps = sp.LeviCivita
    ok = True
    for i in range(4):
        for j in range(i + 1, 4):
            F = sp.zeros(4)
            F[i, j], F[j, i] = 1, -1

            def hodge(F):
                Fu = etai * F * etai
                return sp.Matrix(4, 4, lambda m, nn: sum(sp.Rational(1, 2) * eps(m, nn, p, q) * Fu[p, q]
                                                        for p in range(4) for q in range(4)))
            ok &= hodge(hodge(F)) == -F
    report("on Lorentzian two-forms ** = -1, so self-dual and anti-self-dual parts are complex [exact]", ok)


# ---------------------------------------------------------------- 14. the field-space metric in the one-loop measure (Proposition 7.6)

def check_measure():
    ok_end = ok_det = ok_one = ok_pos = True
    for n in range(3, 7):
        g = feta(n)
        gi = finv(g)
        coord = fsym_units(n)
        G = lambda a_, b_, lv: (ftrace(fmul(fmul(gi, a_), fmul(gi, b_)))
                                + lv * ftrace(fmul(gi, a_)) * ftrace(fmul(gi, b_)))
        # matrix of P_T h = (1/n) tr(g^-1 h) g in the coordinate basis (columns = images of basis elements)
        gcoord = [g[i][j] for i in range(n) for j in range(i, n)]
        PT = [[gcoord[r_] * ftrace(fmul(gi, e)) / n for e in coord] for r_ in range(len(coord))]
        GO = [[G(a_, b_, Fraction(-1, 2)) for b_ in coord] for a_ in coord]
        # G_lam^-1 G_{-1/2} is a rational function of lam of degree (1,1) entrywise (Sherman-Morrison), so >= 3 samples prove it
        for lv in [Fraction(-3), Fraction(-2, 3), Fraction(-1, 2), Fraction(-1, 7), Fraction(2, 5), Fraction(4)]:
            if 1 + n * lv == 0:
                continue
            Gl = [[G(a_, b_, lv) for b_ in coord] for a_ in coord]
            M = fmul(finv(Gl), GO)
            r = (1 - Fraction(n, 2)) / (1 + n * lv)
            want = fadd(feye(len(coord)), PT, r - 1)
            ok_end &= M == want
            ok_det &= fdet(M) == r
            ok_one &= (r == 1) == (lv == Fraction(-1, 2))
            ok_pos &= (r > 0) == (lv < Fraction(-1, n))
    report("G_lam^-1 G_{-1/2} = 1 + (r - 1) P_T with r = (1 - n/2)/(1 + n lam), P_T the projector onto the conformal "
           "direction along V_0; n = 3..6, six values of lam (degree (1,1) entrywise, so this proves it) [exact]", ok_end)
    report("det(G_lam^-1 G_{-1/2}) = r; r = 1 iff lam = -1/2; r > 0 iff lam < -1/n [exact]", ok_det and ok_one and ok_pos)


# ================================================================ sections 15-22
# Sections 15-21 use a second random stream and section 22 a third (see main), so that the output of each earlier
# section does not depend on the later ones.

P1 = 2_147_483_629        # a prime = 1 (mod 4): Z[i] -> F_P1 with i -> sqrt(-1) mod P1 is a ring homomorphism
I_MOD = int(sp.sqrt_mod(-1, P1))
SIGS = {"(1,2)": (1, -1, -1), "(1,3)": (1, -1, -1, -1), "(2,2)": (1, 1, -1, -1), "(1,4)": (1, -1, -1, -1, -1),
        "(2,3)": (1, 1, -1, -1, -1), "(3,0)": (1, 1, 1), "(4,0)": (1, 1, 1, 1), "(5,0)": (1, 1, 1, 1, 1)}


def idiag(signs):
    n = len(signs)
    return [[signs[i] if i == j else 0 for j in range(n)] for i in range(n)]


def ip_m(k, l, Minv):
    """<k,l> = k^T Minv l, for a form Minv on covectors."""
    n = len(k)
    return sum(k[i] * Minv[i][j] * l[j] for i in range(n) for j in range(n))


def dewitt(M, h1, h2, lam):
    """G^M_lam(h1, h2) for matrices; exact for int, Fraction or sympy entries."""
    A = matmul(M, h1)
    B = matmul(M, h2)
    return trace(matmul(A, B)) + lam * trace(A) * trace(B)


def dewitt_matrix(M, n, lam):
    E = [basis_matrix(n, ab) for ab in pairs(n)]
    return [[dewitt(M, E[I], E[J], lam) for J in range(len(E))] for I in range(len(E))]


def rand_cov(n, rng, signs=None, lo=-5, hi=5):
    """A random nonzero integer covector; non-null for diag(signs) when signs are given."""
    while True:
        k = [rng.randint(lo, hi) for _ in range(n)]
        if all(c == 0 for c in k):
            continue
        if signs is not None and sum(s * c * c for s, c in zip(signs, k)) == 0:
            continue
        return k


def inertia3(Mnum, tol=1e-9):
    w = np.linalg.eigvalsh(np.array(Mnum, dtype=float))
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


def random_unimodular_sym(n, signs, rng):
    """M = U^T diag(signs) U with U an integer matrix of determinant 1: an integer form with an integer inverse."""
    U = sp.eye(n)
    for _ in range(3 * n):
        i, j = rng.sample(range(n), 2)
        U[i, :] = U[i, :] + rng.randint(-2, 2) * U[j, :]
    assert U.det() == 1
    M = U.T * sp.diag(*signs) * U
    Minv = M.inv()
    return [[int(M[i, j]) for j in range(n)] for i in range(n)], [[int(Minv[i, j]) for j in range(n)] for i in range(n)]


def sym_hmat(n, name="h"):
    hs = sp.symbols(f"{name}0:{n * (n + 1) // 2}")
    h = sp.zeros(n, n)
    for idx, (a, b) in enumerate(pairs(n)):
        h[a, b] = hs[idx]
        h[b, a] = hs[idx]
    return h, hs


# ---------------------------------------------------------------- 15. complex null covectors (Proposition 3.6)

def cayley_orthogonal(n, rng, scale=None):
    """A rational orthogonal matrix (1 - A)(1 + A)^-1, A a random rational skew matrix (small if scale is given)."""
    A = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            v = sp.Rational(rng.randint(-5, 5), scale) if scale else sp.Rational(rng.randint(-6, 6), rng.randint(1, 4))
            A[i, j] = v
            A[j, i] = -v
    return (sp.eye(n) - A) * (sp.eye(n) + A).inv()


def complex_null_euclid(n, rng, scale=None):
    """A Gaussian-integer covector k = r1 + i r2, r1 and r2 orthogonal rows of equal length (rows of a scaled rational
    orthogonal matrix), so <k,k> = 0 for the Euclidean metric. With scale, the rows lie near e_1 and e_2: an open subset
    of the complex null quadric."""
    O = cayley_orthogonal(n, rng, scale)
    k = [O[0, j] + sp.I * O[1, j] for j in range(n)]
    den = sp.ilcm(*[sp.Rational(sp.re(c)).q for c in k] + [sp.Rational(sp.im(c)).q for c in k])
    k = [sp.expand(c * den) for c in k]
    assert sp.expand(sum(c * c for c in k)) == 0
    return k


def to_gauss_int(k):
    return [(int(sp.re(c)), int(sp.im(c))) for c in k]


def gmod(z, p=P1):
    return (z[0] + z[1] * I_MOD) % p


def gmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def rows_complex_planes(ks):
    """Rows B(k.e_a, k.e_b) = 0 for complex covectors k (Gaussian-integer pairs); unknowns B_IJ, all I, J; mod P1."""
    n = len(ks[0])
    E = pairs(n)
    rows = []
    for k in ks:
        cs = []
        for a in range(n):
            c = []
            for (i, j) in E:
                v = (0, 0)
                if j == a:
                    v = (v[0] + k[i][0], v[1] + k[i][1])
                if i == a:
                    v = (v[0] + k[j][0], v[1] + k[j][1])
                c.append(gmod(v))
            cs.append(c)
        for a in range(n):
            ca = np.array(cs[a], dtype=np.int64)
            for b in range(n):
                cb = np.array(cs[b], dtype=np.int64)
                rows.append(((ca[:, None] * cb[None, :]) % P1).reshape(-1))
    return np.array(rows, dtype=np.int64)


def check_complex(rng):
    # the lemma over C: quadratic forms vanishing at complex null covectors of the Euclidean metric
    for n in [3, 4, 5]:
        unk = pairs(n)
        ok = True
        for scale in (None, 400):
            ks = [complex_null_euclid(n, rng, scale) for _ in range(2 * len(unk) + 2)]
            kg = [to_gauss_int(k) for k in ks]
            rows = [[gmod(gmul(k[a], k[b])) * (1 if a == b else 2) % P1 for (a, b) in unk] for k in kg]
            w = [1 if a == b else 0 for (a, b) in unk]
            ok &= all(sp.expand(sum(k[a] * k[b] * (1 if a == b else 2) * w[i] for i, (a, b) in enumerate(unk))) == 0
                      for k in ks)
            ok &= len(unk) - rank_mod_p(rows, len(unk), P1) == 1
        report(f"complex lemma, n = {n}, Euclidean g: complex quadratic forms vanishing at complex null covectors (all of "
               f"them, or only those near a fixed one) are the multiples of <,> [exact (mod p over Z[i] + witness)]", ok)
    # the theorem over C: arbitrary complex bilinear forms with totally null gauge planes for complex null k
    for n in [3, 4, 5]:
        N = n * (n + 1) // 2
        ks = [complex_null_euclid(n, rng) for _ in range(N + 4)]
        dim = N * N - rank_mod_p_array(rows_complex_planes([to_gauss_int(k) for k in ks]), N * N, P1)
        w_ok = True
        for k in ks:
            for a in range(n):
                for b in range(n):
                    ea = [1 if i == a else 0 for i in range(n)]
                    eb = [1 if i == b else 0 for i in range(n)]
                    w_ok &= sp.expand(dewitt(idiag((1,) * n), sym_prod(k, ea), sym_prod(k, eb), sp.Rational(-1, 2))) == 0
        report(f"Proposition 3.6, n = {n}, Euclidean g: arbitrary complex bilinear forms on V_C whose gauge planes "
               f"N_k are totally null for complex null k are the multiples of G_-1/2 [exact (mod p over Z[i] + witness)]",
               dim == 1 and w_ok, f"unknowns {N * N}, solution dim {dim}")
    n, N = 4, 10
    ks = [complex_null_euclid(n, rng, 400) for _ in range(N + 6)]
    dim = N * N - rank_mod_p_array(rows_complex_planes([to_gauss_int(k) for k in ks]), N * N, P1)
    report("Proposition 3.6, n = 4: complex null covectors from a small neighbourhood (Cayley parameters in "
           "[-5,5]/400) suffice [exact (mod p over Z[i])]", dim == 1, f"solution dim {dim}")
    # a non-diagonal complex metric g = U^T U (U Gaussian-integer): null covectors k' = U^T k
    U = sp.Matrix([[1, sp.I, 0, 0], [0, 1, 1 + sp.I, 0], [0, 0, 1, 2], [sp.I, 0, 0, 1]])
    gCinv = (U.T * U).inv()
    ksC = [list(U.T * sp.Matrix(k)) for k in [complex_null_euclid(4, rng) for _ in range(N + 6)]]
    ok = all(sp.simplify((sp.Matrix(k).T * gCinv * sp.Matrix(k))[0]) == 0 for k in ksC)
    dim = N * N - rank_mod_p_array(rows_complex_planes([to_gauss_int(k) for k in ksC]), N * N, P1)
    Minv = [[sp.expand(gCinv[i, j]) for j in range(4)] for i in range(4)]
    for k in ksC[:3]:
        for a in range(4):
            for b in range(4):
                ea = [1 if i == a else 0 for i in range(4)]
                eb = [1 if i == b else 0 for i in range(4)]
                ok &= sp.simplify(dewitt(Minv, sym_prod(k, ea), sym_prod(k, eb), sp.Rational(-1, 2))) == 0
    report("Proposition 3.6, n = 4, a non-diagonal complex metric g = U^T U (U Gaussian-integer): the solutions "
           "are the multiples of G^{g^-1}_-1/2 [exact (mod p over Z[i] + witness)]", ok and dim == 1, f"solution dim {dim}")
    # the Wick rotation: real Lorentzian null covectors become complex Euclidean ones, and G_lam goes to G_lam
    lam = sp.Symbol("lam")
    ok = True
    for n in [3, 4, 5]:
        W = sp.diag(1, *([sp.I] * (n - 1)))
        eta = sp.diag(1, *([-1] * (n - 1)))
        ok &= sp.simplify(W.T * eta * W - sp.eye(n)) == sp.zeros(n, n)
        k = sp.Matrix(sp.symbols(f"k0:{n}"))
        kE = W.T * k                                   # v = W v_E, so k(v) = (W^T k)(v_E)
        ok &= sp.expand((kE.T * kE)[0] - (k.T * eta.inv() * k)[0]) == 0
        hm, _ = sym_hmat(n)
        hE = W.T * hm * W
        G_L = (eta.inv() * hm * eta.inv() * hm).trace() + lam * (eta.inv() * hm).trace() ** 2
        G_E = (hE * hE).trace() + lam * hE.trace() ** 2
        ok &= sp.expand(G_L - G_E) == 0
        xi = sp.Matrix(sp.symbols(f"x0:{n}"))
        ok &= sp.expand(W.T * (k * xi.T + xi * k.T) * W - ((W.T * k) * (W.T * xi).T + (W.T * xi) * (W.T * k).T)) \
            == sp.zeros(n, n)
    report("the Wick rotation W = diag(1,i,...,i) carries eta = diag(1,-1,...,-1) to delta, real null covectors of eta to "
           "complex null covectors of delta, gauge planes to gauge planes and G_lam to G_lam, n = 3, 4, 5; so (P) for eta "
           "and complex (P) for delta are one polynomial identity [symbolic]", ok)


# ---------------------------------------------------------------- 16. the reverse closure (Theorem 4.4)

def gauge_vec(Minv, k, h, lam, n):
    """F^lam_k(h) as a vector, with components G^Minv_lam(k.e^c, h); lam = -1/2 gives the (P) gauge F_k."""
    out = []
    for c in range(n):
        e = [0] * n
        e[c] = 1
        out.append(dewitt(Minv, sym_prod(k, e), h, lam))
    return out


def closure_rows(Minv, ks, lam, per_k=False):
    """Hypotheses (i)-(ii) of Theorem 4.4 as linear equations. Unknowns: G (N x N, arbitrary) and W (n x n,
    arbitrary; one W for each sampled k if per_k). With Q_k := <k,k> G + W(F^lam_k, F^lam_k), the rows are
    Q_k(E_I, k.e_a) = 0 for each sampled k, basis form E_I and unit covector e_a."""
    n = len(Minv)
    E = [basis_matrix(n, ab) for ab in pairs(n)]
    N = len(E)
    nunk = N * N + n * n * (len(ks) if per_k else 1)
    rows = []
    for j, k in enumerate(ks):
        kk = ip_m(k, k, Minv)
        FE = [gauge_vec(Minv, k, EI, lam, n) for EI in E]
        off = N * N + (j * n * n if per_k else 0)
        for a in range(n):
            e = [0] * n
            e[a] = 1
            X = sym_prod(k, e)
            cX = coords(X, n)
            FX = gauge_vec(Minv, k, X, lam, n)
            for I in range(N):
                row = [0] * nunk
                for J in range(N):
                    row[I * N + J] = kk * cX[J]
                for b in range(n):
                    for c in range(n):
                        row[off + b * n + c] = FE[I][b] * FX[c]
                rows.append(row)
    return rows, nunk


def closure_witness(Minv, M, lam, ks=None):
    """(G, W) = (-2 G^Minv_lam, W_k) with W_k = M - (1+2lam)/(2(1+lam)) k k^T/<k,k> (c = -2 in Proposition
    4.6(b)); one W_k per k if ks is given. At lam = -1/2 this is b = 1 in Theorem 4.4."""
    n = len(M)
    Gm = dewitt_matrix(Minv, n, lam)
    N = len(Gm)
    w = [-2 * Gm[I][J] for I in range(N) for J in range(N)]
    beta = (1 + 2 * lam) / (2 * (1 + lam))
    for k in (ks if ks is not None else [None]):
        for b in range(n):
            for c in range(n):
                w.append(M[b][c] - (0 if k is None else beta * k[b] * k[c] / ip_m(k, k, Minv)))
    return w


def sym_closure_identity(Minv):
    """For the witness (G, W) = b(-2 G^Minv_-1/2, M): Q_k := <k,k>G + W(F_k, F_k) equals 4b Q^FP_k as a polynomial
    identity in k and h, and Q^FP_k is gauge invariant (polynomial identity in k, h and xi)."""
    ginv = sp.Matrix(Minv)
    gm = ginv.inv()
    n = ginv.shape[0]
    k = sp.Matrix(sp.symbols(f"k0:{n}"))
    h, hs = sym_hmat(n)
    H = ginv * h
    t = H.trace()
    kk = (k.T * ginv * k)[0]
    kh = h * ginv * k                                  # (kh)_nu = g^{mu rho} k_rho h_{mu nu}
    QFP = -sp.Rational(1, 2) * kk * ((H * H).trace() - t ** 2) + (kh.T * ginv * kh)[0] - t * (k.T * ginv * h * ginv * k)[0]
    Fvec = ginv * (2 * (kh - t * k / 2))               # F_k(h): components G_-1/2(k.e^c, h)
    b = sp.Symbol("b")
    Q = kk * (-2 * b * ((H * H).trace() - sp.Rational(1, 2) * t ** 2)) + b * (Fvec.T * gm * Fvec)[0]
    ok = sp.expand(Q - 4 * b * QFP) == 0
    xi = sp.Matrix(sp.symbols(f"x0:{n}"))
    hp = k * xi.T + xi * k.T
    e = sp.Symbol("e")
    sub = {h[a_, b_]: h[a_, b_] + e * hp[a_, b_] for (a_, b_) in pairs(n)}
    ok &= sp.expand(QFP.xreplace(sub) - QFP) == 0
    return ok


def check_reverse_closure(rng):
    for name in ["(1,2)", "(1,3)", "(2,2)", "(1,4)", "(2,3)", "(3,0)", "(4,0)", "(5,0)"]:
        signs = SIGS[name]
        n = len(signs)
        Minv = idiag(signs)
        ks = [rand_cov(n, rng, signs) for _ in range(2 * n + 4)]
        rows, nunk = closure_rows(Minv, ks, Fraction(-1, 2))
        r = rank_mod_p(rows, nunk)
        ok = nunk - r == 1 and check_rows(rows, closure_witness(Minv, idiag(signs), Fraction(-1, 2)))
        report(f"Theorem 4.4, signature {name}: gauge invariance and minimality in the (P) gauge leave the line "
               f"(G, W) = b(-2 G_-1/2, g), with G and W arbitrary (not symmetric, no covariance) [exact (mod p + witness)]",
               ok, f"unknowns {nunk}, rank_p {r}")
    ok = all(sym_closure_identity(idiag(SIGS[name])) for name in ["(1,2)", "(1,3)", "(2,2)", "(4,0)", "(1,4)"])
    report("Theorem 4.4: for the witness, Q_k = <k,k>G + W(F_k,F_k) = 4b Q^FP_k, and Q^FP_k is gauge invariant, "
           "as polynomial identities in k, signatures (1,2), (1,3), (2,2), (4,0), (1,4) [symbolic]", ok)


# ---------------------------------------------------------------- 17. closure in its own gauge (Proposition 4.6)

def check_own_gauge(rng):
    others = [Fraction(-1), Fraction(-3, 4), Fraction(-2, 5), Fraction(-1, 3), Fraction(-1, 4), Fraction(0),
              Fraction(1, 2)]
    for name in ["(1,3)", "(2,2)", "(4,0)", "(1,2)", "(2,3)"]:
        signs = SIGS[name]
        n = len(signs)
        dims = {}
        for lv in others + [Fraction(-1, 2)]:
            ks = [rand_cov(n, rng, signs) for _ in range(2 * n + 4)]
            rows, nunk = closure_rows(idiag(signs), ks, lv)
            dims[str(lv)] = nunk - rank_mod_p(rows, nunk)
        ok = all(d == 0 for l, d in dims.items() if l != "-1/2") and dims["-1/2"] == 1
        report(f"Proposition 4.6(a), signature {name}: with the G_lam-orthogonal gauge and a constant weight W "
               f"the solution space is 0 for seven values lam != -1/2 and 1 at lam = -1/2 [exact (mod p)]", ok,
               f"dims {dims}")
    for name in ["(1,3)", "(4,0)", "(2,2)"]:
        signs = SIGS[name]
        n = len(signs)
        ok = True
        dims = {}
        for lv in [Fraction(-3, 4), Fraction(-1, 3), Fraction(0), Fraction(1, 2), Fraction(-1, 2)]:
            ks = [rand_cov(n, rng, signs) for _ in range(2 * n + 4)]
            rows, nunk = closure_rows(idiag(signs), ks, lv, per_k=True)
            dims[str(lv)] = nunk - rank_mod_p(rows, nunk)
            w = closure_witness(idiag(signs), idiag(signs), lv, ks)
            N = n * (n + 1) // 2
            W0, W1 = w[N * N:N * N + n * n], w[N * N + n * n:N * N + 2 * n * n]
            ok &= dims[str(lv)] == 1 and check_rows(rows, w) and ((W0 == W1) == (lv == Fraction(-1, 2)))
        report(f"Proposition 4.6(b), signature {name}: with a separate weight W_k for each sampled k the solution "
               f"space is one-dimensional for five values of lam, spanned by G_lam with W_k = -(1/2)[g - (1+2lam)/(2(1+lam)) "
               f"k k/<k,k>]; these weights are independent of k only at lam = -1/2 [exact (mod p + witness)]", ok,
               f"dims {dims}")


# ---------------------------------------------------------------- 18. what the reverse closure uses (Remark 4.5)

def lv_gauge_invariant_space(n, nsamp, rng):
    """Symmetric bilinear symbols Q_k = sum_{a<=b} k_a k_b Q^{ab} on V, with no covariance, and Q_k(h, k.xi) = 0 as a
    polynomial identity in k. Returns (rank of the span of sampled FP(g'), upper bound on the dimension, all solve)."""
    E = [basis_matrix(n, ab) for ab in pairs(n)]
    N = len(E)
    mons = pairs(n)
    unk = [(m, I, J) for m in range(len(mons)) for I in range(N) for J in range(I, N)]
    uidx = {u: i for i, u in enumerate(unk)}
    cub = sorted(set(tuple(sorted(c)) for c in itertools.product(range(n), repeat=3)))
    cidx = {c: i for i, c in enumerate(cub)}
    rows = []
    for I in range(N):
        for c in range(n):
            eq = [dict() for _ in cub]
            for d in range(n):
                kd = [1 if i == d else 0 for i in range(n)]
                ec = [1 if i == c else 0 for i in range(n)]
                cX = coords(sym_prod(kd, ec), n)
                for m, (a, b) in enumerate(mons):
                    mon = tuple(sorted((a, b, d)))
                    for J in range(N):
                        if cX[J] == 0:
                            continue
                        key = uidx[(m, min(I, J), max(I, J))]
                        eq[cidx[mon]][key] = eq[cidx[mon]].get(key, 0) + cX[J]
            for dct in eq:
                if dct:
                    row = [0] * len(unk)
                    for j, v in dct.items():
                        row[j] = v
                    rows.append(row)
    up = len(unk) - rank_mod_p(rows, len(unk))
    kq = sp.symbols(f"q0:{n}")
    K = sp.Matrix(kq)
    hm, hsym = sym_hmat(n, "y")
    vecs = []
    while len(vecs) < nsamp:
        gp = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
        gp = [[gp[i][j] + gp[j][i] + (rng.choice([7, -7]) if i == j else 0) for j in range(n)] for i in range(n)]
        gpm = sp.Matrix(gp)
        if gpm.det() == 0:
            continue
        gi = gpm.inv()
        H = gi * hm
        t = H.trace()
        kh = hm * gi * K
        QFP = (-sp.Rational(1, 2) * (K.T * gi * K)[0] * ((H * H).trace() - t ** 2) + (kh.T * gi * kh)[0]
               - t * (K.T * gi * hm * gi * K)[0])
        poly = sp.Poly(sp.expand(QFP), *kq, *hsym)
        v = [0] * len(unk)
        for (m, I, J), j in uidx.items():
            a, b = mons[m]
            expk = [0] * n
            expk[a] += 1
            expk[b] += 1
            exph = [0] * N
            exph[I] += 1
            exph[J] += 1
            c = sp.Rational(poly.coeff_monomial(tuple(expk) + tuple(exph)))
            if I != J:
                c = c / 2
            v[j] = Fraction(int(c.p), int(c.q))
        vecs.append(v)
    return rank_mod_p(vecs, len(unk)), up, all(check_rows(rows, v) for v in vecs)


def check_reverse_remarks(rng):
    # the metric-free form: an arbitrary nondegenerate integer M (non-diagonal) in place of g
    ok = True
    for n, signs in [(3, (1, -1, -1)), (4, (1, -1, -1, -1)), (4, (1, 1, -1, -1)), (4, (1, 1, 1, 1))]:
        M, Minv = random_unimodular_sym(n, list(signs), rng)          # M on vectors, Minv on covectors
        ks = [k for k in (rand_cov(n, rng) for _ in range(2 * n + 4)) if ip_m(k, k, Minv) != 0]
        rows, nunk = closure_rows(Minv, ks, Fraction(-1, 2))
        ok &= nunk - rank_mod_p(rows, nunk) == 1 and check_rows(rows, closure_witness(Minv, M, Fraction(-1, 2)))
        ok &= sym_closure_identity(Minv)
    report("Remark 4.5, metric-free form: with g replaced by a non-diagonal integer M of inertia (1,2), (1,3), "
           "(2,2) or (4,0), the solutions are b(-2 G^M_-1/2, M) and Q_k = 4b Q^FP_k[M] [exact (mod p + witness); "
           "symbolic]", ok)
    low, up, all_solve = lv_gauge_invariant_space(3, 12, rng)
    report("Remark 4.5, n = 3: without covariance or minimality, the gauge-invariant symbols quadratic in k form "
           "a one-dimensional space, FP(g') being proportional to FP(g) for every g' [exact (mod p + witnesses)]",
           all_solve and low == 1 and up == 1, f"dimension between {low} and {up}")
    low, up, all_solve = lv_gauge_invariant_space(4, 12, rng)
    report("Remark 4.5, n = 4: without covariance or minimality, the gauge-invariant symbols quadratic in k form "
           "a ten-dimensional space, spanned by the FP(g') of other metrics g' [exact (mod p + witnesses)]",
           all_solve and low == 10 and up == 10, f"dimension between {low} and {up}")
    a1, a2, a3, a4 = sp.symbols("a1:5")
    ok = True
    for signs in [(1, -1, -1, -1), (1, -1, -1), (1, 1, 1, 1), (1, -1, -1, -1, -1)]:
        n = len(signs)
        ginv = sp.diag(*signs)
        K = sp.Matrix(sp.symbols(f"k0:{n}"))
        X = sp.Matrix(sp.symbols(f"x0:{n}"))
        hm, hs = sym_hmat(n)
        hp = K * X.T + X * K.T

        def Qb(h1, h2):
            H1, H2 = ginv * h1, ginv * h2
            kk = (K.T * ginv * K)[0]
            kh1, kh2 = h1 * ginv * K, h2 * ginv * K
            return (a1 * kk * (H1 * H2).trace() + a2 * kk * H1.trace() * H2.trace() + a3 * (kh1.T * ginv * kh2)[0]
                    + a4 * (H1.trace() * (K.T * ginv * h2 * ginv * K)[0] + H2.trace() * (K.T * ginv * h1 * ginv * K)[0]) / 2)
        eqs = sp.Poly(sp.expand(Qb(hm, hp)), *K, *X, *hs).coeffs()
        sol = sp.solve(eqs, [a2, a3, a4], dict=True)
        ok &= (len(sol) == 1 and sp.simplify(sol[0][a2] + a1) == 0 and sp.simplify(sol[0][a3] + 2 * a1) == 0
               and sp.simplify(sol[0][a4] - 2 * a1) == 0)
    report("Remark 4.5: within the Lorentz-covariant four-term family, gauge invariance alone gives the "
           "Fierz-Pauli ratios (1, -1, -2, 2), signatures (1,3), (1,2), (4,0), (1,4) [symbolic; classical]", ok)


# ---------------------------------------------------------------- 19. beyond the principal symbol (Remark 4.7)

def einstein_linearisation_check(n, background, rng, npts=3):
    """On an Einstein background g0 (R_ab = kappa g0_ab, Lambda = (n-2)kappa/2), compare
        d/de [G_ab + Lambda g_ab](g0 + e h)|_0  with  1/2 (Delta_L h)_ab + nabla_(a V_b) - kappa h_ab
                                                  - 1/2 g0_ab (nabla.nabla.h - nabla^2 tr h - kappa tr h),
    V = div h - 1/2 d tr h. The left side is computed from Christoffel symbols, the right side from covariant
    derivatives; the two are compared exactly at random rational points."""
    xs = sp.symbols(f"x0:{n}")
    if background == "sphere":
        conf = 4 / (1 + sum(x * x for x in xs)) ** 2
        kappa = sp.Integer(n - 1)
    else:                                                     # hyperbolic space, Poincare half-space, unit radius
        conf = 1 / xs[-1] ** 2
        kappa = -sp.Integer(n - 1)
    g0 = conf * sp.eye(n)
    g0i = sp.eye(n) / conf
    Lam = (n - 2) * kappa / 2
    h = sp.zeros(n, n)
    for a in range(n):
        for b in range(a, n):
            v = rng.randint(-2, 2) + sum(rng.randint(-2, 2) * x for x in xs)
            h[a, b] = v
            h[b, a] = v
    d = lambda f, i: sp.diff(f, xs[i])
    G0 = [[[sum(g0i[a, e] * (d(g0[e, b], c) + d(g0[e, c], b) - d(g0[b, c], e)) for e in range(n)) / 2
            for c in range(n)] for b in range(n)] for a in range(n)]
    G1 = [[[sum(g0i[a, dd] * (sp.Rational(1, 2) * (d(h[dd, c], b) + d(h[dd, b], c) - d(h[b, c], dd))
                              - sum(h[dd, e] * G0[e][b][c] for e in range(n))) for dd in range(n))
            for c in range(n)] for b in range(n)] for a in range(n)]
    Ric0 = sp.Matrix(n, n, lambda b, dd: sum(d(G0[a][dd][b], a) - d(G0[a][a][b], dd)
                                             + sum(G0[a][a][e] * G0[e][dd][b] - G0[a][dd][e] * G0[e][a][b]
                                                   for e in range(n)) for a in range(n)))
    Ric1 = sp.Matrix(n, n, lambda b, dd: sum(d(G1[a][dd][b], a) - d(G1[a][a][b], dd)
                                             + sum(G0[a][a][e] * G1[e][dd][b] + G1[a][a][e] * G0[e][dd][b]
                                                   - G0[a][dd][e] * G1[e][a][b] - G1[a][dd][e] * G0[e][a][b]
                                                   for e in range(n)) for a in range(n)))
    R0 = sum(g0i[a, b] * Ric0[a, b] for a in range(n) for b in range(n))
    hup = g0i * h * g0i
    R1 = -sum(hup[a, b] * Ric0[a, b] for a in range(n) for b in range(n)) + sum(g0i[a, b] * Ric1[a, b]
                                                                                 for a in range(n) for b in range(n))
    Edir = Ric1 - h * R0 / 2 - g0 * R1 / 2 + Lam * h
    Dh = [[[d(h[a, b], c) - sum(G0[e][c][a] * h[e, b] + G0[e][c][b] * h[a, e] for e in range(n))
            for b in range(n)] for a in range(n)] for c in range(n)]
    DDh = [[[[d(Dh[c][a][b], dd) - sum(G0[e][dd][c] * Dh[e][a][b] + G0[e][dd][a] * Dh[c][e][b]
                                       + G0[e][dd][b] * Dh[c][a][e] for e in range(n))
              for b in range(n)] for a in range(n)] for c in range(n)] for dd in range(n)]
    lap = sp.Matrix(n, n, lambda a, b: sum(g0i[dd, c] * DDh[dd][c][a][b] for dd in range(n) for c in range(n)))
    divh = [sum(g0i[c, a] * Dh[c][a][b] for c in range(n) for a in range(n)) for b in range(n)]
    t = sum(g0i[a, b] * h[a, b] for a in range(n) for b in range(n))
    V = [divh[b] - d(t, b) / 2 for b in range(n)]
    DV = sp.Matrix(n, n, lambda a, b: d(V[b], a) - sum(G0[e][a][b] * V[e] for e in range(n)))
    symV = (DV + DV.T) / 2
    ddh = sum(g0i[dd, a] * g0i[c, b] * DDh[dd][c][a][b] for dd in range(n) for c in range(n) for a in range(n)
              for b in range(n))
    lapt = sum(g0i[dd, c] * (d(d(t, c), dd) - sum(G0[e][dd][c] * d(t, e) for e in range(n)))
               for dd in range(n) for c in range(n))
    Rud = {}
    for a, b, c, dd in itertools.product(range(n), repeat=4):
        Rud[(a, b, c, dd)] = (d(G0[a][dd][b], c) - d(G0[a][c][b], dd)
                              + sum(G0[a][c][e] * G0[e][dd][b] - G0[a][dd][e] * G0[e][c][b] for e in range(n)))
    Rl = lambda a, b, c, dd: sum(g0[a, e] * Rud[(e, b, c, dd)] for e in range(n))
    riem_h = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, dd) * hup[c, dd] for c in range(n) for dd in range(n)))
    ric_h = Ric0 * g0i * h
    DL = -lap - 2 * riem_h + ric_h + ric_h.T
    Eform = DL / 2 + symV - kappa * h - g0 * (ddh - lapt - kappa * t) / 2
    ok = True
    for _ in range(npts):
        pt = {x: sp.Rational(rng.randint(1, 9), rng.randint(2, 7)) for x in xs}
        ok &= all(sp.simplify(v) == 0 for v in (Edir - Eform).subs(pt))
        ok &= all(sp.simplify(v) == 0 for v in (Ric0 - kappa * g0).subs(pt))
    return ok


def check_curved(rng):
    ok = True
    for n, bg in [(3, "sphere"), (3, "hyperbolic"), (4, "hyperbolic"), (4, "sphere")]:
        ok &= einstein_linearisation_check(n, bg, rng)
    report("Remark 4.7: on Einstein backgrounds, d/de[G_ab + Lambda g_ab](g + e h) = 1/2 Delta_L h + nabla_(a V_b) "
           "- kappa h - 1/2 g (div div h - lap tr h - kappa tr h), against a direct Christoffel computation on S^3, H^3, "
           "H^4 and S^4 [exact at random rational points]", ok)
    L, M, kap = sp.symbols("L M kappa")
    # scalar gauge modes h = 2 nabla nabla sigma (-lap sigma = L sigma, Int sigma^2 = 1); transverse ones h = 2 nabla_(a xi_b)
    IG = 4 * (L ** 2 - kap * L - sp.Rational(1, 2) * L ** 2)          # Int G_-1/2(h, h)
    IV2 = (L - 2 * kap) ** 2 * L                                     # Int V^2, V = (2 kappa - L) grad sigma
    S_scalar = sp.Rational(1, 4) * (L - 2 * kap) * IG - IV2 / 2
    S_vector = sp.Rational(1, 4) * (M - kap) * (2 * M - 2 * kap) - (M - kap) ** 2 / 2
    ok = sp.simplify(S_scalar) == 0 and sp.simplify(S_vector) == 0
    dl = sp.Symbol("delta")
    ok &= sp.solve(sp.simplify(sp.Rational(1, 4) * (L - 2 * kap + dl) * IG - IV2 / 2), dl) == [0]
    report("Remark 4.7: 1/4 G_-1/2(h, (Delta_L - 2 kappa) h) - 1/2 V^2 vanishes on scalar and transverse gauge "
           "modes of an Einstein space, and -2 kappa is the only zeroth-order coefficient for which it does [symbolic]", ok)
    ok = True
    for n in [3, 4, 5, 6]:
        H, _ = sym_hmat(n)
        g = sp.eye(n)
        Rl = lambda a, b, c, dd: kap / (n - 1) * (g[a, c] * g[b, dd] - g[a, dd] * g[b, c])
        riem_h = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, dd) * H[c, dd] for c in range(n) for dd in range(n)))
        Cend = -2 * riem_h + 2 * kap * H                        # Delta_L + nabla^2 on a maximally symmetric space
        E = Cend - 2 * kap * H
        ok &= sp.simplify(E - 2 * kap / (n - 1) * (H - g * H.trace())) == sp.zeros(n, n)
        G_hE = (H * E).trace() - sp.Rational(1, 2) * H.trace() * E.trace()
        ok &= sp.expand(G_hE - 2 * kap / (n - 1) * ((H * H).trace() + sp.Rational(n - 3, 2) * H.trace() ** 2)) == 0
    report("Remark 4.7: on a maximally symmetric background Delta_L - 2 kappa = -nabla^2 + E with "
           "E = (2 kappa/(n-1))(1 - g tr), and G_-1/2(h, E h) = (2 kappa/(n-1)) G_{(n-3)/2}(h, h), n = 3..6 [symbolic]", ok)
    ok = True
    eps_ = sp.Symbol("epsilon")
    for n in [3, 4, 5, 6]:
        H, _ = sym_hmat(n)
        Rl = lambda a, b, c, dd: kap / (n - 1) * ((1 if a == c else 0) * (1 if b == dd else 0)
                                                  - (1 if a == dd else 0) * (1 if b == c else 0))
        riem_q = sum(Rl(a, c, b, dd) * H[a, b] * H[c, dd] for a, b, c, dd in itertools.product(range(n), repeat=4))
        B = (H * H).trace() - sp.Rational(1, 2) * H.trace() ** 2 + eps_ * riem_q
        x = eps_ * kap / (n - 1)
        ok &= sp.expand(B - ((1 - x) * (H * H).trace() + (-sp.Rational(1, 2) + x) * H.trace() ** 2)) == 0
        ok &= sp.solve(sp.Eq((-sp.Rational(1, 2) + x) / (1 - x), sp.Rational(-1, 2)), eps_) == [0]
    report("Remark 4.7: at a point of a maximally symmetric space, G_-1/2 + e R_acbd h^ab h^cd is the DeWitt form "
           "with parameter (-1/2 + x)/(1 - x), x = e kappa/(n-1), so (P) forces e = 0, n = 3..6 [symbolic]", ok)


# ---------------------------------------------------------------- 20. the gauge plane of a general covector and the window
# (Proposition 6.1(v), Theorem 6.3, Corollary 6.4, Remark 6.5)

def kernel_basis(k):
    """An integer basis of the vectors v with k(v) = 0."""
    out = []
    for v in sp.Matrix([list(k)]).nullspace():
        den = sp.ilcm(*[sp.Rational(x).q for x in v])
        out.append([int(x * den) for x in v])
    return out


def schur_over_gauge_plane(g, k, lam):
    """The Schur complement of G_lam over N_k, as an N x N matrix on the basis E_ab (it vanishes on N_k)."""
    n = len(g)
    ginv = sp.Matrix(g).inv()
    E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
    N = len(E)
    Gm = sp.Matrix(N, N, lambda I, J: (ginv * E[I] * ginv * E[J]).trace()
                   + lam * (ginv * E[I]).trace() * (ginv * E[J]).trace())
    K = sp.Matrix(list(k))
    cols = []
    for a in range(n):
        e = sp.zeros(n, 1)
        e[a] = 1
        X = K * e.T + e * K.T
        cols.append([X[a_, b_] for (a_, b_) in pairs(n)])
    Pm = sp.Matrix(cols).T                           # N x n: coordinates of k.e_a
    blk = Pm.T * Gm * Pm                             # G_lam on N_k
    return Gm - Gm * Pm * blk.inv() * Pm.T * Gm, Gm, Pm, blk


def restriction_form(g, k, lam_red):
    """The DeWitt form with parameter lam_red on Sym^2(ker k)^*, pulled back to V by h -> h|ker k."""
    n = len(g)
    Vm = sp.Matrix(kernel_basis(k)).T                # n x (n-1)
    gami = (Vm.T * sp.Matrix(g) * Vm).inv()
    E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
    S = [Vm.T * e * Vm for e in E]
    N = len(E)
    return sp.Matrix(N, N, lambda I, J: (gami * S[I] * gami * S[J]).trace()
                     + lam_red * (gami * S[I]).trace() * (gami * S[J]).trace())


def qfp_matrix(g, k):
    """The Fierz-Pauli symbol Q_k (bilinear) on the basis E_ab, and <k,k>."""
    n = len(g)
    ginv = sp.Matrix(g).inv()
    K = sp.Matrix(list(k))
    E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
    N = len(E)
    kk = (K.T * ginv * K)[0]

    def Q(h1, h2):
        H1, H2 = ginv * h1, ginv * h2
        kh1, kh2 = h1 * ginv * K, h2 * ginv * K
        return (-sp.Rational(1, 2) * kk * ((H1 * H2).trace() - H1.trace() * H2.trace()) + (kh1.T * ginv * kh2)[0]
                - (H1.trace() * (K.T * ginv * h2 * ginv * K)[0] + H2.trace() * (K.T * ginv * h1 * ginv * K)[0]) / 2)
    return sp.Matrix(N, N, lambda I, J: Q(E[I], E[J])), kk


def lms_rule_flat(n, alpha, rng):
    """Flat Euclidean space, one real wave covector k. S2 = -1/2 Q^FP (the Euclidean Einstein-Hilbert symbol), G_alpha,
    and the gauge-breaking form K with K(h,h) = |G_alpha(k.e_c, h)|^2. The rule: the saddle is stable iff every
    eigenvalue of L = G^-1 (S2 + K) on the physical (K-null) eigenvectors has positive real part. Also returns whether
    the pure-gauge block G_alpha|N_k is positive."""
    lam = alpha / 2
    k = np.array([rng.uniform(0.3, 1.0) for _ in range(n)])
    E = [np.array(basis_matrix(n, ab), dtype=float) for ab in pairs(n)]
    N = len(E)

    def G(h1, h2):
        return np.trace(h1 @ h2) + lam * np.trace(h1) * np.trace(h2)

    def QFP(h1, h2):
        return (-0.5 * (k @ k) * (np.trace(h1 @ h2) - np.trace(h1) * np.trace(h2)) + (h1 @ k) @ (h2 @ k)
                - 0.5 * (np.trace(h1) * (k @ h2 @ k) + np.trace(h2) * (k @ h1 @ k)))
    Gm = np.array([[G(E[I], E[J]) for J in range(N)] for I in range(N)])
    S2 = np.array([[-0.5 * QFP(E[I], E[J]) for J in range(N)] for I in range(N)])
    Pm = np.array([[(np.outer(k, e) + np.outer(e, k))[a, b] for (a, b) in pairs(n)] for e in np.eye(n)]).T
    F = Pm.T @ Gm
    Kform = F.T @ F
    gauge_pos = bool(np.all(np.linalg.eigvalsh(Pm.T @ Gm @ Pm) > 1e-9))
    w, Vv = np.linalg.eig(np.linalg.solve(Gm, S2 + Kform))
    stable = True
    for i in range(N):
        v = Vv[:, i]
        s2 = np.conj(v) @ S2 @ v
        kf = np.conj(v) @ Kform @ v
        if abs(kf) < 1e-9 * max(1.0, abs(s2)) and w[i].real <= 1e-9:
            stable = False
    return stable, gauge_pos


def check_canonical_general():
    """Proposition 6.1(v): the reduction over the gauge plane of a non-null covector k, any signature, with
    gamma = g|ker k in a basis of ker k that need not be orthonormal."""
    cases = [("(1,3)", (3, 1, 1, 0)), ("(1,3)", (1, 2, 1, 1)), ("(4,0)", (1, -1, 2, 1)), ("(3,0)", (1, 2, 0)),
             ("(2,2)", (2, 1, 1, 1)), ("(2,2)", (1, 1, 2, 1)), ("(1,4)", (1, 2, 0, 1, 1)), ("(2,3)", (1, 2, 1, 0, 1))]
    ok_schur = ok_co = ok_gr = ok_win = True
    for name, k in cases:
        signs = SIGS[name]
        n = len(signs)
        d = n - 1
        gmat = [[Fraction(signs[i]) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
        gi = finv(gmat)
        kf = [Fraction(c) for c in k]
        kk = sum(gi[i][j] * kf[i] * kf[j] for i in range(n) for j in range(n))
        assert kk != 0
        ksharp = [sum(gi[i][j] * kf[j] for j in range(n)) for i in range(n)]
        evec = [ksharp] + [[Fraction(c) for c in v] for v in kernel_basis(k)]          # e_0 = k^sharp, e_1.. in ker k
        fco = finv(ftr(evec))                                                       # rows: the dual covectors f^mu
        gam = [[sum(evec[a][i] * gmat[i][j] * evec[b][j] for i in range(n) for j in range(n)) for b in range(1, n)]
               for a in range(1, n)]
        gami = finv(gam)
        U = fsym_units(d)
        coord = fsym_units(n)
        R_model = lambda c: [[ftrace(fmul(fmul(gami, a), fmul(gami, b))) + c * ftrace(fmul(gami, a)) * ftrace(fmul(gami, b))
                              for b in U] for a in U]
        P_model = lambda c: [[ftrace(fmul(fmul(gam, a), fmul(gam, b))) + c * ftrace(fmul(gam, a)) * ftrace(fmul(gam, b))
                              for b in U] for a in U]
        Nb = [[[kf[i] * fco[mu][j] + fco[mu][i] * kf[j] for j in range(n)] for i in range(n)] for mu in range(n)]
        Fm = [[fco[1 + a][i] for a in range(d)] for i in range(n)]                   # columns f^1..f^d
        Em = [[evec[1 + a][i] for a in range(d)] for i in range(n)]                  # columns e_1..e_d
        Sb = [fmul(fmul(Fm, s), ftr(Fm)) for s in U]                                 # forms with Sb(s)|ker k = s
        Wb = [fmul(fmul(Em, s), ftr(Em)) for s in U]                                 # momenta in W_k = Sym^2(ker k)
        pair_ = lambda p, h: sum((p[i][j] * h[i][j] for i in range(n) for j in range(n)), Fraction(0))
        fW = [[pair_(p, c) for c in coord] for p in Wb]
        D = [[pair_(Wb[b], Sb[a]) for b in range(len(U))] for a in range(len(U))]
        definite = all(x > 0 for x in np.linalg.eigvalsh(np.array(gam, dtype=float))) or \
            all(x < 0 for x in np.linalg.eigvalsh(np.array(gam, dtype=float)))
        adm = [l for l in LAMS if l != Fraction(-1, n) and l != -1][::2]
        if Fraction(-1, 2) not in adm:
            adm.append(Fraction(-1, 2))
        ok_schur &= len(adm) >= n + 3
        for lv in adm:
            G = lambda h, k_: (ftrace(fmul(fmul(gi, h), fmul(gi, k_))) + lv * ftrace(fmul(gi, h)) * ftrace(fmul(gi, k_)))
            B = Nb + Sb
            GB = [[G(a, b) for b in B] for a in B]
            C = [row[:n] for row in GB[:n]]
            Bm = [row[:n] for row in GB[n:]]
            schur = fadd([row[n:] for row in GB[n:]], fmul(fmul(Bm, finv(C)), ftr(Bm)), Fraction(-1))
            ok_schur &= schur == R_model(lv / (1 + lv))
            Gc = finv([[G(a, b) for b in coord] for a in coord])
            MW = [[sum((fa[x] * Gc[x][y] * fb[y] for x in range(len(coord)) for y in range(len(coord))), Fraction(0))
                   for fb in fW] for fa in fW]
            ok_co &= schur == fmul(fmul(D, finv(MW)), ftr(D)) and MW == P_model(-lv / (1 + n * lv))
            ok_gr &= (schur == R_model(Fraction(-1))) == (lv == Fraction(-1, 2))
            if definite:
                pq = inertia3(np.array(schur, dtype=float))
                ok_win &= (pq[0] > 0 and pq[1] > 0) == (-1 < lv < Fraction(-1, n))
    report("Proposition 6.1(v): over the gauge plane N_k of a non-null k, the Schur complement of G_lam is "
           "tr(gam^-1 s gam^-1 s') + lam/(1+lam) tr tr with gam = g|ker k, for timelike and spacelike k in (1,3), (1,4), "
           "k in (2,2), (2,3), (3,0), (4,0), at >= n+3 values of lam [exact]", ok_schur)
    report("Proposition 6.1(v): the inverse of the co-metric restricted to W_k = {p : p(k,.) = 0} equals that "
           "Schur complement, and the constrained co-metric is tr(gam p gam p') - lam/(1+n lam) tr tr [exact]", ok_co)
    report("Proposition 6.1(v): the ADM form (parameter -1) is reached only at lam = -1/2; when gam is "
           "definite the reduced form is indefinite exactly for -1 < lam < -1/n [exact; numerical inertia]",
           ok_gr and ok_win)


def check_window(rng):
    lam = sp.Symbol("lam")
    ok = True
    cases = [("(3,0)", (1, 2, 0)), ("(4,0)", (1, -1, 2, 1)), ("(5,0)", (2, 0, 1, -1, 1)), ("(1,3)", (3, 1, 1, 0)),
             ("(1,3)", (1, 2, 1, 1)), ("(1,4)", (3, 1, 0, 1, 1)), ("(2,2)", (2, 1, 1, 1)), ("(1,2)", (2, 1, 0)),
             ("(2,3)", (1, 2, 1, 0, 1))]
    for name, k in cases:
        g = idiag(SIGS[name])
        S = schur_over_gauge_plane(g, k, lam)[0]
        ok &= sp.simplify(S - restriction_form(g, k, lam / (1 + lam))) == sp.zeros(*S.shape)
    report("Theorem 6.3(b): the Schur complement of G_lam over N_k is the DeWitt form with parameter lam/(1+lam) "
           "on Sym^2(ker k)^*, for k Euclidean in n = 3, 4, 5, timelike and spacelike in (1,3), and in (1,4), (2,2), (1,2), "
           "(2,3) [symbolic in lam]", ok)
    ok = True
    for name, k in [("(4,0)", (1, -1, 2, 1)), ("(1,3)", (3, 1, 1, 0)), ("(5,0)", (2, 0, 1, -1, 1)),
                    ("(3,0)", (1, 2, 0)), ("(2,2)", (2, 1, 1, 1)), ("(1,3)", (1, 2, 1, 1))]:
        g = idiag(SIGS[name])
        Qm, kk = qfp_matrix(g, k)
        ok &= sp.simplify(Qm + sp.Rational(1, 2) * kk * restriction_form(g, k, -1)) == sp.zeros(*Qm.shape)
    report("Theorem 6.3(c): Q_k(h,h') = -1/2 <k,k> [tr(gam^-1 s gam^-1 s') - tr tr], s = h|ker k: the Fierz-Pauli "
           "symbol on V/N_k is the ADM form, six (signature, k) pairs [exact]", ok)
    ok = True
    for n in [3, 4, 5, 6]:
        m = n - 1
        mu = lam / (1 + lam)
        rho = (2 - n) * (1 + lam) / (1 + n * lam)
        ok &= sp.simplify((1 - m) / (1 + mu * m) - rho) == 0
        ok &= sp.solve_univariate_inequality(rho > 0, lam, relational=False) == sp.Interval.open(-1, sp.Rational(-1, n))
        ok &= sp.solve(sp.Eq(rho, 1), lam) == [sp.Rational(-1, 2)]
    report("Theorem 6.3(d)-(e): the trace-to-traceless ratio of the pencil is rho = (2-n)(1+lam)/(1+n lam); rho > 0 "
           "exactly on (-1, -1/n) and rho = 1 exactly at lam = -1/2, n = 3..6 [symbolic]", ok)
    ok = True
    for name, k in [("(4,0)", (1, -1, 2, 1)), ("(1,3)", (3, 1, 1, 0)), ("(5,0)", (2, 0, 1, -1, 1))]:
        n = len(SIGS[name])
        g = idiag(SIGS[name])
        Qm, kk = qfp_matrix(g, k)
        for lv in [sp.Rational(-3, 4), sp.Rational(-1, 2), sp.Rational(-2, 5), sp.Rational(-3, 2), sp.Rational(1, 3)]:
            S, Gm, Pm, blk = schur_over_gauge_plane(g, k, lv)
            B = sp.Matrix.hstack(*(Pm.T * Gm).nullspace())          # the G_lam-orthogonal slice, dimension N - n
            ev = (B.T * S * B).inv() * (B.T * Qm * B)
            rho = (2 - n) * (1 + lv) / (1 + n * lv)
            want = {}
            for val, mult in [(sp.simplify(-kk / 2), n * (n - 1) // 2 - 1), (sp.simplify(-kk / 2 * rho), 1)]:
                want[val] = want.get(val, 0) + mult
            ok &= {sp.simplify(a): b for a, b in ev.eigenvals().items()} == want
    report("Theorem 6.3(d): on the G_lam-orthogonal slice the generalized eigenvalues of (Q_k, G_lam) are -<k,k>/2 "
           "(multiplicity n(n-1)/2 - 1) and -<k,k> rho/2, signatures (4,0), (1,3), (5,0), five values of lam [exact]", ok)
    al, dd = sp.symbols("alpha d")
    hm, hs = sym_hmat(4)
    dl = lambda i, j: 1 if i == j else 0
    Gal = sum(sp.Rational(1, 2) * (dl(a, c) * dl(b, e) + dl(a, e) * dl(b, c) + al * dl(a, b) * dl(c, e)) * hm[a, b] * hm[c, e]
              for a in range(4) for b in range(4) for c in range(4) for e in range(4))
    ok = sp.expand(Gal - ((hm * hm).trace() + lam * hm.trace() ** 2).subs(lam, al / 2)) == 0
    ok &= sp.simplify(-2 * al / (2 + dd * al) / 2 - (-lam / (1 + dd * lam)).subs(lam, al / 2)) == 0
    kv, xv, yv = sp.Matrix(sp.symbols("k0:4")), sp.Matrix(sp.symbols("x0:4")), sp.Matrix(sp.symbols("y0:4"))
    X1, Y1 = kv * xv.T + xv * kv.T, kv * yv.T + yv * kv.T
    Glam = (X1 * Y1).trace() + (al / 2) * X1.trace() * Y1.trace()
    ok &= sp.expand(Glam - 2 * ((kv.T * kv)[0] * (xv.T * yv)[0] + (1 + al) * (kv.T * xv)[0] * (kv.T * yv)[0])) == 0
    report("Theorem 6.3(a), conventions of Liu-Marolf-Santos: their 1/2(gg + gg + alpha gg) is G_lam at alpha = 2 lam; "
           "their inverse parameter -2alpha/(2+d alpha) is twice the co-metric coefficient -lam/(1+n lam); the symbol of "
           "their gauge operator, |k|^2 xi + (1+alpha) k <k,xi>, is 1/2 G_lam(k.xi, k.) [symbolic]", ok)
    ok = True
    rows = []
    for n in [3, 4, 5]:
        k = [1] + [0] * (n - 1)
        for lv in [sp.Rational(-3, 2), sp.Rational(-11, 10), sp.Rational(-9, 10), sp.Rational(-1, 2),
                   sp.Rational(-1, n) - sp.Rational(1, 100), sp.Rational(-1, n) + sp.Rational(1, 100), sp.Rational(1, 3)]:
            S, Gm, Pm, blk = schur_over_gauge_plane(idiag((1,) * n), k, lv)
            tot, ib = inertia3(Gm), inertia3(blk)
            Ered = [sp.Matrix(basis_matrix(n - 1, ab)) for ab in pairs(n - 1)]
            Rm = sp.Matrix(len(Ered), len(Ered), lambda I, J: (Ered[I] * Ered[J]).trace()
                           + lv / (1 + lv) * Ered[I].trace() * Ered[J].trace())
            ir = inertia3(Rm)
            where = "gauge" if ib[1] else ("reduced" if ir[1] else "none")
            expect = "gauge" if lv < -1 else ("reduced" if lv < sp.Rational(-1, n) else "none")
            ok &= tot[1] == ib[1] + ir[1] and tot[0] == ib[0] + ir[0] and where == expect
            if n == 4:
                rows.append(f"{lv}:{where}")
    report("Remark 6.5: Euclidean n = 3, 4, 5: inertia(G_lam) = inertia(G_lam|N_k) + inertia(Schur complement); the "
           "negative direction lies in the gauge block for lam < -1, in the gauge-invariant part for -1 < lam < -1/n, "
           "nowhere for lam > -1/n [exact matrices, numerical inertia]", ok, "n = 4: " + ", ".join(rows))
    ok = True
    verdicts = []
    for n in [3, 4, 5]:
        for alpha in [-3.0, -2.5, -2.1, -1.9, -1.5, -1.0, -2.0 / n - 0.05, -2.0 / n + 0.05, 0.0]:
            stable, gauge_pos = lms_rule_flat(n, alpha, rng)
            ok &= stable == (-2 < alpha < -2.0 / n) and gauge_pos == (alpha > -2)
            if n == 4:
                verdicts.append(f"{alpha:.2f}:{'S' if stable else 'U'}{'+' if gauge_pos else '-'}")
    report("Corollary 6.4: the Liu-Marolf-Santos rule applied wave by wave to flat Euclidean space, n = 3, 4, 5, is "
           "stable exactly for alpha in (-2, -2/n), and the pure-gauge block is positive exactly for alpha > -2 "
           "[numerical, tolerance 1e-9]", ok, "n = 4: " + " ".join(verdicts))


def check_de_sitter_gauge_block():
    lam = sp.Symbol("lam")
    ok = True
    for n in range(3, 7):
        kp = sp.Integer(1)                                          # kappa = 1: radius^2 = n - 1
        Ll = lambda l: sp.Rational(l * (l + n - 1), n - 1) * kp     # scalar Laplacian eigenvalues on S^n
        grad = lambda l, lv: 4 * ((1 + lv) * Ll(l) - kp)            # G_lam-norm of 2 nabla nabla sigma_l per Int |xi|^2
        ok &= sp.simplify(grad(1, lam) - 4 * kp * (1 + n * lam) / (n - 1)) == 0
        ok &= sp.simplify(Ll(1) ** 2 - kp * Ll(1) - Ll(1) ** 2 / n) == 0           # l = 1: the traceless part vanishes
        trans = lambda l: 2 * (sp.Rational(l * (l + n - 1) - 1, n - 1) * kp - kp)  # transverse vector harmonics
        ok &= trans(1) == 0 and all(trans(l) > 0 for l in range(2, 8))
        mult = lambda l: sp.binomial(l + n, n) - sp.binomial(l + n - 2, n)
        ok &= sum(mult(l) for l in range(1, 30) if grad(l, sp.Rational(-1, 2)) < 0) == n + 1
        ok &= sp.simplify(sp.solve(sp.Eq(grad(2, lam), 0), lam)[0] + sp.Rational(n + 3, 2 * (n + 1))) == 0
    report("Remark 6.5: on S^n (n = 3..6) the gauge modes of the conformal Killing vectors (l = 1) are pure trace, "
           "with G_lam-norm 4 kappa (1 + n lam)/(n-1) per unit |xi|^2; at lam = -1/2 they are the only negative gauge "
           "directions (n+1 of them); l = 2 turns negative below lam = -(n+3)/(2(n+1)); Killing vectors are null and the "
           "other transverse modes positive [symbolic]", ok)


# ---------------------------------------------------------------- 21. the measure flow and on-shell locality (Sections 8, 10)

def check_flow_locality(rng):
    lam = sp.Symbol("lam")
    ok = True
    for n in [3, 4, 5, 6]:
        r = (1 - sp.Rational(n, 2)) / (1 + n * lam)
        beta = sp.simplify(-n * sp.log(r) / sp.diff(sp.log(r), lam))     # d/dt[e^{nt} log r(lam(t))] = 0
        ok &= sp.simplify(beta - (1 + n * lam) * sp.log(r)) == 0
        ok &= sp.simplify(beta.subs(lam, sp.Rational(-1, 2))) == 0
        ok &= sp.simplify(sp.diff(beta, lam).subs(lam, sp.Rational(-1, 2))) == -n
    lk = sp.Symbol("lk")
    x = sp.Symbol("x", negative=True)                                    # x = 2 lambda_KK + 1 < 0
    betaKK = sp.simplify(2 * ((1 + 4 * lam) * sp.log(-1 / (1 + 4 * lam))).subs(lam, lk / 2))
    ok &= sp.simplify(betaKK.subs(lk, (x - 1) / 2) - (-2 * x * sp.log(-x))) == 0
    report("Section 8: holding the measure term mu^n log r fixed gives beta_lam = (1 + n lam) log r, with "
           "zero at lam = -1/2 and slope -n there (UV attractive), n = 3..6; for n = 4, in lambda_KK = 2 lam, this is "
           "beta = -2(2 lambda_KK + 1) log|2 lambda_KK + 1| [symbolic]", ok)
    ok = True
    for n in [3, 4, 5]:
        for _ in range(3):
            A = sp.Matrix(n, n, lambda i, j: rng.randint(-3, 3))
            g = A.T * A + 2 * sp.eye(n)
            if n == 4:
                g[0, 0] = -g[0, 0]                                       # a non-diagonal indefinite metric
            if g.det() == 0:
                continue
            gi = g.inv()
            E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
            Gh = sp.Matrix(len(E), len(E), lambda I, J: (gi * E[I] * gi * E[J]).trace()
                           - sp.Rational(1, 2) * (gi * E[I]).trace() * (gi * E[J]).trace())
            for lv in [sp.Rational(-3, 4), sp.Rational(1, 3)]:
                Gl = sp.Matrix(len(E), len(E), lambda I, J: (gi * E[I] * gi * E[J]).trace()
                               + lv * (gi * E[I]).trace() * (gi * E[J]).trace())
                ok &= sp.simplify((Gl.inv() * Gh).det() - (1 - sp.Rational(n, 2)) / (1 + n * lv)) == 0
        kap = sp.Symbol("kappa")
        g = sp.eye(n)
        Rl = lambda a, b, c, d_: kap / (n - 1) * (g[a, c] * g[b, d_] - g[a, d_] * g[b, c])
        riem_g = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, d_) * g[c, d_] for c in range(n) for d_ in range(n)))
        ok &= sp.simplify(-2 * riem_g + 2 * kap * g) == sp.zeros(n, n)
    report("Section 10: det(G_lam^-1 G_-1/2) = r for non-diagonal metrics (n = 3, 4, 5), so lam enters the "
           "one-loop measure only through (log r) Tr P_T, a local term; on a maximally symmetric background the trace "
           "sector of the minimal operator Delta_L - 2 kappa is the scalar operator -nabla^2 - 2 kappa [exact]", ok)


# ---------------------------------------------------------------- 22. the full diffeomorphism group and the volume mode (Remarks 5.2, 6.5)

def check_full_diffeo_and_volume_mode(rng):
    lam = sp.Symbol("lam")
    ok = True
    for name in ["(1,2)", "(1,3)", "(2,2)", "(1,4)"]:
        signs = SIGS[name]
        n = len(signs)
        p = sum(1 for s in signs if s > 0)
        g = idiag(signs)                                                  # g = g^-1 for diag(+-1)
        for _ in range(3):
            k = integer_null(p, n - p, rng)
            ann = sp.Matrix([[s * c for s, c in zip(signs, k)]]).nullspace()   # {xi : <k,xi> = 0}, dimension n - 1
            ok &= len(ann) == n - 1
            planes = [sym_prod(k, list(v)) for v in ann]
            ok &= all(sp.expand(dewitt(g, a, b, lam)) == 0 for a in planes for b in planes)   # totally null, every lam
            ok &= all(sp.expand(dewitt(g, g, a, lam)) == 0 for a in planes)                    # orthogonal to g
            ok &= sp.solve(sp.Eq(dewitt(g, g, g, lam), 0), lam) == [sp.Rational(-1, n)]      # g added: lam = -1/n
            xi = rand_cov(n, rng)
            while ip(k, xi, signs) == 0:
                xi = rand_cov(n, rng)
            full = sp.expand(dewitt(g, sym_prod(k, xi), sym_prod(k, xi), lam))             # (2 + 4 lam) <k,xi>^2
            ok &= sp.solve(sp.Eq(full, 0), lam) == [sp.Rational(-1, 2)]
            ok &= sp.solve([full, dewitt(g, g, g, lam)], lam) == []                          # all of N_k and g: none
    report("Remark 5.2: for null k the gauge planes {k.xi : <k,xi> = 0} of the volume-preserving diffeomorphisms are "
           "totally null and orthogonal to g for every G_lam; with g added the DeWitt solutions are exactly lam = -1/n; "
           "with all of N_k and g there is none; signatures (1,2), (1,3), (2,2), (1,4) [exact]", ok)
    ok = True
    a, c, Lam = sp.symbols("a c Lambda", positive=True)
    for n in range(3, 7):
        I = -c * (n * (n - 1) * a ** (n - 2) - 2 * Lam * a ** n)       # -c Int vol (R - 2 Lambda), round S^n of radius a
        sol = sp.solve(sp.diff(I, a), Lam)
        ok &= len(sol) == 1 and sp.simplify(sol[0] - sp.Rational((n - 1) * (n - 2), 2) / a ** 2) == 0
        kap = (n - 1) / a ** 2                                           # R_mn = kappa g_mn on the sphere of radius a
        ok &= sp.simplify(sol[0] - sp.Rational(n - 2, 2) * kap) == 0     # Lambda = (n-2) kappa/2, as in Remark 4.7(a)
        d2 = sp.simplify(sp.diff(I, a, 2).subs(Lam, sol[0]))
        ok &= sp.simplify(d2 - 2 * c * n * (n - 1) * (n - 2) * a ** (n - 4)) == 0
        gm = idiag([1] * n)
        ok &= sp.expand(dewitt(gm, gm, gm, lam) - n * (1 + n * lam)) == 0
        H = sym_hmat(n)[0].tolist()
        ok &= sp.expand(dewitt(gm, gm, H, lam) - (1 + n * lam) * trace(H)) == 0
    report("Remark 6.5: on S^n (n = 3..6) the constant mode h = g has G_lam-norm n(1 + n lam) per unit volume, and "
           "G_lam(g,h) = (1 + n lam) tr(g^-1 h), so it is orthogonal to the gauge modes; along the round spheres of "
           "radius a, with I = -c Int vol (R - 2 Lambda), the saddle is Lambda = (n-1)(n-2)/(2a^2) = (n-2) kappa/2, and "
           "there d^2I/da^2 = 2c n(n-1)(n-2) a^(n-4) > 0 [symbolic]", ok)


def main():
    t0 = time.time()
    print(f"gauge_metric_checks.py   python {sys.version.split()[0]}   numpy {np.__version__}   sympy {sp.__version__}")
    rng = random.Random(20261010)
    check_identity()
    check_plane_wave()
    check_lemma(rng)
    check_theorem_a(rng)
    check_theorem_b(rng)
    check_conformal_sign()
    check_volume(rng)
    check_observer()
    check_structure()
    check_schur()
    check_kinetic()
    check_canonical()
    check_variables()
    check_so4()
    check_measure()
    rng2 = random.Random(20261015)                     # sections 15-21
    check_complex(rng2)
    check_reverse_closure(rng2)
    check_own_gauge(rng2)
    check_reverse_remarks(rng2)
    check_curved(rng2)
    check_canonical_general()
    check_window(rng2)
    check_de_sitter_gauge_block()
    check_flow_locality(rng2)
    rng3 = random.Random(20261021)                     # section 22
    check_full_diffeo_and_volume_mode(rng3)
    print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.0f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
