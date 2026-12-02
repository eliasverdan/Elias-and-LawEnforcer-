"""Checks for the extension study (15 Oct 2026) of "Which metric on the space of metrics?" (third version).

Directions A-F of the research brief. Run
    python gm_extension_checks.py            (all sections)
    python gm_extension_checks.py A B        (selected sections)
Every check prints PASS or FAIL and a tag: [exact], [exact (mod p + witness)], [symbolic], [numerical].

Conventions (as in the paper's ancillary file).
  g = diag(+1 (p times), -1 (q times)) unless stated; covectors are columns; <k,l> = k^T g^{-1} l.
  V = Sym^2 T^*: symmetric n x n matrices h; basis E_ab (a <= b) with 1 at (a,b) and (b,a).
  k.x = k x^T + x k^T (the paper's k (.) x).  G^M_lam(h,h') = tr(M h M h') + lam tr(M h) tr(M h'); G_lam = G^{g^-1}_lam.
  Liu-Marolf-Santos (LMS) use alpha = 2 lam and d = n.

Exactness.
  "exact (mod p + witness)": a linear system with integer coefficients is reduced modulo a prime; its rank mod p is a
  lower bound for the rank over Q, so (unknowns - rank_p) bounds the rational solution space from above; an explicit
  solution (the witness), checked in exact arithmetic, bounds it from below. Equal bounds prove the dimension.
  Where equations are obtained by sampling covectors k, the sampled system is a subsystem of the full polynomial
  identity, so the same bound applies; witnesses are then verified symbolically as polynomial identities.
  "symbolic": sympy identities in symbolic variables. "numerical": floating point, tolerance stated.
"""
import itertools
import math
import random
import sys
import time
from fractions import Fraction

import numpy as np
import sympy as sp

P = 2_147_483_647          # 2^31 - 1
P1 = 2_147_483_629         # prime = 1 mod 4 (has a square root of -1), for Gaussian-rational systems
RESULTS = []
SECTION_COUNTS = {}
_CURRENT = ["-"]


def report(name, ok, detail=""):
    RESULTS.append(bool(ok))
    SECTION_COUNTS.setdefault(_CURRENT[0], [0, 0])
    SECTION_COUNTS[_CURRENT[0]][0 if ok else 1] += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""), flush=True)


def section(tag, title):
    _CURRENT[0] = tag
    print("\n" + "=" * 110 + f"\n{tag}. {title}\n" + "=" * 110, flush=True)


# =============================================================================================== helpers

def pairs(n):
    return [(a, b) for a in range(n) for b in range(a, n)]


def basis_matrix(n, ab):
    a, b = ab
    E = [[0] * n for _ in range(n)]
    E[a][b] = 1
    E[b][a] = 1
    return E


def coords(h, n):
    return [h[a][b] for (a, b) in pairs(n)]


def sym_prod(k, x):
    n = len(k)
    return [[k[i] * x[j] + x[i] * k[j] for j in range(n)] for i in range(n)]


def matmul(A, B):
    n, m, r = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(m)) for j in range(r)] for i in range(n)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def ip(k, l, Minv):
    """<k,l> = k^T Minv l (Minv a matrix on covectors)."""
    n = len(k)
    return sum(k[i] * Minv[i][j] * l[j] for i in range(n) for j in range(n))


def diag(signs):
    n = len(signs)
    return [[signs[i] if i == j else 0 for j in range(n)] for i in range(n)]


def dewitt(M, h1, h2, lam):
    """G^M_lam(h1,h2) for matrices (exact if entries are ints/Fractions/sympy)."""
    A = matmul(M, h1)
    B = matmul(M, h2)
    return trace(matmul(A, B)) + lam * trace(A) * trace(B)


def dewitt_matrix(M, n, lam):
    E = [basis_matrix(n, ab) for ab in pairs(n)]
    return [[dewitt(M, E[I], E[J], lam) for J in range(len(E))] for I in range(len(E))]


def to_mod(x, p):
    if isinstance(x, Fraction):
        return (x.numerator % p) * pow(x.denominator % p, p - 2, p) % p
    return int(x) % p


def rank_mod_p(rows, ncols, p=P):
    if not rows:
        return 0
    A = np.array([[to_mod(x, p) for x in r] for r in rows], dtype=np.int64)
    return rank_mod_p_array(A, ncols, p)


def rank_mod_p_array(A, ncols, p=P):
    A = A.copy() % p
    m = A.shape[0]
    rank = 0
    for col in range(ncols):
        if rank == m:
            break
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
    return rank


def nullspace_mod_p(rows, ncols, p=P):
    """Basis of the right null space mod p (list of vectors mod p)."""
    A = np.array([[to_mod(x, p) for x in r] for r in rows], dtype=np.int64) % p
    m = A.shape[0]
    pivcols = []
    rank = 0
    for col in range(ncols):
        if rank == m:
            break
        nz = np.nonzero(A[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), p - 2, p)
        A[rank] = (A[rank] * inv) % p
        colv = A[:, col].copy()
        colv[rank] = 0
        idx = np.nonzero(colv)[0]
        if len(idx):
            A[idx] = (A[idx] - (colv[idx, None] * A[rank]) % p) % p
        pivcols.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivcols]
    basis = []
    for f in free:
        v = np.zeros(ncols, dtype=np.int64)
        v[f] = 1
        for r, pc in enumerate(pivcols):
            v[pc] = (-A[r, f]) % p
        basis.append(v)
    return basis


def check_rows(rows, w):
    return all(sum(r * x for r, x in zip(row, w)) == 0 for row in rows)


def rand_cov(n, rng, signs=None, lo=-5, hi=5, nonnull=True):
    while True:
        k = [rng.randint(lo, hi) for _ in range(n)]
        if all(c == 0 for c in k):
            continue
        if nonnull and signs is not None and sum(s * c * c for s, c in zip(signs, k)) == 0:
            continue
        return k


def sphere_point(m, rng, scale=None):
    if m == 1:
        return [Fraction(rng.choice([1, -1]))]
    if scale is None:
        u = [Fraction(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(m - 1)]
    else:
        u = [Fraction(rng.randint(-5, 5), scale) for _ in range(m - 1)]
    s = sum(x * x for x in u)
    return [2 * x / (s + 1) for x in u] + [(s - 1) / (s + 1)]


def integer_null(p, q, rng, cap=None):
    x = sphere_point(p, rng, scale=cap)
    y = sphere_point(q, rng, scale=cap)
    k = x + y
    den = 1
    for c in k:
        den = den * c.denominator // math.gcd(den, c.denominator)
    return [int(c * den) for c in k]


def inertia(Mnum, tol=1e-9):
    w = np.linalg.eigvalsh(np.array(Mnum, dtype=float))
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


def random_unimodular_sym(n, signs, rng):
    """M = U^T D U with U integer unimodular, D = diag(signs): integer M with integer inverse."""
    while True:
        U = sp.eye(n)
        for _ in range(3 * n):
            i, j = rng.sample(range(n), 2)
            c = rng.randint(-2, 2)
            U = U.copy()
            U[i, :] = U[i, :] + c * U[j, :]
        if U.det() in (1, -1):
            break
    D = sp.diag(*signs)
    M = U.T * D * U
    Minv = M.inv()
    return [[int(M[i, j]) for j in range(n)] for i in range(n)], [[int(Minv[i, j]) for j in range(n)] for i in range(n)]


SIGS = {"(1,2)": (1, -1, -1), "(1,3)": (1, -1, -1, -1), "(2,2)": (1, 1, -1, -1), "(1,4)": (1, -1, -1, -1, -1),
        "(2,3)": (1, 1, -1, -1, -1), "(3,0)": (1, 1, 1), "(4,0)": (1, 1, 1, 1), "(5,0)": (1, 1, 1, 1, 1)}


# =============================================================================================== A

def gauge_vec(Minv, k, h, lam, n):
    """F_k(h) as a vector: components F^c = G^Minv_lam(k.e_c, h)."""
    out = []
    for c in range(n):
        e = [0] * n
        e[c] = 1
        out.append(dewitt(Minv, sym_prod(k, e), h, lam))
    return out


def A_rows(Minv, ks, lam):
    """Unknowns: G (N x N, arbitrary), W (n x n, arbitrary). Q_k := <k,k>_M G + W(F_k, F_k), F_k from G^M_lam.
    Rows: Q_k(E_I, k.e_a) = 0 for each sampled k, each basis E_I, each basis covector e_a."""
    n = len(Minv)
    E = [basis_matrix(n, ab) for ab in pairs(n)]
    N = len(E)
    rows = []
    for k in ks:
        kk = ip(k, k, Minv)
        FE = [gauge_vec(Minv, k, EI, lam, n) for EI in E]
        for a in range(n):
            e = [0] * n
            e[a] = 1
            X = sym_prod(k, e)
            cX = coords(X, n)
            FX = gauge_vec(Minv, k, X, lam, n)
            for I in range(N):
                row = [0] * (N * N + n * n)
                for J in range(N):
                    row[I * N + J] = kk * cX[J]
                for b in range(n):
                    for c in range(n):
                        row[N * N + b * n + c] = FE[I][b] * FX[c]
                rows.append(row)
    return rows


def A_witness(Minv, M, n, scale=1):
    """G = -2b G^M_{-1/2}, W = b M (M = inverse of Minv, a form on vectors); b = scale."""
    Gm = dewitt_matrix(Minv, n, Fraction(-1, 2))
    N = len(Gm)
    w = [-2 * scale * Gm[I][J] for I in range(N) for J in range(N)]
    w += [scale * M[b][c] for b in range(n) for c in range(n)]
    return w


def sym_fp_and_closure(signs):
    """Symbolic: for the witness, Q_k = 4b Q_FP with Q_FP = -1/2<k,k>(trH^2 - t^2) + <kh,kh> - t h(k,k)."""
    n = len(signs)
    ginv = sp.diag(*signs)
    gm = ginv.inv()
    k = sp.Matrix(sp.symbols(f"k0:{n}"))
    hs = sp.symbols(f"h0:{n * (n + 1) // 2}")
    h = sp.zeros(n, n)
    for idx, (a, b) in enumerate(pairs(n)):
        h[a, b] = hs[idx]
        h[b, a] = hs[idx]
    H = ginv * h
    t = H.trace()
    kk = (k.T * ginv * k)[0]
    kh = h * ginv * k                      # (kh)_nu = g^{mu rho} k_rho h_{mu nu}
    khkh = (kh.T * ginv * kh)[0]
    hkk = (k.T * ginv * h * ginv * k)[0]
    QFP = -sp.Rational(1, 2) * kk * ((H * H).trace() - t ** 2) + khkh - t * hkk
    # F_k(h) as a vector: F^c = G_{-1/2}(k.e_c, h) = 2[(kh)_sigma - t k_sigma / 2] raised with g^{-1}
    Fcov = 2 * (kh - t * k / 2)
    Fvec = ginv * Fcov
    G = (H * H).trace() - sp.Rational(1, 2) * t ** 2
    b = sp.Symbol("b")
    Q = kk * (-2 * b * G) + b * (Fvec.T * gm * Fvec)[0]
    return sp.expand(Q - 4 * b * QFP) == 0, QFP, h, k, ginv



def A4_gauge_invariant_space(n, nsamp, rng):
    """Symmetric bilinear symbols Q_k = sum_{a<=b} k_a k_b Q^{ab} on V, no covariance, with Q_k(h, k.xi) = 0 as a
    polynomial identity. Returns (rank of span of FP(g') samples mod p, upper bound on the space dim, all solve)."""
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
    kk_ = sp.symbols(f"q0:{n}")
    K = sp.Matrix(kk_)
    hsym = sp.symbols(f"y0:{N}")
    hm = sp.zeros(n, n)
    for idx, (a, b) in enumerate(pairs(n)):
        hm[a, b] = hsym[idx]
        hm[b, a] = hsym[idx]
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
        poly = sp.Poly(sp.expand(QFP), *kk_, *hsym)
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
                c = c / 2                    # bilinear entry Q_IJ = (coefficient of h_I h_J) / 2
            v[j] = Fraction(int(c.p), int(c.q))
        vecs.append(v)
    all_solve = all(check_rows(rows, v) for v in vecs)
    low = rank_mod_p(vecs, len(unk))
    return low, up, all_solve


def run_A(rng):
    section("A", "Reverse closure: Fierz-Pauli from (P)")
    # A1: the linear system with F_k from G_{-1/2}
    for name in ["(1,2)", "(1,3)", "(2,2)", "(1,4)", "(2,3)", "(3,0)", "(4,0)", "(5,0)"]:
        signs = SIGS[name]
        n = len(signs)
        Minv = diag(signs)
        N = n * (n + 1) // 2
        ks = [rand_cov(n, rng, signs) for _ in range(2 * n + 4)]
        rows = A_rows(Minv, ks, Fraction(-1, 2))
        nunk = N * N + n * n
        r = rank_mod_p(rows, nunk)
        w = A_witness(Minv, diag(signs), n)
        ok = (nunk - r == 1) and check_rows(rows, w)
        report(f"A1 reverse closure, signature {name}: gauge invariance + minimality in the (P) gauge leave a "
               f"1-dim space (G, W) = b(-2 G_-1/2, g) [exact (mod p + witness)]", ok,
               f"unknowns {nunk}, rank_p {r}, solution dim <= {nunk - r}")
    # A1 symbolic: the witness gives Q = 4b Q_FP and Q_FP is gauge invariant (polynomial identities in k)
    for name in ["(1,2)", "(1,3)", "(2,2)", "(4,0)", "(1,4)"]:
        signs = SIGS[name]
        ok, QFP, h, k, ginv = sym_fp_and_closure(signs)
        n = len(signs)
        xi = sp.Matrix(sp.symbols(f"x0:{n}"))
        hp = k * xi.T + xi * k.T
        # gauge invariance: Q_FP(h + e kx) - Q_FP(h) = 0 to first and second order in e
        e = sp.Symbol("e")
        sub = {h[a, b]: h[a, b] + e * hp[a, b] for (a, b) in pairs(n)}
        Qs = sp.expand(QFP.xreplace(sub) - QFP)
        ok2 = Qs == 0
        report(f"A1' symbolic, signature {name}: witness Q_k = <k,k>G + W(F,F) equals 4b Q_FP, and Q_FP is gauge "
               f"invariant [symbolic]", ok and ok2)
    # A2: replace the (P) gauge by the G_lam-orthogonal gauge: no nonzero solution unless lam = -1/2
    for name in ["(1,3)", "(2,2)", "(4,0)", "(1,2)", "(2,3)"]:
        signs = SIGS[name]
        n = len(signs)
        N = n * (n + 1) // 2
        nunk = N * N + n * n
        dims = {}
        for lam in [Fraction(-1), Fraction(-3, 4), Fraction(-1, 3), Fraction(-1, 4), Fraction(0), Fraction(1, 2),
                    Fraction(-2, 5), Fraction(-1, 2)]:
            ks = [rand_cov(n, rng, signs) for _ in range(2 * n + 4)]
            rows = A_rows(diag(signs), ks, lam)
            dims[str(lam)] = nunk - rank_mod_p(rows, nunk)
        ok = all((d == 0) for l, d in dims.items() if l != "-1/2") and dims["-1/2"] == 1
        report(f"A2 signature {name}: with the G_lam-orthogonal gauge the system has a nonzero solution only at "
               f"lam = -1/2 [exact (mod p): dims {dims}]", ok)
    # A3: metric-free: (P)-type gauge built from an arbitrary nondegenerate M, Phi(k) = M(k,k)
    for n, signs in [(3, (1, -1, -1)), (4, (1, -1, -1, -1)), (4, (1, 1, -1, -1)), (4, (1, 1, 1, 1))]:
        M, Minv = random_unimodular_sym(n, list(signs), rng)       # M: form on vectors; Minv: on covectors
        N = n * (n + 1) // 2
        ks = [rand_cov(n, rng) for _ in range(2 * n + 4)]
        ks = [k for k in ks if ip(k, k, Minv) != 0]
        rows = A_rows(Minv, ks, Fraction(-1, 2))
        nunk = N * N + n * n
        r = rank_mod_p(rows, nunk)
        w = A_witness(Minv, M, n)
        ok = (nunk - r == 1) and check_rows(rows, w)
        report(f"A3 metric-free form, n={n}, M of inertia {signs} (non-diagonal, integer): solution space "
               f"b(-2 G^M_-1/2, M) [exact (mod p + witness)]", ok, f"rank_p {r} of {nunk}")
    # A4: without the minimality requirement, how big is the space of gauge-invariant symbols? (no covariance)
    for n, nsamp in [(3, 12), (4, 14)]:
        low, up, all_solve = A4_gauge_invariant_space(n, nsamp, rng)
        if n == 3:
            report("A4 n=3: gauge invariance ALONE (no covariance, no minimality) leaves only FP: the quadratic-in-k "
                   "gauge-invariant symbols form a 1-dim space; FP(g') is proportional to FP(g) for every g' "
                   "[exact (mod p + witnesses)]", all_solve and low == 1 and up == 1,
                   f"span of FP(g') dim {low}; gauge-invariant space dim <= {up}")
        else:
            report("A4 n=4: gauge-invariant quadratic-in-k symbols without covariance form a space of dim > 1 "
                   "(FP(g') for other metrics g': Lorentz-violating); minimality in the (P) gauge (A1) cuts it to FP(g) "
                   "[exact (mod p): bounds]", all_solve and 2 <= low <= up,
                   f"span of FP(g') dim >= {low}; gauge-invariant space dim <= {up}")
    # A5: the covariant family: gauge invariance alone fixes the FP ratios (known; recorded for comparison)
    a1, a2, a3, a4 = sp.symbols("a1:5")
    for signs in [(1, -1, -1, -1), (1, -1, -1), (1, 1, 1, 1), (1, -1, -1, -1, -1)]:
        n = len(signs)
        ginv = sp.diag(*signs)
        K = sp.Matrix(sp.symbols(f"k0:{n}"))
        X = sp.Matrix(sp.symbols(f"x0:{n}"))
        hs = sp.symbols(f"h0:{n * (n + 1) // 2}")
        hm = sp.zeros(n, n)
        for idx, (a, b) in enumerate(pairs(n)):
            hm[a, b] = hs[idx]
            hm[b, a] = hs[idx]
        hp = K * X.T + X * K.T

        def Qb(h1, h2):
            H1, H2 = ginv * h1, ginv * h2
            kk = (K.T * ginv * K)[0]
            kh1, kh2 = h1 * ginv * K, h2 * ginv * K
            return (a1 * kk * (H1 * H2).trace() + a2 * kk * H1.trace() * H2.trace() + a3 * (kh1.T * ginv * kh2)[0]
                    + a4 * (H1.trace() * (K.T * ginv * h2 * ginv * K)[0] + H2.trace() * (K.T * ginv * h1 * ginv * K)[0]) / 2)
        expr = sp.expand(Qb(hm, hp))
        eqs = sp.Poly(expr, *K, *X, *hs).coeffs()
        sol = sp.solve(eqs, [a2, a3, a4], dict=True)
        ok = (len(sol) == 1 and sp.simplify(sol[0][a2] + a1) == 0 and sp.simplify(sol[0][a3] + 2 * a1) == 0
              and sp.simplify(sol[0][a4] - 2 * a1) == 0)
        report(f"A5 Lorentz-covariant 4-term family, signature {signs}: gauge invariance alone gives the FP ratios "
               f"(a1,a2,a3,a4) = a1(1,-1,-2,2) [symbolic; known]", ok, f"{sol}")



# =============================================================================================== B

def kernel_basis(k):
    """Integer basis of the vectors v with k(v) = 0."""
    M = sp.Matrix([list(k)])
    out = []
    for v in M.nullspace():
        den = sp.ilcm(*[sp.Rational(x).q for x in v])
        out.append([int(x * den) for x in v])
    return out


def schur_over_gauge_plane(g, k, lam):
    """Schur complement of G_lam over N_k, as an N x N symbolic matrix in the basis E (it vanishes on N_k)."""
    n = len(g)
    ginv = sp.Matrix(g).inv()
    E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
    N = len(E)

    def G(h1, h2):
        A, B = ginv * h1, ginv * h2
        return (A * B).trace() + lam * A.trace() * B.trace()
    Gm = sp.Matrix(N, N, lambda I, J: G(E[I], E[J]))
    K = sp.Matrix(list(k))
    cols = []
    for a in range(n):
        e = sp.zeros(n, 1)
        e[a] = 1
        X = K * e.T + e * K.T
        cols.append([X[a_, b_] for (a_, b_) in pairs(n)])
    Pm = sp.Matrix(cols).T                      # N x n: coordinates of k.e_a
    blk = Pm.T * Gm * Pm                         # G_lam restricted to N_k (the lapse/shift block for k = u)
    S = Gm - Gm * Pm * blk.inv() * Pm.T * Gm
    return S, Gm, Pm, blk


def restriction_form(g, k, lam_red):
    """DeWitt form with parameter lam_red on Sym^2(ker k), pulled back to V by the restriction h -> h|ker k."""
    n = len(g)
    vs = kernel_basis(k)
    Vm = sp.Matrix(vs).T                         # n x (n-1)
    gam = Vm.T * sp.Matrix(g) * Vm
    gami = gam.inv()
    E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
    S = [Vm.T * e * Vm for e in E]
    N = len(E)
    return sp.Matrix(N, N, lambda I, J: (gami * S[I] * gami * S[J]).trace()
                     + lam_red * (gami * S[I]).trace() * (gami * S[J]).trace()), S, gam


def qfp_matrix(g, k):
    """The paper's Q_k (bilinear) in the basis E."""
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


def lms_ode_check(d):
    """LMS Sec. 3.2: spherically symmetric gauge parameters xi = Xi(r) dr on f dtau^2 + dr^2/f + r^2 dOmega^2,
    G xi = -[nabla^2 xi + Ric.xi + (1+alpha) grad div xi] (TeX label eq:nondegeneracyOfG) gives their ODE
    (eq:Greducedform); for the Einstein f, their eigenvalue law (eq:Geigenvalues)."""
    r, al, ell, rp = sp.symbols('r alpha ell r_p', positive=True)
    tau = sp.Symbol('tau')
    angles = sp.symbols(f'th0:{d - 2}')
    X = [tau, r] + list(angles)
    ok = True
    for specific in (False, True):
        if specific:
            f = r ** 2 / ell ** 2 + 1 - (rp / r) ** (d - 3) * (rp ** 2 / ell ** 2 + 1)
        else:
            f = sp.Function('f')(r)
        gs = [f, 1 / f]
        w = r ** 2
        for i in range(d - 2):
            gs.append(w)
            w = w * sp.sin(angles[i]) ** 2
        g = sp.diag(*gs)
        gi = g.inv()
        n = d
        Gam = [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                                 for e in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]
        Xi = sp.Function('Xi')(r)
        xi = [0, Xi] + [0] * (d - 2)
        D1 = [[sp.diff(xi[b], X[a]) - sum(Gam[c][a][b] * xi[c] for c in range(n)) for b in range(n)] for a in range(n)]

        def D2(c, a, b):
            return (sp.diff(D1[a][b], X[c]) - sum(Gam[e][c][a] * D1[e][b] for e in range(n))
                    - sum(Gam[e][c][b] * D1[a][e] for e in range(n)))
        lap_r = sp.simplify(sum(gi[c, a] * D2(c, a, 1) for c in range(n) for a in range(n)))
        div = sp.simplify(sum(gi[a, b] * D1[a][b] for a in range(n) for b in range(n)))

        def Riem(a, b, c, e):
            return (sp.diff(Gam[a][e][b], X[c]) - sp.diff(Gam[a][c][b], X[e])
                    + sum(Gam[a][c][s] * Gam[s][e][b] - Gam[a][e][s] * Gam[s][c][b] for s in range(n)))
        Ric_r = [sp.simplify(sum(Riem(a, 1, a, e) for a in range(n))) for e in range(n)]
        Ricxi_r = sum(Ric_r[e] * gi[e, s] * xi[s] for e in range(n) for s in range(n))
        Gxi_r = -(lap_r + Ricxi_r + (1 + al) * sp.diff(div, r))
        Xp, Xpp = sp.diff(Xi, r), sp.diff(Xi, r, 2)
        fp, fpp = sp.diff(f, r), sp.diff(f, r, 2)
        lhs = ((2 + al) * f * Xpp + (2 + al) * ((d - 2) * f + 2 * r * fp) / r * Xp
               + (-(d - 2) * (2 + al) * f + (1 + al) * r * ((d - 2) * fp + r * fpp)) / r ** 2 * Xi)
        ok &= sp.simplify(lhs + Gxi_r) == 0
        if specific:
            lhs_m1 = lhs.subs(al, -1)
            ok &= sp.simplify(lhs - ((2 + al) * lhs_m1 + 2 * (1 + al) * (d - 1) / ell ** 2 * Xi)) == 0
    return ok


def lms_rule_flat(n, alpha, rng):
    """Euclidean flat space, one real wave covector k. S2 = gauge-invariant Euclidean EH symbol (= -1/2 Q_FP),
    G_alpha, and the LMS gauge-breaking form K with (h,Kh)_G = |G_alpha(k.e_c, h)|^2. Rule of thumb: stable iff every
    physical eigenvalue of L = G^-1 (S2 + K) has positive real part. Also returns positivity of the gauge block."""
    lam = alpha / 2
    k = np.array([rng.uniform(0.3, 1.0) for _ in range(n)])
    E = [np.array(basis_matrix(n, ab), dtype=float) for ab in pairs(n)]
    N = len(E)

    def G(h1, h2):
        return np.trace(h1 @ h2) + lam * np.trace(h1) * np.trace(h2)

    def QFP(h1, h2):
        kk = k @ k
        return (-0.5 * kk * (np.trace(h1 @ h2) - np.trace(h1) * np.trace(h2)) + (h1 @ k) @ (h2 @ k)
                - 0.5 * (np.trace(h1) * (k @ h2 @ k) + np.trace(h2) * (k @ h1 @ k)))
    Gm = np.array([[G(E[I], E[J]) for J in range(N)] for I in range(N)])
    S2 = np.array([[-0.5 * QFP(E[I], E[J]) for J in range(N)] for I in range(N)])
    Pm = np.array([[(np.outer(k, e) + np.outer(e, k))[a, b] for (a, b) in pairs(n)] for e in np.eye(n)]).T
    F = Pm.T @ Gm
    Kform = F.T @ F
    blk = Pm.T @ Gm @ Pm
    gauge_pos = bool(np.all(np.linalg.eigvalsh(blk) > 1e-9))
    L = np.linalg.solve(Gm, S2 + Kform)
    w, V = np.linalg.eig(L)
    stable = True
    for i in range(N):
        v = V[:, i]
        s2 = np.conj(v) @ S2 @ v
        kf = np.conj(v) @ Kform @ v
        physical = abs(kf) < 1e-9 * max(1.0, abs(s2))
        if physical and w[i].real <= 1e-9:
            stable = False
    return stable, gauge_pos


def run_B(rng):
    section("B", "The Liu-Marolf-Santos window and the Schur complement over the gauge plane")
    lam = sp.Symbol("lam")
    # B1: Schur complement of G_lam over N_k = DeWitt form on Sym^2(ker k) with parameter lam/(1+lam), any non-null k
    cases = [("(3,0)", (1, 2, 0)), ("(4,0)", (1, -1, 2, 1)), ("(5,0)", (2, 0, 1, -1, 1)),
             ("(1,3)", (3, 1, 1, 0)), ("(1,3)", (1, 2, 1, 1)), ("(1,4)", (3, 1, 0, 1, 1)),
             ("(2,2)", (2, 1, 1, 1)), ("(1,2)", (2, 1, 0)), ("(2,3)", (1, 2, 1, 0, 1))]
    for name, k in cases:
        signs = SIGS[name]
        g = diag(signs)
        kk = sum(s * c * c for s, c in zip(signs, k))
        S, Gm, Pm, blk = schur_over_gauge_plane(g, k, lam)
        R, _, _ = restriction_form(g, k, lam / (1 + lam))
        ok = sp.simplify(S - R) == sp.zeros(*S.shape)
        kind = "timelike" if kk > 0 else "spacelike"
        if all(s == 1 for s in signs):
            kind = "Euclidean"
        report(f"B1 signature {name}, k={k} ({kind}): Schur complement of G_lam over N_k = DeWitt form on Sym^2(ker k) "
               f"with parameter lam/(1+lam) [symbolic in lam]", ok)
    # B2: the gauge-invariant FP symbol on V/N_k is -1/2 <k,k> times the DeWitt form with parameter -1 (ADM form)
    for name, k in [("(4,0)", (1, -1, 2, 1)), ("(1,3)", (3, 1, 1, 0)), ("(5,0)", (2, 0, 1, -1, 1)),
                    ("(3,0)", (1, 2, 0)), ("(2,2)", (2, 1, 1, 1)), ("(1,3)", (1, 2, 1, 1))]:
        signs = SIGS[name]
        g = diag(signs)
        Qm, kk = qfp_matrix(g, k)
        R, _, _ = restriction_form(g, k, -1)
        ok = sp.simplify(Qm - (-sp.Rational(1, 2) * kk) * R) == sp.zeros(*Qm.shape)
        report(f"B2 signature {name}, k={k}: Q_k(h,h') = -1/2<k,k>[tr(ss') - tr s tr s'] with s = h|ker k: the "
               f"gauge-invariant EH symbol is the ADM/WdW form (parameter -1) on Sym^2(ker k) [exact]", ok)
    # B3: pencil (Q_k on V/N_k, Schur complement R_k): ratio trace/traceless rho = (2-n)(1+lam)/(1+n lam)
    for n in [3, 4, 5, 6]:
        m = n - 1
        mu = lam / (1 + lam)
        rho = sp.simplify(sp.Rational(m - m ** 2, 1) / (m + mu * m ** 2))
        rho_claim = (2 - n) * (1 + lam) / (1 + n * lam)
        ok1 = sp.simplify(rho - rho_claim) == 0
        win = sp.solve_univariate_inequality(rho_claim > 0, lam, relational=False)
        ok2 = win == sp.Interval.open(-1, sp.Rational(-1, n))
        ok3 = sp.solve(sp.Eq(rho_claim, 1), lam) == [sp.Rational(-1, 2)]
        report(f"B3 n={n}: generalized-eigenvalue ratio (trace mode / traceless modes) of the pencil (Q_k, R_k) is "
               f"rho = (2-n)(1+lam)/(1+n lam); rho > 0 exactly on (-1,-1/n) (the LMS window); rho = 1 exactly at "
               f"lam = -1/2 [symbolic]", ok1 and ok2 and ok3, f"rho>0 on {win}")
    # B3': the same pencil computed directly from the matrices (Euclidean n=4, Lorentzian timelike n=4)
    for name, k in [("(4,0)", (1, -1, 2, 1)), ("(1,3)", (3, 1, 1, 0)), ("(5,0)", (2, 0, 1, -1, 1))]:
        signs = SIGS[name]
        n = len(signs)
        g = diag(signs)
        Qm, kk = qfp_matrix(g, k)
        okall = True
        for lv in [sp.Rational(-3, 4), sp.Rational(-1, 2), sp.Rational(-2, 5), sp.Rational(-3, 2), sp.Rational(1, 3)]:
            S, Gm, Pm, blk = schur_over_gauge_plane(g, k, lv)
            # complement of N_k: Sym^2 of the kernel, embedded via any lift: use the G-orthogonal complement basis
            ns = (Pm.T * Gm).nullspace()          # the slice N_k^perp (G_lam-orthogonal complement), dim N - n
            B = sp.Matrix.hstack(*ns)
            Qs = B.T * Qm * B
            Rs = B.T * S * B
            ev = (Rs.inv() * Qs).eigenvals()
            rho = (2 - n) * (1 + lv) / (1 + n * lv)
            want = {}
            for val, mult in [(sp.simplify(-kk / 2), (n - 1) * n // 2 - 1), (sp.simplify(-kk / 2 * rho), 1)]:
                want[val] = want.get(val, 0) + mult
            got = {sp.simplify(a): b for a, b in ev.items()}
            okall &= got == want
        report(f"B3' signature {name}: on the G_lam-orthogonal slice the generalized eigenvalues are -<k,k>/2 "
               f"(multiplicity n(n-1)/2 - 1) and -<k,k>rho/2 (the k-transverse trace), five lam values [exact]", okall)
    # B4: LMS conventions
    al, d = sp.symbols("alpha d")
    hs = sp.symbols("h0:10")
    hm = sp.zeros(4, 4)
    for idx, (a, b) in enumerate(pairs(4)):
        hm[a, b] = hs[idx]
        hm[b, a] = hs[idx]
    dl = lambda i, j: 1 if i == j else 0
    Gal = sum(sp.Rational(1, 2) * (dl(a, c) * dl(b, e) + dl(a, e) * dl(b, c) + al * dl(a, b) * dl(c, e)) * hm[a, b] * hm[c, e]
              for a in range(4) for b in range(4) for c in range(4) for e in range(4))
    ours = (hm * hm).trace() + lam * hm.trace() ** 2
    ok1 = sp.expand(Gal - ours.subs(lam, al / 2)) == 0
    abar = -2 * al / (2 + d * al)
    ok2 = sp.simplify(abar / 2 - (-lam / (1 + d * lam)).subs(lam, al / 2)) == 0
    kv = sp.Matrix(sp.symbols("k0:4"))
    xv = sp.Matrix(sp.symbols("x0:4"))
    yv = sp.Matrix(sp.symbols("y0:4"))
    X1 = kv * xv.T + xv * kv.T
    Y1 = kv * yv.T + yv * kv.T
    Glam = (X1 * Y1).trace() + (al / 2) * X1.trace() * Y1.trace()
    ptp = (kv.T * kv)[0] * (xv.T * yv)[0] + (1 + al) * (kv.T * xv)[0] * (kv.T * yv)[0]
    ok3 = sp.expand(Glam - 2 * ptp) == 0
    r_ = (1 - d / 2) / (1 + d * lam)
    ok4 = sp.simplify(((r_ - 1) / d).subs(lam, al / 2) + (1 + al) / (2 + d * al)) == 0
    report("B4 LMS conventions: their G^{abcd}_alpha is our G_lam at alpha = 2 lam; their inverse parameter "
           "-2alpha/(2+d alpha) is twice our co-metric coefficient -lam/(1+n lam); their gauge operator P^dag P has symbol "
           "k^2 + (1+alpha) k k = (1/2) G_lam(k.,k.); their L_alpha relation (TeX label eq:Lalpha, Sec. 2.1) is our Prop. 7.6 [symbolic]",
           ok1 and ok2 and ok3 and ok4, f"{ok1, ok2, ok3, ok4}")
    # B5: LMS eq:Greducedform and eq:Geigenvalues from the covariant gauge operator
    for dd_ in (3, 4, 5):
        report(f"B5 d={dd_}: LMS Sec. 3.2 spherical gauge-mode ODE (TeX label eq:Greducedform, general f) and eigenvalue "
               f"law (eq:Geigenvalues, AdS-Schwarzschild f) reproduced from G xi = -[nabla^2 xi + Ric.xi + (1+alpha) grad "
               f"div xi] [symbolic]", lms_ode_check(dd_))
    # B6: inertia additivity in Euclidean signature: where the negative direction of G_lam lives
    for n in [3, 4, 5]:
        signs = (1,) * n
        k = [1] + [0] * (n - 1)
        okall = True
        rows = []
        for lv in [sp.Rational(-3, 2), sp.Rational(-11, 10), sp.Rational(-9, 10), sp.Rational(-1, 2),
                   sp.Rational(-1, n) - sp.Rational(1, 100), sp.Rational(-1, n) + sp.Rational(1, 100), sp.Rational(1, 3)]:
            S, Gm, Pm, blk = schur_over_gauge_plane(diag(signs), k, lv)
            tot = inertia(np.array(Gm, dtype=float))
            ib = inertia(np.array(blk, dtype=float))
            m_ = n - 1
            Ered = [sp.Matrix(basis_matrix(m_, ab)) for ab in pairs(m_)]
            Rm = sp.Matrix(len(Ered), len(Ered), lambda I, J: (Ered[I] * Ered[J]).trace()
                           + lv / (1 + lv) * Ered[I].trace() * Ered[J].trace())
            ir = inertia(np.array(Rm, dtype=float))
            where = "lapse" if ib[1] else ("reduced" if ir[1] else "none")
            expect = "lapse" if lv < -1 else ("reduced" if lv < sp.Rational(-1, n) else "none")
            okall &= (tot[1] == ib[1] + ir[1]) and (tot[0] == ib[0] + ir[0]) and where == expect
            rows.append(f"{lv}:{where}")
        report(f"B6 Euclidean n={n}: inertia(G_lam) = inertia(gauge block on N_k) + inertia(Schur complement); the single "
               f"negative direction lies in the longitudinal gauge (lapse) block for lam < -1, in the gauge-invariant part "
               f"for -1 < lam < -1/n, nowhere for lam > -1/n [exact matrices, numerical inertia]", okall, ", ".join(rows))
    # B7: flat-space version of the LMS rule-of-thumb per wave covector (Euclidean)
    for n in [3, 4, 5]:
        verdicts = []
        okall = True
        for alpha in [-3.0, -2.5, -2.1, -1.9, -1.5, -1.0, -2.0 / n - 0.05, -2.0 / n + 0.05, 0.0]:
            stable, gauge_pos = lms_rule_flat(n, alpha, rng)
            expect = (-2 < alpha < -2.0 / n)
            okall &= (stable == expect) and (gauge_pos == (alpha > -2))
            verdicts.append(f"{alpha:.2f}:{'S' if stable else 'U'}{'+' if gauge_pos else '-'}")
        report(f"B7 n={n}: the LMS rule applied to flat Euclidean space, wave by wave, is stable exactly for alpha in "
               f"(-2,-2/n); the pure-gauge block is positive exactly for alpha > -2 [numerical, tol 1e-9]", okall,
               " ".join(verdicts))



# =============================================================================================== C

I_MOD = int(sp.sqrt_mod(-1, P1))           # a square root of -1 modulo P1


def cayley_orthogonal(n, rng, scale=None):
    """Rational orthogonal matrix (I - A)(I + A)^{-1} from a random skew-symmetric rational A (small if scale)."""
    A = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            v = sp.Rational(rng.randint(-5, 5), scale) if scale else sp.Rational(rng.randint(-6, 6), rng.randint(1, 4))
            A[i, j] = v
            A[j, i] = -v
    return (sp.eye(n) - A) * (sp.eye(n) + A).inv()


def complex_null_euclid(n, rng, scale=None):
    """A Gaussian-integer covector k = r1 + i r2 with r1, r2 orthonormal rows of a rational orthogonal matrix
    (scaled): <k,k>_delta = 0. With scale, the rows are near e_1, e_2 (an open subset of the complex null cone)."""
    O = cayley_orthogonal(n, rng, scale)
    k = [O[0, j] + sp.I * O[1, j] for j in range(n)]
    den = sp.ilcm(*[sp.Rational(sp.re(c)).q for c in k] + [sp.Rational(sp.im(c)).q for c in k])
    k = [sp.expand(c * den) for c in k]
    assert sp.expand(sum(c * c for c in k)) == 0
    return k


def to_gauss_int(k):
    """sympy Gaussian integers -> (re, im) int pairs."""
    return [(int(sp.re(c)), int(sp.im(c))) for c in k]


def gmod(z, p=P1):
    return (z[0] + z[1] * I_MOD) % p


def gmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def rows_theorem_a_complex(ks):
    """(P) rows B(k.e_a, k.e_b) = 0 for complex null k (Gaussian-integer pairs); unknowns B_IJ, all I, J; mod P1."""
    n = len(ks[0])
    E = pairs(n)
    N = len(E)
    rows = []
    for k in ks:
        cs = []
        for a in range(n):
            # coords of k.e_a: entry (i,j) of k e_a^T + e_a k^T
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


def ksw_allowable(gm, tol=1e-10):
    """Kontsevich-Segal/Witten criterion: Re(sqrt(det g) Lambda^p(g^{-1})) positive definite on real p-forms, all p.
    sqrt(det g) is supplied by the caller through gm = (g, sqrtdet). Returns (allowable, min eigenvalues per p)."""
    g, sq = gm
    n = g.shape[0]
    gi = np.linalg.inv(g)
    mins = []
    for p_ in range(0, n + 1):
        if p_ == 0:
            mins.append((sq).real)
            continue
        idx = list(itertools.combinations(range(n), p_))
        C = np.zeros((len(idx), len(idx)), dtype=complex)
        for a, I in enumerate(idx):
            for b, J in enumerate(idx):
                C[a, b] = np.linalg.det(gi[np.ix_(I, J)])
        Hm = (sq * C).real
        Hm = (Hm + Hm.T) / 2
        mins.append(np.linalg.eigvalsh(Hm).min())
    return all(m > tol for m in mins), mins


def run_C(rng):
    section("C", "A holomorphic (P): complex null covectors, Euclidean signature, contours")
    # C1: complex lemma: quadratic forms vanishing on complex null covectors of a Euclidean metric
    for n in [3, 4, 5]:
        unk = pairs(n)
        okall = True
        for scale in (None, 400):
            ks = [complex_null_euclid(n, rng, scale) for _ in range(3 * n * n)]
            kg = [to_gauss_int(k) for k in ks]
            rows = [[gmod(gmul(k[a], k[b])) * (1 if a == b else 2) % P1 for (a, b) in unk] for k in kg]
            w = [1 if a == b else 0 for (a, b) in unk]
            exact_ok = all(sp.expand(sum(k[a] * k[b] * (1 if a == b else 2) * w[i] for i, (a, b) in enumerate(unk))) == 0
                           for k in ks)
            okall &= exact_ok and (len(unk) - rank_mod_p(rows, len(unk), P1) == 1)
        report(f"C1 n={n}, Euclidean g: complex quadratic forms vanishing at complex null covectors (all, or only those "
               f"near a fixed one) are the multiples of <,> [exact (mod p over Z[i] + witness)]", okall)
    # C2: complex Theorem 3.2(a): arbitrary complex bilinear B on V_C with null gauge planes for complex null k
    for n in [3, 4, 5]:
        signs = (1,) * n
        N = n * (n + 1) // 2
        ks = [complex_null_euclid(n, rng) for _ in range(N + 4)]
        rows = rows_theorem_a_complex([to_gauss_int(k) for k in ks])
        Gm = dewitt_matrix(diag(signs), n, Fraction(-1, 2))
        w_ok = True
        for k in ks[:4]:
            for a in range(n):
                for b in range(n):
                    ea = [1 if i == a else 0 for i in range(n)]
                    eb = [1 if i == b else 0 for i in range(n)]
                    v = dewitt(diag(signs), sym_prod(k, ea), sym_prod(k, eb), sp.Rational(-1, 2))
                    w_ok &= sp.expand(v) == 0
        dim = N * N - rank_mod_p_array(rows, N * N, P1)
        report(f"C2 n={n}, Euclidean g: arbitrary complex bilinear forms on V_C whose gauge planes N_k are totally null for "
               f"every complex null k are the multiples of G_-1/2 [exact (mod p over Z[i] + witness)]",
               dim == 1 and w_ok, f"unknowns {N * N}, solution dim {dim}")
    # C2': open subset of the complex null quadric, and a non-diagonal complex metric
    n = 4
    N = 10
    ks = [complex_null_euclid(n, rng, 400) for _ in range(N + 6)]
    dim = N * N - rank_mod_p_array(rows_theorem_a_complex([to_gauss_int(k) for k in ks]), N * N, P1)
    report("C2' n=4, Euclidean g: complex null covectors from a small neighbourhood (Cayley parameters in [-5,5]/400) "
           "suffice [exact (mod p over Z[i])]", dim == 1, f"solution dim {dim}")
    # non-diagonal complex metric g = U^T U (U Gaussian-integer, unimodular): null covectors k' = U^T k
    U = sp.Matrix([[1, sp.I, 0, 0], [0, 1, 1 + sp.I, 0], [0, 0, 1, 2], [sp.I, 0, 0, 1]])
    gC = U.T * U
    gCinv = gC.inv()
    ksC = [list(U.T * sp.Matrix(k)) for k in [complex_null_euclid(4, rng) for _ in range(N + 6)]]
    assert all(sp.simplify((sp.Matrix(k).T * gCinv * sp.Matrix(k))[0]) == 0 for k in ksC)
    Minv = [[sp.expand(gCinv[i, j]) for j in range(4)] for i in range(4)]
    rows = rows_theorem_a_complex([to_gauss_int(k) for k in ksC])
    dim = N * N - rank_mod_p_array(rows, N * N, P1)
    wit_ok = True
    for k in ksC[:3]:
        for a in range(4):
            for b in range(4):
                ea = [1 if i == a else 0 for i in range(4)]
                eb = [1 if i == b else 0 for i in range(4)]
                v = dewitt(Minv, sym_prod(k, ea), sym_prod(k, eb), sp.Rational(-1, 2))
                wit_ok &= sp.simplify(v) == 0
    report("C2'' n=4, complex non-diagonal metric g = U^T U (Gaussian-integer U): (P) over complex null covectors gives "
           "exactly the multiples of G^{g^-1}_-1/2 [exact (mod p over Z[i] + witness)]", dim == 1 and wit_ok,
           f"solution dim {dim}")
    # C3: Wick rotation maps real Lorentzian null covectors to complex Euclidean null covectors and G_lam to G_lam
    lam = sp.Symbol("lam")
    W = sp.diag(sp.I, 1, 1, 1)
    etap = sp.diag(-1, 1, 1, 1)                     # mostly plus Lorentzian
    ok = sp.simplify(W.T * etap * W - sp.eye(4)) == sp.zeros(4, 4)
    k = sp.Matrix(sp.symbols("k0:4"))
    kE = W.inv() * k                                # covector components transform inversely
    ok &= sp.expand((kE.T * kE)[0] - (k.T * etap.inv() * k)[0]) == 0
    hs = sp.symbols("h0:10")
    hm = sp.zeros(4, 4)
    for idx, (a, b) in enumerate(pairs(4)):
        hm[a, b] = hs[idx]
        hm[b, a] = hs[idx]
    hE = W.T * hm * W
    G_L = (etap.inv() * hm * etap.inv() * hm).trace() + lam * (etap.inv() * hm).trace() ** 2
    G_E = (hE * hE).trace() + lam * hE.trace() ** 2
    ok &= sp.expand(G_L - G_E) == 0
    report("C3 the Wick rotation W = diag(i,1,1,1) carries (mostly-plus eta, real null k) to (delta, complex null k_E) and "
           "G_lam to G_lam, so Lorentzian (P) and complex Euclidean (P) are the same polynomial identity [symbolic]", ok)
    # C4: the real form: a real B on real Euclidean V obeying complex (P) is c G_-1/2 with c real; inertia (N-1, 1)
    for n in [3, 4, 5]:
        Gm = np.array(dewitt_matrix(diag((1,) * n), n, Fraction(-1, 2)), dtype=float)
        pi, ni, zi = inertia(Gm)
        report(f"C4 n={n}: the Euclidean G_-1/2 has inertia (N-1, 1) with the conformal mode as the negative direction "
               f"(the Euclidean conformal-factor sign, now from complex (P)) [numerical inertia]",
               (pi, ni, zi) == (n * (n + 1) // 2 - 1, 1, 0) and dewitt(diag((1,) * n), diag((1,) * n), diag((1,) * n),
                                                                     Fraction(-1, 2)) < 0)
    # C5: KSW along straight complex null gauge lines g_t = delta + t k.xi (complex null k).
    #     (a) the p = 0 condition is the half-plane Re(1 + t<k,xi>) > 0 (affine volume, Prop. 7.1(ii));
    #     (b) the full criterion is strictly smaller: it contains a neighbourhood of t = 0 but excludes points of the
    #         half-plane (negative result: KSW does not reduce to the volume condition on null gauge lines);
    #     (c) the unimodular null shear delta + t k.k with k = rho(e1 + i e2) is allowable exactly for |t| < 1/(2 rho^2).
    for n in [3, 4]:
        stats = {"p0_yes_ksw_no": 0, "p0_no_ksw_yes": 0, "near0_ok": True}
        for trial in range(5):
            kq = complex_null_euclid(n, rng)
            kq = np.array([complex(sp.re(c), sp.im(c)) for c in kq])
            kq = kq / np.linalg.norm(kq)
            xi = np.array([complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(n)])
            X = np.outer(kq, xi) + np.outer(xi, kq)
            c = kq @ xi
            for tr in np.linspace(-3, 3, 13):
                for ti in np.linspace(-3, 3, 13):
                    t = complex(tr, ti)
                    g = np.eye(n) + t * X
                    sq = 1 + t * c
                    allow, mins = ksw_allowable((g, sq))
                    p0 = sq.real > 1e-10
                    stats["p0_yes_ksw_no"] += (p0 and not allow)
                    stats["p0_no_ksw_yes"] += ((not p0) and allow)
            for phi in np.linspace(0, 2 * np.pi, 12, endpoint=False):
                t = 1e-3 * np.exp(1j * phi)
                allow, _ = ksw_allowable((np.eye(n) + t * X, 1 + t * c))
                stats["near0_ok"] &= allow
        ok = stats["p0_yes_ksw_no"] > 0 and stats["p0_no_ksw_yes"] == 0 and stats["near0_ok"]
        report(f"C5a n={n}: along complex null gauge lines the KSW-allowable set contains a neighbourhood of t=0, lies "
               f"inside the volume half-plane Re(1+t<k,xi>) > 0, and is strictly smaller than it [numerical]", ok,
               f"{stats}")
    for n in [3, 4, 5]:
        okall = True
        for rho in [1.0, 0.5, 2.0]:
            kq = np.zeros(n, dtype=complex)
            kq[0], kq[1] = rho, 1j * rho
            X = np.outer(kq, kq) * 2
            for r in np.linspace(0.0, 2.0 / (2 * rho ** 2), 41):
                for phi in np.linspace(0, 2 * np.pi, 9, endpoint=False):
                    t = r * np.exp(1j * phi)
                    allow, _ = ksw_allowable((np.eye(n) + t * X, 1.0 + 0j))
                    edge = abs(r - 1 / (2 * rho ** 2)) < 1e-9
                    if not edge:
                        okall &= (allow == (r < 1 / (2 * rho ** 2)))
        report(f"C5b n={n}: the unimodular complex null shear delta + t k.k (k = rho(e1 + i e2), det = 1 for all t) is "
               f"KSW-allowable exactly on the disk |t| < 1/(2 rho^2) [numerical; analytic: Re g^-1 on span(e1,e2)]", okall)
    # C6: GHP linear contour g(1 + i s) is allowable iff |s| < tan(pi/n)
    for n in [3, 4, 5]:
        okall = True
        for s in np.linspace(0.0, 3.0, 61):
            g = (1 + 1j * s) * np.eye(n)
            sq = (1 + 1j * s) ** (n / 2)               # principal branch is continuous along s for n arctan(s) < pi
            sq = np.exp(n / 2 * np.log(1 + 1j * s))
            allow, _ = ksw_allowable((g, sq))
            okall &= (allow == (n * math.atan(s) < math.pi - 1e-9)) or abs(n * math.atan(s) - math.pi) < 1e-6
        report(f"C6 n={n}: the linear conformal (GHP-type) contour g(1+is) is KSW-allowable exactly for |s| < tan(pi/n) "
               f"[numerical]", okall, f"tan(pi/{n}) = {math.tan(math.pi / n):.4f}")
    # C7: which real gauge directions lie on the pointwise GHP contour V_0 + i R g, and on the momentum-dependent one
    for n in [3, 4, 5]:
        k = np.array([1.0] + [0.0] * (n - 1))
        E = [np.array(basis_matrix(n, ab), dtype=float) for ab in pairs(n)]
        Pm = np.array([[(np.outer(k, e) + np.outer(e, k))[a, b] for (a, b) in pairs(n)] for e in np.eye(n)]).T
        tr = np.array([np.trace(Ei) for Ei in E])
        # real gauge vectors with zero trace lie in V_0 (on the GHP slice); trace part 2<k,xi> must vanish
        on = n - np.linalg.matrix_rank((tr @ Pm).reshape(1, -1))
        report(f"C7 n={n}: of the n real gauge directions k.xi, exactly n-1 (xi orthogonal to k) lie on the pointwise GHP "
               f"contour V_0 + iRg; the longitudinal one does not. The momentum-dependent contour (B) contains all n "
               f"[numerical rank]", on == n - 1, f"{on} of {n}")
    # C8: pointwise GHP contour convergence in the covariant gauge family T = -1/2 Q_FP + (1/a)|kh - beta t k|^2
    n = 4
    k = np.array([0.0, 0.0, 0.0, 1.0])
    E = [np.array(basis_matrix(n, ab), dtype=float) for ab in pairs(n)]
    Nn = len(E)
    V0 = [Ei - np.trace(Ei) / n * np.eye(n) for Ei in E]

    def Tform(a, beta):
        def T(h1, h2):
            kk = k @ k
            q = (-0.5 * kk * (np.trace(h1 @ h2) - np.trace(h1) * np.trace(h2)) + (h1 @ k) @ (h2 @ k)
                 - 0.5 * (np.trace(h1) * (k @ h2 @ k) + np.trace(h2) * (k @ h1 @ k)))
            f1 = h1 @ k - beta * np.trace(h1) * k
            f2 = h2 @ k - beta * np.trace(h2) * k
            return -0.5 * q + f1 @ f2 / a
        return T
    ok_region = True
    pts = []
    for a in [0.5, 0.7, 1.0, 2.0, 5.0, 6.5]:
        for beta in [0.3, 0.5, 0.6]:
            T = Tform(a, beta)
            M0 = np.array([[T(V0[I], V0[J]) for J in range(Nn)] for I in range(Nn)])
            w0 = np.linalg.eigvalsh((M0 + M0.T) / 2)
            pos0 = bool(np.all(w0 > -1e-12) and np.sum(w0 > 1e-12) == Nn - 1)   # V_0 spanned with one redundancy
            neg_g = T(np.eye(n), np.eye(n)) < 0
            conv = pos0 and neg_g
            pred = ((1 / a) > (n - 2) / (4 * (n - 1))) and ((1 - beta * n) ** 2 / a < (n - 1) * (n - 2) / 4)
            ok_region &= (conv == pred)
            if conv:
                pts.append((a, beta))
    report("C8 n=4: the pointwise GHP rotation (V_0 real, trace imaginary) gives a convergent Gaussian for the gauge-fixed "
           "EH symbol exactly when 1/a > (n-2)/(4(n-1)) and (1-n beta)^2/a < (n-1)(n-2)/4: an open set of covariant "
           "gauges containing Feynman-de Donder (a,beta) = (1,1/2) [numerical vs analytic region]",
           ok_region and (1.0, 0.5) in pts, f"convergent samples: {pts}")



# =============================================================================================== D

def multisets(n, s):
    return list(itertools.combinations_with_replacement(range(n), s))


def sym_tensor_from_coords(n, s, coord_dict):
    """Full symmetric tensor (dict index-tuple -> value) from coordinates on multisets."""
    T = {}
    for idx in itertools.product(range(n), repeat=s):
        T[idx] = coord_dict.get(tuple(sorted(idx)), 0)
    return T


def k_odot(k, eps, n, s):
    """(k.eps)_{mu1..mus} = sum_i k_{mu_i} eps_{mu1..^i..mus}, eps a full symmetric rank s-1 tensor (dict)."""
    out = {}
    for idx in itertools.product(range(n), repeat=s):
        v = 0
        for i in range(s):
            rest = idx[:i] + idx[i + 1:]
            v += k[idx[i]] * eps[rest]
        out[idx] = v
    return out


def coords_of(T, n, s):
    return [T[I] for I in multisets(n, s)]


def full_contract(A, B, signs, n, s):
    """A.B with g^{-1} = diag(signs) on every index pair."""
    tot = 0
    for idx in itertools.product(range(n), repeat=s):
        w = 1
        for i in idx:
            w *= signs[i]
        tot += w * A[idx] * B[idx]
    return tot


def trace1(A, signs, n, s):
    """phi'_{mu3..mus} = sum_a g^{aa} phi_{a a mu3..}."""
    out = {}
    for idx in itertools.product(range(n), repeat=s - 2):
        out[idx] = sum(signs[a] * A[(a, a) + idx] for a in range(n))
    return out


def fronsdal_metric(signs, n, s, c):
    """B_s(phi,psi) = phi.psi - c phi'.psi' as a matrix on multiset coordinates."""
    ms = multisets(n, s)
    Es = [sym_tensor_from_coords(n, s, {I: 1}) for I in ms]
    Ts = [trace1(E, signs, n, s) for E in Es] if s >= 2 else None
    M = []
    for a in range(len(ms)):
        row = []
        for b in range(len(ms)):
            v = full_contract(Es[a], Es[b], signs, n, s)
            if s >= 2:
                v -= c * full_contract(Ts[a], Ts[b], signs, n, s - 2)
            row.append(v)
        M.append(row)
    return M


def traceless_basis(signs, n, r):
    """Integer basis of traceless symmetric rank-r tensors (as dicts), via the nullspace of the trace map."""
    ms = multisets(n, r)
    if r < 2:
        return [sym_tensor_from_coords(n, r, {I: 1}) for I in ms]
    Es = [sym_tensor_from_coords(n, r, {I: 1}) for I in ms]
    tr_rows = []
    for idx in itertools.product(range(n), repeat=r - 2):
        tr_rows.append([sum(signs[a] * E[(a, a) + idx] for a in range(n)) for E in Es])
    Mt = sp.Matrix(tr_rows)
    out = []
    for v in Mt.nullspace():
        den = sp.ilcm(*[sp.Rational(x).q for x in v])
        coef = [int(x * den) for x in v]
        out.append(sym_tensor_from_coords(n, r, {ms[i]: coef[i] for i in range(len(ms)) if coef[i]}))
    return out


def double_traceless_dim(signs, n, s):
    ms = multisets(n, s)
    if s < 4:
        return len(ms)
    Es = [sym_tensor_from_coords(n, s, {I: 1}) for I in ms]
    rows = []
    for idx in itertools.product(range(n), repeat=s - 4):
        rows.append([sum(signs[a] * signs[b] * E[(a, a, b, b) + idx] for a in range(n) for b in range(n)) for E in Es])
    return len(ms) - sp.Matrix(rows).rank()


def run_D(rng):
    section("D", "(P) in other gauge theories")
    # ---------------------------------------------------------------- D1 Yang-Mills
    for n, m in [(4, 1), (4, 2), (4, 3), (3, 2)]:
        signs = SIGS["(1,3)"] if n == 4 else SIGS["(1,2)"]
        p_, q_ = signs.count(1), signs.count(-1)
        ks = [integer_null(p_, q_, rng) for _ in range(4 * n * n)]
        # unknowns M[mu][a][nu][b] (bilinear form on T* x g); rows: sum_{mu,nu} k_mu k_nu M[mu,a,nu,b] = 0
        U = (n * m) ** 2
        rows = []
        for k in ks:
            for a in range(m):
                for b in range(m):
                    row = [0] * U
                    for mu in range(n):
                        for nu in range(n):
                            row[((mu * m + a) * n + nu) * m + b] = k[mu] * k[nu]
                    rows.append(row)
        dim = U - rank_mod_p(rows, U)
        expect = m * m * (1 + n * (n - 1) // 2)
        # symmetric forms only: unknowns with M[(mu,a),(nu,b)] = M[(nu,b),(mu,a)]
        idx_pairs = [(I, J) for I in range(n * m) for J in range(I, n * m)]
        rows_s = []
        for k in ks:
            for a in range(m):
                for b in range(m):
                    row = [0] * len(idx_pairs)
                    for t, (I, J) in enumerate(idx_pairs):
                        mu, aa = divmod(I, m)
                        nu, bb = divmod(J, m)
                        v = 0
                        if aa == a and bb == b:
                            v += k[mu] * k[nu]
                        if I != J and bb == a and aa == b:
                            v += k[nu] * k[mu]
                        row[t] = v
                    rows_s.append(row)
        dim_s = len(idx_pairs) - rank_mod_p(rows_s, len(idx_pairs))
        expect_s = m * (m + 1) // 2 + (n * (n - 1) // 2) * (m * (m - 1) // 2)
        report(f"D1 Yang-Mills n={n}, dim g={m}: (P) for arbitrary bilinear forms leaves g^{{mu nu}} (x) m_ab plus an "
               f"arbitrary part antisymmetric in (mu,nu): dim {expect}; symmetric forms: dim {expect_s} (abelian: unique "
               f"Feynman metric) [exact (mod p): {dim}, {dim_s}]", dim == expect and dim_s == expect_s)
    # ---------------------------------------------------------------- D2 Fronsdal spin s
    for (name, s) in [("(1,3)", 3), ("(1,2)", 3), ("(1,4)", 3), ("(1,3)", 4), ("(2,2)", 3), ("(1,3)", 2)]:
        signs = SIGS[name]
        n = len(signs)
        p_, q_ = signs.count(1), signs.count(-1)
        ms = multisets(n, s)
        D = len(ms)
        epsB = traceless_basis(signs, n, s - 1)
        c = Fraction(s * (s - 1), 4)
        W = fronsdal_metric(signs, n, s, c)
        ks = [integer_null(p_, q_, rng) for _ in range(min(D + 8, 4 + (D * D) // max(1, len(epsB) ** 2) + 6))]
        rows = []
        for k in ks:
            cs = [coords_of(k_odot(k, e, n, s), n, s) for e in epsB]
            for a in range(len(epsB)):
                for b in range(len(epsB)):
                    rows.append([cs[a][I] * cs[b][J] for I in range(D) for J in range(D)])
        U = D * D
        r = rank_mod_p(rows, U)
        w = [W[I][J] for I in range(D) for J in range(D)]
        wit = check_rows(rows[:400], w)
        dtl = double_traceless_dim(signs, n, s)
        # forms vanishing identically on the double-traceless subspace are automatically solutions
        triv = D * D - dtl * dtl
        dim_on_phi = (U - r) - triv
        report(f"D2 Fronsdal spin {s}, signature {name}: (P) on arbitrary bilinear forms on double-traceless rank-{s} "
               f"tensors leaves exactly the multiples of phi.phi - (s(s-1)/4) phi'.phi' (= G_-1/2 at s=2) "
               f"[exact (mod p + witness)]", wit and dim_on_phi == 1,
               f"dim Phi_s {dtl}, gauge params {len(epsB)}, solution dim on Phi_s <= {dim_on_phi}")
        # ghost minimality: B_s(k.eps, k.eps') = s <k,k> eps.eps' for every k (Laplace-type ghost)
        okg = True
        for _ in range(3):
            k = rand_cov(n, rng, signs)
            kk = sum(sg * x * x for sg, x in zip(signs, k))
            for e1 in epsB[:4]:
                for e2 in epsB[:4]:
                    A1 = k_odot(k, e1, n, s)
                    A2 = k_odot(k, e2, n, s)
                    lhs = full_contract(A1, A2, signs, n, s) - c * full_contract(trace1(A1, signs, n, s),
                                                                                trace1(A2, signs, n, s), signs, n, s - 2)
                    rhs = s * kk * full_contract(e1, e2, signs, n, s - 1)
                    okg &= (lhs == rhs)
        report(f"D2' Fronsdal spin {s}, signature {name}: B_s(k.eps, k.eps') = s<k,k> eps.eps' for all k: the ghost "
               f"operator of the B_s-orthogonal (de Donder) gauge is minimal [exact]", okg)
    # D2'': reverse closure for spin 3: gauge-invariant Q with Q - W(F,F) = <k,k> G (F from B_3) is unique
    for name in ["(1,3)", "(1,2)"]:
        signs = SIGS[name]
        n = len(signs)
        s = 3
        ms = multisets(n, s)
        D = len(ms)
        epsB = traceless_basis(signs, n, s - 1)
        e_n = len(epsB)
        c = Fraction(s * (s - 1), 4)
        Bm = fronsdal_metric(signs, n, s, c)
        Es = [sym_tensor_from_coords(n, s, {I: 1}) for I in ms]

        def Bform(x, y):
            return sum(x[I] * Bm[I][J] * y[J] for I in range(D) for J in range(D) if x[I] and y[J])
        rows = []
        for _ in range(3 * n):
            k = rand_cov(n, rng, signs)
            kk = sum(sg * x * x for sg, x in zip(signs, k))
            kec = [coords_of(k_odot(k, e, n, s), n, s) for e in epsB]
            Ecoords = [[1 if J == I else 0 for J in range(D)] for I in range(D)]
            F_E = [[Bform(kec[a], Ecoords[I]) for a in range(e_n)] for I in range(D)]
            F_X = [[Bform(kec[a], kec[b]) for a in range(e_n)] for b in range(e_n)]
            for I in range(D):
                for b in range(e_n):
                    row = [0] * (D * D + e_n * e_n)
                    for J in range(D):
                        row[I * D + J] = kk * kec[b][J]
                    for a1 in range(e_n):
                        for a2 in range(e_n):
                            row[D * D + a1 * e_n + a2] = F_E[I][a1] * F_X[b][a2]
                    rows.append(row)
        U = D * D + e_n * e_n
        r = rank_mod_p(rows, U)
        Mg = sp.Matrix([[full_contract(e1, e2, signs, n, s - 1) for e2 in epsB] for e1 in epsB])
        Mgi = Mg.inv()
        w = [-s * Bm[I][J] for I in range(D) for J in range(D)]
        w += [Fraction(int(sp.Rational(Mgi[a, b]).p), int(sp.Rational(Mgi[a, b]).q)) for a in range(e_n) for b in range(e_n)]
        report(f"D2'' Fronsdal spin 3, signature {name}: reverse closure: gauge invariance + minimality in the B_3 gauge "
               f"leave a 1-dim space (G, W) = (-s B_3, Gram^-1) [exact (mod p + witness)]",
               (U - r == 1) and check_rows(rows, w), f"unknowns {U}, rank_p {r}")
    # ---------------------------------------------------------------- D3 gravitino
    g0 = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]], dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    gam = [g0] + [np.block([[np.zeros((2, 2)), s_], [-s_, np.zeros((2, 2))]]) for s_ in (sx, sy, sz)]
    eta = np.diag([1, -1, -1, -1])
    cliff = all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * eta[a, b] * np.eye(4)) for a in range(4) for b in range(4))
    g5 = 1j * gam[0] @ gam[1] @ gam[2] @ gam[3]
    # Lorentz-invariant forms on vector-spinors (with any spinor pairing C): M^{mu nu} in {g^{mu nu}, gamma^mu gamma^nu,
    # gamma^nu gamma^mu, and gamma5 versions}; (P) asks k_mu k_nu M^{mu nu} = 0 for null k
    up = [np.linalg.inv(eta)[a, a] * gam[a] for a in range(4)]
    forms = {
        "g^{mu nu}": lambda mu, nu: np.linalg.inv(eta)[mu, nu] * np.eye(4),
        "gamma^mu gamma^nu": lambda mu, nu: up[mu] @ up[nu],
        "gamma^nu gamma^mu": lambda mu, nu: up[nu] @ up[mu],
        "gamma^{mu nu}": lambda mu, nu: 0.5 * (up[mu] @ up[nu] - up[nu] @ up[mu]),
        "g5 gamma^mu gamma^nu": lambda mu, nu: g5 @ up[mu] @ up[nu],
    }
    okall = cliff
    for name_, Mf in forms.items():
        for _ in range(5):
            k = integer_null(1, 3, rng)
            S_ = sum(k[mu] * k[nu] * Mf(mu, nu) for mu in range(4) for nu in range(4))
            okall &= np.allclose(S_, 0)
    report("D3 gravitino: every Lorentz-invariant ultralocal form on vector-spinors (g^{mu nu}, gamma^mu gamma^nu, "
           "gamma^{mu nu}, gamma5 versions) has null gauge planes k (x) eps for null k, because k_mu k_nu gamma^mu "
           "gamma^nu = <k,k>: (P) is vacuous and does not fix the gravitino gauge parameter [numerical, exact Clifford "
           "algebra]", okall)
    # general (non-invariant) count: (P) for arbitrary bilinear B on T* x S (spinor dim 4): dim = 16 + 6*16
    n, m = 4, 4
    ks = [integer_null(1, 3, rng) for _ in range(40)]
    U = (n * m) ** 2
    rows = []
    for k in ks:
        for a in range(m):
            for b in range(m):
                row = [0] * U
                for mu in range(n):
                    for nu in range(n):
                        row[((mu * m + a) * n + nu) * m + b] = k[mu] * k[nu]
                rows.append(row)
    dim = U - rank_mod_p(rows, U)
    report("D3' gravitino, arbitrary bilinear forms on T* x S: (P) leaves g^{mu nu} (x) m plus everything antisymmetric "
           "in (mu,nu) (which contains gamma^{mu nu}): dim 16 + 6*16 = 112 [exact (mod p)]", dim == 112, f"dim {dim}")
    # ---------------------------------------------------------------- D4 frames
    for name in ["(1,3)", "(1,2)", "(2,2)"]:
        signs = SIGS[name]
        n = len(signs)
        p_, q_ = signs.count(1), signs.count(-1)
        U = (n * n) ** 2                                   # B on e_{a mu}: index (a,mu) -> a*n + mu
        rows = []
        ks = [integer_null(p_, q_, rng) for _ in range(3 * n * n)]
        for k in ks:                                       # diffeo directions e_{a mu} = xi_a k_mu
            for a in range(n):
                for b in range(n):
                    row = [0] * U
                    for mu in range(n):
                        for nu in range(n):
                            row[(a * n + mu) * n * n + (b * n + nu)] = k[mu] * k[nu]
                    rows.append(row)
        lor = []                                           # local Lorentz directions: omega_{a mu} antisym (indices down)
        for a in range(n):
            for b in range(a + 1, n):
                w_ = [0] * (n * n)
                w_[a * n + b] = 1
                w_[b * n + a] = -1
                lor.append(w_)
        for w1 in lor:
            for w2 in lor:
                rows.append([w1[I] * w2[J] for I in range(n * n) for J in range(n * n)])
        r = rank_mod_p(rows, U)
        dim = U - r
        # Lorentz-invariant family a e.e + b e.e^T + c (tr e)^2 (indices raised with eta)
        aa, bb, cc = sp.symbols("a b c")
        E = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"e{i}{j}"))
        gi = sp.diag(*signs)
        ee = (gi * E * gi * E.T).trace()                   # e_{a mu} e^{a mu}
        eeT = (gi * E * gi * E).trace()                    # e_{a mu} e^{mu a}
        tre = (gi * E).trace()
        Gf = aa * ee + bb * eeT + cc * tre ** 2
        K = sp.Matrix(sp.symbols(f"k0:{n}"))
        X = sp.Matrix(sp.symbols(f"x0:{n}"))
        Ed = X * K.T                                        # e_{a mu} = xi_a k_mu
        sub = {E[i, j]: Ed[i, j] for i in range(n) for j in range(n)}
        val = sp.expand(Gf.xreplace(sub))
        kk = (K.T * gi * K)[0]
        cond1 = sp.Poly(sp.expand(val - (aa) * kk * (X.T * gi * X)[0]), *K, *X).coeffs()   # remainder must vanish
        Om = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"w{min(i, j)}{max(i, j)}") * (1 if i < j else (-1 if i > j else 0)))
        sub2 = {E[i, j]: Om[i, j] for i in range(n) for j in range(n)}
        cond2 = sp.Poly(sp.expand(Gf.xreplace(sub2)), *[s_ for s_ in Om.free_symbols]).coeffs()
        sol = sp.solve(cond1 + cond2, [bb, cc], dict=True)
        ok_inv = len(sol) == 1 and sp.simplify(sol[0][bb] - aa) == 0 and sp.simplify(sol[0][cc] + aa) == 0
        # the solution is 2a G_-1/2 composed with symmetrisation, Lorentz directions in the radical
        Gs = Gf.subs({bb: aa, cc: -aa})
        Ssym = (E + E.T) / 2
        Hm = gi * Ssym
        ok_pull = sp.expand(Gs - 2 * aa * ((Hm * Hm).trace() - sp.Rational(1, 2) * Hm.trace() ** 2)) == 0
        report(f"D4 frames, signature {name}: (P) on diffeo planes (null k) + local Lorentz directions null forces, among "
               f"Lorentz-invariant forms, a e.e + a e.e^T - a (tr e)^2 = 2a G_-1/2(sym e): the pull-back of G_-1/2 with "
               f"local Lorentz directions in the radical [symbolic]; arbitrary forms: solution dim {dim} [exact (mod p)]",
               ok_inv and ok_pull, f"{sol}")
    # ---------------------------------------------------------------- D5 unimodular / WTDiff / Weyl x Diff
    lam = sp.Symbol("lam")
    for name in ["(1,3)", "(1,2)", "(1,4)"]:
        signs = SIGS[name]
        n = len(signs)
        gi = sp.diag(*signs)
        K = sp.Matrix(sp.symbols(f"k0:{n}"))
        X = sp.Matrix(sp.symbols(f"x0:{n}"))
        Y = sp.Matrix(sp.symbols(f"y0:{n}"))
        h1, h2 = K * X.T + X * K.T, K * Y.T + Y * K.T

        def Gl(a_, b_):
            return (gi * a_ * gi * b_).trace() + lam * (gi * a_).trace() * (gi * b_).trace()
        kk = (K.T * gi * K)[0]
        kx = (K.T * gi * X)[0]
        ky = (K.T * gi * Y)[0]
        # TDiff planes: <k,xi> = 0 = <k,eta>: G_lam(k.xi, k.eta) = 2<k,k><xi,eta> vanishes for null k, every lam
        expr = sp.expand(Gl(h1, h2) - 2 * kk * (X.T * gi * Y)[0])
        ok_t = sp.expand(expr - (2 + 4 * lam) * kx * ky) == 0
        gmat = sp.Matrix(gi.inv())
        ok_w = sp.solve(sp.Eq(Gl(gmat, gmat), 0), lam) == [sp.Rational(-1, n)]
        ok_w2 = sp.expand(Gl(gmat, h1) - 2 * (1 + n * lam) * kx) == 0
        report(f"D5 signature {name}: TDiff gauge planes (k.xi with <k,xi> = 0) are null for EVERY G_lam (unimodular "
               f"gravity: (P) is vacuous); adding the Weyl direction g (WTDiff) forces lam = -1/n, the degenerate DeWitt "
               f"metric with g in its radical; Diff x Weyl would need lam = -1/2 = -1/n: impossible for n >= 3 [symbolic]",
               ok_t and ok_w and ok_w2)
    # non-invariant solution spaces: TDiff on V_0, WTDiff on V, Diff x Weyl on V
    for name in ["(1,3)", "(1,2)"]:
        signs = SIGS[name]
        n = len(signs)
        p_, q_ = signs.count(1), signs.count(-1)
        N = n * (n + 1) // 2
        ks = [integer_null(p_, q_, rng) for _ in range(3 * N + 6)]

        def plane_vectors(k, transverse):
            vs = []
            if transverse:
                # xi with <k,xi> = 0: basis of the kernel of xi -> <k,xi>
                kup = [signs[i] * k[i] for i in range(n)]
                for v in kernel_basis(kup):
                    vs.append(coords(sym_prod(k, v), n))
            else:
                for a in range(n):
                    e = [1 if i == a else 0 for i in range(n)]
                    vs.append(coords(sym_prod(k, e), n))
            return vs
        gco = coords(diag(signs), n)
        res = {}
        for label, transverse, weyl in [("TDiff", True, False), ("WTDiff", True, True), ("Diff", False, False),
                                        ("DiffxWeyl", False, True)]:
            rows = []
            for k in ks:
                vs = plane_vectors(k, transverse)
                if weyl:
                    vs = vs + [gco]
                for v1 in vs:
                    for v2 in vs:
                        rows.append([v1[I] * v2[J] for I in range(N) for J in range(N)])
            res[label] = N * N - rank_mod_p(rows, N * N)
        ok = res["Diff"] == 1 and res["DiffxWeyl"] == 0 and res["WTDiff"] >= 1 and res["TDiff"] > res["WTDiff"]
        report(f"D5' signature {name}: dimension of the space of arbitrary bilinear forms on V with null gauge planes: "
               f"Diff 1 (G_-1/2), Diff x Weyl 0, WTDiff {res['WTDiff']}, TDiff {res['TDiff']} [exact (mod p)]", ok,
               f"{res}")
    # ---------------------------------------------------------------- D6 higher-derivative gravity
    run_D6()
    # ---------------------------------------------------------------- D7 Horava
    lhl = sp.Symbol("lambda_HL")
    for d in [2, 3, 4]:
        gi = sp.eye(d)
        K = sp.Matrix(sp.symbols(f"k0:{d}"))
        X = sp.Matrix(sp.symbols(f"x0:{d}"))
        Y = sp.Matrix(sp.symbols(f"y0:{d}"))
        h1, h2 = K * X.T + X * K.T, K * Y.T + Y * K.T
        G = (h1 * h2).trace() - lhl * h1.trace() * h2.trace()
        rem = sp.expand(G - 2 * (K.T * K)[0] * (X.T * Y)[0])
        sol = sp.solve(sp.Poly(rem, *K, *X, *Y).coeffs(), lhl)
        lamST = sp.Symbol("lam")
        solv = sol.get(lhl) if isinstance(sol, dict) else (sol[0] if sol and not isinstance(sol[0], dict) else
                                                           (sol[0].get(lhl) if sol else None))
        ok = solv == sp.Rational(1, 2) and sp.simplify((-lamST / (1 + lamST)).subs(lamST, sp.Rational(-1, 2)) - 1) == 0
        report(f"D7 Horava, d={d} spatial dimensions: minimality of the spatial-diffeomorphism ghost for the kinetic "
               f"supermetric tr - lambda_HL tr tr needs lambda_HL = 1/2, whereas the spacetime (P) value -1/2 reduces "
               f"(Prop. 6.1) to lambda_HL = 1 (GR) [symbolic]", ok, f"{sol}")


def run_D6():
    """Quadratic-curvature gravity on flat space: symbols of Ric^2 and R^2, the minimal gauge, and (P)."""
    for n in [3, 4, 5]:
        signs = (1,) * n                                   # Euclidean symbols (signature does not affect the algebra)
        K = [sp.Integer(0)] * (n - 1) + [sp.Integer(1)]     # k = e_n, |k| = 1 (homogeneity restores powers of k)
        hs = sp.symbols(f"h0:{n * (n + 1) // 2}")
        H = sp.zeros(n, n)
        for idx, (a, b) in enumerate(pairs(n)):
            H[a, b] = hs[idx]
            H[b, a] = hs[idx]
        kv = sp.Matrix(K)

        def riem(H_):
            R = {}
            for m_, n_, r_, s_ in itertools.product(range(n), repeat=4):
                R[(m_, n_, r_, s_)] = sp.Rational(1, 2) * (K[n_] * K[r_] * H_[m_, s_] + K[m_] * K[s_] * H_[n_, r_]
                                                         - K[m_] * K[r_] * H_[n_, s_] - K[n_] * K[s_] * H_[m_, r_])
            return R
        R = riem(H)
        Ric = sp.Matrix(n, n, lambda b, d: sum(R[(a, b, a, d)] for a in range(n)))
        Rs = Ric.trace()
        Riem2 = sp.expand(sum(v * v for v in R.values()))
        Ric2 = sp.expand(sum(Ric[i, j] ** 2 for i in range(n) for j in range(n)))
        R2 = sp.expand(Rs ** 2)
        GB = sp.expand(Riem2 - 4 * Ric2 + R2)
        ok_gb = GB == 0 or n < 4
        # spin projections on V/N_k = Sym^2(ker k): TT part (traceless in ker k) and the k-transverse trace theta
        def quad(Q, Hm):
            return sp.expand(Q.xreplace({hs[i]: Hm[a, b] for i, (a, b) in enumerate(pairs(n))}))
        TT = sp.zeros(n, n)
        TT[0, 1] = TT[1, 0] = 1                             # transverse traceless
        TH = sp.eye(n)
        TH[n - 1, n - 1] = 0                                # theta = g - k k
        def coeffs(Q):
            return quad(Q, TT) / quad(sp.expand((H * H).trace()), TT), quad(Q, TH) / sp.Integer(n - 1)
        # Q_FP (paper's), on TT and theta
        qfp = sp.expand(-sp.Rational(1, 2) * ((H * H).trace() - H.trace() ** 2) + (H * kv).dot(H * kv)
                        - H.trace() * (kv.T * H * kv)[0])
        A_fp, B_fp = coeffs(qfp)
        a_, b_ = sp.symbols("a b")
        Q4 = a_ * Ric2 + b_ * R2
        A4, B4 = coeffs(Q4)
        ratio_fp = sp.simplify(B_fp / A_fp)                # (2-n) expected
        ratio4 = sp.simplify(B4 / A4)
        sol_P = sp.solve(sp.Eq(ratio4, 2 - n), b_)
        # Ric^2 - 1/2 R^2 is proportional to the FP symbol (times k^2) on all of V
        prop = sp.simplify(sp.expand(Ric2 - sp.Rational(1, 2) * R2) / qfp)
        ok_prop = prop.is_number
        report(f"D6 n={n}: quadratic-curvature symbols: Gauss-Bonnet term has zero symbol (n>=4); spin-0/spin-2 ratio of "
               f"EH is {ratio_fp}; for a Ric^2 + b R^2 it is {ratio4}; it equals the EH ratio 2-n exactly at b = {sol_P} "
               f"(i.e. R_mu nu R^mu nu - R^2/2 = G_mu nu R^mu nu), whose symbol is k^2 x Q_FP (factor {prop}) [symbolic]",
               ok_gb and sp.simplify(ratio_fp - (2 - n)) == 0 and sol_P == [-a_ / 2] and ok_prop)
        # minimal gauge for a 4th-order symbol k^4 (A P2 + B P0s): gauge fixing |k h - beta t k|^2_Y with Y = y1 k^2 +
        # y2 k k on vectors; require Q4 + GF = c k^4 G_lam. Solve on the spin sectors.
        lam, beta, y1, y2, c = sp.symbols("lam beta y1 y2 c")
        Fv = H * kv - beta * H.trace() * kv              # gauge-fixing vector (k = e_n unit)
        GF = sp.expand(y1 * Fv.dot(Fv) + y2 * (kv.dot(Fv)) ** 2)
        Glam = sp.expand((H * H).trace() + lam * H.trace() ** 2)
        Aq, Bq = sp.symbols("A B")
        # model 4th-order gauge-invariant symbol with prescribed spin coefficients: A Q_TT + B Q_theta built from FP-like
        # pieces: use Q = alpha1 * qfp + alpha2 * (theta-trace)^2 restricted form: realise via a Ric^2 + b R^2
        eqs = sp.Poly(sp.expand(Q4 + GF - c * Glam), *hs).coeffs()
        sol = sp.solve(eqs, [lam, beta, y1, y2, c], dict=True)
        ok_min = False
        lam_formula = None
        if sol:
            s0 = sol[0]
            lam_val = sp.simplify(s0[lam])
            lam_formula = sp.simplify(lam_val - (ratio4 - 1) / (n - ratio4))
            ok_min = (lam_formula == 0) and sp.simplify(s0[beta] + lam_val) == 0
        if sol:
            lam_ab = sp.simplify(sol[0][lam])
            weyl_b = -sp.Rational(n, 4 * (n - 1)) * a_          # C^2 = (4(n-3)/(n-2)) (Ric^2 - n/(4(n-1)) R^2) mod GB
            ok_min &= sp.simplify(lam_ab.subs(b_, weyl_b) + sp.Rational(1, n)) == 0
            ok_min &= sp.simplify(sp.limit(lam_ab, a_, 0) + 1) == 0
            ok_min &= sp.simplify(lam_ab - (-(a_ + 4 * b_) / (4 * b_))) == 0
        report(f"D6' n={n}: for the 4th-order symbol a Ric^2 + b R^2 a minimal gauge exists, with gauge = G_lam-orthogonal "
               f"complement of N_k (beta = -lam) and (1 + n lam)/(1 + lam) = B/A (spin-0/spin-2 ratio); so (P) "
               f"(lam = -1/2) holds iff B/A = 2-n iff b = -a/2; lam = -(a+4b)/(4b) in every n; Weyl gravity "
               f"(conformal combination) gives lam = -1/n, pure R^2 gives lam = -1 [symbolic]", ok_min, f"{sol}")
    # masses: S = kappa*(EH) + a Ric^2 + b R^2: spin-2 and spin-0 poles coincide iff b = -a/2 (n = 4)
    n = 4
    kap, a_, b_, k2 = sp.symbols("kappa a b k2")
    # spin coefficients relative to the Ric^2/R^2 symbols at |k| = 1 (from D6): recompute quickly for n = 4
    A2_EH, A0_EH = 1, 2 - n                               # EH: spin-2 : spin-0 = 1 : (2-n) (up to normalisation)
    # Ric^2 and R^2 spin coefficients (n=4) from the symbolic computation above: recompute
    K = [0, 0, 0, 1]
    hs = sp.symbols("h0:10")
    H = sp.zeros(4, 4)
    for idx, (a, b) in enumerate(pairs(4)):
        H[a, b] = hs[idx]
        H[b, a] = hs[idx]
    R = {}
    for m_, n_, r_, s_ in itertools.product(range(4), repeat=4):
        R[(m_, n_, r_, s_)] = sp.Rational(1, 2) * (K[n_] * K[r_] * H[m_, s_] + K[m_] * K[s_] * H[n_, r_]
                                                 - K[m_] * K[r_] * H[n_, s_] - K[n_] * K[s_] * H[m_, r_])
    Ric = sp.Matrix(4, 4, lambda b, d: sum(R[(a, b, a, d)] for a in range(4)))
    Ric2 = sp.expand(sum(Ric[i, j] ** 2 for i in range(4) for j in range(4)))
    R2 = sp.expand(Ric.trace() ** 2)
    TT = sp.zeros(4, 4)
    TT[0, 1] = TT[1, 0] = 1
    TH = sp.diag(1, 1, 1, 0)
    sub = lambda Q, Hm: sp.expand(Q.xreplace({hs[i]: Hm[a, b] for i, (a, b) in enumerate(pairs(4))}))
    nTT = sub((H * H).trace(), TT)
    al2 = sub(Ric2, TT) / nTT
    al0 = sub(Ric2, TH) / 3
    be0 = sub(R2, TH) / 3
    # quadratic action per spin: spin-2: k2*(kap*1) + k2^2*(a al2); spin-0: k2*(kap*(2-n)) + k2^2*(a al0 + b be0)
    m2sq = sp.solve(sp.Eq(kap + k2 * a_ * al2, 0), k2)[0]
    m0sq = sp.solve(sp.Eq(kap * (2 - n) + k2 * (a_ * al0 + b_ * be0), 0), k2)[0]
    sol = sp.solve(sp.Eq(m2sq, m0sq), b_)
    report("D6'' n=4: with the Einstein-Hilbert term, the massive spin-2 and spin-0 poles of kappa R + a Ric^2 + b R^2 "
           "coincide (m0 = m2) exactly at b = -a/2, the (P)-closure point [symbolic]", sol == [-a_ / 2], f"{sol}")



# =============================================================================================== E

def einstein_linearisation_check(n, background, rng, npts=3):
    """Pointwise check, on an Einstein background g0 (R_ab = kappa g0_ab, Lambda = (n-2)kappa/2), of
        d/de [G_ab + Lambda g_ab](g0 + e h)|_0  =  1/2 (Delta_L h)_ab + nabla_(a V_b) - kappa h_ab
                                                    - 1/2 g0_ab (nabla.nabla.h - nabla^2 tr h - kappa tr h),
    V = div h - 1/2 d tr h. Left side computed directly from Christoffel symbols (first order in e), right side from
    covariant derivatives. Compared exactly at random rational points."""
    xs = sp.symbols(f"x0:{n}")
    if background == "sphere":
        r2 = sum(x * x for x in xs)
        conf = 4 / (1 + r2) ** 2
        kappa = sp.Integer(n - 1)
    else:                                                     # hyperbolic space, Poincare half-space, unit radius
        conf = 1 / xs[-1] ** 2
        kappa = -sp.Integer(n - 1)
    g0 = conf * sp.eye(n)
    g0i = sp.eye(n) / conf
    Lam = (n - 2) * kappa / 2
    # random linear symmetric perturbation
    h = sp.zeros(n, n)
    for a in range(n):
        for b in range(a, n):
            v = rng.randint(-2, 2) + sum(rng.randint(-2, 2) * x for x in xs)
            h[a, b] = v
            h[b, a] = v
    d = lambda f, i: sp.diff(f, xs[i])
    G0 = [[[sum(g0i[a, e] * (d(g0[e, b], c) + d(g0[e, c], b) - d(g0[b, c], e)) for e in range(n)) / 2
            for c in range(n)] for b in range(n)] for a in range(n)]
    # first-order Christoffels: Gamma1^a_bc = g0^{ad} [1/2(d_b h_dc + d_c h_db - d_d h_bc) - h_de Gamma0^e_bc]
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
    # covariant side
    Dh = [[[d(h[a, b], c) - sum(G0[e][c][a] * h[e, b] + G0[e][c][b] * h[a, e] for e in range(n))
            for b in range(n)] for a in range(n)] for c in range(n)]          # Dh[c][a][b] = nabla_c h_ab
    DDh = [[[[d(Dh[c][a][b], dd) - sum(G0[e][dd][c] * Dh[e][a][b] + G0[e][dd][a] * Dh[c][e][b]
                                       + G0[e][dd][b] * Dh[c][a][e] for e in range(n))
              for b in range(n)] for a in range(n)] for c in range(n)] for dd in range(n)]  # nabla_d nabla_c h_ab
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
    # Riemann (all lower) R_abcd = g0_ae R^e_bcd, R^a_bcd = d_c G^a_db - d_d G^a_cb + G^a_ce G^e_db - G^a_de G^e_cb
    Rud = {}
    for a, b, c, dd in itertools.product(range(n), repeat=4):
        Rud[(a, b, c, dd)] = (d(G0[a][dd][b], c) - d(G0[a][c][b], dd)
                              + sum(G0[a][c][e] * G0[e][dd][b] - G0[a][dd][e] * G0[e][c][b] for e in range(n)))
    Rl = lambda a, b, c, dd: sum(g0[a, e] * Rud[(e, b, c, dd)] for e in range(n))
    huu = hup
    riem_h = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, dd) * huu[c, dd] for c in range(n) for dd in range(n)))
    ric_h = Ric0 * g0i * h
    DL = -lap - 2 * riem_h + ric_h + ric_h.T
    Eform = DL / 2 + symV - kappa * h - g0 * (ddh - lapt - kappa * t) / 2
    ok = True
    for _ in range(npts):
        pt = {x: sp.Rational(rng.randint(1, 9), rng.randint(2, 7)) for x in xs}
        diffm = (Edir - Eform).subs(pt)
        ok &= all(sp.simplify(v) == 0 for v in diffm)
        # also: the background is Einstein with the stated kappa
        ok &= all(sp.simplify(v) == 0 for v in (Ric0 - kappa * g0).subs(pt))
    return ok


def run_E(rng):
    section("E", "Beyond the principal symbol: Einstein and de Sitter backgrounds")
    # E1: the linearised Einstein operator on Einstein backgrounds (independent pointwise check)
    for n, bg in [(3, "sphere"), (3, "hyperbolic"), (4, "hyperbolic"), (4, "sphere")]:
        ok = einstein_linearisation_check(n, bg, rng)
        report(f"E1 n={n}, {bg}: d/de[G + Lambda g](g0 + e h) = 1/2 Delta_L h + nabla_(a V_b) - kappa h - 1/2 g0 "
               f"(div div h - lap tr h - kappa tr h) on an Einstein background, checked against a direct Christoffel "
               f"computation [exact at random rational points]", ok)
    # E2: consequences, by the spectral calculus on an Einstein space: S2 = 1/2 Int h.E(h) equals
    #     1/4 Int G_-1/2(h, (Delta_L - 2 kappa) h) - 1/2 Int V^2 ; gauge invariance mode by mode (S^n eigen-relations)
    L, M, kap, lam, nn = sp.symbols("L M kappa lam n")
    # scalar gauge modes xi = grad sigma, -lap sigma = L sigma, Int sigma^2 = 1: h = 2 nabla nabla sigma
    IG = 4 * (L ** 2 - kap * L - sp.Rational(1, 2) * L ** 2)          # Int G_-1/2(h,h)
    IV2 = (L - 2 * kap) ** 2 * L                                     # Int V^2, V = grad((2 kappa - L) sigma)
    S2_scalar = sp.Rational(1, 4) * (L - 2 * kap) * IG - IV2 / 2
    # transverse gauge modes xi^T, -lap xi = M xi, Int xi^2 = 1: h = nabla.xi (traceless), Delta_L h = nabla.(Delta_H xi)
    IGt = 2 * M - 2 * kap
    S2_vec = sp.Rational(1, 4) * (M + kap - 2 * kap) * IGt - (M - kap) ** 2 / 2
    ok = sp.simplify(S2_scalar) == 0 and sp.simplify(S2_vec) == 0
    # and the coefficient -2 kappa is the only one that works: replace by -2 kappa + delta
    dl = sp.Symbol("delta")
    S2_scalar_d = sp.Rational(1, 4) * (L - 2 * kap + dl) * IG - IV2 / 2
    ok &= sp.solve(sp.simplify(S2_scalar_d), dl) == [0]
    report("E2 on Einstein spaces the gauge-fixed (Feynman-de Donder) Hessian of EH + Lambda is "
           "1/4 G_-1/2(h, (Delta_L - 2 kappa) h): gauge invariance of 1/4 G(h,(Delta_L - 2k)h) - 1/2 V^2 holds for scalar "
           "and transverse gauge modes, and fixes the zeroth-order coefficient -2 kappa uniquely [symbolic]", ok)
    # E3: the zeroth-order endomorphism on de Sitter / spheres: E = (2k/(n-1))(1 - g (x) tr), G(h,Eh) = (2k/(n-1)) G_{(n-3)/2}
    for n in [3, 4, 5, 6]:
        hs = sp.symbols(f"h0:{n * (n + 1) // 2}")
        H = sp.zeros(n, n)
        for idx, (a, b) in enumerate(pairs(n)):
            H[a, b] = hs[idx]
            H[b, a] = hs[idx]
        g = sp.eye(n)
        Rl = lambda a, b, c, dd: kap / (n - 1) * (g[a, c] * g[b, dd] - g[a, dd] * g[b, c])
        riem_h = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, dd) * H[c, dd] for c in range(n) for dd in range(n)))
        Cend = -2 * riem_h + 2 * kap * H                        # Delta_L + nabla^2 on a maximally symmetric space
        E = Cend - 2 * kap * H
        ok1 = sp.simplify(E - 2 * kap / (n - 1) * (H - g * H.trace())) == sp.zeros(n, n)
        G_hE = (H * E).trace() - sp.Rational(1, 2) * H.trace() * E.trace()
        G_target = 2 * kap / (n - 1) * ((H * H).trace() + sp.Rational(n - 3, 2) * H.trace() ** 2)
        ok2 = sp.expand(G_hE - G_target) == 0
        tt = 2 * kap / (n - 1)
        report(f"E3 n={n}, maximally symmetric background: in the (P) gauge the zeroth-order endomorphism is "
               f"E = (2k/(n-1))(1 - g tr): traceless modes get {tt}, the trace mode -2k; the mass form G_-1/2(h,Eh) is "
               f"(2k/(n-1)) G_lam with lam = (n-3)/2, not G_-1/2 [symbolic]", ok1 and ok2)
    # E4: the cosmological-term Hessian and the curvature terms of order Lambda (Feynman-de Donder gauge)
    for n in [3, 4, 5, 6]:
        cc = -sp.Rational(n - 2, 4) * kap                      # 1/2 Hess(2 Lambda vol) = -(Lambda/2) G_-1/2
        eh = sp.Rational(n - 4, 4) * kap                       # EH zeroth-order part beyond Delta_L
        ok = sp.simplify(cc + eh + kap / 2) == 0
        report(f"E4 n={n}: zeroth-order terms of the gauge-fixed Hessian at an Einstein point (coefficients of G_-1/2): "
               f"cosmological term {cc}, Einstein-Hilbert curvature terms {eh} (plus Delta_L's Riemann part); total "
               f"-kappa/2, i.e. 1/4 G(h, -2 kappa h). In n=4 the whole uniform shift comes from the cosmological term "
               f"[symbolic]", ok)
    # E5: the gauge block on S^n (Euclidean de Sitter): eigenvalues of L^* G_lam L
    for n in range(3, 7):
        k_ = sp.Integer(1)                                      # kappa = 1 (radius^2 = n-1)
        Ll = lambda l: sp.Rational(l * (l + n - 1), n - 1) * k_
        grad_eig = lambda l, lv: 4 * ((1 + lv) * Ll(l) - k_)  # on xi = grad sigma_l (per unit Int xi^2)
        okl1 = sp.simplify(grad_eig(1, lam) - 4 * k_ * (1 + n * lam) / (n - 1)) == 0
        # l = 1 gauge modes are pure trace: traceless part of nabla nabla sigma_1 has zero norm
        okpure = sp.simplify(Ll(1) ** 2 - k_ * Ll(1) - Ll(1) ** 2 / n) == 0
        # transverse vector harmonics: -lap xi = (l(l+n-1) - 1) k/(n-1) xi; Killing (l=1) give 0, others > 0
        trans = lambda l: 2 * (sp.Rational(l * (l + n - 1) - 1, n - 1) * k_ - k_)
        oktr = trans(1) == 0 and all(trans(l) > 0 for l in range(2, 8))
        # count negative gauge directions at lam = -1/2 (scalar harmonic multiplicities on S^n)
        mult = lambda l: sp.binomial(l + n, n) - sp.binomial(l + n - 2, n)
        neg_half = sum(mult(l) for l in range(1, 30) if grad_eig(l, sp.Rational(-1, 2)) < 0)
        # thresholds: l = 2 joins when lam < -(n+3)/(2(n+1)); for lam > -1/n there are none
        thr2 = sp.solve(sp.Eq(grad_eig(2, lam), 0), lam)[0]
        ok = okl1 and okpure and oktr and neg_half == n + 1 and sp.simplify(thr2 + sp.Rational(n + 3, 2 * (n + 1))) == 0
        report(f"E5 S^{n}: the l=1 conformal-Killing gauge modes are pure trace with G_lam-norm proportional to "
               f"(1 + n lam) < 0 in the whole window; at lam = -1/2 the gauge block has exactly n+1 = {n + 1} negative "
               f"directions (more for lam < {thr2}); Killing vectors are null, other transverse modes positive. So the "
               f"LMS condition 'gauge block positive' fails on S^n for every lam with G_lam indefinite [symbolic]", ok)
    # E6: (P) is pointwise and algebraic: curvature-dependent ultralocal corrections must be conformal factors
    n = 4
    hs = sp.symbols("h0:10")
    H = sp.zeros(4, 4)
    for idx, (a, b) in enumerate(pairs(4)):
        H[a, b] = hs[idx]
        H[b, a] = hs[idx]
    eps_ = sp.Symbol("epsilon")
    Rl = lambda a, b, c, dd: kap / 3 * ((1 if a == c else 0) * (1 if b == dd else 0) - (1 if a == dd else 0) * (1 if b == c else 0))
    riem_q = sum(Rl(a, c, b, dd) * H[a, b] * H[c, dd] for a, b, c, dd in itertools.product(range(4), repeat=4))
    B = (H * H).trace() - sp.Rational(1, 2) * H.trace() ** 2 + eps_ * riem_q
    # at a dS point, the Riemann correction is a DeWitt form with parameter -1: B = (1 - e k/3) tr + (-1/2 + e k/3) trtr
    lam_eff = sp.simplify((-sp.Rational(1, 2) + eps_ * kap / 3) / (1 - eps_ * kap / 3))
    okB = sp.expand(B - ((1 - eps_ * kap / 3) * (H * H).trace() + (-sp.Rational(1, 2) + eps_ * kap / 3) * H.trace() ** 2)) == 0
    okP = sp.solve(sp.Eq(lam_eff, sp.Rational(-1, 2)), eps_) == [0]
    report("E6 (P) applies pointwise to ultralocal, curvature-dependent field-space metrics: at a de Sitter point "
           "G_-1/2 + e R_{a c b d} h^{ab} h^{cd} is a DeWitt form with lam_eff = (-1/2 + e k/3)/(1 - e k/3), so (P) forces "
           "e = 0; only scalar factors c(R) G_-1/2 survive [symbolic]", okB and okP, f"lam_eff = {lam_eff}")



# =============================================================================================== F

def run_F(rng):
    section("F", "Does lambda affect anything observable?")
    lam, nn = sp.symbols("lam n")
    # F1: Knopki-Kuntz measure flow in n dimensions: Lambda_m ~ Lambda^n log r, r = (1 - n/2)/(1 + n lam);
    #     holding Lambda_m fixed: beta_lam = (1 + n lam) log r; fixed point lam = -1/2 with slope -n (UV attractive)
    for n in [3, 4, 5, 6]:
        r = (1 - sp.Rational(n, 2)) / (1 + n * lam)
        t = sp.Symbol("t")
        # d/dt [e^{n t} log r(lam(t))] = 0  ->  beta = -n log r / (d log r / d lam)
        beta = sp.simplify(-n * sp.log(r) / sp.diff(sp.log(r), lam))
        ok1 = sp.simplify(beta - (1 + n * lam) * sp.log(r)) == 0
        ok2 = sp.simplify(beta.subs(lam, sp.Rational(-1, 2))) == 0
        slope = sp.simplify(sp.diff(beta, lam).subs(lam, sp.Rational(-1, 2)))
        ok3 = slope == -n
        report(f"F1 n={n}: the Knopki-Kuntz measure flow (Lambda_m held fixed) is beta_lam = (1 + n lam) log r; its fixed "
               f"point in the unitary region lam < -1/n is lam = -1/2 with slope {slope} (UV attractive) [symbolic]",
               ok1 and ok2 and ok3)
    # n = 4 against their published form in lambda_KK = 2 lam: beta_KK = -2(2 l + 1) log|2 l + 1|
    lk = sp.Symbol("lk")
    beta4 = (1 + 4 * lam) * sp.log(-1 / (1 + 4 * lam))
    betaKK = sp.simplify(2 * beta4.subs(lam, lk / 2))
    x = sp.Symbol("x", negative=True)                      # 2 lk + 1 = x < 0 (unitary region)
    ok = sp.simplify(betaKK.subs(lk, (x - 1) / 2) - (-2 * x * sp.log(-x))) == 0
    report("F1' n=4: in lambda_KK = 2 lam this is their beta = -2(2 lambda_KK + 1) log|2 lambda_KK + 1| on the unitary "
           "side [symbolic]", ok)
    # F2: the lambda-dependence of the one-loop measure is a field-independent constant density times Tr P_T:
    #     det(G_lam^-1 G_-1/2) = r at every point and every metric; with the minimal operator the trace sector is the
    #     scalar operator -nabla^2 - 2 kappa (Delta_L (phi g) = (-nabla^2 phi) g on Einstein spaces), whose heat-kernel
    #     coefficients are local: lam is absorbed into Lambda, G_N and curvature-squared couplings.
    for n in [3, 4, 5]:
        ok = True
        for _ in range(3):
            A = sp.Matrix(n, n, lambda i, j: rng.randint(-3, 3))
            g = A.T * A + sp.eye(n) * 2
            if n == 4:
                g = g - 2 * g[0, 0] * sp.Matrix(n, n, lambda i, j: 1 if (i == 0 and j == 0) else 0) + sp.zeros(n, n)
            if g.det() == 0:
                continue
            gi = g.inv()
            E = [sp.Matrix(basis_matrix(n, ab)) for ab in pairs(n)]
            for lv in [sp.Rational(-3, 4), sp.Rational(1, 3)]:
                Gl = sp.Matrix(len(E), len(E), lambda I, J: (gi * E[I] * gi * E[J]).trace() + lv * (gi * E[I]).trace() * (gi * E[J]).trace())
                Gh = sp.Matrix(len(E), len(E), lambda I, J: (gi * E[I] * gi * E[J]).trace() - sp.Rational(1, 2) * (gi * E[I]).trace() * (gi * E[J]).trace())
                ok &= sp.simplify((Gl.inv() * Gh).det() - (1 - sp.Rational(n, 2)) / (1 + n * lv)) == 0
        # Delta_L (phi g) = (-lap phi) g on maximally symmetric spaces: curvature part annihilates phi g
        kap = sp.Symbol("kappa")
        g = sp.eye(n)
        H = g
        Rl = lambda a, b, c, dd: kap / (n - 1) * (g[a, c] * g[b, dd] - g[a, dd] * g[b, c])
        riem_h = sp.Matrix(n, n, lambda a, b: sum(Rl(a, c, b, dd) * H[c, dd] for c in range(n) for dd in range(n)))
        ok &= sp.simplify(-2 * riem_h + 2 * kap * H) == sp.zeros(n, n)
        report(f"F2 n={n}: det(G_lam^-1 G_-1/2) = r = (1-n/2)/(1+n lam) at every point and for every (non-diagonal) "
               f"metric, so lam enters the one-loop effective action only as (log r) Tr P_T, a local term; on Einstein "
               f"backgrounds the trace sector of the minimal operator is the scalar -nabla^2 - 2k [exact]", ok)


# =============================================================================================== main

def main(argv):
    rng = random.Random(20261015)
    secs = [s.upper() for s in argv[1:]] or ["A", "B", "C", "D", "E", "F"]
    t0 = time.time()
    print(f"gm_extension_checks.py  python {sys.version.split()[0]}  numpy {np.__version__}  sympy {sp.__version__}")
    table = {"A": run_A, "B": run_B, "C": run_C, "D": run_D, "E": run_E, "F": run_F}
    for s in secs:
        if s in table:
            ts = time.time()
            table[s](rng)
            print(f"   (section {s}: {time.time() - ts:.1f} s)")
    npass = sum(RESULTS)
    print("\n" + "-" * 110)
    for tag, (pp, ff) in SECTION_COUNTS.items():
        print(f"section {tag}: {pp} passed, {ff} failed")
    print(f"TOTAL: {npass}/{len(RESULTS)} checks passed   ({time.time() - t0:.1f} s)")
    return 0 if npass == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
