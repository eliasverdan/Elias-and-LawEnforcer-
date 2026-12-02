"""Checks for the matter extension (15 Oct 2026) of Theorem B (thm:schur) of "Which metric on the space of metrics?".

Question: does the per-wave Schur-complement form of the Liu-Marolf-Santos (LMS) window survive the coupling of
gravity to matter, and is the LMS matter conjecture (arXiv:2310.08555, Sec. 5) right at the level of the principal
symbol?

Run
    python matter_window_checks.py                 (all sections, about 7 minutes)
    python matter_window_checks.py M0 M1           (selected sections)
Sections
    M0  the per-wave rule with arbitrary gauge directions: block structure, inertia additivity, the splitting criterion
    M1  Einstein + scalar with non-minimal coupling xi R phi^2 (the main case)
    M2  Einstein-Maxwell
    M3  the programme's Pati-Salam scalars (1,2,2), (10,1,3), (6,1,1), as a field-space-metric question
Every check prints PASS or FAIL and a tag: [symbolic], [exact], [exact at a random rational point],
[exact, sampled] (exact Routh-Hurwitz verdict of the full LMS operator at rational grid points), [numerical].
Requires sympy (tested with 1.14) and numpy.

Conventions (those of the paper and of extension_2026-10-15/gm_extension_checks.py)
  Euclidean g = identity; covectors are columns; <k,l> = k^T l. V = Sym^2: symmetric matrices h, basis E_ab (a <= b)
  with 1 at (a,b) and (b,a). k.x = k x^T + x k^T. G_lam(h,h') = tr(h h') + lam tr h tr h'.
  Scalar case: field space V + R, coordinates (h, p). Quadratic forms
     metric  G(h,p)   = G_lam(h,h) + 2 beta p tr h + c p^2              (the most general ultralocal O(n)-invariant form,
                                                                         up to an overall positive factor)
     action  S_k(h,p) = -(F0/4) Q_k(h) + J p (<k,k> tr h - h(k,k)) + (Z/2) <k,k> p^2,
  the principal symbol (plane-wave average, overall factor 1/2 dropped) of the Euclidean action
     S_E = int sqrt(g) [ -F(phi) R / 2 + Z (d phi)^2 / 2 + U(phi) ]   at (g, phi0), F0 = F(phi0), J = -F'(phi0)/2.
  For F = M^2 - xi phi^2: J = xi phi0. Conformal coupling xi_c = (n-2)/(4(n-1)). Q_k is the paper's Fierz-Pauli symbol.
  Gauge directions (diffeomorphisms) at wave covector k: (k.xi, 0) to leading order in k.
  LMS rule at one wave: L = G^{-1}(S + K) with K = F^T F, F = (gauge directions)^T G; stable iff every eigenvalue of L
  has positive real part (LMS Sec. 2.2: "regardless of the sign of their norm").
  The paper's normalisation S^(2) = -Q_k/2 is F0 = 2.
"""
import itertools
import math
import random
import sys
import time
from fractions import Fraction

import numpy as np
import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

P = 2_147_483_647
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


def basis(n):
    out = []
    for (a, b) in pairs(n):
        E = sp.zeros(n, n)
        E[a, b] = 1
        E[b, a] = 1
        out.append(E)
    return out


def coords(h, n):
    return [h[a, b] for (a, b) in pairs(n)]


def odot(k, x):
    K, X = sp.Matrix(k), sp.Matrix(x)
    return K * X.T + X * K.T


def kernel_basis(k):
    """Integer basis (columns) of {v : k.v = 0}."""
    out = []
    for v in sp.Matrix([list(k)]).nullspace():
        den = sp.ilcm(*[sp.Rational(x).q for x in v])
        out.append([int(x * den) for x in v])
    return sp.Matrix(out).T


def fp_bilinear(K, kk, h1, h2):
    """The paper's Fierz-Pauli symbol Q_k, polarised (Euclidean g)."""
    return (-sp.Rational(1, 2) * kk * ((h1 * h2).trace() - h1.trace() * h2.trace()) + ((h1 * K).T * (h2 * K))[0]
            - (h1.trace() * (K.T * h2 * K)[0] + h2.trace() * (K.T * h1 * K)[0]) / 2)


def to_frac(x):
    x = sp.Rational(x)
    return Fraction(int(x.p), int(x.q))


def dm(M):
    return DomainMatrix.from_Matrix(sp.Matrix(M)).convert_to(QQ)


def charpoly_frac(M):
    """Exact characteristic polynomial det(wI - M) of a rational matrix, coefficients high to low."""
    return [to_frac(QQ.to_sympy(c)) for c in dm(M).charpoly()]


def inertia_exact(M):
    """Inertia (n+, n-, n0) of a rational symmetric matrix: Descartes' rule is exact for real-rooted polynomials."""
    c = charpoly_frac(M)
    d = len(c) - 1
    nz = 0
    while nz < len(c) and c[len(c) - 1 - nz] == 0:
        nz += 1

    def changes(seq):
        s = [x for x in seq if x != 0]
        return sum(1 for a, b in zip(s, s[1:]) if (a > 0) != (b > 0))
    pos = changes(c)
    neg = changes([c[j] * (-1) ** (d - j) for j in range(d + 1)])
    return pos, neg, nz


def all_roots_rhp(c):
    """c: monic polynomial (high to low, Fractions). True iff every root has Re > 0 (Routh-Hurwitz, exact).
    A zero in the first column of the Routh table means a root with Re <= 0 (Routh), so the answer is then False."""
    d = len(c) - 1
    q = [c[j] * (-1) ** j for j in range(d + 1)]            # q(s) = (-1)^d p(-s): Hurwitz <=> roots of p in Re > 0
    if d == 0:
        return True
    width = d // 2 + 1
    r0 = q[0::2] + [Fraction(0)] * (width - len(q[0::2]))
    r1 = q[1::2] + [Fraction(0)] * (width - len(q[1::2]))
    rows = [r0, r1]
    for _ in range(2, d + 1):
        a, b = rows[-2], rows[-1]
        if b[0] == 0:
            return False
        rows.append([(b[0] * a[j + 1] - a[0] * b[j + 1]) / b[0] for j in range(width - 1)] + [Fraction(0)])
    return all(r[0] > 0 for r in rows)


def pos_def_exact(M):
    M = sp.Matrix(M)
    return all(M[:j, :j].det() > 0 for j in range(1, M.shape[0] + 1))


def lms_operator(G, S, Pm, weight=None):
    """L = G^{-1}(S + F^T W F), F = Pm^T G (the LMS gauge-breaking term), exact rational DomainMatrix."""
    Gd, Sd, Pd = dm(G), dm(S), dm(Pm)
    F = Pd.transpose() * Gd
    Wd = DomainMatrix.eye(F.shape[0], QQ) if weight is None else dm(weight)
    K = F.transpose() * Wd * F
    return Gd.inv() * (Sd + K)


def lms_verdict(G, S, Pm, weight=None):
    """Exact LMS verdict for one wave: every eigenvalue of L has Re > 0 (gauge modes included)."""
    L = lms_operator(G, S, Pm, weight)
    c = [to_frac(QQ.to_sympy(x)) for x in L.charpoly()]
    return all_roots_rhp(c), "RH"


def min_re_eig(G, S, Pm):
    L = lms_operator(G, S, Pm).to_Matrix()
    w = np.linalg.eigvals(np.array(L, dtype=float))
    return float(min(w.real))


def rand_k(n, rng):
    while True:
        k = [rng.randint(-3, 3) for _ in range(n)]
        if any(k):
            return k


def so_generators(m):
    gens = []
    for i in range(m):
        for j in range(i + 1, m):
            X = sp.zeros(m, m)
            X[i, j] = 1
            X[j, i] = -1
            gens.append(X)
    return gens


def sym2_rep(X):
    """Matrix of s -> X s - s X (X antisymmetric) on Sym^2 in the basis E_ab."""
    m = X.shape[0]
    Eb = basis(m)
    A = sp.zeros(len(Eb), len(Eb))
    for J_, s in enumerate(Eb):
        v = coords(X * s - s * X, m)
        for I_ in range(len(Eb)):
            A[I_, J_] = v[I_]
    return A


def _rank_QQ(M):
    if isinstance(M, np.ndarray):
        M = sp.Matrix(M.astype(object).tolist())
    return DomainMatrix.from_Matrix(sp.Matrix(M)).convert_to(QQ).rank()


def _int_array(A):
    return np.array([[int(x) for x in row] for row in sp.Matrix(A).tolist()], dtype=np.int64)


def inv_sym_forms_dim(mats):
    """Dimension of {B symmetric : A^T B + B A = 0 for all A in mats} (exact; integer generator matrices)."""
    D = mats[0].shape[0]
    idx = [(i, j) for i in range(D) for j in range(i, D)]
    Psym = np.zeros((D * D, len(idx)), dtype=np.int64)
    for u, (i, j) in enumerate(idx):
        Psym[i + D * j, u] = 1
        Psym[j + D * i, u] = 1
    I = np.eye(D, dtype=np.int64)
    blocks = []
    for A in mats:
        An = _int_array(A)
        blocks.append((np.kron(I, An.T) + np.kron(An.T, I)) @ Psym)
    Mx = np.vstack(blocks)
    Mx = Mx[np.any(Mx != 0, axis=1)]
    return len(idx) - _rank_QQ(Mx)


def inv_bilinear_dim(mats1, mats2):
    """Dimension of {M : A1^T M + M A2 = 0 for all (A1, A2)} (invariant pairings), exact."""
    D1, D2 = mats1[0].shape[0], mats2[0].shape[0]
    blocks = []
    for A1, A2 in zip(mats1, mats2):
        a1, a2 = _int_array(A1), _int_array(A2)
        blocks.append(np.kron(np.eye(D2, dtype=np.int64), a1.T) + np.kron(a2.T, np.eye(D1, dtype=np.int64)))
    Mx = np.vstack(blocks)
    Mx = Mx[np.any(Mx != 0, axis=1)]
    return D1 * D2 - _rank_QQ(Mx)


# =============================================================================================== M0

def run_M0(rng):
    section("M0", "The per-wave LMS rule with arbitrary gauge directions")
    # M0.1: block structure of L = G^{-1}(S + F^T W F)
    for dim, ng, trial in [(7, 3, 0), (10, 4, 1), (16, 5, 2)]:
        while True:
            A = sp.Matrix(dim, dim, lambda i, j: rng.randint(-3, 3))
            G = A + A.T
            G[0, 0] += 1
            Pm = sp.Matrix(dim, ng, lambda i, j: rng.randint(-2, 2))
            B = Pm.T * G * Pm
            if G.det() != 0 and B.det() != 0 and Pm.rank() == ng:
                break
        # gauge-invariant S: S = X^T M X with X a left annihilator of Pm
        Xn = sp.Matrix.hstack(*(Pm.T.nullspace())).T          # rows annihilate the columns of Pm
        Mx = sp.Matrix(Xn.shape[0], Xn.shape[0], lambda i, j: rng.randint(-3, 3))
        S = Xn.T * (Mx + Mx.T) * Xn
        Wt = sp.diag(*[rng.randint(1, 4) for _ in range(ng)])
        L = lms_operator(G, S, Pm, Wt).to_Matrix()
        ns = (Pm.T * G).nullspace()
        Ws = sp.Matrix.hstack(*ns)                               # the slice: G-orthogonal complement of the gauge plane
        R = Ws.T * G * Ws
        Ss = Ws.T * S * Ws
        c_full = charpoly_frac(L)
        c_gauge = charpoly_frac(Wt * B)
        c_slice = charpoly_frac(R.inv() * Ss)
        prod = [Fraction(0)] * (len(c_gauge) + len(c_slice) - 1)
        for i, a in enumerate(c_gauge):
            for j, b in enumerate(c_slice):
                prod[i + j] += a * b
        ok1 = prod == c_full
        # L maps the gauge plane and the slice into themselves
        ok2 = (Ws.T * G * (L * Pm)) == sp.zeros(Ws.shape[1], ng) and (Pm.T * G * (L * Ws)) == sp.zeros(ng, Ws.shape[1])
        report(f"M0.1 random rational G (dim {dim}), gauge plane (dim {ng}), gauge-invariant S, weight W > 0: "
               f"L = G^-1(S + F^T W F) preserves the gauge plane and its G-orthogonal slice; "
               f"charpoly(L) = charpoly(W G|gauge) x charpoly(R^-1 S|slice) [exact]", ok1 and ok2)
    # M0.2: inertia additivity over a nondegenerate subspace (Haynsworth)
    ok = True
    for trial in range(6):
        dim, ng = rng.choice([(7, 3), (11, 4), (16, 5)])
        while True:
            A = sp.Matrix(dim, dim, lambda i, j: rng.randint(-3, 3))
            G = A + A.T
            Pm = sp.Matrix(dim, ng, lambda i, j: rng.randint(-2, 2))
            B = Pm.T * G * Pm
            if G.det() != 0 and B.det() != 0:
                break
        Ws = sp.Matrix.hstack(*(Pm.T * G).nullspace())
        R = Ws.T * G * Ws
        a, b, c = inertia_exact(G), inertia_exact(B), inertia_exact(R)
        ok &= (a[0] == b[0] + c[0]) and (a[1] == b[1] + c[1])
    report("M0.2 inertia(G) = inertia(G|gauge plane) + inertia(Schur complement), 6 random rational cases [exact]", ok)
    # M0.3: the splitting criterion. If R = diag(-I, I) on V- + V+ and S|V- < 0, S|V+ > 0 (cross terms arbitrary),
    # then spec(R^-1 S) lies in Re > 0.
    ok = True
    for trial in range(40):
        nm, npl = rng.choice([(1, 1), (1, 3), (2, 2), (1, 6), (3, 4)])
        Am = sp.Matrix(nm, nm, lambda i, j: rng.randint(-3, 3))
        Ap = sp.Matrix(npl, npl, lambda i, j: rng.randint(-3, 3))
        Smm = -(Am * Am.T + sp.eye(nm))
        Spp = Ap * Ap.T + sp.eye(npl)
        X = sp.Matrix(nm, npl, lambda i, j: rng.randint(-9, 9))
        Sfull = sp.BlockMatrix([[Smm, X], [X.T, Spp]]).as_explicit()
        Rfull = sp.diag(*([-1] * nm + [1] * npl))
        T = sp.Matrix(nm + npl, nm + npl, lambda i, j: rng.randint(-2, 2)) + 5 * sp.eye(nm + npl)  # change of basis
        if T.det() == 0:
            continue
        R2, S2 = T.T * Rfull * T, T.T * Sfull * T
        c = charpoly_frac(R2.inv() * S2)
        ok &= all_roots_rhp(c) is True
    report("M0.3 splitting criterion: an R-orthogonal split V- + V+ (R < 0 on V-, R > 0 on V+) with S < 0 on V- and "
           "S > 0 on V+ forces every eigenvalue of R^-1 S into Re > 0, whatever the cross terms of S; 40 random "
           "cases, random bases [exact]", ok)
    # M0.3': conversely, a diagonalisable pencil with spectrum in Re > 0 has such a split, built from its eigenvectors
    # (real eigenvectors by the sign of their norm; for a complex pair, the real basis of its plane that diagonalises R)
    nprng = np.random.default_rng(7)
    ok = True
    worst = 0.0
    for trial in range(30):
        npairs = int(nprng.integers(0, 3))
        nreal = int(nprng.integers(1, 4))
        signs = [1 if nprng.random() < 0.6 else -1 for _ in range(nreal)]
        blocksR, blocksS = [], []
        for s_ in signs:
            om = nprng.uniform(0.2, 3.0)
            blocksR.append(np.array([[s_]]))
            blocksS.append(np.array([[om * s_]]))
        for _ in range(npairs):
            a_, b_ = nprng.uniform(0.2, 3.0), nprng.uniform(0.2, 3.0)
            blocksR.append(np.diag([1.0, -1.0]))
            blocksS.append(np.array([[a_, -b_], [-b_, -a_]]))      # R^-1 S has eigenvalues a +- i b
        dimx = sum(b.shape[0] for b in blocksR)
        R0 = np.zeros((dimx, dimx))
        S0 = np.zeros((dimx, dimx))
        i0 = 0
        for bR, bS in zip(blocksR, blocksS):
            d_ = bR.shape[0]
            R0[i0:i0 + d_, i0:i0 + d_] = bR
            S0[i0:i0 + d_, i0:i0 + d_] = bS
            i0 += d_
        T = nprng.normal(size=(dimx, dimx)) + 2 * np.eye(dimx)
        R, S = T.T @ R0 @ T, T.T @ S0 @ T
        wv, V = np.linalg.eig(np.linalg.solve(R, S))
        Vm_, Vp_ = [], []
        used = set()
        for i in range(dimx):
            if i in used:
                continue
            v = V[:, i]
            if abs(wv[i].imag) < 1e-9:
                v = v.real
                (Vp_ if v @ R @ v > 0 else Vm_).append(v)
                used.add(i)
            else:
                j = [jj for jj in range(dimx) if jj not in used and jj != i and abs(wv[jj] - np.conj(wv[i])) < 1e-7][0]
                used |= {i, j}
                x, y = v.real, v.imag
                th = 0.5 * math.atan2(2 * (x @ R @ y), (x @ R @ x) - (y @ R @ y))
                x2, y2 = math.cos(th) * x + math.sin(th) * y, -math.sin(th) * x + math.cos(th) * y
                if x2 @ R @ x2 > 0:
                    Vp_.append(x2)
                    Vm_.append(y2)
                else:
                    Vp_.append(y2)
                    Vm_.append(x2)
        Am, Ap = np.array(Vm_).T, np.array(Vp_).T
        cross = np.abs(Am.T @ R @ Ap).max() / np.abs(R).max() if Am.size and Ap.size else 0.0
        worst = max(worst, cross)
        ok &= cross < 1e-8
        if Am.size:
            ok &= np.all(np.linalg.eigvalsh(Am.T @ R @ Am) < 0) and np.all(np.linalg.eigvalsh(Am.T @ S @ Am) < 0)
        if Ap.size:
            ok &= np.all(np.linalg.eigvalsh(Ap.T @ R @ Ap) > 0) and np.all(np.linalg.eigvalsh(Ap.T @ S @ Ap) > 0)
    report("M0.3' converse: for 30 random diagonalisable pencils with spectrum in Re > 0 (real and complex pairs), the "
           "eigenvectors give an R-orthogonal split with R, S < 0 on V- and R, S > 0 on V+ [numerical, tol 1e-8]", ok,
           f"max relative R-cross term {worst:.1e}")
    # M0.4: O(n-1)-invariant symmetric forms on the slice: multiplicities of the k-isotypic components
    for n in (3, 4, 5):
        m = n - 1
        gens = so_generators(m)
        A_sym = [sym2_rep(X) for X in gens]
        mats_g = A_sym
        mats_gs = [sp.diag(A, sp.zeros(1, 1)) for A in A_sym]
        mats_gv = [sp.diag(A, X) for A, X in zip(A_sym, gens)]
        dg, dgs, dgv = inv_sym_forms_dim(mats_g), inv_sym_forms_dim(mats_gs), inv_sym_forms_dim(mats_gv)
        report(f"M0.4 n={n}: so(n-1)-invariant symmetric forms on the slice Sym^2(ker k) [+ matter]: gravity {dg}, "
               f"+ scalar {dgs}, + vector (Maxwell) {dgv}; expected 2, 4, 3: the k-singlet has multiplicity 1 for "
               f"gravity and Einstein-Maxwell, 2 for Einstein-scalar [exact]", (dg, dgs, dgv) == (2, 4, 3))


# =============================================================================================== M1

eps, Cc, Ss_ = sp.symbols('eps C S')


def _trunc(expr, order=2):
    expr = sp.expand(expr)
    return sum(expr.coeff(eps, j) * eps ** j for j in range(order + 1))


def _dth(expr):
    return sp.expand(sp.diff(expr, Cc) * (-Ss_) + sp.diff(expr, Ss_) * Cc)


def _avg_eps2(expr):
    e2 = sp.expand(sp.expand(expr).coeff(eps, 2))
    if e2 == 0:
        return sp.Integer(0)
    p = sp.Poly(e2, Cc, Ss_)
    out = 0
    for (i, j), cf in p.terms():
        if (i, j) in ((2, 0), (0, 2)):
            out += cf * sp.Rational(1, 2)
        elif i + j == 2:
            continue
        else:
            raise ValueError((i, j))
    return sp.expand(out)


def ricci_scalar_density_planewave(n, k, H):
    """sqrt(g) R and sqrt(g), g^{-1} to O(eps^2) for g = 1 + eps cos(theta) H, theta = k.x."""
    I = sp.eye(n)
    g = I + eps * Cc * H
    gp = g.applyfunc(_dth)
    ginv = (I - eps * Cc * H + eps ** 2 * Cc ** 2 * H * H).applyfunc(_trunc)
    Gam = [[[_trunc(sum(ginv[a, d] * (k[b] * gp[d, c] + k[c] * gp[d, b] - k[d] * gp[b, c]) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Gamp = [[[_dth(Gam[a][b][c]) for c in range(n)] for b in range(n)] for a in range(n)]
    Rs = 0
    for b in range(n):
        for c in range(n):
            if ginv[b, c] == 0:
                continue
            val = sum(k[a] * Gamp[a][b][c] for a in range(n)) - k[c] * sum(Gamp[a][b][a] for a in range(n))
            val += sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for a in range(n) for d in range(n))
            Rs += ginv[b, c] * _trunc(val)
    Rs = _trunc(Rs)
    t = H.trace()
    sqrtg = 1 + eps * Cc * t / 2 + eps ** 2 * Cc ** 2 * (t ** 2 / 8 - (H * H).trace() / 4)
    return sqrtg, ginv, Rs


def scalar_tensor_avg(n, k, H, Pa, F0, Fp, Z):
    """<sqrt(g)[-F(phi)R/2 + Z g^{mn} d_m phi d_n phi / 2]> at O(eps^2), phi = phi0 + eps Pa cos(theta)."""
    sqrtg, ginv, Rs = ricci_scalar_density_planewave(n, k, H)
    x = eps * Pa * Cc
    dphi = [-k[m] * eps * Pa * Ss_ for m in range(n)]
    L = sqrtg * (-sp.Rational(1, 2) * (F0 + Fp * x) * Rs)
    L += sp.Rational(1, 2) * Z * sqrtg * sum(ginv[m, q] * dphi[m] * dphi[q] for m in range(n) for q in range(n))
    return _avg_eps2(_trunc(L))


_PARTS = {}


def grav_parts(n, k):
    """Cached k-dependent pieces: tr(E_I E_J), tr E_I tr E_J, Q_k(E_I, E_J), tr E_I, r_k(E_I), gauge plane."""
    key = (n, tuple(k))
    if key in _PARTS:
        return _PARTS[key]
    E = basis(n)
    N = len(E)
    K = sp.Matrix(k)
    kk = (K.T * K)[0]
    G0 = sp.Matrix(N, N, lambda I_, J_: (E[I_] * E[J_]).trace())
    G1 = sp.Matrix(N, N, lambda I_, J_: E[I_].trace() * E[J_].trace())
    Q = sp.Matrix(N, N, lambda I_, J_: fp_bilinear(K, kk, E[I_], E[J_]))
    trv = sp.Matrix([e.trace() for e in E])
    rv = sp.Matrix([kk * e.trace() - (K.T * e * K)[0] for e in E])     # symbol of the linearised scalar curvature
    cols = []
    for a in range(n):
        e = [0] * n
        e[a] = 1
        cols.append(coords(odot(k, e), n))
    Pm = sp.Matrix(cols).T
    _PARTS[key] = dict(N=N, kk=kk, G0=G0, G1=G1, Q=Q, trv=trv, rv=rv, Pm=Pm)
    return _PARTS[key]


def multi_forms(n, k, lam, B, C, F0, J, Z):
    """Metric G and action symbol S on V + R^ns, basis (E_ab, p_1..p_ns), and the gauge plane (k.xi, 0).
    G = G_lam + 2 tr h (B.p) + p^T C p;  S = -(F0/4) Q_k + (J.p)(<k,k> tr h - h(k,k)) + (<k,k>/2) p^T Z p."""
    gp = grav_parts(n, k)
    N, kk = gp["N"], gp["kk"]
    ns = len(B)
    G = sp.zeros(N + ns, N + ns)
    S = sp.zeros(N + ns, N + ns)
    G[:N, :N] = gp["G0"] + lam * gp["G1"]
    S[:N, :N] = -F0 / 4 * gp["Q"]
    for i in range(ns):
        G[:N, N + i] = B[i] * gp["trv"]
        G[N + i, :N] = (B[i] * gp["trv"]).T
        S[:N, N + i] = J[i] * gp["rv"] / 2
        S[N + i, :N] = (J[i] * gp["rv"] / 2).T
    G[N:, N:] = sp.Matrix(C)
    S[N:, N:] = kk * sp.Matrix(Z) / 2
    Pm = sp.Matrix.vstack(gp["Pm"], sp.zeros(ns, n))
    return G, S, Pm, kk


def scalar_forms(n, k, lam, beta, c, F0, J, Z):
    """One scalar: G = G_lam + 2 beta p tr h + c p^2, S as in the module docstring."""
    return multi_forms(n, k, lam, [beta], sp.Matrix([[c]]), F0, [J], sp.Matrix([[Z]]))


def schur(G, Pm):
    blk = Pm.T * G * Pm
    return G - G * Pm * blk.inv() * Pm.T * G, blk


def claimed_R_scalar(n, k, lam, beta, c):
    """Claimed Schur complement, pulled back by h -> (s = h|ker k, p)."""
    Vm = kernel_basis(k)
    gam = Vm.T * Vm
    gi = gam.inv()
    E = basis(n)
    N = len(E)
    Ssub = [Vm.T * e * Vm for e in E] + [sp.zeros(n - 1, n - 1)]
    pp = [0] * N + [1]
    mu = lam / (1 + lam)
    R = sp.zeros(N + 1, N + 1)
    for I_ in range(N + 1):
        for J_ in range(N + 1):
            tI, tJ = (gi * Ssub[I_]).trace(), (gi * Ssub[J_]).trace()
            R[I_, J_] = ((gi * Ssub[I_] * gi * Ssub[J_]).trace() + mu * tI * tJ
                         + beta / (1 + lam) * (pp[I_] * tJ + pp[J_] * tI) + (c - beta ** 2 / (1 + lam)) * pp[I_] * pp[J_])
    return R


def adapted_slice_basis(n, k):
    """Basis of the transverse complement {h : h k = 0} + R of the gauge plane, adapted to the k-isotypic split:
    gamma-traceless lifts, the trace lift (s = gamma/(n-1), i.e. tau = 1) and p. Returns (B, m0)."""
    Vm = kernel_basis(k)
    gam = Vm.T * Vm
    gi = gam.inv()
    m = n - 1
    Em = basis(m)
    lifts = []

    def lift(s):
        h = Vm * gi * s * gi * Vm.T
        return coords(h, n) + [0]
    tl = []
    for s in Em:
        s0 = s - (gi * s).trace() / m * gam
        tl.append(s0)
    # choose an independent subset of the projected elements
    chosen = []
    for s0 in tl:
        trial = chosen + [s0]
        Mx = sp.Matrix([coords(x, m) for x in trial])
        if Mx.rank() == len(trial):
            chosen.append(s0)
    for s0 in chosen:
        lifts.append(lift(s0))
    lifts.append(lift(gam / m))
    N = n * (n + 1) // 2
    lifts.append([0] * N + [1])
    return sp.Matrix(lifts).T, len(chosen)


def singlet_blocks(n, kk, lam, beta, c, F0, J, Z):
    S2 = kk * sp.Matrix([[-F0 / 8 * sp.Rational(n - 2, n - 1), J / 2], [J / 2, Z / 2]])
    R2 = sp.Matrix([[(1 + n * lam) / ((n - 1) * (1 + lam)), beta / (1 + lam)],
                    [beta / (1 + lam), c - beta ** 2 / (1 + lam)]])
    return S2, R2


def W1_expr(n, lam, beta, c):
    """W1 <=> W1_expr < 0 (given lam > -1): det of the singlet block of R has the sign of this."""
    return (1 + n * lam) * c - n * beta ** 2


def W2_expr(n, lam, beta, c, F0, J, Z):
    """W2 <=> W2_expr < 0 (given lam > -1 and W1): tr(adj(R) S) times 8(n-1)(1+lam)/kk."""
    return 4 * Z * (1 + n * lam) - (n - 2) * F0 * (c * (1 + lam) - beta ** 2) - 8 * (n - 1) * beta * J


def window_predicate(n, lam, beta, c, F0, J, Z):
    """Analytic per-wave window, healthy matter (F0 > 0, Z > 0)."""
    if not (lam > -1 and F0 > 0 and Z > 0):
        return False
    return W1_expr(n, lam, beta, c) < 0 and W2_expr(n, lam, beta, c, F0, J, Z) < 0


def premise_LMS(G, Pm):
    """LMS Sec. 5 premise: exactly one negative eigenvalue of G, and G positive on the pure-gauge directions."""
    ine = inertia_exact(G)
    return ine[1] == 1 and ine[2] == 0 and pos_def_exact(Pm.T * G * Pm)


def run_M1(rng):
    section("M1", "Einstein + scalar with non-minimal coupling: the per-wave window")
    lam, beta, c, F0, J, Z, Fp, Pa, w = sp.symbols('lam beta c F0 J Z Fp P omega')
    # M1.1 covariant symbol
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        t0 = time.time()
        K = sp.Matrix(k)
        kk = (K.T * K)[0]
        if n < 5:
            hs = sp.symbols(f'h0:{n * (n + 1) // 2}')
            H = sp.zeros(n, n)
            for idx, (a, b) in enumerate(pairs(n)):
                H[a, b] = H[b, a] = hs[idx]
            tag = "symbolic in h, P, F0, F', Z"
            pts = [None]
        else:
            tag = "exact at 2 random rational (h, P), symbolic in F0, F', Z"
            pts = [0, 1]
        ok = True
        for _ in pts:
            if n == 5:
                H = sp.zeros(n, n)
                for (a, b) in pairs(n):
                    H[a, b] = H[b, a] = sp.Rational(rng.randint(-5, 5), rng.randint(1, 3))
                Pv = sp.Rational(rng.randint(-5, 5), rng.randint(1, 3))
            else:
                Pv = Pa
            Lav = scalar_tensor_avg(n, k, H, Pv, F0, Fp, Z)
            Jv = -Fp / 2
            target = sp.Rational(1, 2) * (-F0 / 4 * fp_bilinear(K, kk, H, H)
                                          + Jv * Pv * (kk * H.trace() - (K.T * H * K)[0]) + Z * kk * Pv ** 2 / 2)
            ok &= sp.expand(Lav - target) == 0
        report(f"M1.1 n={n}, k={k}: the plane-wave average of sqrt(g)[-F(phi)R/2 + Z(dphi)^2/2] at O(eps^2) is "
               f"(1/2)[-(F0/4)Q_k(h) + J P(<k,k>tr h - h(k,k)) + (Z/2)<k,k>P^2], J = -F'(phi0)/2 [{tag}]", ok,
               f"{time.time() - t0:.0f} s")
    # M1.2 gauge invariance; M1.3 Schur complement; M1.4 block structure of the pencil
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        G, S, Pm, kk = scalar_forms(n, k, lam, beta, c, F0, J, Z)
        ok_g = sp.simplify(S * Pm) == sp.zeros(S.shape[0], n)
        report(f"M1.2 n={n}, k={k}: the action symbol vanishes on the gauge directions (k.xi, 0): S_k(k.xi, .) = 0 "
               f"[symbolic in F0, J, Z]", ok_g)
        SG, blk = schur(G, Pm)
        Rc = claimed_R_scalar(n, k, lam, beta, c)
        ok_s = sp.simplify(SG - Rc) == sp.zeros(*SG.shape)
        ok_blk = sp.simplify(blk - sp.Matrix(n, n, lambda a, b: 2 * kk * (1 if a == b else 0) + (2 + 4 * lam) * k[a] * k[b])) == sp.zeros(n, n)
        report(f"M1.3 n={n}, k={k}: the gauge block is G_lam(k.xi, k.eta) (matter-free), and the Schur complement of "
               f"G over N_k is tr(gs gs') + lam/(1+lam) tau tau' + beta/(1+lam)(p tau' + p' tau) + (c - beta^2/(1+lam)) "
               f"p p', with s = h|ker k, tau = tr(gamma^-1 s) [symbolic in lam, beta, c]", ok_s and ok_blk)
        Bm, m0 = adapted_slice_basis(n, k)
        RT = sp.simplify(Bm.T * SG * Bm)
        ST = sp.simplify(Bm.T * S * Bm)
        D = RT.shape[0]
        tl = list(range(m0))
        ok_dec = all(RT[i, j] == 0 and ST[i, j] == 0 for i in tl for j in (D - 2, D - 1))
        ok_tt = sp.simplify(ST[:m0, :m0] - F0 * kk / 8 * RT[:m0, :m0]) == sp.zeros(m0, m0)
        S2, R2 = singlet_blocks(n, kk, lam, beta, c, F0, J, Z)
        ok_2 = (sp.simplify(ST[D - 2:, D - 2:] - S2) == sp.zeros(2, 2)) and (sp.simplify(RT[D - 2:, D - 2:] - R2) == sp.zeros(2, 2))
        report(f"M1.4 n={n}: on the slice the pencil splits into the k-traceless block (eigenvalue F0<k,k>/8, "
               f"multiplicity {m0} = n(n-1)/2 - 1, unchanged by matter) and the 2x2 singlet block (tau, p) with "
               f"S = <k,k>[[-(F0/8)(n-2)/(n-1), J/2], [J/2, Z/2]] and R = [[(1+n lam)/((n-1)(1+lam)), beta/(1+lam)], "
               f"[beta/(1+lam), c - beta^2/(1+lam)]] [symbolic]", ok_dec and ok_tt and ok_2 and m0 == n * (n - 1) // 2 - 1)
        # M1.5 the window inequalities from the singlet block
        detR = sp.simplify(R2.det())
        detS = sp.simplify(S2.det())
        trAS = sp.simplify((R2.adjugate() * S2).trace())
        K0 = Z + 4 * (n - 1) * J ** 2 / ((n - 2) * F0)
        ok5 = (sp.simplify(detR - W1_expr(n, lam, beta, c) / ((n - 1) * (1 + lam))) == 0
               and sp.simplify(detS + kk ** 2 * (n - 2) * F0 * K0 / (16 * (n - 1))) == 0
               and sp.simplify(trAS - kk * W2_expr(n, lam, beta, c, F0, J, Z) / (8 * (n - 1) * (1 + lam))) == 0)
        report(f"M1.5 n={n}: det R_sing = [(1+n lam)c - n beta^2]/((n-1)(1+lam)); det S_sing = -(n-2)F0 K0 <k,k>^2/"
               f"(16(n-1)) with K0 = Z + 4(n-1)J^2/((n-2)F0); tr(adj(R) S) = <k,k>[4Z(1+n lam) - (n-2)F0(c(1+lam) - "
               f"beta^2) - 8(n-1)beta J]/(8(n-1)(1+lam)). Hence for lam > -1, F0 K0 > 0: rule converges <=> W1: (1+n lam)c "
               f"< n beta^2 and W2: 4Z(1+n lam) + (n-2)F0(beta^2 - (1+lam)c) < 8(n-1) beta J [symbolic]", ok5)
    # M1.6 invariant (Einstein-frame) form of W1, W2
    okall = True
    for n in (3, 4, 5):
        K0 = Z + 4 * (n - 1) * J ** 2 / ((n - 2) * F0)
        aS = -4 * J / ((n - 2) * F0)
        delta = beta / (1 + n * lam) - aS
        cE = c - n * beta ** 2 / (1 + n * lam)
        inv2 = (1 + n * lam) * (4 * K0 - (n - 1) * (n - 2) * F0 * delta ** 2) - (n - 2) * F0 * (1 + lam) * cE
        okall &= sp.simplify(W2_expr(n, lam, beta, c, F0, J, Z) - inv2) == 0
        okall &= sp.simplify(W1_expr(n, lam, beta, c) - (1 + n * lam) * cE) == 0
        # the shift h -> h + a p g with a = a_S removes the action's (tau, p) cross term and gives p the coefficient K0/2
        k = rand_k(n, rng)
        G, S, Pm, kk = scalar_forms(n, k, lam, beta, c, F0, J, Z)
        N = n * (n + 1) // 2
        A = sp.eye(N + 1)
        gco = coords(sp.eye(n), n)
        for I_ in range(N):
            A[I_, N] = -aS * gco[I_]                     # h = h_E - a_S p g: Jordan coordinates in terms of Einstein ones
        okall &= (A * Pm == Pm)
        SE = sp.simplify(A.T * S * A)
        GE = sp.simplify(A.T * G * A)
        Bm, m0 = adapted_slice_basis(n, k)
        STE = sp.simplify(Bm.T * SE * Bm)
        D = STE.shape[0]
        okall &= sp.simplify(STE[D - 2, D - 1]) == 0 and sp.simplify(STE[D - 1, D - 1] - kk * K0 / 2) == 0
        # the Einstein-frame metric: mixing beta_E = delta (1 + n lam); its scalar entry is c_E + n delta^2 (1 + n lam)
        okall &= sp.simplify(GE[N, :N] - sp.Matrix([[delta * (1 + n * lam) * x for x in gco]])) == sp.zeros(1, N)
        okall &= sp.simplify(GE[N, N] - (cE + n * delta ** 2 * (1 + n * lam))) == 0
    report("M1.6 n=3,4,5: Einstein-frame form. With a_S = -4J/((n-2)F0), delta = beta/(1+n lam) - a_S, c_E = c - n "
           "beta^2/(1+n lam): W1 <=> (1+n lam) c_E < 0 and W2 <=> (1+n lam)[4K0 - (n-1)(n-2)F0 delta^2] < (n-2)F0(1+lam)"
           " c_E. The linearised Einstein-frame map h_E = h + a_S p g fixes the gauge plane, removes the action's "
           "(tau, p) cross term (scalar coefficient K0/2), and turns the metric mixing into delta(1+n lam) [symbolic]", okall)
    # M1.7 decoupled limit = pure gravity (Theorem B) plus a scalar
    okall = True
    for n in (3, 4, 5):
        S2, R2 = singlet_blocks(n, 1, lam, 0, c, F0, 0, Z)
        ev = (R2.inv() * S2).eigenvals()
        rho = (2 - n) * (1 + lam) / (1 + n * lam)
        want = {sp.simplify(F0 / 8 * rho): 1, sp.simplify(Z / (2 * c)): 1}
        got = {sp.simplify(a): b for a, b in ev.items()}
        okall &= got == want
    report("M1.7 n=3,4,5: with beta = J = 0 the singlet eigenvalues are (F0/8)rho, rho = (2-n)(1+lam)/(1+n lam) "
           "(Theorem B), and Z/(2c) (the scalar); window (-1,-1/n) x {cZ > 0} [symbolic]", okall)
    # M1.8 exact LMS verdict on the full field space versus the analytic window (sampled grid)
    lam_vals_all = {3: [], 4: [], 5: []}
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        lams = [sp.Rational(-3, 2), sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Rational(-1, n) - sp.Rational(1, 20),
                sp.Rational(-1, n) + sp.Rational(1, 20), sp.Rational(1, 2), sp.Integer(3)]
        betas = [0, sp.Rational(1, 3), -1, 2, sp.Rational(7, 2)]
        cs = [-3, sp.Rational(-1, 4), sp.Rational(1, 2), 2, 9]
        Js = [0, sp.Rational(1, 2), -2]
        F0v, Zv = 2, 1
        agree = 0
        total = 0
        cover = {"I": 0, "II": 0, "out": 0}
        prem_and_unstable = 0
        prem_unstable_natural = 0
        stable_not_prem = 0
        fallbacks = 0
        t0 = time.time()
        for lv, bv, cv, Jv in itertools.product(lams, betas, cs, Js):
            G, S, Pm, kk = scalar_forms(n, k, lv, bv, cv, F0v, Jv, Zv)
            if dm(G).det() == 0:
                continue
            v, how = lms_verdict(G, S, Pm)
            fallbacks += how != "RH"
            pred = window_predicate(n, lv, bv, cv, F0v, Jv, Zv)
            total += 1
            agree += (v == pred)
            if pred:
                cover["I" if lv < sp.Rational(-1, n) else "II"] += 1
            else:
                cover["out"] += 1
            prem = premise_LMS(G, Pm)
            prem_and_unstable += prem and not v
            prem_unstable_natural += bool(prem and not v and cv > 0 and -1 < lv < sp.Rational(-1, n))
            stable_not_prem += v and not prem
        report(f"M1.8 n={n}, k={k}: exact LMS verdict (Routh-Hurwitz on the characteristic polynomial of the full "
               f"operator L, gauge modes included) agrees with the analytic window [lam > -1, W1, W2] at every grid point "
               f"(lam x beta x c x J, F0 = 2, Z = 1) [exact, sampled]", agree == total and fallbacks == 0,
               f"{agree}/{total}; window points: {cover['I']} with lam < -1/n, {cover['II']} with lam > -1/n; "
               f"{time.time() - t0:.0f} s")
        report(f"M1.9 n={n}: the LMS premise (exactly one negative direction, positive gauge block) is necessary but "
               f"not sufficient: stable without the premise at 0 points, premise without stability at "
               f"{prem_and_unstable} points [exact, sampled]", stable_not_prem == 0 and prem_and_unstable > 0,
               f"stable & not premise: {stable_not_prem}; premise & unstable: {prem_and_unstable}, of which "
               f"{prem_unstable_natural} have c > 0 and -1 < lam < -1/n (failure by mixing alone)")
    # M1.10 explicit counterexamples and an extension of the window beyond -1/n
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        rows = []
        okall = True
        cases = [("(a) lam=-1/2, beta=2, c=1, J=0", sp.Rational(-1, 2), 2, 1, 0, False),
                 ("(b) lam=0, beta=0, c=-1, J=1/2", 0, 0, -1, sp.Rational(1, 2), False),
                 ("(c) lam=0, J=0, beta, c in window", 0, {3: 2, 4: 1, 5: 1}[n], {3: 8, 4: 3, 5: 3}[n], 0, True)]
        for name, lv, bv, cv, Jv, expect in cases:
            G, S, Pm, kk = scalar_forms(n, k, lv, bv, cv, 2, Jv, 1)
            v, _ = lms_verdict(G, S, Pm)
            prem = premise_LMS(G, Pm)
            mre = min_re_eig(G, S, Pm)
            okall &= (v == expect) and prem
            rows.append(f"{name}: premise {prem}, stable {v}, min Re eig(L) {mre:.3f}")
        report(f"M1.10 n={n}: counterexamples to the LMS conjecture as stated, (a) inside the pure-gravity window with "
               f"strong trace-scalar mixing, (b) outside it with a negative-norm scalar; and (c) a convergent case at "
               f"lam = 0 > -1/n (matter mixing moves the upper end) [exact]", okall, "; ".join(rows))
    # M1.10d the projection of the window on lam is (-1, infinity): an explicit matter metric for every lam > -1;
    # for lam < -1 the matter-free gauge block has a negative direction whatever (beta, c)
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        rows = []
        okall = True
        for lv in [sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Rational(-1, n), 0, 1, 10]:
            if lv < sp.Rational(-1, n):
                bv, cv = 0, 1
            elif lv == sp.Rational(-1, n):
                bv, cv = 1, sp.Rational(n, n - 1) + 1
            else:                                   # J = 0, F0 = 2, Z = 1 (K0 = 1): delta = 2, c-hat at half its bound
                dl = 2
                dhat = sp.Rational((n - 1) * (n - 2), 4) * 2 * dl ** 2
                chat = -(1 + n * lv) * (dhat - 1) / (2 * (n - 2) * (1 + lv))
                bv = dl * (1 + n * lv)
                cv = 2 * chat + n * dl ** 2 * (1 + n * lv)
            G, S, Pm, kk = scalar_forms(n, k, lv, bv, cv, 2, 0, 1)
            v, _ = lms_verdict(G, S, Pm)
            okall &= v
            rows.append(f"lam={lv}: (beta, c) = ({bv}, {cv}) converges {v}")
        for lv in [sp.Rational(-11, 10), -2]:
            for trial in range(5):
                bv = sp.Rational(rng.randint(-9, 9), rng.randint(1, 3))
                cv = sp.Rational(rng.randint(-9, 9), rng.randint(1, 3))
                Jv = sp.Rational(rng.randint(-3, 3), 2)
                G, S, Pm, kk = scalar_forms(n, k, lv, bv, cv, 2, Jv, 1)
                if dm(G).det() == 0:
                    continue
                v, _ = lms_verdict(G, S, Pm)
                okall &= not v
        report(f"M1.10d n={n}: for every lam > -1 some ultralocal matter metric makes the rule converge (lam up to 10 "
               f"shown), while for lam < -1 no (beta, c, J) does (10 random tries): with matter the window's lower end "
               f"-1 is fixed by the matter-free gauge block, and its upper end is not fixed at all [exact]", okall,
               "; ".join(rows))
    # M1.11 conformal coupling
    xi, M2, phi0 = sp.symbols('xi M2 phi0')
    okall = True
    for n in (3, 4, 5):
        xic = sp.Rational(n - 2, 4 * (n - 1))
        F0x = M2 - xi * phi0 ** 2
        Jx = xi * phi0
        K0x = 1 + 4 * (n - 1) * Jx ** 2 / ((n - 2) * F0x)
        okall &= sp.simplify(F0x * K0x - (M2 - xi * (1 - xi / xic) * phi0 ** 2)) == 0
        okall &= sp.simplify((F0x * K0x).subs(xi, xic) - M2) == 0
        # beta = 0 family and the Einstein-pullback family: the window is xi-independent
        E0 = W2_expr(n, lam, 0, c, F0x, Jx, 1)
        okall &= sp.simplify(E0 - (4 * (1 + n * lam) - (n - 2) * F0x * c * (1 + lam))) == 0
        cE_, aS_ = sp.symbols('c_E a_S')
        aSx = -4 * Jx / ((n - 2) * F0x)
        bpb = aSx * (1 + n * lam)
        cpb = cE_ + n * aSx ** 2 * (1 + n * lam)
        Epb = W2_expr(n, lam, bpb, cpb, F0x, Jx, 1)
        okall &= sp.simplify(Epb - ((1 + n * lam) * 4 * K0x - (n - 2) * F0x * (1 + lam) * cE_)) == 0
        okall &= sp.simplify(W1_expr(n, lam, bpb, cpb) - (1 + n * lam) * cE_) == 0
    report("M1.11a n=3,4,5: F0 K0 = M^2 - xi(1 - xi/xi_c)phi0^2, equal to M^2 at xi = xi_c for every phi0; with no "
           "metric mixing (beta = 0), and for the Einstein-frame block-diagonal family, the window conditions do not "
           "involve xi beyond F0 > 0 [symbolic]", okall)
    # W2 boundary in xi for fixed metric data is generically not xi_c: explicit samples straddling xi_c
    okall = True
    rows = []
    for n in (3, 4, 5):
        xic = sp.Rational(n - 2, 4 * (n - 1))
        for (lv, bv, cv, M2v, ph) in [(sp.Rational(-1, 2), 1, 1, 10, 3), (0, 1, 3, 10, 2)]:
            vals = []
            for xv in (xic - sp.Rational(1, 40), xic, xic + sp.Rational(1, 40)):
                F0v = M2v - xv * ph ** 2
                vals.append(window_predicate(n, lv, bv, cv, F0v, xv * ph, 1))
            Ex = W2_expr(n, lv, bv, cv, M2v - xi * ph ** 2, xi * ph, 1)
            root = sp.solve(sp.Eq(Ex, 0), xi)
            okall &= len(set(vals)) == 1 and all(sp.simplify(r - xic) != 0 for r in root)
            rows.append(f"n={n} lam={lv},beta={bv},c={cv}: verdict {vals[1]} on both sides; W2 root xi*={[float(r) for r in root]}")
    report("M1.11b the window does not change at xi = xi_c (verdict constant across xi_c; the W2 root in xi is "
           "elsewhere) [exact]", okall, "; ".join(rows))
    # M1.12 the isotropic (closure) point with matter, and the frame-covariant kinetic metric
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        bk = 2 * J / F0
        ck = 4 * Z / F0 + 8 * J ** 2 / F0 ** 2
        G, S, Pm, kk = scalar_forms(n, k, sp.Rational(-1, 2), bk, ck, F0, J, Z)
        F = Pm.T * G
        ok1 = sp.simplify(S + F0 / 16 * F.T * F - F0 * kk / 8 * G) == sp.zeros(*G.shape)
        ok2 = sp.simplify(Pm.T * G * Pm - 2 * kk * sp.eye(n)) == sp.zeros(n, n)
        S2, R2 = singlet_blocks(n, kk, lam, beta, c, F0, J, Z)
        sol = sp.solve(list(R2 * F0 * kk / 8 - S2), [lam, beta, c], dict=True)
        ok3 = len(sol) == 1 and all(sp.simplify(sol[0][s_] - v_) == 0 for s_, v_ in
                                    [(lam, sp.Rational(-1, 2)), (beta, bk), (c, ck)])
        # pull-back of the Einstein-frame G_{-1/2} + (4 K0/F0) dp^2 by h_E = h + a_S p g
        K0 = Z + 4 * (n - 1) * J ** 2 / ((n - 2) * F0)
        aS = -4 * J / ((n - 2) * F0)
        GE, _, _, _ = scalar_forms(n, k, sp.Rational(-1, 2), 0, 4 * K0 / F0, F0, J, Z)
        N = n * (n + 1) // 2
        A = sp.eye(N + 1)
        gco = coords(sp.eye(n), n)
        for I_ in range(N):
            A[I_, N] = aS * gco[I_]                       # Einstein coordinates in terms of Jordan ones
        ok4 = sp.simplify(A.T * GE * A - G) == sp.zeros(*G.shape)
        report(f"M1.12 n={n}: the unique isotropic point of the matter pencil is (lam, beta, c) = (-1/2, 2J/F0, 4Z/F0 + "
               f"8J^2/F0^2): its G-orthogonal gauge has the minimal ghost 2<k,k>, S + (F0/16)|F|^2 = (F0<k,k>/8) G, and "
               f"G is the pull-back of the Einstein-frame G_(-1/2) + (4K0/F0)dphi^2 (the frame-covariant kinetic "
               f"metric) [symbolic]", ok1 and ok2 and ok3 and ok4)
    # M1.13 the Weyl-compensator form of GR: xi = xi_c, M = 0, ghost-sign scalar; Weyl is a gauge direction
    chi0 = sp.Symbol('chi0', positive=True)
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        xic = sp.Rational(n - 2, 4 * (n - 1))
        F0c, Jc, Zc = xic * chi0 ** 2, -xic * chi0, -1
        G, S, Pm, kk = scalar_forms(n, k, lam, beta, c, F0c, Jc, Zc)
        Wv = sp.Matrix(coords(2 * sp.eye(n), n) + [-sp.Rational(n - 2, 2) * chi0])
        okW = sp.simplify(S * Wv) == sp.zeros(S.shape[0], 1)
        # sampled exact comparison: LMS premise (one negative direction, positive diffeo+Weyl gauge block) vs rule
        agree = total = 0
        cover = 0
        for lv, bv, cv, ch in itertools.product([sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Rational(1, 3), 2],
                                                [0, sp.Rational(1, 2), -1, 3], [-4, sp.Rational(-1, 3), 1, 6], [1, 2]):
            Gs, Sx, Pm_, _ = scalar_forms(n, k, lv, bv, cv, xic * ch ** 2, -xic * ch, -1)
            Wx = sp.Matrix(coords(2 * sp.eye(n), n) + [-sp.Rational(n - 2, 2) * ch])
            Pws = sp.Matrix.hstack(Pm_, Wx)
            if dm(Gs).det() == 0 or (Pws.T * Gs * Pws).det() == 0:
                continue
            v, how = lms_verdict(Gs, Sx, Pws)
            prem = premise_LMS(Gs, Pws)
            total += 1
            agree += (v == prem)
            cover += v
        report(f"M1.13 n={n}: Weyl-compensator gravity (xi = xi_c, M = 0, Z = -1): the Weyl direction (2g, -(n-2)chi0/2)"
               f" is a null direction of the action symbol, and with diffeomorphisms + Weyl as gauge directions the LMS "
               f"premise is equivalent to convergence of the rule [symbolic + exact, sampled]", okW and agree == total,
               f"{agree}/{total} agree, {cover} convergent")
        # closed form of that window (k = e_0): u = beta p_W, v = c p_W^2, p_W = -(n-2) chi0 / 2
        k0 = [1] + [0] * (n - 1)
        G0_, S0_, Pm0, _ = scalar_forms(n, k0, lam, beta, c, F0c, Jc, Zc)
        Pw0 = sp.Matrix.hstack(Pm0, Wv)
        Bg = sp.simplify(Pw0.T * G0_ * Pw0)
        pW = -sp.Rational(n - 2, 2) * chi0
        u, v = beta * pW, c * pW ** 2
        # basis order: (k.e_0, k.e_1, ..., k.e_{n-1}, W); transverse diffeos decouple with norm 2
        okT = all(sp.simplify(Bg[a, b] - (2 if a == b else 0)) == 0 for a in range(1, n) for b in range(1, n)) and \
            all(sp.simplify(Bg[a, b]) == 0 for a in range(1, n) for b in (0, n))
        lw = sp.Matrix([[Bg[0, 0], Bg[0, n]], [Bg[n, 0], Bg[n, n]]])
        okL = (sp.simplify(lw[0, 0] - 4 * (1 + lam)) == 0
               and sp.simplify(lw.det() - 4 * (4 * (n - 1) * (1 + n * lam) + 4 * (n - 1) * u + (1 + lam) * v - u ** 2)) == 0)
        # exactly one negative direction of G <=> (1 + n lam) v < n u^2
        tp = sp.Matrix([[(1 + n * lam) / n, beta], [beta, c]])
        okN = sp.simplify(tp.det() * pW ** 2 - ((1 + n * lam) * v - n * u ** 2) / n) == 0
        report(f"M1.13b n={n}: closed form of the compensator window: gauge block positive <=> lam > -1 and "
               f"u^2 < 4(n-1)(1 + n lam + u) + (1+lam) v; one negative direction <=> (1 + n lam) v < n u^2 (u = beta p_W, "
               f"v = c p_W^2). With u = 0 and a negative compensator norm, -4(n-1)(1+n lam)/(1+lam) < v < 0, the window is "
               f"lam > -1/n: the rule then rotates the compensator, not the conformal factor of g [symbolic]",
               okT and okL and okN)


# =============================================================================================== M2

def maxwell_density_avg(n, k, H, a_c, a_s, F0, eM, Fbar, s=1, gravity=True):
    """<sqrt(g)[-F0 R/2 + (eM/4) g^{ma} g^{nb} F_mn F_ab]> at O(eps^2) for g = 1 + eps cos(theta) H and
    A = Abar + eps (a_c cos + a_s sin), with constant background field strength Fbar; k -> s k in the fluctuation."""
    sqrtg, ginv, Rs = ricci_scalar_density_planewave(n, k, H) if gravity else (None, None, None)
    if not gravity:
        I = sp.eye(n)
        t = H.trace()
        sqrtg = 1 + eps * Cc * t / 2 + eps ** 2 * Cc ** 2 * (t ** 2 / 8 - (H * H).trace() / 4)
        ginv = (I - eps * Cc * H + eps ** 2 * Cc ** 2 * H * H).applyfunc(_trunc)
    Ap = eps * (-sp.Matrix(a_c) * Ss_ + sp.Matrix(a_s) * Cc)          # d/dtheta of the fluctuation
    K = s * sp.Matrix(k)
    F = sp.Matrix(Fbar) + K * Ap.T - Ap * K.T
    M1 = (ginv * F).applyfunc(_trunc)                                 # truncate at O(eps^2) after every product
    M2 = (M1 * ginv).applyfunc(_trunc)
    trF = _trunc(sum(M2[i, j] * F[i, j] for i in range(n) for j in range(n)))   # tr(g^-1 F g^-1 F^T)
    L = eM / 4 * _trunc(sqrtg * trF)
    if gravity:
        L += _trunc(sqrtg * (-F0 / 2 * Rs))
    return _avg_eps2(_trunc(L))


def maxwell_forms(n, k, lam, e, F0, eM):
    """Metric G_lam + e g^{-1} and the Einstein-Maxwell action symbol on V + T*, and the gauge plane:
    diffeomorphisms (k.xi, 0) and U(1) (0, k)."""
    gp = grav_parts(n, k)
    N, kk = gp["N"], gp["kk"]
    K = sp.Matrix(k)
    G = sp.diag(gp["G0"] + lam * gp["G1"], e * sp.eye(n))
    S = sp.diag(-F0 / 4 * gp["Q"], eM / 2 * (kk * sp.eye(n) - K * K.T))
    Pm = sp.Matrix.hstack(sp.Matrix.vstack(gp["Pm"], sp.zeros(n, n)), sp.Matrix.vstack(sp.zeros(N, 1), K))
    return G, S, Pm, kk


def run_M2(rng):
    section("M2", "Einstein-Maxwell")
    lam, e, F0, eM = sp.symbols('lam e F0 e_M')
    # M2.1 ultralocal invariant metrics on V + T*: no mixing exists
    for n in (3, 4, 5):
        gens = so_generators(n)
        A_sym = [sym2_rep(X) for X in gens]
        dpair = inv_bilinear_dim(A_sym, gens)
        dsym = inv_sym_forms_dim(A_sym)
        dvec = inv_sym_forms_dim(gens)
        report(f"M2.1 n={n}: so(n)-invariant bilinear pairings Sym^2 x T* -> R: {dpair}; invariant symmetric forms on "
               f"Sym^2: {dsym} (the DeWitt family), on T*: {dvec}. With U(1) invariance and ultralocality (no A-dependence), "
               f"the most general metric is G_lam + e g^-1 (overall scale aside) [exact]", (dpair, dsym, dvec) == (0, 2, 1))
    # M2.2 the covariant symbol (Fbar = 0)
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        K = sp.Matrix(k)
        kk = (K.T * K)[0]
        if n < 5:
            hs = sp.symbols(f'h0:{n * (n + 1) // 2}')
            H = sp.zeros(n, n)
            for idx, (a, b) in enumerate(pairs(n)):
                H[a, b] = H[b, a] = hs[idx]
            av = list(sp.symbols(f'a0:{n}'))
            tag = "symbolic in h, a"
        else:
            H = sp.zeros(n, n)
            for (a, b) in pairs(n):
                H[a, b] = H[b, a] = sp.Rational(rng.randint(-5, 5), rng.randint(1, 3))
            av = [sp.Rational(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(n)]
            tag = "exact at a random rational point"
        Lav = maxwell_density_avg(n, k, H, av, [0] * n, F0, eM, sp.zeros(n, n))
        A = sp.Matrix(av)
        target = sp.Rational(1, 2) * (-F0 / 4 * fp_bilinear(K, kk, H, H) + eM / 2 * (kk * (A.T * A)[0] - (K.T * A)[0] ** 2))
        report(f"M2.2 n={n}, k={k}: plane-wave average of sqrt(g)[-F0 R/2 + (e_M/4)F^2] at O(eps^2) is (1/2)[-(F0/4)Q_k(h) "
               f"+ (e_M/2)(<k,k>|a|^2 - <k,a>^2)], no h-a term [{tag}]", sp.expand(Lav - target) == 0)
    # M2.3-2.5 gauge invariance, Schur complement, pencil
    for n in (3, 4, 5):
        k = rand_k(n, rng)
        G, S, Pm, kk = maxwell_forms(n, k, lam, e, F0, eM)
        okg = sp.simplify(S * Pm) == sp.zeros(S.shape[0], n + 1)
        SG, blk = schur(G, Pm)
        Rg = claimed_R_scalar(n, k, lam, 0, 0)
        N = n * (n + 1) // 2
        K = sp.Matrix(k)
        Rc = sp.diag(Rg[:N, :N], e * (sp.eye(n) - K * K.T / kk))
        oks = sp.simplify(SG - Rc) == sp.zeros(*SG.shape)
        report(f"M2.3 n={n}, k={k}: the action is invariant under (k.xi, 0) and (0, k); the Schur complement of "
               f"G_lam + e g^-1 over the (n+1)-dimensional gauge plane is R_k (Theorem B) + e |a_perp|^2 [symbolic in lam, e]",
               okg and oks)
        # pencil on the slice: traceless lifts, trace lift, transverse a
        Bs, m0 = adapted_slice_basis(n, k)
        Bs = Bs[:N, :Bs.shape[1] - 1]                          # drop the scalar column
        Vm = kernel_basis(k)
        Bfull = sp.Matrix.hstack(sp.Matrix.vstack(Bs, sp.zeros(n, Bs.shape[1])), sp.Matrix.vstack(sp.zeros(N, n - 1), Vm))
        RT = sp.simplify(Bfull.T * SG * Bfull)
        ST = sp.simplify(Bfull.T * S * Bfull)
        Dm = RT.shape[0]
        it = Dm - (n - 1) - 1                                  # index of the trace lift
        rho = (2 - n) * (1 + lam) / (1 + n * lam)
        ok_tt = sp.simplify(ST[:m0, :m0] - F0 * kk / 8 * RT[:m0, :m0]) == sp.zeros(m0, m0)
        ok_tr = sp.simplify(ST[it, it] - F0 * kk / 8 * rho * RT[it, it]) == 0
        ok_a = sp.simplify(ST[it + 1:, it + 1:] - eM * kk / (2 * e) * RT[it + 1:, it + 1:]) == sp.zeros(n - 1, n - 1)
        ok_off = all(sp.simplify(RT[i, j]) == 0 and sp.simplify(ST[i, j]) == 0
                     for i in range(Dm) for j in range(Dm)
                     if (i < m0) != (j < m0) or (i == it) != (j == it) or (i > it) != (j > it))
        report(f"M2.4 n={n}: the pencil is block diagonal on the k-isotypic components with eigenvalues F0<k,k>/8 "
               f"(traceless, mult {m0}), (F0<k,k>/8) rho (trace), e_M<k,k>/(2e) (transverse photon, mult {n - 1}) "
               f"[symbolic]", ok_tt and ok_tr and ok_a and ok_off)
        # sampled exact: rule <=> window (-1 < lam < -1/n, e > 0) <=> LMS premise
        agree = total = 0
        for lv, ev in itertools.product([sp.Rational(-3, 2), sp.Rational(-9, 10), sp.Rational(-1, 2),
                                         sp.Rational(-1, n) - sp.Rational(1, 30), sp.Rational(-1, n) + sp.Rational(1, 30),
                                         sp.Rational(1, 2)], [sp.Rational(-2), sp.Rational(-1, 3), sp.Rational(1, 2), 3]):
            Gs, Ssym, Pms, _ = maxwell_forms(n, k, lv, ev, 2, 1)
            v, _ = lms_verdict(Gs, Ssym, Pms)
            pred = (-1 < lv < sp.Rational(-1, n)) and ev > 0
            prem = premise_LMS(Gs, Pms)
            total += 1
            agree += (v == pred == prem)
        report(f"M2.5 n={n}: exact LMS verdict = window (-1 < lam < -1/n, e > 0) = LMS premise, on a (lam, e) grid "
               f"[exact, sampled]: the conjecture holds for Einstein-Maxwell at the level of the symbol", agree == total,
               f"{agree}/{total}")
    # M2.6 a constant background field strength mixes h and a only at first order in k
    for n in (3, 4, 5):
        khat = rand_k(n, rng)
        Fb = sp.zeros(n, n)
        for i in range(n):
            for j in range(i + 1, n):
                v = sp.Rational(rng.randint(-3, 3), rng.randint(1, 2))
                Fb[i, j], Fb[j, i] = v, -v
        hs = sp.symbols(f'h0:{n * (n + 1) // 2}')
        H = sp.zeros(n, n)
        for idx, (a, b) in enumerate(pairs(n)):
            H[a, b] = H[b, a] = hs[idx]
        ac = list(sp.symbols(f'ac0:{n}'))
        asn = list(sp.symbols(f'as0:{n}'))
        s = sp.Symbol('s')
        Lav = sp.expand(maxwell_density_avg(n, khat, H, ac, asn, 0, 1, Fb, s=s, gravity=False))
        poly = sp.Poly(Lav, *(list(hs) + ac + asn))
        cross = 0
        for mon, cf in poly.terms():
            dh = sum(mon[:len(hs)])
            da = sum(mon[len(hs):])
            if dh == 1 and da == 1:
                cross += cf * sp.prod([v ** e_ for v, e_ in zip(list(hs) + ac + asn, mon)])
        cross = sp.expand(cross)
        c2 = cross.coeff(s, 2)
        c1 = cross.coeff(s, 1)
        report(f"M2.6 n={n}: with a constant background Fbar != 0 the h-a cross terms of the quadratic Maxwell action "
               f"are exactly first order in k (s^1), never s^2: the principal symbol stays block diagonal [symbolic in h, a, s]",
               sp.expand(c2) == 0 and sp.expand(c1) != 0 and sp.expand(cross - c1 * s) == 0)


# =============================================================================================== M3

def su_basis(N):
    """Anti-Hermitian traceless basis of su(N) (sympy matrices with I)."""
    out = []
    for i in range(N):
        for j in range(i + 1, N):
            X = sp.zeros(N, N)
            X[i, j], X[j, i] = 1, -1
            out.append(X)
            Y = sp.zeros(N, N)
            Y[i, j], Y[j, i] = sp.I, sp.I
            out.append(Y)
    for j in range(N - 1):
        D = sp.zeros(N, N)
        D[j, j], D[j + 1, j + 1] = sp.I, -sp.I
        out.append(D)
    return out


def realify(Mc):
    Re = Mc.applyfunc(lambda z: sp.re(z))
    Im = Mc.applyfunc(lambda z: sp.im(z))
    return sp.BlockMatrix([[Re, -Im], [Im, Re]]).as_explicit()


def rep_on(basis_list, coord_fn, action):
    """Complex matrix of a linear action in a basis (coords by coord_fn)."""
    cols = [coord_fn(action(b)) for b in basis_list]
    return sp.Matrix(cols).T


def ps_scalar_reps():
    """Real 80-dimensional scalar fibre (10,1,3)_C + (1,2,2)_C + (6,1,1)_C; integer matrices of the 21 generators of
    su(4) + su(2)_L + su(2)_R (complex coordinates realified as (Re z, Im z) per irreducible piece)."""
    s4, s2 = su_basis(4), su_basis(2)
    sym4, sym2 = basis(4), basis(2)
    asym4 = []
    for a in range(4):
        for b in range(a + 1, 4):
            A = sp.zeros(4, 4)
            A[a, b], A[b, a] = 1, -1
            asym4.append(A)
    mat2 = []
    for a in range(2):
        for b in range(2):
            E = sp.zeros(2, 2)
            E[a, b] = 1
            mat2.append(E)
    cs4 = lambda M: [M[a, b] for (a, b) in pairs(4)]
    cs2 = lambda M: [M[a, b] for (a, b) in pairs(2)]
    ca4 = lambda M: [M[a, b] for a in range(4) for b in range(a + 1, 4)]
    cm2 = lambda M: [M[a, b] for a in range(2) for b in range(2)]
    out = []
    for idx in range(21):
        if idx < 15:
            X = s4[idx]
            c1013 = sp.kronecker_product(rep_on(sym4, cs4, lambda S: X * S + S * X.T), sp.eye(3))
            c122 = sp.zeros(4, 4)
            c611 = rep_on(asym4, ca4, lambda A: X * A + A * X.T)
        elif idx < 18:
            Y = s2[idx - 15]                      # su(2)_L
            c1013 = sp.zeros(30, 30)
            c122 = rep_on(mat2, cm2, lambda P_: Y * P_)
            c611 = sp.zeros(6, 6)
        else:
            Y = s2[idx - 18]                      # su(2)_R; the bidoublet carries the conjugate doublet: P -> -P Y
            c1013 = sp.kronecker_product(sp.eye(10), rep_on(sym2, cs2, lambda T: Y * T + T * Y.T))
            c122 = rep_on(mat2, cm2, lambda P_: -P_ * Y)
            c611 = sp.zeros(6, 6)
        M = sp.diag(realify(c1013), realify(c122), realify(c611))
        out.append(np.array([[int(x) for x in row] for row in M.tolist()], dtype=np.int64))
    return out


def ps_vev(vR, v1, v2):
    """Real coordinates (80) of Delta0 = vR S_44 (x) T_11 in (10,1,3) and Phi0 = diag(v1, v2) in (1,2,2)."""
    w = np.zeros(80, dtype=object)
    I44 = pairs(4).index((3, 3))
    J11 = pairs(2).index((0, 0))
    w[I44 * 3 + J11] = vR                         # real part of the (10,1,3) coordinate
    w[60 + 0] = v1                                # (1,2,2): complex coords (P00, P01, P10, P11), real parts first
    w[60 + 3] = v2
    return w


def _nullspace_int(M):
    """Integer basis (rows) of the right null space of an integer matrix, exact."""
    ns = DomainMatrix.from_Matrix(sp.Matrix(M.astype(object).tolist())).convert_to(QQ).nullspace().to_Matrix()
    rows = []
    for r in range(ns.shape[0]):
        v = [sp.Rational(x) for x in ns.row(r)]
        den = sp.ilcm(*[x.q for x in v]) if v else 1
        rows.append([int(x * den) for x in v])
    return np.array(rows, dtype=object)


def stabiliser_and_fixed(gens, w0):
    Mst = np.stack([(A.astype(object) @ w0) for A in gens], axis=1)           # 80 x 21
    hcoef = _nullspace_int(Mst)
    if len(hcoef) == 0:
        return 0, 80, None
    hb = [sum(int(cf) * A for cf, A in zip(row, gens)) for row in hcoef]
    fixed = _nullspace_int(np.vstack(hb).astype(object))
    return len(hb), len(fixed), fixed


def run_M3(rng):
    section("M3", "The programme's Pati-Salam scalars as a field-space-metric question")
    t0 = time.time()
    gens = ps_scalar_reps()
    # M3.1 representation check: commutators of the 21 generators reproduce su(4) + su(2) + su(2)
    s4, s2 = su_basis(4), su_basis(2)
    alg = [sp.diag(X, sp.zeros(2, 2), sp.zeros(2, 2)) for X in s4] + \
          [sp.diag(sp.zeros(4, 4), Y, sp.zeros(2, 2)) for Y in s2] + [sp.diag(sp.zeros(4, 4), sp.zeros(2, 2), Y) for Y in s2]
    Amat = sp.Matrix.hstack(*[sp.Matrix([sp.re(z) for z in B] + [sp.im(z) for z in B]) for B in alg])
    ok = True
    for _ in range(15):
        i, j = rng.sample(range(21), 2)
        Cm = alg[i] * alg[j] - alg[j] * alg[i]
        b = sp.Matrix([sp.re(z) for z in Cm] + [sp.im(z) for z in Cm])
        sol, params = Amat.gauss_jordan_solve(b)
        den = sp.ilcm(*[sp.Rational(x).q for x in sol]) if len(sol) else 1
        rhs = sum((int(sol[a] * den) * gens[a] for a in range(21)), np.zeros((80, 80), dtype=np.int64))
        ok &= np.array_equal(int(den) * (gens[i] @ gens[j] - gens[j] @ gens[i]), rhs)
    report("M3.1 the real 80-dimensional fibre (10,1,3)_C + (1,2,2)_C + (6,1,1)_C carries a representation of su(4) + "
           "su(2)_L + su(2)_R: commutators of the 21 generators match the Lie algebra (15 random pairs) [exact]", ok,
           f"{time.time() - t0:.0f} s")
    # M3.2 stabilisers and fixed subspaces (the only scalar directions that can mix with the conformal mode)
    rows = []
    res = {}
    for name, w0 in [("Delta0 only (PS -> SM)", ps_vev(1, 0, 0)), ("Delta0 + Phi0, v1 != v2", ps_vev(1, 2, 1)),
                     ("Delta0 + Phi0, v1 = v2", ps_vev(1, 1, 1))]:
        dh, dfix, fixed = stabiliser_and_fixed(gens, w0)
        res[name] = (dh, dfix)
        rows.append(f"{name}: dim stab = {dh}, dim fixed subspace = {dfix}")
    ok = res["Delta0 only (PS -> SM)"] == (12, 2) and res["Delta0 + Phi0, v1 != v2"] == (9, 6)
    report("M3.2 stabiliser h0 of the vacuum in su(4)+su(2)+su(2) (dim 21) and the h0-fixed subspace W^h0 of the scalar "
           "fibre: by equivariance the mixing vector B(Phi0) and the coupling J = xi Phi0 lie in W^h0, and every other scalar "
           "direction decouples from the conformal mode [exact]", ok, "; ".join(rows))
    # M3.3 invariant metrics on the smaller pieces: three parameters each for (1,2,2)_C and (6,1,1)_C
    g122 = [sp.Matrix(A[60:68, 60:68]) for A in gens if np.any(A[60:68, 60:68])]
    g611 = [sp.Matrix(A[68:80, 68:80]) for A in gens if np.any(A[68:80, 68:80])]
    d122, d611 = inv_sym_forms_dim(g122), inv_sym_forms_dim(g611)
    report(f"M3.3 invariant symmetric forms: (1,2,2)_C (8 real) has {d122}, (6,1,1)_C (12 real) has {d611} (two copies "
           f"of a real irreducible, so a 2x2 symmetric matrix of norms); (10,1,3)_C is of complex type (one form, Re<,>) "
           f"[exact]", (d122, d611) == (3, 3))
    # M3.4 reduced model of the k-singlet sector, n = 4, xi = 1/6 (spectral action), units M = 1
    n = 4
    k = rand_k(n, rng)
    xi_c = sp.Rational(1, 6)
    # (a) both VEVs, B = 0, positive matter metric: tau + 6 fixed directions + 2 decoupled directions
    vR, v1, v2 = 1, sp.Rational(1, 3), sp.Rational(1, 5)
    Phi0 = [vR, 0, v1, 0, v2, 0]                             # (radial R, phase R, Re P00, Im P00, Re P11, Im P11)
    F0v = 1 - xi_c * (vR ** 2 + v1 ** 2 + v2 ** 2)
    Jv = [xi_c * x for x in Phi0] + [0, 0]
    Zv = sp.eye(8)
    okA = totA = 0
    for lv in [sp.Rational(-3, 2), sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Rational(-3, 10), sp.Rational(-1, 5),
               sp.Rational(1, 2)]:
        for trial in range(3):
            Am = sp.Matrix(8, 8, lambda i, j: rng.randint(-2, 2))
            C = Am * Am.T + sp.eye(8)
            G, S, Pm, kk = multi_forms(n, k, lv, [0] * 8, C, F0v, Jv, Zv)
            v, _ = lms_verdict(G, S, Pm)
            totA += 1
            okA += (v == (-1 < lv < sp.Rational(-1, 4)))
    report("M3.4a reduced programme model (n = 4, xi = 1/6, both VEVs, tau + the 6 fixed directions + 2 decoupled ones): "
           "with no trace-scalar mixing (B = 0) and any positive matter metric the rule converges exactly for "
           "-1 < lam < -1/4, whatever the VEVs [exact, sampled]", okA == totA, f"{okA}/{totA}")
    # (b) PS -> SM stage (Delta0 only): fixed subspace = complex line of Delta0 (radial + phase, common norm c_R);
    # with a radial mixing B_R the exact verdict is the single-field window with (beta, c, J) = (B_R, c_R, xi vR)
    vR = sp.Rational(1, 10)
    F0v = 1 - xi_c * vR ** 2
    JR = xi_c * vR
    agree = tot = 0
    cnt = {"conv": 0, "prem_fail": 0}
    for lv, bR, cR in itertools.product([sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Rational(-1, 5), 0, 1],
                                        [0, sp.Rational(1, 2), 1, 2, -3], [-1, sp.Rational(1, 2), 1, sp.Rational(7, 2), 6]):
        C = sp.diag(cR, cR, 1, 1)
        G, S, Pm, kk = multi_forms(n, k, lv, [bR, 0, 0, 0], C, F0v, [JR, 0, 0, 0], sp.eye(4))
        if dm(G).det() == 0:
            continue
        v, _ = lms_verdict(G, S, Pm)
        pred = window_predicate(n, lv, bR, cR, F0v, JR, 1) and cR > 0
        tot += 1
        agree += (v == pred)
        cnt["conv"] += v
        cnt["prem_fail"] += premise_LMS(G, Pm) and not v
    report("M3.4b PS -> SM stage: with mixing along the (10,1,3) VEV the exact rule equals the single-field window "
           "(W1, W2 with beta = B_R, c = c_R, J = xi vR) together with c_R > 0 for the phase direction; premise-without-"
           "convergence points occur here too [exact, sampled]", agree == tot and cnt["prem_fail"] > 0,
           f"{agree}/{tot}; convergent {cnt['conv']}, premise but divergent {cnt['prem_fail']}")
    # M3.5 the hierarchy: the action's Weyl shift is far below the mixing threshold
    Mbar = 2.435e18
    rows = []
    ok = True
    for vR_GeV in (1e13, 4.5e13, 1e15, 1e16):
        x = vR_GeV / Mbar
        K0m1 = 4 * 3 / 2 * (1 / 6) ** 2 * x ** 2 / (1 - x ** 2 / 6)
        aS_planck = 4 * (1 / 6) * x / 2                      # |a_S| Mbar = 4 xi v/((n-2) F0) Mbar
        thr = 2 / math.sqrt(6)                               # |delta| Mbar above which d-hat > 1 (n = 4, K0 = 1)
        ok &= aS_planck < 1e-2 * thr and K0m1 < 1e-5
        rows.append(f"v_R = {vR_GeV:.1e} GeV: K0 - 1 = {K0m1:.1e}, |a_S| Mbar = {aS_planck:.1e}")
    report("M3.5 programme hierarchy (n = 4, xi = 1/6, Mbar = 2.435e18 GeV): the conformal coupling shifts K0 by "
           "< 1e-5 and the action's Weyl shift is < 1% of the threshold |delta| Mbar = 2/sqrt(6) at which mixing can "
           "move the window; only a Planck-size metric mixing beta Mbar ~ 1 matters [numerical]", ok, "; ".join(rows))


# =============================================================================================== main

def main(argv):
    rng = random.Random(20261015)
    secs = [a.upper() for a in argv] or ["M0", "M1", "M2", "M3"]
    table = {"M0": run_M0, "M1": run_M1}
    if "run_M2" in globals():
        table["M2"] = globals()["run_M2"]
    if "run_M3" in globals():
        table["M3"] = globals()["run_M3"]
    t0 = time.time()
    for s in secs:
        if s in table:
            ts = time.time()
            table[s](rng)
            print(f"   (section {s}: {time.time() - ts:.1f} s)")
    print("\n" + "=" * 110)
    for tag, (pp, ff) in SECTION_COUNTS.items():
        print(f"section {tag}: {pp} passed, {ff} failed")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks pass ({time.time() - t0:.0f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
