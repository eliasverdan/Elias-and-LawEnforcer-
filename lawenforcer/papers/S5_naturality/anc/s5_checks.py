"""Independent exact checks for the S5 paper (no import from the research record).

Exact rational arithmetic (sympy). Conventions: eta = diag(+1,-1,...,-1) (Lorentzian) or the identity
(Euclidean). Lower-index tensors transform infinitesimally under L (L^T eta + eta L = 0) by
    covector k:      -L^T k
    h in Sym^2:      -(L^T h + h L)
    F in Lambda^2:   -(L^T F + F L)
The pure-gauge plane of a covector k is N_k = {k xi^T + xi k^T}.

C1  Theorem 4.1 (the representation step of the proof of Theorem D): linear maps M: Sym^2 -> Lambda^2 that are
    equivariant under the little algebra of a non-null k and vanish on N_k. Expected: dimension 0 for n = 4, 5, 6;
    dimension 1 for n = 3, and that map is not closed (k ^ M(h) != 0).
C2  Contrast: Euclidean n = 4 with the Lie algebra su(2)_+ = Lambda^2_+ carrying the rotation action (the self-dual
    connection): gauge-invariant equivariant maps Sym^2 -> Lambda^2 (x) Lambda^2_+ exist (dimension >= 1); with a
    trivial action on the Lie algebra they do not (dimension 0).
C3  Proposition 5.1: commutant of rho_V(so(1,3)) in gl(V) has dimension 2; in so(V, G_lambda) dimension 0 for
    lambda = -1/2, 1/3, 2 (1 + 4 lambda != 0).
C4  Lemma 5.2: common stabiliser in gl(V) of the gauge planes
      Diff  (null covectors only): the scalars;
      TDiff, WTDiff, Diff x Weyl (null and off-shell covectors): dimension 11, solvable, real basis spectra.
C5  Lemma 6.1: symmetric bilinear forms on V invariant under the little algebra of a non-null k: dimension 5;
    with N_k in the radical: dimension 2.
"""
import itertools
import sympy as sp

PASS = []


def report(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}   {detail}")


def metric(n, euclid=False):
    return sp.eye(n) if euclid else sp.diag(1, *([-1] * (n - 1)))


def so_basis(n, euclid=False):
    """Basis of {L : L^T g + g L = 0}."""
    g = metric(n, euclid)
    out = []
    for a, b in itertools.combinations(range(n), 2):
        E = sp.zeros(n)
        E[a, b] = 1
        E[b, a] = -1
        out.append(g.inv() * E)  # L = g^{-1} A with A antisymmetric
    for L in out:
        assert sp.simplify(L.T * g + g * L) == sp.zeros(n)
    return out


def sym_basis(n):
    B = []
    for a in range(n):
        for b in range(a, n):
            E = sp.zeros(n)
            E[a, b] = 1
            E[b, a] = 1
            B.append(E)
    return B


def alt_basis(n):
    B = []
    for a, b in itertools.combinations(range(n), 2):
        E = sp.zeros(n)
        E[a, b] = 1
        E[b, a] = -1
        B.append(E)
    return B


def coords(M, basis):
    """Coordinates of matrix M in a basis of matrices (exact)."""
    cs = sp.symbols(f"c0:{len(basis)}")
    expr = sum((c * B for c, B in zip(cs, basis)), sp.zeros(*M.shape)) - M
    sol = sp.solve(list(expr), cs, dict=True)
    assert sol, "not in span"
    return sp.Matrix([sol[0].get(c, 0) for c in cs])


def rep_matrix(L, basis):
    """Matrix of h -> -(L^T h + h L) on the span of basis."""
    cols = [coords(-(L.T * B + B * L), basis) for B in basis]
    return sp.Matrix.hstack(*cols)


def little_algebra(n, k, euclid=False):
    basis = so_basis(n, euclid)
    cs = sp.symbols(f"l0:{len(basis)}")
    L = sum((c * B for c, B in zip(cs, basis)), sp.zeros(n))
    eqs = list(L.T * k)
    sols = sp.linsolve(eqs, cs)
    (sol,) = sols
    free = sorted(set().union(*[s.free_symbols for s in sol]), key=str)
    out = []
    for f in free:
        sub = {g: (1 if g == f else 0) for g in free}
        vals = [s.subs(sub) for s in sol]
        out.append(sum((v * B for v, B in zip(vals, basis)), sp.zeros(n)))
    return out


def gauge_plane(n, k):
    out = []
    for a in range(n):
        xi = sp.zeros(n, 1)
        xi[a] = 1
        out.append(k * xi.T + xi * k.T)
    return out


def nullspace_dim_maps(src_reps, dst_reps, src_kill_vectors):
    """dim of {M : M src(L) = dst(L) M for all L; M v = 0 for v in kill list}."""
    ds, dd = src_reps[0].shape[0], dst_reps[0].shape[0]
    Ms = sp.Matrix(dd, ds, sp.symbols(f"m0:{dd * ds}"))
    eqs = []
    for S, D in zip(src_reps, dst_reps):
        eqs += list(Ms * S - D * Ms)
    for v in src_kill_vectors:
        eqs += list(Ms * v)
    A, _ = sp.linear_eq_to_matrix(eqs, list(Ms))
    ns = A.nullspace()
    return len(ns), ns, Ms


# ---------------------------------------------------------------- C1
def check_C1():
    cases = {3: [sp.Matrix([2, 1, 0]), sp.Matrix([1, 2, 1])],
             4: [sp.Matrix([3, 1, 1, 0]), sp.Matrix([1, 2, 0, 1])],
             5: [sp.Matrix([2, 1, 0, 1, 0]), sp.Matrix([0, 1, 2, 0, 1])],
             # n = 6 (m = 5): the highest-weight eps1+eps2 case of Lambda^2 W (added 13 Nov after referee m4)
             6: [sp.Matrix([3, 1, 1, 0, 1, 0]), sp.Matrix([1, 2, 0, 1, 1, 0])]}
    g = None
    for n, ks in cases.items():
        S, A = sym_basis(n), alt_basis(n)
        for k in ks:
            lit = little_algebra(n, k)
            src = [rep_matrix(L, S) for L in lit]
            dst = [rep_matrix(L, A) for L in lit]
            kill = [coords(N, S) for N in gauge_plane(n, k)]
            dim, ns, Ms = nullspace_dim_maps(src, dst, kill)
            g = metric(n)
            ksq = (k.T * g.inv() * k)[0]
            if n >= 4:
                report(f"C1 n={n} k={list(k)} (k^2={ksq}): gauge-invariant little-group-equivariant maps Sym2->Lambda2",
                       dim == 0, f"dim {dim}")
            else:
                ok = dim == 1
                # closure: k ^ F for F = M(h), generic h
                sol = dict(zip(list(Ms), list(ns[0])))
                Mnum = Ms.subs(sol)
                h = sp.Matrix(3, 3, lambda i, j: sp.Rational(i + 2 * j + 1) if i <= j else 0)
                h = h + h.T
                Fv = Mnum * coords(h, S)
                F = sum((c * B for c, B in zip(Fv, A)), sp.zeros(3))
                # (k ^ F)_{012} = k0 F12 - k1 F02 + k2 F01
                kF = k[0] * F[1, 2] - k[1] * F[0, 2] + k[2] * F[0, 1]
                report(f"C1 n=3 k={list(k)} (k^2={ksq}): one gauge-invariant equivariant map, not closed",
                       ok and kF != 0, f"dim {dim}, (k^F)_012 = {kF}")


# ---------------------------------------------------------------- C2
def check_C2():
    n = 4
    S, A = sym_basis(n), alt_basis(n)
    # self-dual 2-forms (Euclidean): F01+F23, F02-F13, F03+F12 (one orientation)
    def two(a, b):
        E = sp.zeros(4)
        E[a, b] = 1
        E[b, a] = -1
        return E
    Lp = [two(0, 1) + two(2, 3), two(0, 2) - two(1, 3), two(0, 3) + two(1, 2)]
    for k in [sp.Matrix([1, 2, 0, 1]), sp.Matrix([3, 0, 1, 1])]:
        lit = little_algebra(n, k, euclid=True)
        src = [rep_matrix(L, S) for L in lit]
        dstA = [rep_matrix(L, A) for L in lit]
        dstP = [rep_matrix(L, Lp) for L in lit]  # Lambda^2_+ is invariant under SO(4)
        # Lie-algebra action on a tensor product: DA (x) 1 + 1 (x) DP
        dst = [sp.kronecker_product(DA, sp.eye(3)) + sp.kronecker_product(sp.eye(6), DP)
               for DA, DP in zip(dstA, dstP)]
        kill = [coords(N, S) for N in gauge_plane(n, k)]
        d_su2, _, _ = nullspace_dim_maps(src, dst, kill)
        d_triv, _, _ = nullspace_dim_maps(src, dstA, kill)
        report(f"C2 Euclidean n=4 k={list(k)}: maps Sym2 -> Lambda2 (x) Lambda2_+ (rotation action) vs trivial action",
               d_su2 >= 1 and d_triv == 0, f"dims {d_su2} vs {d_triv}")


# ---------------------------------------------------------------- C3
def check_C3():
    n = 4
    S = sym_basis(n)
    reps = [rep_matrix(L, S) for L in so_basis(n)]
    X = sp.Matrix(10, 10, sp.symbols("x0:100"))
    eqs = []
    for R in reps:
        eqs += list(X * R - R * X)
    A, _ = sp.linear_eq_to_matrix(eqs, list(X))
    dgl = len(A.nullspace())
    g = metric(n)
    res = []
    for lam in [sp.Rational(-1, 2), sp.Rational(1, 3), sp.Integer(2)]:
        # Gram matrix of G_lambda(h,h') = tr(g^-1 h g^-1 h') + lam tr(g^-1 h) tr(g^-1 h')
        G = sp.Matrix(10, 10, lambda i, j: (g.inv() * S[i] * g.inv() * S[j]).trace()
                      + lam * (g.inv() * S[i]).trace() * (g.inv() * S[j]).trace())
        e2 = eqs + list(G * X + X.T * G)
        A2, _ = sp.linear_eq_to_matrix(e2, list(X))
        res.append(len(A2.nullspace()))
    report("C3 commutant of rho_V(so(1,3)): dim 2 in gl(V), 0 in so(V,G_lambda) for lambda = -1/2, 1/3, 2",
           dgl == 2 and res == [0, 0, 0], f"gl: {dgl}, so: {res}")


# ---------------------------------------------------------------- C4
def stabiliser(planes, S):
    X = sp.Matrix(10, 10, sp.symbols("y0:100"))
    eqs = []
    for P in planes:
        Pc = sp.Matrix.hstack(*[coords(v, S) for v in P])
        ann = Pc.T.nullspace()  # vectors w with w^T Pc = 0
        if not ann:
            continue
        W = sp.Matrix.hstack(*ann).T
        eqs += list(W * X * Pc)
    A, _ = sp.linear_eq_to_matrix(eqs, list(X))
    ns = A.nullspace()
    return [sp.Matrix(10, 10, list(v)) for v in ns]


def derived_series(basis):
    dims = [len(basis)]
    cur = basis
    while cur:
        brs = [a * b - b * a for a in cur for b in cur]
        vecs = [sp.Matrix(list(m)) for m in brs]
        if not vecs:
            break
        M = sp.Matrix.hstack(*vecs)
        r = M.rank()
        if r == 0:
            dims.append(0)
            break
        cols = M.columnspace()
        cur = [sp.Matrix(10, 10, list(c)) for c in cols]
        dims.append(len(cur))
        if len(dims) > 6:
            break
    return dims


def check_C4():
    n = 4
    S = sym_basis(n)
    g = metric(n)
    null = [sp.Matrix(v) for v in [(5, 3, 4, 0), (5, 0, 3, 4), (5, 4, 0, 3), (5, -3, 4, 0), (5, 0, -3, 4),
                                    (5, 4, 0, -3), (3, 1, 2, 2), (3, 2, -2, 1), (3, -2, 1, 2), (13, 5, 12, 0),
                                    (13, 0, 5, 12), (3, 2, 1, -2)]]
    offs = [sp.Matrix(v) for v in [(1, 0, 0, 0), (0, 1, 0, 0), (2, 1, 0, 0), (1, 1, 1, 0), (0, 1, 2, 3),
                                    (3, 1, 2, 0), (1, 2, 3, 4), (2, 0, 1, 1), (4, 1, 1, 2), (1, 3, 0, 2)]]
    ginv = g.inv()

    def N(k):
        return gauge_plane(n, k)

    def T(k):
        # {k xi^T + xi k^T : <k, xi> = 0}
        xs = sp.Matrix([list(k.T * ginv)]).nullspace()
        return [k * x.T + x * k.T for x in xs]

    stab = stabiliser([N(k) for k in null], S)
    is_scalar = len(stab) == 1 and (stab[0] - stab[0][0, 0] * sp.eye(10)) == sp.zeros(10)
    report("C4 Diff: common stabiliser of the null gauge planes is the scalars", is_scalar, f"dim {len(stab)}")

    eta_v = g
    for name, planes in [("TDiff", [T(k) for k in null + offs]),
                         ("WTDiff", [T(k) + [eta_v] for k in null + offs]),
                         ("Diff x Weyl", [N(k) + [eta_v] for k in null + offs])]:
        st = stabiliser(planes, S)
        ds = derived_series(st)
        real = all(all(sp.im(sp.nsimplify(ev)) == 0 for ev in B.eigenvals()) for B in st)
        report(f"C4 {name}: stabiliser dim 11, solvable, real basis spectra", len(st) == 11 and ds[-1] == 0 and real,
               f"dim {len(st)}, derived series {ds}, real {real}")


# ---------------------------------------------------------------- C5
def check_C5():
    n = 4
    S = sym_basis(n)
    for k in [sp.Matrix([3, 1, 1, 0]), sp.Matrix([1, 2, 0, 1])]:
        lit = little_algebra(n, k)
        reps = [rep_matrix(L, S) for L in lit]
        Bm = sp.Matrix(10, 10, sp.symbols("b0:100"))
        eqs = list(Bm - Bm.T)
        for R in reps:
            eqs += list(Bm * R + R.T * Bm)
        A, _ = sp.linear_eq_to_matrix(eqs, list(Bm))
        d5 = len(A.nullspace())
        kill = [coords(Nv, S) for Nv in gauge_plane(n, k)]
        for v in kill:
            eqs += list(Bm * v)
        A2, _ = sp.linear_eq_to_matrix(eqs, list(Bm))
        d2 = len(A2.nullspace())
        report(f"C5 k={list(k)}: invariant symmetric forms on V: 5; with N_k in the radical: 2", d5 == 5 and d2 == 2,
               f"{d5}, {d2}")


if __name__ == "__main__":
    check_C1()
    check_C2()
    check_C3()
    check_C4()
    check_C5()
    print(f"\n{sum(PASS)}/{len(PASS)} checks passed")
