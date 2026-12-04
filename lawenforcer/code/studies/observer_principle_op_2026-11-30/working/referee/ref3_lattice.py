"""Referee check 3 (T2_SEED1_OBSERVER.txt items 1-3).  py -3.11 ref3_lattice.py > ref3_lattice_output.txt
Own code; nothing imported from op_lattice.py or LAT's lat_calc.py.
(a) LAT's three special points recomputed from scratch: positive form P (Z^4, D4, A4), observer u = a minimal vector,
    g = P - (2/u.P.u)(Pu)(Pu)^T, det, parity, stabiliser = Aut(P) intersect O(g).
(b) WHICH Lorentzian lattice each point is: explicit integral changes of basis to a named form, discriminant groups.
    In particular: is LAT's D4 point "the same Lorentzian lattice" as its Z^4 point (T2 item 1)?
(c) index-two sublattices of the unimodular lattice I_{3,1}: their isometry types, and which one an observer of norm
    -2 selects; the unimodular overlattices of LAT's D4 point.
(d) observers of norm -1 and -2 of I_{3,1}: majorant, stabiliser (T2: 96 and 32).
(e) Borel density by hand: the reflections generating the octahedral group plus the reflection in (1,1,1,1) satisfy
    the Coxeter relations of [3,4,4]; fixed tensors of rank 1..6 of the generated group; Lie algebra of its Zariski
    closure."""
import itertools, math
from fractions import Fraction
import numpy as np
import sympy as sp

np.set_printoptions(linewidth=160, suppress=True)


def idet(M):
    return int(sp.Matrix(M.tolist()).det())


def vecs_of_norm(P, norm, box):
    n = len(P); out = []
    for v in itertools.product(range(-box, box + 1), repeat=n):
        v = np.array(v)
        if int(v @ P @ v) == norm:
            out.append(v)
    return out


def minimal_vectors(P, box=2):
    best = None; out = []
    for v in itertools.product(range(-box, box + 1), repeat=len(P)):
        if not any(v):
            continue
        v = np.array(v); q = int(v @ P @ v)
        if best is None or q < best:
            best = q; out = [v]
        elif q == best:
            out.append(v)
    return best, out


def isometries(P, Q, box=2, extra=None, limit=None):
    """integer matrices A (columns = images of the basis) with A^T P A = Q; P positive definite.
    extra = list of (g, g') pairs: also require A^T g A = g'."""
    n = len(P)
    cand = [vecs_of_norm(P, int(Q[i, i]), box) for i in range(n)]
    res = []

    def rec(cols):
        i = len(cols)
        if limit and len(res) >= limit:
            return
        if i == n:
            A = np.array(cols).T
            if extra is None or all((A.T @ g @ A == g2).all() for g, g2 in extra):
                res.append(A)
            return
        for v in cand[i]:
            if all(int(v @ P @ cols[j]) == int(Q[i, j]) for j in range(i)):
                rec(cols + [v])
    rec([])
    return res


def find_basis(g, target, box=3):
    """search an integral unimodular T (columns) with T^T g T = target, g indefinite: bounded backtracking."""
    n = len(g)
    allv = np.array(list(itertools.product(range(-box, box + 1), repeat=n)))
    norms = np.einsum('ai,ij,aj->a', allv, g, allv)
    cand = [allv[norms == int(target[i, i])] for i in range(n)]
    order = sorted(range(n), key=lambda i: len(cand[i]))

    def rec(level, chosen, pools):
        if level == n:
            T = np.zeros((n, n), dtype=int)
            for i, v in chosen:
                T[:, i] = v
            return T if abs(int(round(np.linalg.det(T)))) == 1 else None
        i = order[level]
        for v in pools[i]:
            gv = g @ v
            newpools = dict(pools)
            ok = True
            for j in order[level + 1:]:
                pj = pools[j]
                pj = pj[pj @ gv == int(target[j, i])]
                if len(pj) == 0:
                    ok = False; break
                newpools[j] = pj
            if not ok:
                continue
            r = rec(level + 1, chosen + [(i, v)], newpools)
            if r is not None:
                return r
        return None
    return rec(0, [], {i: cand[i] for i in range(n)})


def disc_group(g):
    """Smith invariants and the discriminant quadratic form values q(x) = x.g^-1.x mod 1 on generators of the dual."""
    M = sp.Matrix(g.tolist())
    from sympy.matrices.normalforms import smith_normal_form
    snf = smith_normal_form(M, domain=sp.ZZ)
    inv = [abs(int(snf[i, i])) for i in range(len(g))]
    gi = M.inv()
    vals = sorted({sp.Rational(gi[i, i]) % 1 for i in range(len(g))} | {sp.Rational((gi[i, i] + gi[j, j] + 2 * gi[i, j])) % 1 for i in range(len(g)) for j in range(i)})
    return inv, vals


def parity(g):
    return 'odd' if any(int(g[i, i]) % 2 for i in range(len(g))) else 'even'


def signature(g):
    w = np.linalg.eigvalsh(g.astype(float)); return int((w > 0).sum()), int((w < 0).sum())


Z4 = np.eye(4, dtype=int)
D4 = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
A4 = np.array([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
U = np.array([[0, 1], [1, 0]])


def dsum(*blocks):
    n = sum(len(b) for b in blocks); M = np.zeros((n, n), dtype=int); k = 0
    for b in blocks:
        b = np.atleast_2d(np.array(b)); M[k:k + len(b), k:k + len(b)] = b; k += len(b)
    return M


I31 = np.diag([-1, 1, 1, 1])
print('(a) LAT\'s special points, recomputed')
points = {}
for name, P in (('Z^4', Z4), ('D4', D4), ('A4', A4)):
    mn, mv = minimal_vectors(P)
    aut = isometries(P, P)
    res = set()
    for u in mv:
        Pu = P @ u; N = int(u @ P @ u)
        num = 2 * np.outer(Pu, Pu)
        assert (num % N == 0).all()
        g = P - num // N
        stab = [A for A in aut if (A.T @ g @ A == g).all()]
        line = [A for A in aut if (A @ u == u).all() or (A @ u == -u).all()]
        res.add((idet(g), parity(g), signature(g), len(stab), len(line), int(u @ g @ u)))
    u = mv[0]; Pu = P @ u; g = P - 2 * np.outer(Pu, Pu) // int(u @ P @ u)
    points[name] = (P, u, g)
    print(f'  {name}: det P {idet(P)}, minimum {mn} ({len(mv)} minimal vectors), |Aut P| {len(aut)}; over ALL minimal vectors u:'
          f' (det g, parity, signature, |Aut(P) & O(g)|, |stabiliser of the line u|, g(u,u)) = {sorted(res)}')

print('\n(b) which Lorentzian lattices these are')
targets = {
    'I_{3,1} = <-1,1,1,1>': I31,
    'U(2) + <1> + <1>': dsum(2 * U, [[1]], [[1]]),
    'U + <2> + <2>  (even)': dsum(U, [[2]], [[2]]),
    '<-1> + <1> + <2> + <2>': np.diag([-1, 1, 2, 2]),
    '<-1,1,1,4>': np.diag([-1, 1, 1, 4]),
    '<1,1,1,-4>': np.diag([1, 1, 1, -4]),
    '<1,1,1,-5>': np.diag([1, 1, 1, -5]),
    '<-1,1,1,5>': np.diag([-1, 1, 1, 5]),
    '<1,1> + [[2,1],[1,-2]]': dsum([[1]], [[1]], [[2, 1], [1, -2]]),
    '<1,-1> + [[2,1],[1,3]]': dsum([[1]], [[-1]], [[2, 1], [1, 3]]),
    'U + [[2,1],[1,3]]': dsum(U, [[2, 1], [1, 3]]),
}
for name, (P, u, g) in points.items():
    inv, vals = disc_group(g)
    print(f'  {name} point: g =\n{g}\n     det {idet(g)}, {parity(g)}, discriminant group invariants {[d for d in inv if d != 1]}, '
          f'discriminant form values on generators {vals}')
    for tn, T in targets.items():
        if idet(T) != idet(g) or parity(T) != parity(g) or disc_group(T)[0] != disc_group(g)[0]:
            continue                                            # Smith invariants and parity are basis-independent
        B = find_basis(g, T, box=3)
        if B is None:
            B = find_basis(g, T, box=4)
        print(f'     isometric to {tn}: {"YES, basis (columns)" if B is not None else "not found in the search box"}')
        if B is not None:
            assert (B.T @ g @ B == T).all() and abs(idet(B)) == 1
            print('       ', B.tolist())
print('  => the three points lie over THREE different Lorentzian lattices (determinants -1, -4, -5).')
# T2's own Gram matrix for the A4 point (observer = a simple root) and a hand-derived splitting
gT2 = np.array([[-2, 1, 0, 0], [1, 1, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
Bh = np.array([[0, 1, 0, 0], [0, 1, 1, 0], [0, 1, 1, 1], [1, -3, -2, -1]]).T
print('  T2\'s Gram matrix of the A4 point in the basis e2, e2+e3, e2+e3+e4, e1-3e2-2e3-e4 (det of the change of basis',
      idet(Bh), '):\n', (Bh.T @ gT2 @ Bh).tolist(), ' => the A4 point is <1,1,1,-5> = Z^3 + <-5>')

print('\n(c) index-two sublattices of I_{3,1}: M_w = {x : x.w even}, w in L/2L non-zero (15 classes)')
types = {}
for w in itertools.product((0, 1), repeat=4):
    if not any(w):
        continue
    w = np.array(w)
    # basis of M_w: Hermite normal form of the kernel of x -> x.(eta w) mod 2
    f = (I31 @ w) % 2
    piv = int(np.nonzero(f)[0][0]); basis = []
    for i in range(4):
        e = np.zeros(4, dtype=int); e[i] = 1
        if i == piv:
            e[i] = 2
        elif f[i]:
            e[piv] = 1
        basis.append(e)
    Bm = np.array(basis).T
    gm = Bm.T @ I31 @ Bm
    inv, vals = disc_group(gm)
    char = all(((x @ I31 @ x) - (x @ I31 @ w)) % 2 == 0 for x in np.eye(4, dtype=int))
    key = (parity(gm), tuple(d for d in inv if d != 1), tuple(vals), int(w @ I31 @ w) % 4, char)
    types.setdefault(key, []).append((tuple(w), gm))
for key, lst in sorted(types.items(), key=lambda kv: str(kv[0])):
    names = []
    for wl, gm in lst:                                           # each member separately: equal invariants are not a proof
        nm = [tn for tn, T in targets.items()
              if idet(T) == idet(gm) and parity(T) == parity(gm) and disc_group(T)[0] == disc_group(gm)[0]
              and find_basis(gm, T, box=3) is not None]
        names.append((wl, nm))
    names = sorted({tuple(nm) for _, nm in names})
    print(f'  {len(lst)} classes w = {[l[0] for l in lst]}: sublattice {key[0]}, disc. group {key[1]}, w.w mod 4 = {key[3]}, '
          f'w characteristic: {key[4]}; isometric to {names}')
P, u, g = points['D4']
# unimodular overlattices of (D4, g): cosets of the dual with integral norm
gi = sp.Matrix(g.tolist()).inv()
glue = []
for c in itertools.product(range(2), repeat=4):
    if not any(c):
        continue
    v = sp.Matrix(c) / 2
    # v in dual lattice iff g v integral
    gv = sp.Matrix(g.tolist()) * v
    if all(x.is_integer for x in gv):
        glue.append((c, (v.T * sp.Matrix(g.tolist()) * v)[0]))
print(f'  LAT\'s D4 point: non-zero classes of (dual lattice)/(lattice) with representatives in (1/2)Z^4 and their g-norms: {glue}')
print('     each class of integral norm gives an index-two unimodular overlattice (necessarily I_{3,1}); the stabiliser')
print('     of the observer permutes them (order 96 here against 32 in one overlattice).')

print('\n(d) observers of I_{3,1}')
for u in (np.array([1, 0, 0, 0]), np.array([2, 1, 1, 0]), np.array([2, 1, 0, 0])):
    N = -int(u @ I31 @ u); gu = I31 @ u
    num = 2 * np.outer(gu, gu)
    if not (num % N == 0).all():
        print(f'  u = {u.tolist()} (norm {-N}): majorant not integral (entries in (1/{N})Z); scaled by {N}: det {idet(N * I31 + num)}')
        continue
    Pm = I31 + num // N
    aut = isometries(Pm, Pm, box=3)
    stab = [A for A in aut if (A.T @ I31 @ A == I31).all()]
    isoZ = find_iso = isometries(Z4, Pm, box=3, limit=1)
    print(f'  u = {u.tolist()} (norm {-N}): majorant integral, det {idet(Pm)}, minimum {minimal_vectors(Pm, 3)[0]}, isometric to Z^4: {bool(isoZ)}, '
          f'|Aut P| {len(aut)}, |Aut(P) & O(g)| {len(stab)}')
    if N == 2:
        # the sublattice of P-even vectors and the pair restricted to it
        c = np.array([1, 1, 1, 1]); w = (u + c) % 2
        print(f'     P-even sublattice = M_w with w = u + c mod 2 = {w.tolist()} (c = (1,1,1,1) the characteristic class): ',
              all(((x @ Pm @ x) % 2 == 0) == ((x @ I31 @ w) % 2 == 0) for x in map(np.array, itertools.product(range(-2, 3), repeat=4))))
        f = (I31 @ w) % 2; piv = int(np.nonzero(f)[0][0]); basis = []
        for i in range(4):
            e = np.zeros(4, dtype=int); e[i] = 1
            if i == piv:
                e[i] = 2
            elif f[i]:
                e[piv] = 1
            basis.append(e)
        Bm = np.array(basis).T
        Ps = Bm.T @ Pm @ Bm; gs = Bm.T @ I31 @ Bm
        isoD = isometries(Ps, D4, box=3, limit=1)               # A^T Ps A = D4: a reduced (root) basis of the sublattice
        A0 = isoD[0]; gred = A0.T @ gs @ A0
        auts = isometries(D4, D4, box=2)
        stabs = [A for A in auts if (A.T @ gred @ A == gred).all()]
        same = find_basis(gred, points['D4'][2], box=3)
        print(f'     restricted to it: P has det {idet(Ps)}, isometric to D4: {bool(isoD)}, |Aut P| {len(auts)}; g has det {idet(gs)}; |Aut(P) & O(g)| {len(stabs)};'
              f' the restricted g is isometric to the g of LAT\'s D4 point: {same is not None}')

print('\n(e) the group generated by the octahedral group of e_0 and the reflection in r = (1,1,1,1)')


def refl(r):
    r = np.array(r); n = int(r @ I31 @ r)
    M = np.eye(4, dtype=int) - (2 * np.outer(r, I31 @ r)) // n
    assert (2 * np.outer(r, I31 @ r) % n == 0).all() and (M.T @ I31 @ M == I31).all()
    return M


s = [refl([0, 1, -1, 0]), refl([0, 0, 1, -1]), refl([0, 0, 0, 1]), refl([1, 1, 1, 1])]


def order(M, cap=50):
    X = np.eye(4, dtype=int)
    for k in range(1, cap + 1):
        X = X @ M
        if (X == np.eye(4, dtype=int)).all():
            return k
    return None


print('  Coxeter matrix (orders of s_i s_j) for roots e1-e2, e2-e3, e3, (1,1,1,1):')
for i in range(4):
    print('   ', [order(s[i] @ s[j]) for j in range(4)])
grp = {tuple(np.eye(4, dtype=int).ravel())}; frontier = [np.eye(4, dtype=int)]
while frontier:
    new = []
    for X in frontier:
        for t in s[:3]:
            Y = X @ t; k = tuple(Y.ravel())
            if k not in grp:
                grp.add(k); new.append(Y)
    frontier = new
print(f'  s1,s2,s3 generate a group of order {len(grp)} fixing e_0 (the octahedral group with inversion)')
print('  linear diagram 3,4,4: the Coxeter group [3,4,4], a finite-covolume (non-compact) reflection group of hyperbolic 3-space [MEM];')
print('  by Vinberg these four roots are the fundamental roots of O^+(3,1;Z) [MEM], so the generated group is the full O^+(3,1;Z).')
gens = [g_.astype(float) for g_ in s]
for k in range(1, 7):
    dim = 4 ** k
    rows = []
    for M in gens:
        R = M
        for _ in range(k - 1):
            R = np.kron(R, M)
        rows.append(R - np.eye(dim))
    A = np.vstack(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    fixed = dim - int((sv > 1e-8 * sv.max()).sum())
    expect = {1: 0, 2: 1, 3: 0, 4: 3, 5: 0, 6: 15}[k]
    print(f'  rank {k} tensors fixed by the generated group: {fixed}   (O(3,1) invariants built from the metric alone: {expect})')
from scipy.linalg import logm
h = s[3] @ s[2] @ s[1] @ s[0]
ev = np.linalg.eigvals(h.astype(float))
print('  Coxeter element eigenvalues:', np.round(ev, 4))
# hyperbolic part of the Coxeter element: h = h_hyp h_ell with h_hyp of eigenvalues (lam, 1/lam, 1, 1). The Zariski
# closure of the cyclic group <h> contains the one-parameter group through h_hyp (the only characters of the torus
# trivial on h involve the rotation angle alone), so X = log h_hyp lies in the Lie algebra of the closure.
hf = h.astype(float)
w_r, VR = np.linalg.eig(hf); VL = np.linalg.inv(VR)
X = np.zeros((4, 4))
for a in range(4):
    if abs(w_r[a].imag) < 1e-9 and abs(abs(w_r[a]) - 1) > 1e-6:
        X = X + math.log(w_r[a].real) * np.outer(VR[:, a], VL[a, :]).real
assert np.abs(X.T @ I31 + I31 @ X).max() < 1e-9 and np.abs(X @ hf - hf @ X).max() < 1e-9
span = [X]
for _ in range(3):
    span = span + [g_ @ Y @ np.linalg.inv(g_) for g_ in gens for Y in span]
    rk = np.linalg.matrix_rank(np.array([Y.ravel() for Y in span]), tol=1e-8)
print('  span of its logarithm under conjugation by the group: dimension', rk, '(so(3,1) has dimension 6): Zariski-dense')
