"""Scoping OP, check T2: does the lattice seed (Scoping LAT) survive when the observer is a label, not a field?
py -3.11 working/op_lattice.py > working/op_lattice_output.txt
(a) LAT's D4 point without its observer: which Lorentzian lattice is it?
(b) LAT's A4 point without its observer.
(c) The lattice's own Lorentz group O(3,1;Z): does it leave any vector or symmetric tensor invariant besides the metric?
    (finite octahedral subgroup alone, then with one integral reflection that mixes time and space added)
(d) Special observers of the unimodular Minkowski lattice: stabilisers and the majorant's class."""
import itertools, math
import numpy as np

np.set_printoptions(linewidth=150, suppress=True)
eta = np.diag([-1, 1, 1, 1])


def vectors(P, norm, box=3):
    out = []
    for v in itertools.product(range(-box, box + 1), repeat=4):
        v = np.array(v)
        if v @ P @ v == norm:
            out.append(v)
    return out


def auts(P, extra=None, box=3):
    """integer matrices A with A^T P A = P (P positive definite, small); optional extra forms to preserve too."""
    n = 4; cand = [vectors(P, P[i, i], box) for i in range(n)]
    res = []

    def rec(cols):
        i = len(cols)
        if i == n:
            A = np.array(cols).T
            if extra is None or all((A.T @ E @ A == E).all() for E in extra):
                res.append(A)
            return
        for v in cand[i]:
            if all(v @ P @ cols[j] == P[i, j] for j in range(i)):
                rec(cols + [v])
    rec([])
    return res


def reduce_split(g, box=3):
    """split off vectors of norm +-1 repeatedly (each splits an orthogonal summand); returns the diagonal part found and
    the Gram matrix of what is left."""
    diag = []; B = np.eye(len(g), dtype=int); G = g.copy()
    while len(G) > 1:
        found = None
        for v in itertools.product(range(-box, box + 1), repeat=len(G)):
            v = np.array(v)
            if abs(v @ G @ v) == 1 and math.gcd(*[int(abs(x)) for x in v if x] or [1]) == 1:
                found = v; break
        if found is None:
            break
        s = int(found @ G @ found); diag.append(s)
        # orthogonal complement: integer vectors x with x.G.v = 0 ; projection x -> x - s (x.G.v) v is integral since |v.v| = 1
        E = np.eye(len(G), dtype=int)
        proj = np.array([e - s * int(e @ G @ found) * found for e in E])        # rows span the complement (rank n-1)
        # pick a basis of the complement by Hermite-like elimination (small sizes: brute force with fractions avoided)
        from sympy import Matrix
        M = Matrix(proj.tolist())
        # row-reduce over the integers: use the Smith/Hermite form through sympy's integer nullspace of (G v)^T
        gv = Matrix((G @ found).tolist()).T
        ns = gv.nullspace()
        # make the nullspace basis integral and primitive
        Bc = []
        for vec in ns:
            den = math.lcm(*[int(x.q) for x in vec])
            w = np.array([int(x * den) for x in vec]); w //= math.gcd(*[int(abs(x)) for x in w if x])
            Bc.append(w)
        Bc = np.array(Bc)
        # saturate: the integer lattice orthogonal to v may be larger than the span of Bc; use LLL-free check on determinant
        Gc = Bc @ G @ Bc.T
        want = abs(int(round(np.linalg.det(G))))                               # |det complement| = |det G| because |v.v| = 1
        if abs(int(round(np.linalg.det(Gc)))) != want:
            # fall back: take the projections' lattice (index 1 in the complement since v splits off)
            Hm = Matrix(proj.tolist()).T
            from sympy.matrices.normalforms import hermite_normal_form
            Hn = hermite_normal_form(Hm)
            Bc = np.array(Hn.T.tolist(), dtype=int); Bc = Bc[[i for i in range(len(Bc)) if any(Bc[i])]]
            Gc = Bc @ G @ Bc.T
        G = Gc
    return diag, G


print('(a) the D4 point.  P = the Euclidean form on Z^4, observer u = (1,1,0,0) (a minimal vector of D4, norm 2).')
u = np.array([1, 1, 0, 0]); P = np.eye(4, dtype=int)
g = P - np.outer(P @ u, P @ u) * 2 // int(u @ P @ u)
print('    g = P - (2/u.P.u)(Pu)(Pu)^T on Z^4:\n', g, '\n    det', round(np.linalg.det(g)), ' odd' if any(g[i, i] % 2 for i in range(4)) else ' even',
      ' g(u,u) =', int(u @ g @ u))
D4 = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])      # a basis of D4 (rows)
gD = D4 @ g @ D4.T; PD = D4 @ P @ D4.T
print('    restricted to D4: det g', round(np.linalg.det(gD)), ' det P', round(np.linalg.det(PD)), ' all g-norms even:',
      all((v @ g @ v) % 2 == 0 for v in D4))
ev = [v for v in itertools.product(range(-1, 2), repeat=4) if (np.array(v) @ g @ np.array(v)) % 2 == 0]
print('    D4 = {x : sum x_i even} is exactly the set of even-norm vectors of (Z^4, g):',
      all((sum(v) % 2 == 0) == ((np.array(v) @ g @ np.array(v)) % 2 == 0) for v in itertools.product(range(-2, 3), repeat=4)))
d, rest = reduce_split(g)
print('    (Z^4, g) splits as diag', d, '+', rest.tolist(), ': the odd unimodular lattice of signature (3,1)')

print('\n(b) the A4 point.  P = the A4 Gram matrix, observer u = a simple root (norm 2).')
A4 = np.array([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
u = np.array([1, 0, 0, 0])
gA = A4 - np.outer(A4 @ u, A4 @ u) * 2 // int(u @ A4 @ u)
print('    g =\n', gA, '\n    det', round(np.linalg.det(gA)), ' odd' if any(gA[i, i] % 2 for i in range(4)) else ' even', ' signature',
      tuple(int(x) for x in ((np.linalg.eigvalsh(gA) > 0).sum(), (np.linalg.eigvalsh(gA) < 0).sum())))
d, rest = reduce_split(gA)
print('    splits as diag', d, '+ remaining Gram', rest.tolist(), ' det of the remainder', round(np.linalg.det(rest)))

print('\n(c) invariants of the lattice\'s Lorentz group on vectors and on symmetric 2-tensors (dimension of the fixed space)')
octa = []
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1, -1), repeat=3):
        M = np.zeros((4, 4), dtype=int); M[0, 0] = 1
        for i, p in enumerate(perm):
            M[1 + i, 1 + p] = signs[i]
        octa.append(M)
r = np.array([1, 1, 1, 1])                                    # eta-norm 2: the reflection x -> x - (x.r) r is integral
Rr = np.eye(4, dtype=int) - np.outer(r, eta @ r)
assert (Rr.T @ eta @ Rr == eta).all() and (Rr @ Rr == np.eye(4)).all()
print('    reflection in r = (1,1,1,1):\n', Rr, '\n    it sends the observer e_0 to', (Rr @ np.array([1, 0, 0, 0])).tolist())


def fixed_dims(gens):
    Vfix = np.vstack([G - np.eye(4) for G in gens])
    dv = 4 - np.linalg.matrix_rank(Vfix)
    idx = [(i, j) for i in range(4) for j in range(i, 4)]

    def sym_rep(G):
        M = np.zeros((10, 10))
        for a, (i, j) in enumerate(idx):
            E = np.zeros((4, 4)); E[i, j] = E[j, i] = 1
            T = G @ E @ G.T
            for b, (k, l) in enumerate(idx):
                M[b, a] = T[k, l]
        return M
    S = np.vstack([sym_rep(G) - np.eye(10) for G in gens])
    return dv, 10 - np.linalg.matrix_rank(S)


print('    octahedral group of the observer e_0 (48 elements): fixed vectors %d, fixed symmetric tensors %d' % fixed_dims(octa))
print('    with the integral reflection added:                 fixed vectors %d, fixed symmetric tensors %d' % fixed_dims(octa + [Rr]))
print('    (1 fixed symmetric tensor = the metric itself; the contravariant tensor u u is no longer fixed)')

print('\n(d) special observers of the unimodular Minkowski lattice: primitive timelike vectors of norm -1 and -2')
for u in (np.array([1, 0, 0, 0]), np.array([2, 1, 1, 0])):
    N = -int(u @ eta @ u); gu = eta @ u
    P = eta + np.outer(gu, gu) * 2 // N
    A = auts(P, extra=[eta])
    Aall = auts(P)
    mins = min(int(v @ P @ v) for v in itertools.product(range(-2, 3), repeat=4) if any(v) for v in [np.array(v)])
    print(f'    u = {u.tolist()} (norm {-N}): majorant P integral, det {round(np.linalg.det(P))}, minimum {mins}, |Aut P| {len(Aall)}, '
          f'automorphisms of P that also preserve g: {len(A)}; all of them fix the line of u: {all((a @ u == u).all() or (a @ u == -u).all() for a in A)}')
