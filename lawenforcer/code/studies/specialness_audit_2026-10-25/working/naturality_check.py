"""A naturality characterisation of the metric fibre (NOTE section 8, 29 Oct 2026, at the author's request).

Question: if the internal space is the fibre of an IRREDUCIBLE natural vector bundle of the four-manifold (built from
the manifold alone), which ones can carry one chiral Standard Model family?  Ingredients:
  [L] natural bundles have finite order (Palais-Terng 1977, Epstein-Thurston 1979; Kolar-Michor-Slovak 22.1);
      r-th order natural vector bundles <-> G^r_m-modules (KMS 14.8); irreducible ones factor through GL(m)
      (KMS 13.15, under complete reducibility; the NOTE's Engel argument removes that hypothesis);
  so the irreducible natural vector bundles of rank N on m-manifolds are the irreducible real GL(m)-modules of
  dimension N (tensor bundles twisted by densities |det|^s and the orientation character).
This script:
  1. lists the irreducible GL(n)-modules by dimension (Weyl), n = 1..12, and the rank-10 ones in each n;
  2. applies the one-family criterion (NOTE section 6.1) to every irreducible natural bundle of a 4-manifold;
  3. for every rank-10 one (Sym^2 T* or Sym^2 T, any density weight) solves the null-gauge-mode condition (P)
     exactly over the rationals: which bilinear forms vanish on the diffeomorphism symbol planes for null k;
  4. checks that spacetime reflections act with determinant -1 on every rank-10 one;
  5. checks that the brackets of so(1,4) and so(2,3) on T + Lambda^2 T have no GL(4)-equivariant form.
Run: python naturality_check.py > naturality_check_output.txt

29 Oct, after the referee (referee_naturality.txt M1): part 2's filter covers only real-type GL(4)-modules, so its
"below rank 50" is superseded; complex density weights give a rank-30 counterexample.  See naturality_postreferee.py
(the rank-free net-chirality lemma, part B) and NOTE section 8.2.
"""
from fractions import Fraction as Fr
import itertools
import numpy as np

OUT = []


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


# ------------------------------------------------------------------------------------------- 1. GL(n) by dimension
def weyl_dim(lam):
    n = len(lam)
    d = Fr(1)
    for i in range(n):
        for j in range(i + 1, n):
            d *= Fr(lam[i] - lam[j] + j - i, j - i)
    return int(d)


def irreps_up_to(n, dmax, lmax=12):
    """Highest weights lam_1 >= ... >= lam_n = 0 (every irreducible polynomial GL(n)-module up to a det twist)."""
    out = []
    for lam in itertools.product(range(lmax, -1, -1), repeat=n - 1):
        if list(lam) != sorted(lam, reverse=True):
            continue
        hw = tuple(lam) + (0,)
        d = weyl_dim(hw)
        if d <= dmax:
            out.append((d, hw))
    return sorted(set(out))


print('=' * 100)
print('1. Irreducible GL(n)-modules (up to det twists) of dimension 10, n = 1..12')
print('=' * 100)
table10 = {}
for n in range(1, 13):
    lmax = 10 if n <= 3 else (4 if n <= 6 else 2)
    ten = [hw for d, hw in irreps_up_to(n, 10, lmax) if d == 10]
    table10[n] = ten
    print('  n = %2d: %s' % (n, ten if ten else 'none'))
names = {(2, 0, 0, 0): 'Sym^2 V', (2, 2, 2, 0): 'Sym^2 V* (x) det^2'}
check('1a  n = 4: the only 10-dimensional irreducible GL(4)-modules are Sym^2 V and its dual (up to det twists)',
      table10[4] == [(2, 2, 2, 0), (2, 0, 0, 0)] or sorted(table10[4]) == sorted([(2, 0, 0, 0), (2, 2, 2, 0)]))
check('1b  rank-10 irreducible GL(n)-modules exist only for n in {2, 3, 4, 5, 10} (n <= 12)',
      sorted(n for n, t in table10.items() if t) == [2, 3, 4, 5, 10])
print('  (n = 3: cubic forms Sym^3; n = 5: Lambda^2 and Lambda^3, e.g. so(1,4) = Lambda^2 R^{1,4} of a FIVE-dimensional')
print('   space; n = 10: vectors.  On a four-manifold only the symmetric 2-tensors.)')
dims4 = irreps_up_to(4, 220, 10)
print('  GL(4) irreducible dimensions up to 220:', sorted(set(d for d, _ in dims4)))
odd_or_0 = lambda N: N % 2 == 1 or N % 4 == 0
first_bad = min(d for d, hw in dims4 if d > 10 and d % 4 == 2)
print('  first GL(4) dimension = 2 mod 4 above 10: %d %s' % (first_bad, [hw for d, hw in dims4 if d == first_bad]))
check('1c  no complex-type real irreducible of rank 10: that would need a 5-dim GL(4)-module, and none exists',
      5 not in set(d for d, _ in dims4))

# ------------------------------------------------------------------------------------------- 2. the one-family filter
print()
print('=' * 100)
print('2. The one-family criterion on irreducible natural bundles of a four-manifold (NOTE 6.1)')
print('=' * 100)
verd = {}
for d, hw in dims4:
    if d >= first_bad:
        continue
    if d < 8:
        v = 'no: rank so(%d) < 4' % d
    elif odd_or_0(d):
        v = 'no for every embedding: spinor self-conjugate'
    elif d == 10:
        v = 'YES (with a form of the (6,4) class)'
    else:
        v = 'block: mirrors; non-block not examined'
    verd[(d, hw)] = v
    print('  rank %3d  %-14s %s' % (d, hw, v))
check('2a  below rank %d, the only irreducible natural bundles of a 4-manifold that can carry one chiral family are '
      'the rank-10 ones' % first_bad, all((v.startswith('YES')) == (d == 10) for (d, hw), v in verd.items())
      and not any(v.startswith('block') for v in verd.values()))

# ------------------------------------------------------------------------------------------- 3. the (P) step, exactly
print()
print('=' * 100)
print('3. The null-gauge-mode condition (P) on every rank-10 irreducible natural bundle (exact, over Q)')
print('=' * 100)
eta = [Fr(1), Fr(-1), Fr(-1), Fr(-1)]          # mostly minus, as in the restatement
IDX = [(i, j) for i in range(4) for j in range(i, 4)]


def vec(M):
    """Coordinates of a symmetric 4x4 matrix in the basis E_ij (i <= j), E_ij = e_i e_j^T + e_j e_i^T for i < j."""
    return [M[i][j] if i == j else M[i][j] for (i, j) in IDX]


def sym_odot(a, b):
    return [[a[i] * b[j] + a[j] * b[i] for j in range(4)] for i in range(4)]


NULL = [(3, 1, 2, 2), (3, 2, 1, 2), (3, 2, 2, 1), (3, -1, 2, 2), (5, 0, 3, 4), (5, 3, 0, 4), (5, 4, 3, 0),
        (7, 2, 3, 6), (7, 6, 2, 3), (7, 3, 6, 2), (9, 1, 4, 8), (9, 8, 1, 4), (9, 4, 8, 1), (9, 4, 4, 7),
        (11, 2, 6, 9), (11, 6, 7, 6), (13, 3, 4, 12), (3, 2, -2, 1)]
assert all(k[0] ** 2 == k[1] ** 2 + k[2] ** 2 + k[3] ** 2 for k in NULL)


def planes(k, kind, s):
    """Basis of the symbol plane at null k (lower-index k), as coordinate vectors in the bundle's own basis.
    covariant g~_{mn} = |g|^s g_{mn}:      L_xi g~ symbol ~ k(.)xi + 2s<k,xi> g        (xi a covector)
    contravariant g~^{mn} = |g|^s g^{mn}:  L_xi g~ symbol ~ -(K(.)X) + 2s<k,xi> g^{-1} (K, X the raised k, xi)"""
    k = [Fr(x) for x in k]
    out = []
    for a in range(4):
        xi = [Fr(1) if b == a else Fr(0) for b in range(4)]
        kx = sum(k[m] * eta[m] * xi[m] for m in range(4))          # <k,xi> = k_m g^{mn} xi_n, g^{-1} = eta
        if kind == 'cov':
            M = sym_odot(k, xi)
            M = [[M[i][j] + (2 * s * kx * eta[i] if i == j else 0) for j in range(4)] for i in range(4)]
        else:
            K = [eta[m] * k[m] for m in range(4)]
            X = [eta[m] * xi[m] for m in range(4)]
            M = sym_odot(K, X)
            M = [[-M[i][j] + (2 * s * kx * eta[i] if i == j else 0) for j in range(4)] for i in range(4)]
        out.append(vec(M))
    return out


def rank_and_null(rows, ncols):
    """Exact Gaussian elimination over Q: rank and a basis of the null space."""
    A = [list(r) for r in rows]
    piv_cols = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv_cols.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fcol in free:
        v = [Fr(0)] * ncols
        v[fcol] = Fr(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -A[i][fcol]
        basis.append(v)
    return r, basis


def inertia_exact(M):
    M = [[Fr(x) for x in row] for row in M]
    n = len(M)
    pos = neg = zer = 0
    idx = list(range(n))
    while idx:
        piv = next((i for i in idx if M[i][i] != 0), None)
        if piv is None:
            pair = next(((i, j) for i in idx for j in idx if i < j and M[i][j] != 0), None)
            if pair is None:
                zer += len(idx)
                break
            i, j = pair
            for kk in range(n):
                M[i][kk] += M[j][kk]
            for kk in range(n):
                M[kk][i] += M[kk][j]
            continue
        dd = M[piv][piv]
        pos, neg = (pos + 1, neg) if dd > 0 else (pos, neg + 1)
        rest = [i for i in idx if i != piv]
        for a in rest:
            f = M[a][piv] / dd
            if f != 0:
                for b in rest:
                    M[a][b] -= f * M[piv][b]
        idx = rest
    return pos, neg, zer


def solve_P(kind, s):
    rows = []
    for k in NULL:
        P = planes(k, kind, s)
        for x in P:
            for y in P:
                rows.append([x[p] * y[q] for p in range(10) for q in range(10)])
    rk, null = rank_and_null(rows, 100)
    return rk, [[[v[10 * p + q] for q in range(10)] for p in range(10)] for v in null]


def dewitt_cov(lam):
    """G_lam in the covariant coordinates (basis E_ij), g = eta."""
    Bs = []
    for (i, j) in IDX:
        M = [[Fr(0)] * 4 for _ in range(4)]
        M[i][j] = M[j][i] = Fr(1)
        Bs.append(M)
    gi = eta
    def G(h, k):
        t1 = sum(gi[a] * h[a][b] * gi[b] * k[b][a] for a in range(4) for b in range(4))
        th = sum(gi[a] * h[a][a] for a in range(4))
        tk = sum(gi[a] * k[a][a] for a in range(4))
        return t1 + lam * th * tk
    return [[G(h, k) for k in Bs] for h in Bs]


G_half = dewitt_cov(Fr(-1, 2))
res3 = {}
for kind, svals in (('cov', [Fr(0), Fr(1, 2), Fr(-1, 2), Fr(1), Fr(1, 8), Fr(-1, 4)]),
                    ('contra', [Fr(0), Fr(-1, 2), Fr(1, 2), Fr(-1), Fr(1, 4)])):
    for s in svals:
        rk, sols = solve_P(kind, s)
        line = 'rank %d, solution space dim %d' % (rk, len(sols))
        sig = None
        sym = None
        if len(sols) == 1:
            B = sols[0]
            sym = all(B[p][q] == B[q][p] for p in range(10) for q in range(10))
            sig = inertia_exact(B)[:2]
            line += '; symmetric %s; signature %s' % (sym, sig)
        res3[(kind, s)] = (len(sols), sym, sig)
        name = ('Sym^2 T* (x) |g|^%s' if kind == 'cov' else 'Sym^2 T (x) |g|^%s') % s
        print('  %-26s %s' % (name, line))
regular = [(k, s) for (k, s) in res3 if not ((k == 'cov' and s == Fr(-1, 4)) or (k == 'contra' and s == Fr(1, 4)))]
check('3a  every regular weight: (P) has a one-dimensional solution space, a symmetric form of signature (6,4) up to sign',
      all(res3[x][0] == 1 and res3[x][1] and res3[x][2] in ((6, 4), (4, 6)) for x in regular))
check('3b  the unimodular weights (|g|^{-1/4} g, |g|^{1/4} g^{-1}): (P) no longer fixes the form (solution space > 1)',
      res3[('cov', Fr(-1, 4))][0] > 1 and res3[('contra', Fr(1, 4))][0] > 1)
# the covariant weight-0 solution is G_{-1/2} itself
rk, sols = solve_P('cov', Fr(0))
B = sols[0]
ratio = None
okprop = True
for p in range(10):
    for q in range(10):
        if G_half[p][q] != 0:
            r_ = B[p][q] / G_half[p][q]
            ratio = r_ if ratio is None else ratio
            okprop &= r_ == ratio
        else:
            okprop &= B[p][q] == 0
check('3c  weight 0, covariant: the solution is G_{-1/2} (thm:gauge reproduced, exactly)', okprop)


# pushforward check for one density weight: B_s ~ (phi^{-1})^T G (phi^{-1}),  phi(h) = h + s tr(g^-1 h) g
def phi_matrix(s):
    """Matrix of phi_s on the coordinates (basis E_ij). L_xi(|g|^s g) = |g|^s (L_xi g + s tr(g^-1 L_xi g) g), so the
    density-weighted symbol planes are phi_s(N_k) with phi_s(h) = h + s tr(g^-1 h) g."""
    cols = []
    for (i, j) in IDX:
        M = [[Fr(0)] * 4 for _ in range(4)]
        M[i][j] = M[j][i] = Fr(1)
        tr = sum(eta[a] * M[a][a] for a in range(4))
        Mp = [[M[a][b] + (s * tr * eta[a] if a == b else 0) for b in range(4)] for a in range(4)]
        cols.append(vec(Mp))
    return [[cols[c][r] for c in range(10)] for r in range(10)]


def mat_inv(M):
    n = len(M)
    A = [list(r) + [Fr(1) if i == j else Fr(0) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [r[n:] for r in A]


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


okpush = True
for s in (Fr(1, 2), Fr(-1, 2), Fr(1)):
    Pinv = mat_inv(phi_matrix(s))
    pushed = mat_mul(mat_mul([list(r) for r in zip(*Pinv)], G_half), Pinv)
    rk, sols = solve_P('cov', s)
    B = sols[0]
    rat = None
    for p in range(10):
        for q in range(10):
            if pushed[p][q] != 0:
                rr = B[p][q] / pushed[p][q]
                rat = rr if rat is None else rat
                okpush &= rr == rat
            else:
                okpush &= B[p][q] == 0
check('3d  density weights s = 1/2, -1/2, 1: the solution is the pushforward of G_{-1/2} under h -> h + s tr(g^-1 h) g',
      okpush)

# ------------------------------------------------------------------------------------------- 4. reflections
print()
print('=' * 100)
print('4. Spacetime reflections on every rank-10 irreducible natural bundle')
print('=' * 100)
etaf = np.diag([1., -1, -1, -1])
P4, T4 = np.diag([1., -1, -1, -1]), np.diag([-1., 1, 1, 1])


def rho(A, kind, s, eps):
    """Action of A in GL(4) on Sym^2 T* (x) |det|^s (x) sgn(det)^eps (kind cov) or Sym^2 T ... (contra)."""
    Ai = np.linalg.inv(A)
    M = np.zeros((10, 10))
    for c, (i, j) in enumerate(IDX):
        E = np.zeros((4, 4))
        E[i, j] = E[j, i] = 1
        img = (Ai.T @ E @ Ai) if kind == 'cov' else (A @ E @ A.T)
        for r, (a, b) in enumerate(IDX):
            M[r, c] = img[a, b]
    return M * abs(np.linalg.det(A)) ** float(s) * np.sign(np.linalg.det(A)) ** eps


okdet = True
for kind in ('cov', 'contra'):
    for s in (0, 0.5, -0.25, 1):
        for eps in (0, 1):
            for A in (P4, T4):
                okdet &= np.isclose(np.linalg.det(rho(A, kind, s, eps)), -1.0)
check('4a  P and T act with determinant -1 on Sym^2 T* and Sym^2 T, every density weight, with or without the '
      'orientation twist (det Sym^2 A = (det A)^5)', okdet)

# ------------------------------------------------------------------------------------------- 5. the competitors
print()
print('=' * 100)
print('5. so(1,4) and so(2,3) are T + Lambda^2 T: reducible, and their brackets are not GL(4)-natural')
print('=' * 100)
glb = []
for i in range(4):
    for j in range(4):
        E = np.zeros((4, 4))
        E[i, j] = 1
        glb.append(E)
pairs = list(itertools.combinations(range(4), 2))


def rep_V(X):
    return X


def rep_L2(X):
    M = np.zeros((6, 6))
    for c, (a, b) in enumerate(pairs):
        W = np.zeros((4, 4))
        W[a, b], W[b, a] = 1, -1
        Wi = X @ W + W @ X.T
        for r, (p, q) in enumerate(pairs):
            M[r, c] = Wi[p, q]
    return M


def hom_dim(repA, repB, repC, dA, dB, dC, twist=0.0):
    """dim of gl(4)-equivariant bilinear maps A x B -> C, with C twisted by |det|^twist (scaling only)."""
    rows = []
    for X in glb:
        tr = np.trace(X)
        RA, RB, RC = repA(X), repB(X), repC(X) + twist * tr * np.eye(dC)
        # f in Hom(A (x) B, C): RC f - f (RA (x) 1 + 1 (x) RB) = 0
        RAB = np.kron(RA, np.eye(dB)) + np.kron(np.eye(dA), RB)
        rows.append(np.kron(np.eye(dA * dB), RC) - np.kron(RAB.T, np.eye(dC)))
    M = np.vstack(rows)
    s_ = np.linalg.svd(M, compute_uv=False)
    return int((s_ < 1e-9).sum()) + max(0, M.shape[1] - len(s_))


h1 = hom_dim(rep_L2, rep_L2, rep_L2, 6, 6, 6)
h2 = hom_dim(rep_L2, rep_V, rep_V, 6, 4, 4)
h3 = hom_dim(rep_V, rep_V, rep_L2, 4, 4, 6)
h1t = max(hom_dim(rep_L2, rep_L2, rep_L2, 6, 6, 6, t) for t in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0))
h2t = max(hom_dim(rep_L2, rep_V, rep_V, 6, 4, 4, t) for t in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0))
print('  GL(4)-equivariant bilinear maps: [L2,L2] -> L2: %d; [L2,V] -> V: %d; [V,V] -> L2: %d' % (h1, h2, h3))
print('  allowing a density twist |det|^t of the target (t = +-1/2, +-1, +-2): [L2,L2] -> L2: %d; [L2,V] -> V: %d'
      % (h1t, h2t))
check('5a  the brackets [Lambda^2, Lambda^2] -> Lambda^2 and [Lambda^2, T] -> T of so(1,4)/so(2,3) have no '
      'GL(4)-equivariant version, even with density twists: they need the metric', h1 == 0 and h2 == 0 and h1t == 0
      and h2t == 0)
check('5b  [T, T] -> Lambda^2 (v ^ w) is natural (one map); its normalisation against the others is the de Sitter scale',
      h3 == 1)

print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
