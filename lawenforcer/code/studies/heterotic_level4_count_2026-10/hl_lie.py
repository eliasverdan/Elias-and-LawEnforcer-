"""Exact Lie-algebra helpers for the realisation checks (16 Oct 2026): U(N) weights from Gelfand-Tsetlin patterns,
decomposition of weight multisets into SU(N) irreps, su(4) adjoint matrices, and the commutant of a set of rational
matrices (exact Gaussian elimination over Q)."""
from collections import Counter
from fractions import Fraction as Fr
from itertools import product


def gt_weights(lam, N):
    """Multiset of U(N) weights (tuples of length N) of the irrep with partition lam (Gelfand-Tsetlin patterns)."""
    top = list(lam) + [0] * (N - len(lam))
    out = Counter()

    def rec(row, rows):
        if len(row) == 1:
            pats = rows + [row]
            sums = [sum(r) for r in reversed(pats)]          # sums[0] = |bottom row| (length 1)
            w = tuple(sums[i] - (sums[i - 1] if i else 0) for i in range(N))
            out[w] += 1
            return
        ranges = [range(row[i + 1], row[i] + 1) for i in range(len(row) - 1)]
        for nxt in product(*ranges):
            rec(list(nxt), rows + [row])

    rec(top, [])
    return out


def to_su(w):
    """Normalise a U(N) weight modulo (1,...,1) to a canonical SU(N) representative (last entry 0)."""
    return tuple(x - w[-1] for x in w)


def su_multiset(c):
    out = Counter()
    for w, m in c.items():
        out[to_su(w)] += m
    return out


def dominant(w):
    return all(w[i] >= w[i + 1] for i in range(len(w) - 1))


def decompose(c, N):
    """Decompose an SU(N) weight multiset (canonical reps) into irreps: returns Counter of partitions."""
    c = Counter({w: m for w, m in c.items() if m})
    res = Counter()
    while c:
        doms = [w for w in c if dominant(w)]
        hi = max(doms, key=lambda w: (sum(w[i] * (N - i) for i in range(N)), w))
        m = c[hi]
        lam = tuple(x for x in hi if x > 0)
        res[lam] += m
        for w, k in su_multiset(gt_weights(lam, N)).items():
            c[w] -= k * m
            if c[w] == 0:
                del c[w]
        assert all(v > 0 for v in c.values()), "negative multiplicity: decomposition failed"
    return res


def su4_adjoint_basis():
    """A real basis of su(4) as 4x4 complex matrices, encoded as pairs (Re, Im) of rational matrices."""
    def E(i, j):
        return [[Fr(1) if (a, b) == (i, j) else Fr(0) for b in range(4)] for a in range(4)]
    zero = [[Fr(0)] * 4 for _ in range(4)]
    basis = []
    for i in range(4):
        for j in range(i + 1, 4):
            S = [[E(i, j)[a][b] - E(j, i)[a][b] for b in range(4)] for a in range(4)]       # real antisymmetric
            T = [[E(i, j)[a][b] + E(j, i)[a][b] for b in range(4)] for a in range(4)]       # i * symmetric
            basis.append((S, zero))
            basis.append((zero, T))
    for d in range(3):
        D = [[Fr(0)] * 4 for _ in range(4)]
        D[d][d], D[d + 1][d + 1] = Fr(1), Fr(-1)
        basis.append((zero, D))                                                            # i * diagonal
    return basis


def cmul(A, B):
    (ar, ai), (br, bi) = A, B
    n = len(ar)
    rr = [[sum(ar[i][k] * br[k][j] - ai[i][k] * bi[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    ii = [[sum(ar[i][k] * bi[k][j] + ai[i][k] * br[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return rr, ii


def csub(A, B):
    return ([[x - y for x, y in zip(r, s)] for r, s in zip(A[0], B[0])],
            [[x - y for x, y in zip(r, s)] for r, s in zip(A[1], B[1])])


def coords(M, basis):
    """Real coordinates of a real-linear combination M of the basis (solves exactly)."""
    vecs = [sum(([x for r in b[0] for x in r], [x for r in b[1] for x in r]), []) for b in basis]
    target = sum(([x for r in M[0] for x in r], [x for r in M[1] for x in r]), [])
    return solve_exact(vecs, target)


def solve_exact(cols, rhs):
    """Solve sum_j x_j cols[j] = rhs over Q (unique solution assumed)."""
    n, m = len(cols[0]), len(cols)
    A = [[cols[j][i] for j in range(m)] + [rhs[i]] for i in range(n)]
    piv, r = [], 0
    for c in range(m):
        p = next((i for i in range(r, n) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    assert all(all(x == 0 for x in A[i][:m]) <= (A[i][m] == 0) for i in range(n)), "inconsistent"
    x = [Fr(0)] * m
    for i, c in enumerate(piv):
        x[c] = A[i][m]
    return x


def nullspace_dim(rows, ncols):
    """Dimension of the null space of a rational matrix given by rows."""
    A = [list(r) for r in rows]
    rank, c = 0, 0
    nrows = len(A)
    for c in range(ncols):
        p = next((i for i in range(rank, nrows) if A[i][c] != 0), None)
        if p is None:
            continue
        A[rank], A[p] = A[p], A[rank]
        for i in range(nrows):
            if i != rank and A[i][c] != 0:
                f = A[i][c] / A[rank][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[rank])]
        rank += 1
    return ncols - rank


def commutant_dim(mats):
    """dim of {X (n x n rational) : X M = M X for all M in mats}."""
    n = len(mats[0])
    rows = []
    for M in mats:
        for i in range(n):
            for j in range(n):
                row = [Fr(0)] * (n * n)
                for k in range(n):
                    row[i * n + k] += M[k][j]        # (X M)_{ij} = sum_k X_{ik} M_{kj}
                    row[k * n + j] -= M[i][k]        # (M X)_{ij} = sum_k M_{ik} X_{kj}
                rows.append(row)
    return nullspace_dim(rows, n * n)
