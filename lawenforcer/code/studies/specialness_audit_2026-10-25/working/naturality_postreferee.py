"""Post-referee checks for NOTE section 8 (29 Oct 2026; referee_naturality.txt items M1, S1, S2, S4, m4, m6).

  A. (M1) complex-type real irreducibles of GL(4): their ranks, and the rank-30 module (realified sl(4) twisted by a
     complex density): its O(1,3)-invariant forms and their signatures.
  B. (S2) the net-chirality lemma: one family's hypercharge power sums (tr Y = tr Y^3 = 0, tr Y^5 = 5/9); the spinor
     character on the hypercharge line, prod 2i sin(y w_j/2), vanishes identically or to order exactly N/2; checks at
     N = 10 (embedding E1) and on N = 14 and N = 18 embeddings.
  C. (S1) the unimodular weight: every solution of (P) is degenerate (rank <= 2) and vanishes on the traceless 9-plane.
  D. (S4) the contravariant reparametrisation Psi_s(h) = -g^-1 h g^-1 + s tr(g^-1 h) g^-1, and the closed forms
     lambda(s) = -1/4 - 1/(4(1 + 4s)^2) (covariant) and -1/4 - 1/(4(1 - 4s)^2) (contravariant).
  E. (m4) block determinants (det6, det4) of P and T on every rank-10 irreducible natural bundle: (+1, -1).
  F. (m6) the so(1,4)/so(2,3) brackets in all four realisations (T or T*, Lambda^2 T or Lambda^2 T*), with twists.
Run: python naturality_postreferee.py > naturality_postreferee_output.txt
"""
from fractions import Fraction as Fr
import itertools
from collections import Counter
import numpy as np

OUT = []


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def null_space(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    return vh[int((s > tol).sum()):].T


eta = np.diag([1., -1, -1, -1])
pairs4 = list(itertools.combinations(range(4), 2))


def Xab(a, b):
    X = np.zeros((4, 4))
    X[a, b] = eta[b, b]
    X[b, a] = -eta[a, a]
    return X


LOR = [Xab(a, b) for a, b in pairs4]
P4, T4 = np.diag([1., -1, -1, -1]), np.diag([-1., 1, 1, 1])

# ------------------------------------------------------------------------------------------- A. complex type
print('=' * 100)
print('A. Complex-type real irreducibles of GL(4) and the rank-30 module')
print('=' * 100)


def weyl_dim(lam):
    d = Fr(1)
    for i in range(len(lam)):
        for j in range(i + 1, len(lam)):
            d *= Fr(lam[i] - lam[j] + j - i, j - i)
    return int(d)


real_dims = sorted(set(weyl_dim(tuple(l) + (0,)) for l in itertools.product(range(9, -1, -1), repeat=3)
                       if list(l) == sorted(l, reverse=True)))
cplx = sorted(set(2 * d for d in real_dims if 2 * d < 100))
print('  real-type dimensions < 100:', [d for d in real_dims if d < 100])
print('  complex-type real dimensions < 100 (2 x a complex irreducible, twisted by |det|^(a+ib), b != 0):', cplx)
bad = [d for d in cplx if d % 4 == 2 and d >= 8]           # rank 2 (a complex density) has no room for the SM
print('  complex-type ranks = 2 mod 4, at least 8, below 100:', bad)
check('A1  the first complex-type rank = 2 mod 4 is 30 (the realified adjoint sl(4) (x) |det|^(a+ib)): below 50, so the '
      'NOTE\'s "rank below 50" was wrong as stated', bad[0] == 30)
# the rank-30 module as an O(1,3)-module: sl(4) (x) R^2, the density factor trivial on O(1,3)
sl4 = []
for i in range(4):
    for j in range(4):
        if i != j:
            E = np.zeros((4, 4))
            E[i, j] = 1
            sl4.append(E)
for d in ([1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]):
    sl4.append(np.diag(np.array(d, float)))
Bsl = np.array([m.ravel() for m in sl4]).T


def ad_rep(X):
    imgs = [X @ m - m @ X for m in sl4]
    return np.linalg.lstsq(Bsl, np.array([im.ravel() for im in imgs]).T, rcond=None)[0]


def conj_rep(A):
    Ai = np.linalg.inv(A)
    imgs = [A @ m @ Ai for m in sl4]
    return np.linalg.lstsq(Bsl, np.array([im.ravel() for im in imgs]).T, rcond=None)[0]


gens30 = [np.kron(ad_rep(X), np.eye(2)) for X in LOR]
P30 = np.kron(conj_rep(P4), np.eye(2))


def inv_forms(gens, extra=()):
    N = gens[0].shape[0]
    iu = [(i, j) for i in range(N) for j in range(i, N)]
    E = []
    for (i, j) in iu:
        B = np.zeros((N, N))
        B[i, j] = B[j, i] = 1
        E.append(B)
    rows = [np.array([(g.T @ B + B @ g).ravel() for B in E]).T for g in gens]
    rows += [np.array([(R.T @ B @ R - B).ravel() for B in E]).T for R in extra]
    ns = null_space(np.vstack(rows), 1e-8)
    out = []
    for k in range(ns.shape[1]):
        B = np.zeros((N, N))
        for c, (i, j) in zip(ns[:, k], iu):
            B[i, j] = B[j, i] = c
        out.append(B)
    return out


F30 = inv_forms(gens30, extra=[P30])
rng = np.random.default_rng(30)
sig30 = set()
for _ in range(3000):
    B = sum(rng.normal() * f for f in F30)
    w = np.linalg.eigvalsh(B)
    sc = max(1, abs(w).max())
    if (abs(w) > 1e-7 * sc).all():
        sig30.add((int((w > 0).sum()), int((w < 0).sum())))
print('  rank-30 module: O(1,3)-invariant symmetric forms %d-dim; nondegenerate signatures %s' % (len(F30), sorted(sig30)))
check('A2  the rank-30 module carries nondegenerate O(1,3)-invariant forms (e.g. (18,12)); its spinor is not '
      'self-conjugate (30 = 2 mod 4); nothing in the 8.2 filter excluded it', (18, 12) in sig30 and 30 % 4 == 2)

# ------------------------------------------------------------------------------------------- B. the lemma
print()
print('=' * 100)
print('B. The net-chirality lemma: one family needs N = 10, for every N and every embedding')
print('=' * 100)
third = Fr(1, 3)
W3 = [(1 - third, -third, -third), (-third, 1 - third, -third), (-third, -third, 1 - third)]
neg = lambda w: tuple(-x for x in w)


def fam_Y():
    Ys = [Fr(1, 6)] * 6 + [Fr(-2, 3)] * 3 + [Fr(1, 3)] * 3 + [Fr(-1, 2)] * 2 + [Fr(1)] + [Fr(0)]
    return Ys


Yf = fam_Y()
ps = {k: sum(y ** k for y in Yf) for k in range(1, 10)}
print('  one family (with nu^c), power sums of Y:', {k: str(v) for k, v in ps.items()})
check('B1  tr Y = tr Y^3 = 0 and tr Y^5 = 5/9 over one family: its net Y-character vanishes to order exactly 5',
      ps[1] == 0 and ps[3] == 0 and ps[5] == Fr(5, 9))
check('B1  the same without nu^c (the 15)', ps[5] == sum(y ** 5 for y in Yf if y != 0))


def pair_up(weights):
    c = Counter(weights)
    zero = tuple(Fr(0) for _ in weights[0])
    reps = [zero] * (c.pop(zero, 0) // 2)
    for w in sorted(c):
        m = c[w]
        if m == 0:
            continue
        assert c[neg(w)] == m
        reps += [w] * m
        c[w] = 0
        c[neg(w)] = 0
    return reps


def half_spinor(reps, chir):
    out = []
    for signs in itertools.product((1, -1), repeat=len(reps)):
        if int(np.prod(signs)) != chir:
            continue
        w = tuple(Fr(0) for _ in reps[0])
        for s_, r in zip(signs, reps):
            w = tuple(x + Fr(s_, 2) * y for x, y in zip(w, r))
        out.append(w)
    return out


def E1_weights(extra=()):
    """V (x) C for E1 = (3,1) + (1,2), with Y = -1/3 on the 3 of (3,1) and Y = T3' on the (1,2) ~ (2,2) block;
    coordinates (su3 x3, T3, Y).  `extra`: additional complex (1,1)_y or (1,2)_y summands, realified."""
    wv = []
    for w in W3:
        wv.append(w + (Fr(0), Fr(-1, 3)))
        wv.append(neg(w) + (Fr(0), Fr(1, 3)))
    for t in (Fr(1, 2), Fr(-1, 2)):
        for tp in (Fr(1, 2), Fr(-1, 2)):
            wv.append((Fr(0),) * 3 + (t, tp))
    for kind, y in extra:
        if kind == '11':
            wv += [(Fr(0),) * 3 + (Fr(0), y), (Fr(0),) * 3 + (Fr(0), -y)]
        else:                                    # (1,2)_y realified
            for t in (Fr(1, 2), Fr(-1, 2)):
                wv += [(Fr(0),) * 3 + (t, y), (Fr(0),) * 3 + (-t, -y)]
    return wv


def net_power_sums(wv, kmax=9):
    reps = pair_up(wv)
    Sp = half_spinor(reps, +1)
    Sm = half_spinor(reps, -1)
    return {k: sum(w[4] ** k for w in Sp) - sum(w[4] ** k for w in Sm) for k in range(1, kmax + 1, 2)}, reps


ns10, reps10 = net_power_sums(E1_weights())
prod_lead = np.prod([float(r[4]) for r in reps10])
print('  N = 10, E1: net odd power sums of Y over S+ - S-:', {k: str(v) for k, v in ns10.items()})
print('       leading coefficient: product side prod y_j = %+.6f ; family side tr Y^5 / 60 = %+.6f'
      % (prod_lead, float(ps[5]) / 60))
# family side: 2i sum sin(yY) -> net (S+ - S-) power sums are 2 x the S+ ones for N = 2 mod 4 (S- = conj S+)
check('B2  N = 10, E1: the net Y-character equals one family\'s (odd power sums 2 tr_F Y^k, up to the overall chirality '
      'sign), and both vanish to order exactly 5', all(abs(ns10[k]) == 2 * abs(ps[k]) for k in (1, 3, 5, 7, 9))
      and ns10[1] == 0 and ns10[3] == 0 and ns10[5] != 0 and abs(abs(prod_lead) - 1 / 108) < 1e-12)
ok14 = True
for extra in ([('11', Fr(1, 5)), ('11', Fr(2, 7))], [('12', Fr(1, 3))], [('11', Fr(1)), ('11', Fr(0))]):
    nsx, repsx = net_power_sums(E1_weights(extra))
    N = 2 * len(repsx)
    lead_order = next((k for k in sorted(nsx) if nsx[k] != 0), None)
    print('  N = %d, E1 + %s: net odd power sums %s ; first nonzero order %s'
          % (N, [(k, str(y)) for k, y in extra], {k: str(v) for k, v in nsx.items()}, lead_order))
    has_zero = any(r[4] == 0 for r in repsx)
    ok14 &= (lead_order is None) if has_zero else (lead_order == N // 2)
ns18, reps18 = net_power_sums(E1_weights([('12', Fr(1, 4)), ('11', Fr(3, 5)), ('11', Fr(1, 7))]))
lo18 = next((k for k in sorted(ns18) if ns18[k] != 0), None)
print('  N = %d example: first nonzero order %s' % (2 * len(reps18), lo18))
check('B3  N = 14, 18 embeddings: the net Y-character vanishes identically (a Y = 0 weight pair) or to order exactly '
      'N/2 = 7, 9, never 5: no net one family', ok14 and lo18 == 9)

# ------------------------------------------------------------------------------------------- C. unimodular weight
print()
print('=' * 100)
print('C. The unimodular weight: (P) has no nondegenerate solution')
print('=' * 100)
etaF = [Fr(1), Fr(-1), Fr(-1), Fr(-1)]
IDX = [(i, j) for i in range(4) for j in range(i, 4)]
NULL = [(3, 1, 2, 2), (3, 2, 1, 2), (3, 2, 2, 1), (3, -1, 2, 2), (5, 0, 3, 4), (5, 3, 0, 4), (5, 4, 3, 0),
        (7, 2, 3, 6), (7, 6, 2, 3), (7, 3, 6, 2), (9, 1, 4, 8), (9, 8, 1, 4), (9, 4, 8, 1), (9, 4, 4, 7),
        (11, 2, 6, 9), (11, 6, 7, 6), (13, 3, 4, 12), (3, 2, -2, 1)]


def vec(M):
    return [M[i][j] for (i, j) in IDX]


def sym_odot(a, b):
    return [[a[i] * b[j] + a[j] * b[i] for j in range(4)] for i in range(4)]


def planes(k, kind, s):
    k = [Fr(x) for x in k]
    out = []
    for a in range(4):
        xi = [Fr(1) if b == a else Fr(0) for b in range(4)]
        kx = sum(k[m] * etaF[m] * xi[m] for m in range(4))
        if kind == 'cov':
            M = sym_odot(k, xi)
            M = [[M[i][j] + (2 * s * kx * etaF[i] if i == j else 0) for j in range(4)] for i in range(4)]
        else:
            K = [etaF[m] * k[m] for m in range(4)]
            X = [etaF[m] * xi[m] for m in range(4)]
            M = sym_odot(K, X)
            M = [[-M[i][j] + (2 * s * kx * etaF[i] if i == j else 0) for j in range(4)] for i in range(4)]
        out.append(vec(M))
    return out


def rank_and_null(rows, ncols):
    A = [list(r) for r in rows]
    piv = []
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
        piv.append(c)
        r += 1
        if r == len(A):
            break
    basis = []
    for fcol in [c for c in range(ncols) if c not in piv]:
        v = [Fr(0)] * ncols
        v[fcol] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fcol]
        basis.append(v)
    return r, basis


def solve_P(kind, s):
    rows = []
    for k in NULL:
        Pl = planes(k, kind, s)
        for x in Pl:
            for y in Pl:
                rows.append([x[p] * y[q] for p in range(10) for q in range(10)])
    rk, null = rank_and_null(rows, 100)
    return [[[v[10 * p + q] for q in range(10)] for p in range(10)] for v in null]


def exact_rank(M):
    return rank_and_null(M, len(M[0]))[0]


V0 = []                                             # traceless symmetric (w.r.t. eta), coordinates
for (i, j) in IDX:
    if i != j:
        M = [[Fr(0)] * 4 for _ in range(4)]
        M[i][j] = M[j][i] = Fr(1)
        V0.append(vec(M))
for d in ([1, 1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]):  # tr(eta h) = h00 - h11 - h22 - h33 = 0
    V0.append(vec([[Fr(d[i]) if i == j else Fr(0) for j in range(4)] for i in range(4)]))
okC = True
for kind, s in (('cov', Fr(-1, 4)), ('contra', Fr(1, 4))):
    sols = solve_P(kind, s)
    import random
    random.seed(4)
    coef = [Fr(random.randint(-9, 9)) for _ in sols]           # one coefficient per solution
    comb = [[sum(c_ * S[p][q] for c_, S in zip(coef, sols)) for q in range(10)] for p in range(10)]
    rk = exact_rank(comb)
    restr = max(abs(sum(V0[a][p] * S[p][q] * V0[b][q] for p in range(10) for q in range(10)))
                for S in sols for a in range(9) for b in range(9))
    print('  %-6s weight %s: solution space dim %d; rank of a generic solution %d; max |B(V0, V0)| over the basis %s'
          % (kind, s, len(sols), rk, restr))
    okC &= len(sols) == 19 and rk <= 2 and restr == 0
check('C1  unimodular weights: all 19 solutions have rank <= 2 and vanish on the traceless 9-plane: no nondegenerate '
      'form satisfies (P) (K1\'s Diff x Weyl case)', okC)


# ------------------------------------------------------------------------------------------- D. closed forms
print()
print('=' * 100)
print('D. The reparametrisations and the closed forms lambda(s)')
print('=' * 100)


def dewitt_matrix(lam, kind):
    """G_lam in the coordinates of the bundle: covariant h_ij with g = eta; contravariant u^ij with
    G^g_lam(H, K) = tr(g H g K) + lam tr(g H) tr(g K)."""
    Bs = []
    for (i, j) in IDX:
        M = [[Fr(0)] * 4 for _ in range(4)]
        M[i][j] = M[j][i] = Fr(1)
        Bs.append(M)
    def G(h, k):
        t1 = sum(etaF[a] * h[a][b] * etaF[b] * k[b][a] for a in range(4) for b in range(4))
        th = sum(etaF[a] * h[a][a] for a in range(4))
        tk = sum(etaF[a] * k[a][a] for a in range(4))
        return t1 + lam * th * tk
    return [[G(h, k) for k in Bs] for h in Bs]


def proportional(A, B):
    r = None
    for p in range(10):
        for q in range(10):
            if B[p][q] != 0:
                rr = A[p][q] / B[p][q]
                if r is None:
                    r = rr
                elif rr != r:
                    return False
            elif A[p][q] != 0:
                return False
    return True


okD = True
for kind in ('cov', 'contra'):
    for s in (Fr(0), Fr(1, 2), Fr(-1, 2), Fr(1), Fr(1, 8), Fr(-3, 8), Fr(2)):
        if (kind == 'cov' and s == Fr(-1, 4)) or (kind == 'contra' and s == Fr(1, 4)):
            continue
        sols = solve_P(kind, s)
        lam = Fr(-1, 4) - Fr(1, 4) / ((1 + 4 * s) ** 2 if kind == 'cov' else (1 - 4 * s) ** 2)
        okD &= len(sols) == 1 and proportional(sols[0], dewitt_matrix(lam, kind)) and lam < Fr(-1, 4)
        print('  %-6s s = %-5s : (P) solution = G_lambda with lambda(s) = %s' % (kind, s, lam))
check('D1  every non-unimodular weight: the (P) solution is the DeWitt form G_lambda(s) in the bundle\'s own variables, '
      'lambda(s) = -1/4 - 1/(4(1 +- 4s)^2) < -1/4 (covariant +, contravariant -)', okD)

# ------------------------------------------------------------------------------------------- E. block determinants
print()
print('=' * 100)
print('E. Block determinants of P and T on every rank-10 irreducible natural bundle')
print('=' * 100)


def act(A, kind, eps):
    Ai = np.linalg.inv(A)
    M = np.zeros((10, 10))
    for c, (i, j) in enumerate(IDX):
        E = np.zeros((4, 4))
        E[i, j] = E[j, i] = 1
        img = (Ai.T @ E @ Ai) if kind == 'cov' else (A @ E @ A.T)
        for r, (a, b) in enumerate(IDX):
            M[r, c] = img[a, b]
    return M * np.sign(np.linalg.det(A)) ** eps


okE = True
for kind in ('cov', 'contra'):
    for s in (0.0, 0.5, -0.5, 2.0):
        lam = -0.25 - 0.25 / ((1 + 4 * s) ** 2 if kind == 'cov' else (1 - 4 * s) ** 2)
        G = np.array([[float(x) for x in row] for row in dewitt_matrix(Fr(lam).limit_denominator(10 ** 9), kind)])
        w, U = np.linalg.eigh(G)
        if (w > 0).sum() == 4:
            G, w = -G, -w
            w, U = np.linalg.eigh(G)
        Pp, Pn = U[:, w > 0], U[:, w < 0]
        for eps in (0, 1):
            for nm, A in (('P', P4), ('T', T4), ('PT', -np.eye(4))):
                R = act(A, kind, eps)
                assert np.allclose(R.T @ G @ R, G)
                mix = max(np.abs(Pn.T @ R @ Pp).max(), np.abs(Pp.T @ R @ Pn).max())
                d6, d4 = round(np.linalg.det(Pp.T @ R @ Pp)), round(np.linalg.det(Pn.T @ R @ Pn))
                want = (1, 1) if nm == 'PT' else (1, -1)
                okE &= (d6, d4) == want and mix < 1e-9
check('E1  P and T are (+1,-1) (P-type) and PT is (+1,+1), on Sym^2 T* and Sym^2 T, densities s = 0, 1/2, -1/2, 2, '
      'with and without the orientation character', okE)

# ------------------------------------------------------------------------------------------- F. brackets
print()
print('=' * 100)
print('F. The so(1,4)/so(2,3) brackets in all four realisations')
print('=' * 100)
glb = []
for i in range(4):
    for j in range(4):
        E = np.zeros((4, 4))
        E[i, j] = 1
        glb.append(E)


def rep_T(X):
    return X


def rep_Ts(X):
    return -X.T


def rep_L2(X, dual=False):
    Y = -X.T if dual else X
    M = np.zeros((6, 6))
    for c, (a, b) in enumerate(pairs4):
        W = np.zeros((4, 4))
        W[a, b], W[b, a] = 1, -1
        Wi = Y @ W + W @ Y.T
        for r, (p, q) in enumerate(pairs4):
            M[r, c] = Wi[p, q]
    return M


def hom_dim(rA, rB, rC, dA, dB, dC, twist):
    rows = []
    for X in glb:
        tr = np.trace(X)
        RA, RB, RC = rA(X), rB(X), rC(X) + twist * tr * np.eye(dC)
        RAB = np.kron(RA, np.eye(dB)) + np.kron(np.eye(dA), RB)
        rows.append(np.kron(np.eye(dA * dB), RC) - np.kron(RAB.T, np.eye(dC)))
    s_ = np.linalg.svd(np.vstack(rows), compute_uv=False)
    return int((s_ < 1e-9).sum())


okF = True
for l2dual in (False, True):
    for vdual in (False, True):
        rL = (lambda X, d=l2dual: rep_L2(X, d))
        rV = rep_Ts if vdual else rep_T
        for t in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
            okF &= hom_dim(rL, rL, rL, 6, 6, 6, t) == 0 and hom_dim(rL, rV, rV, 6, 4, 4, t) == 0
check('F1  [L2, L2] -> L2 and [L2, V] -> V: no GL(4)-equivariant map in any of the four realisations, for any density '
      'twist tested', okF)

print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
