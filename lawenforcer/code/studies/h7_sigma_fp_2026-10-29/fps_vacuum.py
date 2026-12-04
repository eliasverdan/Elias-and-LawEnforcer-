"""fps_vacuum.py -- Part V of Test FPS (protocol sec. 1): the vacuum of the soldering field's Fierz-Pauli branch.

Exact rational arithmetic (fractions.Fraction) throughout. Objects as Test KS sec. 1:
  V = Sym^2 R^4, basis E_ab (a <= b), E_aa = e_a e_a^T, E_ab = e_a e_b^T + e_b e_a^T; coordinates x_ab = h_ab.
  G_lam(h,k) = tr(eta h eta k) + lam tr(eta h) tr(eta k), lam = -1/2.
  rho_*(L) h = L^T h + h L for L in so(1,3); R_L is its 10 x 10 matrix (columns = images of the basis).
  sigma is a 10 x 10 matrix, row A = the functional sigma^A on V; the redundancy is sigma -> sigma M, M in O(V, G).
  theta(h) = tr(eta h).
Cards V0-V3 return a dict of results with a pass flag per stated claim.
"""
from fractions import Fraction as Fr
import random

ETA = [1, -1, -1, -1]
IDX = [(a, b) for a in range(4) for b in range(a, 4)]          # 10 basis labels
LAM = Fr(-1, 2)


# ---------------------------------------------------------------- Fraction linear algebra
def zeros(m, n):
    return [[Fr(0)] * n for _ in range(m)]


def eye(n):
    A = zeros(n, n)
    for i in range(n):
        A[i][i] = Fr(1)
    return A


def mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum((A[i][t] * B[t][j] for t in range(k)), Fr(0)) for j in range(m)] for i in range(n)]


def tr_(A):
    return [list(r) for r in zip(*A)]


def add(A, B, s=1):
    return [[a + s * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def scal(c, A):
    return [[c * a for a in r] for r in A]


def is_zero(A):
    return all(x == 0 for r in A for x in r)


def rref(A):
    A = [list(r) for r in A]
    m, n = len(A), len(A[0])
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, m) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    return A, piv


def rank(A):
    return len(rref(A)[1]) if A and A[0] else 0


def nullspace(A):
    R, piv = rref(A)
    n = len(A[0])
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        x = [Fr(0)] * n
        x[f] = Fr(1)
        for i, pc in enumerate(piv):
            x[pc] = -R[i][f]
        basis.append(x)
    return basis


def inverse(A):
    n = len(A)
    M = [list(r) + e for r, e in zip(A, eye(n))]
    R, piv = rref(M)
    if piv[:n] != list(range(n)):
        raise ValueError('singular')
    return [r[n:] for r in R]


def congruence(S):
    """Q with Q S Q^T = D diagonal (exact). Returns Q, D."""
    n = len(S)
    A = [list(r) for r in S]
    Q = eye(n)

    def swap(i, j):
        A[i], A[j] = A[j], A[i]
        for r in A:
            r[i], r[j] = r[j], r[i]
        Q[i], Q[j] = Q[j], Q[i]

    def addrc(i, j, f):          # row_i += f row_j, col_i += f col_j
        A[i] = [a + f * b for a, b in zip(A[i], A[j])]
        for r in A:
            r[i] += f * r[j]
        Q[i] = [a + f * b for a, b in zip(Q[i], Q[j])]

    for i in range(n):
        if A[i][i] == 0:
            j = next((j for j in range(i + 1, n) if A[j][j] != 0), None)
            if j is not None:
                swap(i, j)
            else:
                j = next((j for j in range(i + 1, n) if A[i][j] != 0), None)
                if j is not None:
                    addrc(i, j, Fr(1))
        if A[i][i] == 0:
            continue
        for j in range(i + 1, n):
            if A[j][i] != 0:
                addrc(j, i, -A[j][i] / A[i][i])
    return Q, A


def inertia(S):
    Q, D = congruence(S)
    assert mul(mul(Q, S), tr_(Q)) == D
    d = [D[i][i] for i in range(len(D))]
    assert all(D[i][j] == 0 for i in range(len(D)) for j in range(len(D)) if i != j)
    return (sum(1 for x in d if x > 0), sum(1 for x in d if x < 0), sum(1 for x in d if x == 0))


def solve_linear_family(fmap, basis):
    """Dimension and basis of {sum c_k basis_k : fmap(sum c_k basis_k) = 0}, fmap linear, returning a flat list."""
    cols = [fmap(B) for B in basis]
    nrow = len(cols[0])
    A = [[cols[k][r] for k in range(len(basis))] for r in range(nrow)]
    ns = nullspace(A)
    return ns


def flat(A):
    return [x for r in A for x in r]


def elem(n, a, b):
    E = zeros(n, n)
    E[a][b] = Fr(1)
    return E


# ---------------------------------------------------------------- the fibre
def Emat(a, b):
    E = zeros(4, 4)
    E[a][b] = Fr(1)
    E[b][a] = Fr(1)
    return E


BASIS = [Emat(a, b) for (a, b) in IDX]
ETAM = [[Fr(ETA[i]) if i == j else Fr(0) for j in range(4)] for i in range(4)]


def coords(h):
    return [h[a][b] for (a, b) in IDX]


def trace(A):
    return sum((A[i][i] for i in range(len(A))), Fr(0))


def gram_G(lam=LAM):
    G = zeros(10, 10)
    for I in range(10):
        for J in range(10):
            EI, EJ = BASIS[I], BASIS[J]
            G[I][J] = trace(mul(mul(ETAM, EI), mul(ETAM, EJ))) + lam * trace(mul(ETAM, EI)) * trace(mul(ETAM, EJ))
    return G


def lorentz_generators():
    gens = []
    for (i, j) in [(1, 2), (1, 3), (2, 3)]:          # rotations
        L = zeros(4, 4)
        L[i][j], L[j][i] = Fr(1), Fr(-1)
        gens.append(('J%d%d' % (i, j), L))
    for i in (1, 2, 3):                               # boosts
        L = zeros(4, 4)
        L[0][i], L[i][0] = Fr(1), Fr(1)
        gens.append(('K%d' % i, L))
    for name, L in gens:
        assert is_zero(add(mul(tr_(L), ETAM), mul(ETAM, L))), name
    return gens


def rho_star(L):
    cols = [coords(add(mul(tr_(L), E), mul(E, L))) for E in BASIS]
    return tr_(cols)                                   # 10 x 10, columns = images


def rho_finite(B):
    cols = [coords(mul(mul(tr_(B), E), B)) for E in BASIS]
    return tr_(cols)


THETA = [trace(mul(ETAM, E)) for E in BASIS]          # row vector


# ---------------------------------------------------------------- the FP form on sigma's variables (V0)
def fp_form(q, m2=Fr(1)):
    """B(q)_{IJ} = L2(h(e_I), h(e_J); q) with s -> u^{mu nu} (u^{aa} = s_aa, u^{ab} = s_ab / 2), h = eta u eta."""
    def h_of(I):
        a, b = IDX[I]
        u = zeros(4, 4)
        if a == b:
            u[a][a] = Fr(1)
        else:
            u[a][b] = u[b][a] = Fr(1, 2)
        return [[ETA[r] * ETA[c] * u[r][c] for c in range(4)] for r in range(4)]

    qd = [ETA[r] * q[r] for r in range(4)]                       # q lower
    q2 = sum(q[r] * qd[r] for r in range(4))

    def up(h):
        return [[ETA[r] * ETA[c] * h[r][c] for c in range(4)] for r in range(4)]

    def L2(hb, h):
        hu = up(h)
        EbE = sum(hb[r][c] * hu[r][c] for r in range(4) for c in range(4))
        trb = sum(ETA[r] * hb[r][r] for r in range(4))
        trh = sum(ETA[r] * h[r][r] for r in range(4))
        qEb = [sum(q[r] * hb[r][c] for r in range(4)) for c in range(4)]           # lower c
        qE = [ETA[c] * sum(q[r] * h[r][c] for r in range(4)) for c in range(4)]     # upper c
        qEbq = sum(q[r] * hb[r][c] * q[c] for r in range(4) for c in range(4))
        qEq = sum(q[r] * h[r][c] * q[c] for r in range(4) for c in range(4))
        return (q2 * EbE - 2 * sum(qEb[c] * qE[c] for c in range(4)) + qEbq * trh + trb * qEq
                - q2 * trb * trh - m2 * (EbE - trb * trh))

    hs = [h_of(I) for I in range(10)]
    return [[L2(hs[I], hs[J]) for J in range(10)] for I in range(10)]


# ---------------------------------------------------------------- the cards
def card_V0(G, say):
    ogb = solve_linear_family(lambda M: flat(add(mul(tr_(M), G), mul(G, M))),
                              [elem(10, a, b) for a in range(10) for b in range(10)])
    ogm = [[[v[10 * a + b] for b in range(10)] for a in range(10)] for v in ogb]
    qs = [[Fr(2), Fr(1, 3), Fr(1, 2), Fr(1, 5)],          # timelike
          [Fr(3, 2), Fr(1), Fr(-1, 2), Fr(1, 3)],         # timelike
          [Fr(1, 2), Fr(1), Fr(2, 3), Fr(-1, 5)],         # spacelike
          [Fr(1), Fr(3, 5), Fr(4, 5), Fr(0)]]             # null
    kinds = []
    for q in qs:
        q2 = q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2
        kinds.append('timelike' if q2 > 0 else 'spacelike' if q2 < 0 else 'null')
    Bs = [fp_form(q) for q in qs]
    sym_ok = all(B[i][j] == B[j][i] for B in Bs for i in range(10) for j in range(10))

    def fmap(M):
        out = []
        for B in Bs:
            out += flat(add(mul(M, B), mul(B, tr_(M))))
        return out
    ns = solve_linear_family(fmap, ogm)
    # control: G^{-1} is invariant under the right action of o(G) (the original soldering's Phi)
    Gi = inverse(G)
    ctrl = all(is_zero(add(mul(M, Gi), mul(Gi, tr_(M)))) for M in ogm)
    say(f'V0: dim o(V,G) = {len(ogm)} (expect 45); momenta {kinds}; FP forms symmetric: {sym_ok}')
    say(f'V0: control, G^-1 is o(G)-invariant on the rows: {ctrl}')
    say(f'V0: dim {{M in o(V,G): M B(q) + B(q) M^T = 0 for the four q}} = {len(ns)} (expect 0)')
    ok = (len(ogm) == 45) and sym_ok and ctrl and (len(ns) == 0) and kinds == ['timelike', 'timelike', 'spacelike', 'null']
    return {'dim_oG': len(ogm), 'momenta': kinds, 'invariant_dim': len(ns), 'control_Ginv': ctrl, 'pass': ok}


def card_V1(gens, say):
    Rs = [rho_star(L) for _, L in gens]
    stacked = [sum((R[i] for R in Rs), []) for i in range(10)]        # 10 x 60
    ns = nullspace(tr_(stacked))                                        # left kernel
    prop = False
    if len(ns) == 1:
        v = ns[0]
        k = next(i for i in range(10) if THETA[i] != 0)
        c = v[k] / THETA[k]
        prop = all(v[i] == c * THETA[i] for i in range(10))
    theta_inv = all(all(x == 0 for x in mul([THETA], R)[0]) for R in Rs)
    say(f'V1: joint left kernel of the six rho_*(L): dim {len(ns)} (expect 1), proportional to theta: {prop}; '
        f'theta invariant: {theta_inv}')
    say(f'V1: so the Lorentz-invariant sigma are T theta^T: dim {10 * len(ns)} (expect 10), rank <= 1')
    return {'left_kernel_dim': len(ns), 'prop_theta': prop, 'theta_invariant': theta_inv,
            'dim_invariant_sigma': 10 * len(ns), 'pass': len(ns) == 1 and prop and theta_inv}


def card_V2(gens, say):
    I10 = eye(10)
    res, ok = [], True
    images = []
    for name, L in gens[3:]:
        R = rho_star(L)
        P = I10
        for c in (0, 1, -1, 2, -2):
            P = mul(P, add(R, scal(Fr(c), I10), -1))
        minpoly_zero = is_zero(P)
        dims = {c: 10 - rank(add(R, scal(Fr(c), I10), -1)) for c in (2, -2, 1, -1, 0)}
        diag = sum(dims.values()) == 10
        ev_ok = dims == {2: 1, -2: 1, 1: 2, -1: 2, 0: 4}
        piv = rref(R)[1]
        img = [[R[i][j] for i in range(10)] for j in piv]               # pivot columns span the image
        images += img
        res.append({'boost': name, 'minpoly_zero': minpoly_zero, 'eigdims': dims, 'diagonalisable': diag,
                    'rank_image': len(img)})
        ok = ok and minpoly_zero and diag and ev_ok and len(img) == 6
        say(f'V2: {name}: minimal polynomial x(x-1)(x+1)(x-2)(x+2) annihilates rho_*: {minpoly_zero}; '
            f'eigenspace dims {dims}; diagonalisable over Q: {diag}; dim image {len(img)}')
    rk = rank(images)
    in_ker = all(sum(THETA[i] * v[i] for i in range(10)) == 0 for v in images)
    say(f'V2: dim(sum of the three boost images) = {rk} (expect 9); all in ker theta: {in_ker}; '
        f'so the sum equals ker theta: {rk == 9 and in_ker}')
    ok = ok and rk == 9 and in_ker
    return {'boosts': res, 'sum_images_rank': rk, 'in_ker_theta': in_ker, 'pass': ok}


def card_V3(G, gens, say, seed=20261029):
    # (a) the soldered vacuum
    Q, D = congruence(G)
    s0 = tr_(inverse(Q))
    Gi = inverse(G)
    Phi0 = mul(mul(s0, Gi), tr_(s0))
    diagonal = all(Phi0[i][j] == 0 for i in range(10) for j in range(10) if i != j)
    inert = inertia(Phi0)
    det_nonzero = rank(s0) == 10
    antis = []
    for a in range(10):
        for b in range(a + 1, 10):
            X = zeros(10, 10)
            X[a][b], X[b][a] = Fr(1), Fr(-1)
            antis.append(X)
    stab = solve_linear_family(lambda X: flat(mul(X, s0)), antis)
    say(f'V3(a): sigma_0 = (Q^-1)^T with Q G Q^T diagonal; Phi_0 diagonal: {diagonal}, inertia {inert} (expect (6,4,0)); '
        f'sigma_0 invertible: {det_nonzero}; internal stabiliser dim {len(stab)} (expect 0)')
    a_ok = diagonal and inert == (6, 4, 0) and det_nonzero and len(stab) == 0
    # (b) residual algebras
    GJ = [[trace(mul(BASIS[I], BASIS[J])) for J in range(10)] for I in range(10)]
    Bt = [[Fr(5, 4), Fr(3, 4), Fr(0), Fr(0)], [Fr(3, 4), Fr(5, 4), Fr(0), Fr(0)],
          [Fr(0), Fr(0), Fr(1), Fr(0)], [Fr(0), Fr(0), Fr(0), Fr(1)]]
    assert mul(mul(tr_(Bt), ETAM), Bt) == ETAM
    RB = rho_finite(Bt)
    MB = mul(mul(tr_(RB), GJ), RB)
    rng = random.Random(seed)
    A = [[Fr(rng.randint(-3, 3)) for _ in range(10)] for _ in range(10)]
    Mr = add(mul(tr_(A), A), eye(10))
    Rs = [rho_star(L) for _, L in gens]
    dims = {}
    for name, M in (('G_J', GJ), ('boosted G_J', MB), ('random', Mr)):
        pd = inertia(M) == (10, 0, 0)
        cols = []
        for R in Rs:
            cols.append(flat(add(mul(tr_(R), M), mul(M, R))))
        Amat = [[cols[k][r] for k in range(6)] for r in range(100)]
        dims[name] = (6 - rank(Amat), pd)
    say(f'V3(b): residual algebra dims (positive-definite M?): {dims} (expect 3, 3, 0)')
    b_ok = dims['G_J'] == (3, True) and dims['boosted G_J'] == (3, True) and dims['random'] == (0, True)
    # (c) the Lorentz-invariant vacua
    T = [Fr(1)] + [Fr(0)] * 9
    sig = [[T[A_] * THETA[I] for I in range(10)] for A_ in range(10)]
    Phi = mul(mul(sig, Gi), tr_(sig))
    tGt = mul(mul([THETA], Gi), tr_([THETA]))[0][0]
    inert_c = inertia(Phi)
    stabc = solve_linear_family(lambda X: flat(add(mul(X, Phi), mul(Phi, X), -1)), antis)
    say(f'V3(c): theta G^-1 theta^T = {tGt} (expect 4/(1+4 lam) = {4 / (1 + 4 * LAM)}); inertia(Phi) = {inert_c} '
        f'(expect (0,1,9)); stabiliser of Phi in so(10): dim {len(stabc)} (expect 36 = so(9))')
    c_ok = tGt == 4 / (1 + 4 * LAM) and inert_c == (0, 1, 9) and len(stabc) == 36
    return {'a': {'Phi0_diagonal': diagonal, 'inertia_Phi0': inert, 'sigma0_invertible': det_nonzero,
                  'internal_stabiliser_dim': len(stab), 'pass': a_ok},
            'b': {'dims': {k: v[0] for k, v in dims.items()}, 'pos_def': {k: v[1] for k, v in dims.items()},
                  'pass': b_ok},
            'c': {'thetaGinvtheta': str(tGt), 'inertia_Phi': inert_c, 'stab_dim': len(stabc), 'pass': c_ok},
            'pass': a_ok and b_ok and c_ok}


def part_V(say):
    G = gram_G()
    say(f'Part V: inertia(G_-1/2) = {inertia(G)} (expect (6,4,0))')
    gens = lorentz_generators()
    out = {'inertia_G': inertia(G)}
    out['V0'] = card_V0(G, say)
    out['V1'] = card_V1(gens, say)
    out['V2'] = card_V2(gens, say)
    out['V3'] = card_V3(G, gens, say)
    allp = out['inertia_G'] == (6, 4, 0) and all(out[k]['pass'] for k in ('V0', 'V1', 'V2', 'V3'))
    out['qualifier'] = 'SOLDERING-LOST' if allp else 'V-UNEXPECTED'
    say(f'Part V qualifier: {out["qualifier"]}')
    return out
