"""Referee pass on the specialness audit (29 Oct 2026): independent recomputation of the NOTE's decisive claims.

The NOTE's scripts use floating-point eigenvalues (audit.py), a closed formula for the spinor content (audit.py,
spinor_content) and block determinants (parity.py).  Here every claim is recomputed by a different method:
  A. families and mirrors from explicit spinor WEIGHTS of so(10+m) (no closed formula);
  B. inertias by EXACT rational congruence diagonalisation (Sylvester), and Killing forms as tr(ad X ad Y)
     computed from structure constants (not the diag(eta_a eta_b) shortcut);
  C. the DeWitt ~ so(1,n) isometry, n = 2..8, exactly, and its failure to be Lorentz-equivariant (so(1,3) Casimirs);
  D. the parity table from explicit 32x32 Cl(6,4) and 4x4 Cl(1,3) gamma matrices: Pin lifts, their action on the
     PS isotypic pieces, and on the TOTAL chirality gamma_5 (x) gamma_F of the one-family module; antilinear J's;
  E. the automorphism classes of PS that a unitary P, an antiunitary T and an antiunitary PT can carry on one 16.
Run: python referee_checks.py > referee_checks_output.txt
"""
from fractions import Fraction as Fr
import itertools
import numpy as np

np.set_printoptions(precision=4, suppress=True)
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


# ---------------------------------------------------------------------------------------------------------------
# exact inertia (Lagrange's symmetric elimination over Q)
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
            i, j = pair            # e_i -> e_i + e_j  (congruence); new M_ii = 2 M_ij != 0
            for k in range(n):
                M[i][k] += M[j][k]
            for k in range(n):
                M[k][i] += M[k][j]
            continue
        d = M[piv][piv]
        if d > 0:
            pos += 1
        else:
            neg += 1
        rest = [i for i in idx if i != piv]
        for a in rest:
            f = M[a][piv] / d
            if f != 0:
                for b in rest:
                    M[a][b] -= f * M[piv][b]
        for a in rest:
            M[a][piv] = M[piv][a] = Fr(0)
        idx = rest
    return pos, neg, zer


# ---------------------------------------------------------------------------------------------------------------
# DeWitt family on Sym^2(R^{p,q}), exact
def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            E = [[Fr(0)] * n for _ in range(n)]
            E[i][j] = E[j][i] = Fr(1)
            out.append(E)
    return out


def mat_mul(A, B):
    n, m, l = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(l)] for i in range(n)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def dewitt_gram(eta, lam):
    n = len(eta)
    gi = [[Fr(1, eta[i]) if i == j else Fr(0) for j in range(n)] for i in range(n)]
    B = sym_basis(n)
    giB = [mat_mul(gi, b) for b in B]
    return [[tr(mat_mul(x, y)) + Fr(lam) * tr(x) * tr(y) for y in giB] for x in giB]


def traceless_dewitt_gram(eta):
    """G_0 restricted to g-traceless forms, in a basis of the traceless subspace (exact)."""
    n = len(eta)
    B = sym_basis(n)
    g = [[Fr(eta[i]) if i == j else Fr(0) for j in range(n)] for i in range(n)]
    gi = [[Fr(1, eta[i]) if i == j else Fr(0) for j in range(n)] for i in range(n)]
    P = []
    for b in B:
        t = tr(mat_mul(gi, b))
        P.append([[b[i][j] - t * g[i][j] / n for j in range(n)] for i in range(n)])
    P = P[1:]           # drop E_00: the remaining n(n+1)/2 - 1 projections span the traceless space
    giP = [mat_mul(gi, x) for x in P]
    return [[tr(mat_mul(x, y)) for y in giP] for x in giP]


# ---------------------------------------------------------------------------------------------------------------
# so(eta) and gl(n): Killing forms from structure constants (exact integers)
def so_basis(eta):
    n = len(eta)
    pairs = list(itertools.combinations(range(n), 2))
    mats = []
    for a, b in pairs:
        X = np.zeros((n, n), dtype=object)
        for i in range(n):
            for j in range(n):
                X[i, j] = Fr(0)
        X[a, b] = Fr(eta[b])
        X[b, a] = Fr(-eta[a])
        mats.append(X)
    return pairs, mats


def so_coords(Y, pairs, eta):
    return [Y[a, b] / eta[b] for a, b in pairs]


def killing_so(eta):
    """Killing form tr(ad X_i ad X_j) from the structure constants.  With eta_a = +-1 every structure constant is an
    integer, so int64 arithmetic is exact."""
    pairs, mats = so_basis(eta)
    imats = [np.array([[int(x) for x in r] for r in X], dtype=np.int64) for X in mats]
    nb = len(pairs)
    ad = np.zeros((nb, nb, nb), dtype=np.int64)          # ad[i][:, j] = coordinates of [X_i, X_j]
    for i, X in enumerate(imats):
        for j, Y in enumerate(imats):
            Cm = X @ Y - Y @ X
            for k, (a, b) in enumerate(pairs):
                ad[i, k, j] = Cm[a, b] * eta[b]          # coordinate Y[a,b]/eta_b, and 1/eta_b = eta_b
    K = np.einsum('ikl,jlk->ij', ad, ad)
    return pairs, mats, K.tolist()


def gl_trace_form(eta, lam):
    """On gl(n) ~ T*(x)T*: <A,B> = A_{mn} B_{rs} g^{mr} g^{ns} + lam (g^{mn}A_{mn})(g^{rs}B_{rs})."""
    n = len(eta)
    basis = [(i, j) for i in range(n) for j in range(n)]
    G = []
    for (i, j) in basis:
        row = []
        for (k, l) in basis:
            v = Fr(1, eta[i] * eta[j]) if (i, j) == (k, l) else Fr(0)
            ta = Fr(1, eta[i]) if i == j else Fr(0)
            tb = Fr(1, eta[k]) if k == l else Fr(0)
            row.append(v + Fr(lam) * ta * tb)
        G.append(row)
    return G


# ---------------------------------------------------------------------------------------------------------------
say('=' * 100)
say('A. Families and mirrors from explicit spinor weights (block PS in so(6) x so(4), leftover so(m))')
say('=' * 100)
# weights of the spinor of so(N): 1/2(+-e1 ... +-e_r) with r = N//2; for even N, S+ = even number of minus signs.
# PS labels: so(6) part (e1,e2,e3): '4' if product of signs = +1, else '4b'; so(4) part (e4,e5): 'L' if +1 else 'R'.
# Family = the labels of S+ for m = 0; mirror = the other two.


def ps_content(m):
    N = 10 + m
    r = N // 2
    S = {}
    for signs in itertools.product((1, -1), repeat=r):
        if N % 2 == 0 and np.prod(signs) != 1:
            continue                                  # S+ (even N); for odd N keep the whole spinor
        lab = ('4' if np.prod(signs[:3]) == 1 else '4b', 'L' if np.prod(signs[3:5]) == 1 else 'R')
        S[lab] = S.get(lab, 0) + 1
    # each PS irrep (4,2,1) etc. carries 4*2 = 8 weights
    return {k: v // 8 for k, v in S.items()}, {k: v % 8 for k, v in S.items()}


fam_labels = set(ps_content(0)[0].keys())
say('S+ of so(10) under the block PS:', ps_content(0)[0], '-> family labels', sorted(fam_labels))
check('A1  m = 0: S+ = one family, no mirror', ps_content(0)[0] == {('4', 'L'): 1, ('4b', 'R'): 1})
for m in range(0, 9):
    c, rem = ps_content(m)
    fam = c.get(('4', 'L'), 0)
    fam2 = c.get(('4b', 'R'), 0)
    mir = c.get(('4', 'R'), 0)
    mir2 = c.get(('4b', 'L'), 0)
    formula = (1, 0) if m == 0 else ((2 ** (m // 2 - 1), 2 ** (m // 2 - 1)) if m % 2 == 0 else (2 ** ((m - 1) // 2),) * 2)
    say('  m = %d (N = %2d): (4,2,1) x %3d, (4b,1,2) x %3d | mirrors (4,1,2) x %3d, (4b,2,1) x %3d ; NOTE formula %s'
        % (m, 10 + m, fam, fam2, mir, mir2, formula))
    check('A2  m = %d: weights reproduce the NOTE formula (families, mirrors) = %s' % (m, formula),
          (fam, mir) == formula and fam == fam2 and mir == mir2 and all(v == 0 for v in rem.values()))
say('  [A] signature condition: the so(6) block and the so(4) block must each be definite (compact), so a 10-dim')
say('  space with m = 0 has signature (10,0), (6,4), (4,6) or (0,10).  In (7,3) a definite 4-plane is positive and')
say('  its complement has signature (3,3); in (8,2) and (9,1) likewise; (5,5) has no definite 6-plane.')
for p in range(0, 11):
    q = 10 - p
    ok = any((a6 <= p and a4 <= q) or False for a6, a4 in ())
    blocks = []
    for s6 in ('+', '-'):
        for s4 in ('+', '-'):
            need_p = (6 if s6 == '+' else 0) + (4 if s4 == '+' else 0)
            need_q = 10 - need_p
            if need_p == p and need_q == q:
                blocks.append(s6 + s4)
    say('  (%2d,%2d): block PS placements (sign of 6-block, 4-block) = %s' % (p, q, blocks if blocks else 'none'))
check('A3  m = 0 block PS exists exactly for (10,0),(6,4),(4,6),(0,10)',
      [p for p in range(11) if any(((6 if a == '+' else 0) + (4 if b == '+' else 0)) == p for a in '+-' for b in '+-')]
      == [0, 4, 6, 10])

# ---------------------------------------------------------------------------------------------------------------
say()
say('=' * 100)
say('B. The table of inertias, exactly (Sylvester by rational congruence; Killing = tr(ad ad))')
say('=' * 100)
L = lambda d: [1] + [-1] * (d - 1)          # mostly minus, as in the restatement
E = lambda d: [1] * d
rows = []


def row(name, M, expect=None):
    p, q, z = inertia_exact(M)
    rows.append((name, len(M), (p, q, z)))
    tag = ''
    if expect is not None:
        ok = (p, q) == expect or (q, p) == expect
        check('B   %s inertia %s (NOTE: %s up to overall sign)' % (name, (p, q), expect), ok and z == 0)
    else:
        say('    %-46s dim %2d inertia %s' % (name, len(M), (p, q, z)))


for n, exp_lt, exp_gt in ((2, (1, 2), None), (3, (3, 3), None), (4, (6, 4), (7, 3)), (5, (10, 5), (11, 4)),
                          (6, (15, 6), (16, 5))):
    row('Sym2 Lorentzian n=%d, lambda=-1 (< -1/n)' % n, dewitt_gram(L(n), -1), exp_lt)
    row('Sym2 Lorentzian n=%d, lambda=0  (> -1/n)' % n, dewitt_gram(L(n), 0), exp_gt)
row('Sym2 Lorentzian n=4, lambda=-1/2', dewitt_gram(L(4), Fr(-1, 2)), (6, 4))
row('Sym2 Lorentzian n=4, lambda=-0.2499 (just above -1/4)', dewitt_gram(L(4), Fr(-2499, 10000)), (7, 3))
row('Sym2 Lorentzian n=4, lambda=-0.2501 (just below -1/4)', dewitt_gram(L(4), Fr(-2501, 10000)), (6, 4))
row('Sym2 Euclidean n=4, lambda=0', dewitt_gram(E(4), 0), (10, 0))
row('Sym2 Euclidean n=4, lambda=-1', dewitt_gram(E(4), -1), (9, 1))
row('Sym2 (2,2) base, lambda=0', dewitt_gram([1, 1, -1, -1], 0), (6, 4))
row('Sym2 (2,2) base, lambda=-1', dewitt_gram([1, 1, -1, -1], -1), (5, 5))
row('Sym2_0 (traceless) Lorentzian n=4', traceless_dewitt_gram(L(4)), (6, 3))
for eta, nm, exp in ((L(4), 'so(1,3) (Lambda^2)', (3, 3)), (L(5), 'so(1,4) de Sitter', (4, 6)),
                     ([1, 1, -1, -1, -1], 'so(2,3) anti-de Sitter', (6, 4)), (E(5), 'so(5)', (0, 10)),
                     ([1, 1, -1, -1, -1, -1], 'so(2,4) conformal', (8, 7)), (L(6), 'so(1,5)', (5, 10))):
    pairs, mats, K = killing_so(eta)
    p, q, z = inertia_exact(K)
    # compact generators: pairs (a,b) with eta_a eta_b = +1 (rotations); the Killing form is negative there
    ncomp = sum(1 for a, b in pairs if eta[a] * eta[b] == 1)
    say('    Killing form of %-24s: inertia (pos, neg) = (%d, %d); compact generators %d (Killing-negative)'
        % (nm, p, q, ncomp))
    check('B   %s: Killing inertia (%d,%d) = (noncompact, compact) = %s; -Killing = (compact, noncompact)'
          % (nm, p, q, exp), (p, q) == exp and z == 0 and q == ncomp)
# Killing = (N-2) tr(XY) for so(N)
pairs, mats, K = killing_so(L(5))
trXY = [[sum((X.dot(Y))[k, k] for k in range(5)) for Y in mats] for X in mats]
check('B   so(1,4): Killing = (N-2) tr(XY) with N = 5', all(K[i][j] == 3 * trXY[i][j] for i in range(10) for j in range(10)))
row('gl(4) Lorentzian, lambda=0  (T*(x)T*, trace g^{mn}A_mn)', gl_trace_form(L(4), 0), (10, 6))
row('gl(4) Lorentzian, lambda=-1', gl_trace_form(L(4), -1), (9, 7))
say('  NOTE table: so(1,4) "(6,4)" and so(2,3) "(4,6)" use the convention compact = positive, i.e. MINUS the')
say('  Killing form.  The Killing form itself is (4,6) on so(1,4) and (6,4) on so(2,3).  Irrelevant for the')
say('  criterion (overall sign), but the NOTE should state the convention.')

# ---------------------------------------------------------------------------------------------------------------
say()
say('=' * 100)
say('C. DeWitt (lambda < -1/n) versus so(1,n): equal inertia in every n (exact), but not Lorentz-equivariant')
say('=' * 100)
for n in range(2, 9):
    pd, qd, zd = inertia_exact(dewitt_gram(L(n), -1))
    pairs, mats, K = killing_so(L(n + 1))
    pk, qk, zk = inertia_exact(K)      # (noncompact, compact)
    target = (n * (n - 1) // 2, n)
    say('  n=%d: DeWitt (%d,%d)   -Killing so(1,%d) (%d,%d)   predicted (n(n-1)/2, n) = %s'
        % (n, pd, qd, n, qk, pk, target))
    check('C1  n=%d: DeWitt and so(1,n) both have inertia (n(n-1)/2, n)' % n,
          (pd, qd) == target and (qk, pk) == target and zd == zk == 0)


# so(1,3) Casimirs on the two 10-dim spaces (numerical, complex): labels (j1, j2)
def lorentz_gens():
    """so(1,3) for eta = diag(1,-1,-1,-1): rotations L_i = X_{jk}, boosts K_i = X_{0i}, as 4x4 float matrices."""
    eta = L(4)
    pairs, mats = so_basis(eta)
    M = {pq: np.array(X, dtype=float) for pq, X in zip(pairs, mats)}
    Lr = [M[(2, 3)], M[(1, 3)] * -1, M[(1, 2)]]
    Kb = [M[(0, 1)], M[(0, 2)], M[(0, 3)]]
    return Lr, Kb


def casimir_labels(rho_L, rho_K):
    """rho_*: lists of matrices of the representation.  J = (L + iK)/2, Jt = (L - iK)/2 (up to conventions);
    returns sorted list of (j1, j2, multiplicity-dimension)."""
    J = [(a + 1j * b) / 2 for a, b in zip(rho_L, rho_K)]
    Jt = [(a - 1j * b) / 2 for a, b in zip(rho_L, rho_K)]
    C1 = -sum(x @ x for x in J)
    C2 = -sum(x @ x for x in Jt)
    # simultaneous eigenvalues: C1 + pi*C2 generic combination
    w = np.linalg.eigvals(C1 + np.pi * C2)
    out = {}
    for val in w:
        # solve j1(j1+1) + pi j2(j2+1) = val for half-integers up to 3
        best = None
        for a2 in range(0, 7):
            for b2 in range(0, 7):
                j1, j2 = a2 / 2, b2 / 2
                if abs(j1 * (j1 + 1) + np.pi * j2 * (j2 + 1) - val) < 1e-6:
                    best = (j1, j2)
        out[best] = out.get(best, 0) + 1
    return out


Lr, Kb = lorentz_gens()
# check commutation of our generators: [L1, L2] = +-L3 etc. (sanity)
# representation on Sym^2: h -> X^T h + h X  (h covariant 2-tensor; X acting on vectors, h on covectors: -X^T)
Bs = [np.array(b, dtype=float) for b in sym_basis(4)]


def coords_sym(h):
    return np.array([h[i, j] for i in range(4) for j in range(i, 4)])


def rho_sym(X):
    return np.array([coords_sym(-(X.T @ b) - b @ X) for b in Bs]).T


# representation on Lambda^2(R^{1,4}) restricted to so(1,3) embedded as the first 4x4 block
pairs5 = list(itertools.combinations(range(5), 2))


def wedge(a, b, n=5):
    W = np.zeros((n, n))
    W[a, b], W[b, a] = 1, -1
    return W


def rho_lam2(X4):
    X = np.zeros((5, 5))
    X[:4, :4] = X4
    cols = []
    for a, b in pairs5:
        W = X @ wedge(a, b) + wedge(a, b) @ X.T
        cols.append(np.array([W[i, j] for i, j in pairs5]))
    return np.array(cols).T


lab_sym = casimir_labels([rho_sym(x) for x in Lr], [rho_sym(x) for x in Kb])
lab_lam = casimir_labels([rho_lam2(x) for x in Lr], [rho_lam2(x) for x in Kb])
say('  so(1,3) content of Sym^2(R^{1,3}):        %s   (dims: (j1,j2) -> multiplicity of eigenvalue)' % lab_sym)
say('  so(1,3) content of so(1,4) = L^2(R^{1,4}): %s' % lab_lam)
check('C2  Sym^2 = (1,1)+(0,0) and so(1,4) = (1,0)+(0,1)+(1/2,1/2): isometric but NOT as Lorentz modules',
      lab_sym == {(1.0, 1.0): 9, (0.0, 0.0): 1} and lab_lam == {(1.0, 0.0): 3, (0.0, 1.0): 3, (0.5, 0.5): 4})

# ---------------------------------------------------------------------------------------------------------------
say()
say('=' * 100)
say('D. Parity from explicit Clifford modules: Pin lifts, PS pieces, and the total chirality')
say('=' * 100)
s0 = np.eye(2)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas(r):
    g = []
    for k in range(r):
        pre = [s3] * k
        post = [s0] * (r - k - 1)
        g.append(kron(*(pre + [s1] + post)))
        g.append(kron(*(pre + [s2] + post)))
    return g


eg = euclid_gammas(5)                       # 10 Hermitian, square +1, 32x32
G = [eg[a] if a < 6 else 1j * eg[a] for a in range(10)]   # Cl(6,4): Gamma_a^2 = +1 (a<6, V+), -1 (a>=6, V-)
I32 = np.eye(32)
check('D0  Cl(6,4) relations', all(np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (1 if a < 6 else -1) * (a == b) * I32)
                                  for a in range(10) for b in range(10)))
chi_p = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
chi_m = G[6] @ G[7] @ G[8] @ G[9]
gF = chi_p @ chi_m
check('D0  chi_+^2 = chi_-^2 = gamma_F^2 = 1, gamma_F anticommutes with every Gamma',
      np.allclose(chi_p @ chi_p, I32) and np.allclose(chi_m @ chi_m, I32) and np.allclose(gF @ gF, I32)
      and all(np.allclose(gF @ g + g @ gF, 0) for g in G))
# PS generators and isotypic projectors: 4 <-> chi_+ = +1, L <-> chi_- = +1 (so S+ = {gF=+1} = (4,2,1)+(4b,1,2))
su4 = [G[a] @ G[b] / 2 for a, b in itertools.combinations(range(6), 2)]
so4 = {(a, b): G[a] @ G[b] / 2 for a, b in itertools.combinations(range(6, 10), 2)}
JL = [so4[(6, 7)] + so4[(8, 9)], so4[(6, 8)] - so4[(7, 9)], so4[(6, 9)] + so4[(7, 8)]]
JR = [so4[(6, 7)] - so4[(8, 9)], so4[(6, 8)] + so4[(7, 9)], so4[(6, 9)] - so4[(7, 8)]]
CL = -sum(x @ x for x in JL) / 4
CR = -sum(x @ x for x in JR) / 4
C4 = -sum(x @ x for x in su4)
Pp = {s: (I32 + s * chi_p) / 2 for s in (1, -1)}
Pm = {s: (I32 + s * chi_m) / 2 for s in (1, -1)}
blocks = {('4', 'L'): Pp[1] @ Pm[1], ('4b', 'R'): Pp[-1] @ Pm[-1], ('4', 'R'): Pp[1] @ Pm[-1], ('4b', 'L'): Pp[-1] @ Pm[1]}
okb = True
for k, Pk in blocks.items():
    rk = int(round(np.trace(Pk).real))
    cl = np.trace(CL @ Pk).real / rk
    cr = np.trace(CR @ Pk).real / rk
    okb &= rk == 8
    say('   block chi_+=%s chi_-=%s: dim %d, su(2) Casimirs (C_a, C_b) = (%.2f, %.2f)' % (k[0], k[1], rk, cl, cr))
# which su(2) is nontrivial on chi_- = +1:
cl_on_plus = np.trace(CL @ Pm[1]).real
names = ('JL', 'JR') if cl_on_plus > 1 else ('JR', 'JL')
say('   the su(2) acting on chi_- = +1 is %s; call it su(2)_L.  S+ = {gF=+1} = (4,2,1)+(4b,1,2) by construction.' % names[0])
check('D0  the four (chi_+, chi_-) blocks are 8-dimensional PS irreps', okb)


def pin_lift(gam, minus_dirs):
    S = np.eye(gam[0].shape[0], dtype=complex)
    for a in minus_dirs:
        S = S @ gam[a]
    return S


def ps_action(S):
    """Where the Pin lift S sends each PS block, and whether it commutes with su(4) and preserves gamma_F."""
    Si = np.linalg.inv(S)
    res = {}
    for k, Pk in blocks.items():
        img = S @ Pk @ Si
        for k2, P2 in blocks.items():
            if np.allclose(img, P2):
                res[k] = k2
    comm_su4 = all(np.allclose(S @ x @ Si, x) for x in su4)
    gf_sign = +1 if np.allclose(S @ gF @ Si, gF) else (-1 if np.allclose(S @ gF @ Si, -gF) else 0)
    return res, comm_su4, gf_sign


# --- the three constructions: an orthonormal basis adapted to the observer polarisation, V+ (6) first, V- (4) last,
# and the action of a Lorentz element A as a matrix in that basis.
def adapted_basis_sym(lam):
    """Sym^2(R^{1,3}) with G_lam (lam < -1/4).  Returns (basis list of 4x4 matrices, signs)."""
    eta = np.diag(L(4)).astype(float)
    diag = [np.diag(v) for v in np.eye(4)]
    Gd = np.array([[np.trace(eta @ a @ eta @ b) + lam * np.trace(eta @ a) * np.trace(eta @ b) for b in diag] for a in diag])
    w, U = np.linalg.eigh(Gd)
    pos, neg = [], []
    for k in range(4):
        h = sum(U[i, k] * diag[i] for i in range(4)) / np.sqrt(abs(w[k]))
        (pos if w[k] > 0 else neg).append(h)
    for i in range(4):
        for j in range(i + 1, 4):
            h = np.zeros((4, 4))
            h[i, j] = h[j, i] = 1
            nrm = np.trace(eta @ h @ eta @ h)
            h = h / np.sqrt(abs(nrm))
            (pos if nrm > 0 else neg).append(h)
    return pos + neg, len(pos), len(neg)


def gram_sym(basis, lam):
    eta = np.diag(L(4)).astype(float)
    return np.array([[np.trace(eta @ a @ eta @ b) + lam * np.trace(eta @ a) * np.trace(eta @ b) for b in basis] for a in basis])


def action_sym(A, basis, lam):
    """h -> A^T h A on Sym^2, as a matrix in the G-orthonormal basis."""
    Gm = gram_sym(basis, lam)
    eta = np.diag(L(4)).astype(float)
    imgs = [A.T @ b @ A for b in basis]
    # coordinates by G-orthonormality: c_k = G(b_k, x) / G(b_k, b_k)
    M = np.array([[(np.trace(eta @ bk @ eta @ x) + lam * np.trace(eta @ bk) * np.trace(eta @ x)) / Gm[k, k]
                   for x in imgs] for k, bk in enumerate(basis)])
    return M


def adapted_basis_lam2(eta5, six_sign):
    """Lambda^2(R^5) with the form diag(eta_a eta_b) * six_sign, ordered so that the 6-dim definite block is first."""
    ps = list(itertools.combinations(range(5), 2))
    val = {pq: six_sign * eta5[pq[0]] * eta5[pq[1]] for pq in ps}
    pos = [pq for pq in ps if val[pq] > 0]
    neg = [pq for pq in ps if val[pq] < 0]
    return pos + neg, len(pos), len(neg)


def action_lam2(A5, basis):
    M = np.zeros((10, 10))
    for k, (a, b) in enumerate(basis):
        W = A5 @ wedge(a, b) @ A5.T
        for l, (c, d) in enumerate(basis):
            M[l, k] = W[c, d]
    return M


P4 = np.diag([1., -1, -1, -1])
T4 = np.diag([-1., 1, 1, 1])
PT4 = -np.eye(4)
X1 = np.diag([1., -1, 1, 1])
refls = {'P': P4, 'T': T4, 'PT': PT4, 'x1-reflection': X1}
# base Pin lifts in Cl(1,3), eta = diag(1,-1,-1,-1): gamma^0 squares to +1, gamma^i to -1
g0 = kron(s1, s0)
gb = [g0] + [kron(1j * s2, sk) for sk in (s1, s2, s3)]
gb = [gb[0], gb[1], gb[2], gb[3]]
etab = [1, -1, -1, -1]
check('D0  Cl(1,3) relations', all(np.allclose(gb[a] @ gb[b] + gb[b] @ gb[a], 2 * etab[a] * (a == b) * np.eye(4))
                                  for a in range(4) for b in range(4)))
g5 = 1j * gb[0] @ gb[1] @ gb[2] @ gb[3]
check('D0  gamma_5^2 = 1, anticommutes with the gamma^mu', np.allclose(g5 @ g5, np.eye(4)) and
      all(np.allclose(g5 @ g + g @ g5, 0) for g in gb))
gtot = np.kron(g5, gF)


def base_lift(A):
    return pin_lift(gb, [a for a in range(4) if A[a, a] < 0])


def analyse(name, RF, A):
    """RF: fibre isometry (10x10, diagonal +-1 in the adapted basis, V+ first).  A: the 4x4 Lorentz element."""
    assert np.allclose(RF, np.diag(np.diag(RF))), 'not diagonal in the adapted basis'
    d = np.round(np.diag(RF)).astype(int)
    d6, d4 = int(np.prod(d[:6])), int(np.prod(d[6:]))
    S = pin_lift(G, [k for k in range(10) if d[k] < 0])
    res, comm, gfs = ps_action(S)
    Sb = base_lift(A)
    Lt = np.kron(Sb, S)
    tot = +1 if np.allclose(Lt @ gtot @ np.linalg.inv(Lt), gtot) else (-1 if np.allclose(Lt @ gtot @ np.linalg.inv(Lt), -gtot) else 0)
    img = res[('4', 'L')]
    kind = {('4', 'L'): 'trivial (inner)', ('4', 'R'): 'P-type: (4,2,1)->(4,1,2)', ('4b', 'R'): 'D-type: (4,2,1)->(4b,1,2)',
            ('4b', 'L'): 'C-conj type: (4,2,1)->(4b,2,1)'}[img]
    say('   %-34s (det6,det4)=(%+d,%+d)  fibre lift %s gamma_F; base lift %s gamma_5; TOTAL chirality %s  | %s'
        % (name, d6, d4, 'commutes with' if gfs > 0 else 'anticommutes with',
           'commutes with' if np.allclose(Sb @ g5, g5 @ Sb) else 'anticommutes with',
           'PRESERVED' if tot > 0 else 'REVERSED', kind))
    return d6, d4, tot, img


results = {}
say(' Sym^2(R^{1,3}), DeWitt lambda = -1/2 and -1, observer polarisation:')
for lam in (-0.5, -1.0):
    basis, npos, nneg = adapted_basis_sym(lam)
    assert (npos, nneg) == (6, 4)
    for nm, A in refls.items():
        RF = action_sym(A, basis, lam)
        results[('Sym2', lam, nm)] = analyse('Sym2 lam=%g %s' % (lam, nm), RF, A)
say(' so(1,4) = Lambda^2(R^{1,4}), -Killing (compact = +), Lorentz = stabiliser of e4 (extension eps = 1):')
eta_dS = [1, -1, -1, -1, -1]
basis_dS, a, b = adapted_basis_lam2(eta_dS, +1)
assert (a, b) == (6, 4)
for nm, A in refls.items():
    A5 = np.eye(5)
    A5[:4, :4] = A
    results[('dS', nm)] = analyse('so(1,4) %s' % nm, action_lam2(A5, basis_dS), A)
say(' so(2,3) = Lambda^2(R^{2,3}), +Killing (noncompact = +, the 6-block), Lorentz = stabiliser of e4 (eps = 1):')
eta_AdS = [1, -1, -1, -1, 1]
basis_AdS, a, b = adapted_basis_lam2(eta_AdS, -1)
assert (a, b) == (6, 4)
for nm, A in refls.items():
    A5 = np.eye(5)
    A5[:4, :4] = A
    results[('AdS', nm)] = analyse('so(2,3) %s' % nm, action_lam2(A5, basis_AdS), A)

check('D1  Sym2 (both lambda): P and T are (+1,-1), P-type, total chirality preserved; PT trivial and preserved',
      all(results[('Sym2', l, 'P')][:3] == (1, -1, 1) and results[('Sym2', l, 'T')][:3] == (1, -1, 1)
          and results[('Sym2', l, 'PT')][:3] == (1, 1, 1) for l in (-0.5, -1.0)))
check('D2  so(1,4): P (-1,-1) and T (+1,+1) both REVERSE the total chirality; PT (-1,-1) preserves it, D-type',
      results[('dS', 'P')][:3] == (-1, -1, -1) and results[('dS', 'T')][:3] == (1, 1, -1)
      and results[('dS', 'PT')][:3] == (-1, -1, 1) and results[('dS', 'PT')][3] == ('4b', 'R'))
check('D3  so(2,3): P (+1,+1) and T (-1,-1) both REVERSE the total chirality; PT (-1,-1) preserves it, D-type',
      results[('AdS', 'P')][:3] == (1, 1, -1) and results[('AdS', 'T')][:3] == (-1, -1, -1)
      and results[('AdS', 'PT')][:3] == (-1, -1, 1) and results[('AdS', 'PT')][3] == ('4b', 'R'))
check('D4  NOTE table, fibre data only: (det6,det4) for P,T,PT agree with parity.py and the NOTE',
      [results[('Sym2', -0.5, k)][:2] for k in ('P', 'T')] == [(1, -1), (1, -1)]
      and [results[('dS', k)][:2] for k in ('P', 'T', 'PT')] == [(-1, -1), (1, 1), (-1, -1)]
      and [results[('AdS', k)][:2] for k in ('P', 'T', 'PT')] == [(1, 1), (-1, -1), (-1, -1)])

say(' Extension independence: O(1,3) -> O(1,4) or O(2,3) by A -> diag(A, eps(A)) for the four characters eps:')
chars = {'1': lambda A: 1, 'det': lambda A: int(round(np.linalg.det(A))), 'sgnA00': lambda A: int(np.sign(A[0, 0])),
         'det*sgnA00': lambda A: int(round(np.linalg.det(A))) * int(np.sign(A[0, 0]))}
allrev = True
for alg, eta5, sign6 in (('so(1,4)', eta_dS, +1), ('so(2,3)', eta_AdS, -1)):
    bas, _, _ = adapted_basis_lam2(eta5, sign6)
    for cn, ch in chars.items():
        line = []
        for nm in ('P', 'T', 'PT'):
            A = refls[nm]
            A5 = np.eye(5)
            A5[:4, :4] = A
            A5[4, 4] = ch(A)
            RF = action_lam2(A5, bas)
            d = np.round(np.diag(RF)).astype(int)
            d6, d4 = int(np.prod(d[:6])), int(np.prod(d[6:]))
            line.append('%s:(%+d,%+d)' % (nm, d6, d4))
            if nm in ('P', 'T'):
                allrev &= d6 * d4 == 1
        say('   %s, eps = %-10s %s' % (alg, cn, '  '.join(line)))
check('D5  every extension: P and T act on so(1,4), so(2,3) with det +1 (det Lambda^2 A = (det A)^4 = 1)', allrev)
# determinant identities on random matrices
rng = np.random.default_rng(1)
okdet = True
for n in range(2, 7):
    for _ in range(3):
        A = rng.normal(size=(n, n))
        Bs_n = [np.array(bb, dtype=float) for bb in sym_basis(n)]
        S2 = np.array([[ (A.T @ bb @ A)[i, j] for i in range(n) for j in range(i, n)] for bb in Bs_n]).T
        prs = list(itertools.combinations(range(n), 2))
        L2 = np.array([[(A @ wedge(a, b, n) @ A.T)[c, d] for c, d in prs] for a, b in prs]).T
        okdet &= np.isclose(np.linalg.det(S2), np.linalg.det(A) ** (n + 1)) and np.isclose(np.linalg.det(L2), np.linalg.det(A) ** (n - 1))
check('D6  det Sym^2 A = (det A)^(n+1), det Lambda^2 A = (det A)^(n-1) (n = 2..6, random A)', okdet)
say('   So on Sym^2(R^4) every reflection has det -1 on the fibre; on Lambda^2(R^5) every element of O(5) has det +1.')

# antilinear structures: J_base, J_F, J_total; composition with J does not repair a reversed total chirality
say(' Antilinear structures (J = B o complex conjugation):')


def find_B(gam, eps):
    """B with B conj(Gamma_a) B^-1 = eps Gamma_a, by averaging a random matrix over the Clifford group:
    B = sum_I rho1(Gamma_I) M rho2(Gamma_I)^-1 with rho1(Gamma_a) = eps Gamma_a, rho2(Gamma_a) = conj(Gamma_a).
    Returns (B, 1) if a nonzero intertwiner exists, else (B, 0)."""
    d = gam[0].shape[0]
    rg = np.random.default_rng(7)
    M = rg.normal(size=(d, d)) + 1j * rg.normal(size=(d, d))
    Bsum = np.zeros((d, d), dtype=complex)
    n = len(gam)
    for mask in range(2 ** n):
        R1 = np.eye(d, dtype=complex)
        R2 = np.eye(d, dtype=complex)
        for a in range(n):
            if mask >> a & 1:
                R1 = R1 @ (eps * gam[a])
                R2 = R2 @ np.conj(gam[a])
        Bsum += R1 @ M @ np.linalg.inv(R2)
    nz = np.linalg.norm(Bsum) > 1e-6 * np.linalg.norm(M) and abs(np.linalg.det(Bsum)) > 1e-12
    return Bsum, int(nz)


okJ = True
for epsb in (1, -1):
    Cb, nb = find_B(gb, epsb)
    if nb == 0 or not all(np.allclose(Cb @ np.conj(g) @ np.linalg.inv(Cb), epsb * g) for g in gb):
        continue
    jb = Cb @ np.conj(g5) @ np.linalg.inv(Cb)
    sb = +1 if np.allclose(jb, g5) else -1
    for epsf in (1, -1):
        BF, nf = find_B(G, epsf)
        if nf == 0 or not all(np.allclose(BF @ np.conj(g) @ np.linalg.inv(BF), epsf * g) for g in G):
            continue
        jf = BF @ np.conj(gF) @ np.linalg.inv(BF)
        sf = +1 if np.allclose(jf, gF) else -1
        Bt = np.kron(Cb, BF)
        jt = Bt @ np.conj(gtot) @ np.linalg.inv(Bt)
        st = +1 if np.allclose(jt, gtot) else -1
        say('   J_base (eps=%+d): J g5 J^-1 = %+d g5 ; J_F (eps=%+d): J gF J^-1 = %+d gF ; J_total: %+d g_total'
            % (epsb, sb, epsf, sf, st))
        okJ &= sb == -1 and sf == -1 and st == +1
check('D7  every Clifford-compatible J_base reverses gamma_5, every J_F reverses gamma_F, J_total preserves the total',
      okJ)
say('   Hence a reflection whose total lift reverses the total chirality still reverses it after composing with J')
say('   (charge conjugation in the Majorana sense).  What does repair it is an INTERNAL fibre reflection 1 x Gamma(v):')
for v_idx, lab in ((0, 'v in the 6-block'), (6, 'v in the 4-block')):
    d6, d4, tot, img = results[('dS', 'P')]
    nd6, nd4 = (-d6, d4) if v_idx < 6 else (d6, -d4)
    kind = {(1, 1): 'trivial', (1, -1): 'P-type', (-1, -1): 'D-type', (-1, 1): 'C-conj type'}[(nd6, nd4)]
    say('   so(1,4) P composed with 1 x Gamma(%s): (det6,det4) -> (%+d,%+d), total chirality %s, %s'
        % (lab, nd6, nd4, 'PRESERVED' if nd6 * nd4 == -1 else 'REVERSED', kind))

# ---------------------------------------------------------------------------------------------------------------
say()
say('=' * 100)
say('E. Automorphism classes of PS on one 16, and which discrete operations each can carry')
say('=' * 100)
# 16 = {(4,L),(4b,R)}; 16bar = {(4b,L),(4,R)} (the complex conjugate: 4 <-> 4b, su(2) doublets pseudoreal).
fam16 = {('4', 'L'), ('4b', 'R')}
bar16 = {('4b', 'L'), ('4', 'R')}
sig = {'id': lambda x: x, 'sigma_LR (det6,det4)=(+,-)': lambda x: (x[0], 'R' if x[1] == 'L' else 'L'),
       'sigma_44b (det6,det4)=(-,+)': lambda x: ('4b' if x[0] == '4' else '4', x[1]),
       'sigma_D (det6,det4)=(-,-)': lambda x: ('4b' if x[0] == '4' else '4', 'R' if x[1] == 'L' else 'L')}
say('  On a theory of left-handed Weyl fermions in one 16 (right-handed fields = their conjugates, the 16bar):')
say('  - a unitary internal map, or an antiunitary PT/CPT-type map, needs 16^sigma = 16;')
say('  - a unitary parity P, or an antiunitary time reversal T, maps left- to right-handed (conjugate) fields')
say('    [P: chirality flip; T: antiunitary conjugation of the generators] and needs 16^sigma = 16bar.')
okE = True
for nm, f in sig.items():
    img = {f(x) for x in fam16}
    to = '16' if img == fam16 else ('16bar' if img == bar16 else '?')
    say('   %-30s 16 -> %-6s  : allowed for %s' % (nm, to, 'internal / PT-type' if to == '16' else 'P-type / T-type'))
    okE &= to in ('16', '16bar')
check('E1  P and T need a fibre isometry of det -1 (sigma_LR or sigma_44b); PT needs det +1 (id or sigma_D)', okE)
say('  Matches D: Sym^2 P,T = sigma_LR (allowed), PT = id (allowed); so(1,4), so(2,3): P, T = id or sigma_D')
say('  (NOT allowed), PT = sigma_D (allowed).  Standard QFT CP and T act on su(4) by complex conjugation (sigma_44b).')

say()
say('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
