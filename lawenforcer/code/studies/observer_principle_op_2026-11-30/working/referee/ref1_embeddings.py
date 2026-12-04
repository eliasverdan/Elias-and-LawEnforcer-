"""Referee check 1 (REPORT_OP s.2 "no third case", and its own proposed test T1).
py -3.11 ref1_embeddings.py > ref1_embeddings_output.txt

Classify the homomorphisms so(1,3) -> so(6,4) up to conjugation in O(6,4), with the commutant of each image.
Method (independent of working/op_checks.py):
 * so(1,3) is simple, so a homomorphism is zero or injective, and it is a 10-dimensional real representation with an
   invariant symmetric form of signature (6,4) (or (4,6): so(V,B) = so(V,-B)).
 * Real irreducible representations of so(1,3) = sl(2,C)_R of dimension <= 10:
     1 = (0,0);  4v = (1/2,1/2);  9 = (1,1)                               [real type]
     4s = [(1/2,0)]_R;  6 = [(1,0)]_R;  8 = [(3/2,0)]_R;  10c = [(2,0)]_R   [complex type]
 * For every multiset of these of total dimension 10: the space of invariant symmetric forms (exact linear algebra,
   numerically), the signatures its non-degenerate members take, and for signature (6,4): the commutant in so(V,B),
   its dimension and the signature of the trace form on it (negative = compact directions).
Also: the eigenvalues of a boost in each class (real non-zero => the image lies in no maximal compact subalgebra, so
no Cartan involution is invariant), and for the natural class the rotation-invariant majorants of one observer."""
import itertools
import numpy as np
from scipy.linalg import null_space, block_diag

rng = np.random.default_rng(20261130)
np.set_printoptions(precision=4, suppress=True, linewidth=160)


# ---------- so(1,3) generators: J1,J2,J3 rotations, K1,K2,K3 boosts ------------------------------------------------
def check_algebra(J, K, name):
    eps = np.zeros((3, 3, 3))
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[i, j, k] = 1; eps[j, i, k] = -1
    err = 0.0
    for i in range(3):
        for j in range(3):
            JJ = sum(eps[i, j, k] * J[k] for k in range(3)); KK = sum(eps[i, j, k] * K[k] for k in range(3))
            err = max(err, np.abs(J[i] @ J[j] - J[j] @ J[i] - JJ).max(), np.abs(J[i] @ K[j] - K[j] @ J[i] - KK).max(),
                      np.abs(K[i] @ K[j] - K[j] @ K[i] + JJ).max())
    assert err < 1e-10, (name, err)


def spin_matrices(j):
    n = int(round(2 * j)) + 1
    m = [j - a for a in range(n)]
    Sz = np.diag(m).astype(complex)
    Sp = np.zeros((n, n), dtype=complex)
    for a in range(1, n):
        Sp[a - 1, a] = np.sqrt(j * (j + 1) - m[a] * (m[a] + 1))
    Sx = (Sp + Sp.conj().T) / 2; Sy = (Sp - Sp.conj().T) / (2j)
    return [Sx, Sy, Sz]


def realify(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def rep_j0(j):
    """[(j,0)]_R: J_i = -i S_i, K_i = S_i on C^(2j+1), realified."""
    S = spin_matrices(j)
    J = [realify(-1j * s) for s in S]; K = [realify(s) for s in S]
    return J, K


def rep_vector():
    J = []; K = []
    for (a, b) in ((2, 3), (3, 1), (1, 2)):
        A = np.zeros((4, 4)); A[a, b] = -1; A[b, a] = 1; J.append(A)
    for a in (1, 2, 3):
        A = np.zeros((4, 4)); A[0, a] = 1; A[a, 0] = 1; K.append(A)
    return J, K


def rep_11():
    """(1,1): traceless symmetric tensors h, X.h = X h + h X^T, in an orthonormal basis of the eta-traceless ones."""
    eta = np.diag([-1.0, 1, 1, 1])
    Jv, Kv = rep_vector()
    basis = []
    for i in range(4):
        for j in range(i, 4):
            h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1; basis.append(h)
    # contravariant h^{mu nu}; trace = eta_{mu nu} h^{mu nu}
    T = np.array([[np.sum(eta * b)] for b in basis]).T          # 1 x 10
    N = null_space(T)                                          # 10 x 9 coefficients
    Bm = np.array([b.ravel() for b in basis]).T                # 16 x 10
    W = Bm @ N                                                 # 16 x 9
    Wp = np.linalg.pinv(W)
    def act(X):
        return Wp @ np.array([(X @ w.reshape(4, 4) + w.reshape(4, 4) @ X.T).ravel() for w in W.T]).T
    return [act(X) for X in Jv], [act(X) for X in Kv]


IRREPS = {}
IRREPS['1'] = ([np.zeros((1, 1))] * 3, [np.zeros((1, 1))] * 3)
IRREPS['4v'] = rep_vector()
IRREPS['9'] = rep_11()
IRREPS['4s'] = rep_j0(0.5)
IRREPS['6'] = rep_j0(1.0)
IRREPS['8'] = rep_j0(1.5)
IRREPS['10c'] = rep_j0(2.0)
DIM = {'1': 1, '4v': 4, '9': 9, '4s': 4, '6': 6, '8': 8, '10c': 10}
for nm, (J, K) in IRREPS.items():
    check_algebra(J, K, nm)
    assert J[0].shape[0] == DIM[nm]
print('so(1,3) relations verified for the real irreducible representations', list(DIM), '\n')


def build(parts):
    J = [block_diag(*[IRREPS[p][0][i] for p in parts]) for i in range(3)]
    K = [block_diag(*[IRREPS[p][1][i] for p in parts]) for i in range(3)]
    return J, K


def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n)); E[i, j] = E[j, i] = 1; out.append(E)
    return out


def invariant_forms(gens):
    n = gens[0].shape[0]; SB = sym_basis(n)
    rows = np.vstack([np.array([(X.T @ E + E @ X).ravel() for E in SB]).T for X in gens])
    ns = null_space(rows, rcond=1e-10)
    return [sum(c * E for c, E in zip(v, SB)) for v in ns.T]


def signature(B):
    w = np.linalg.eigvalsh(B)
    return int((w > 1e-8).sum()), int((w < -1e-8).sum()), int((np.abs(w) <= 1e-8).sum())


def commutant(gens, B):
    """X in so(V,B) commuting with all gens: returns a basis (list of matrices)."""
    n = B.shape[0]
    # unknown X (n*n); conditions X^T B + B X = 0 and [X, g] = 0
    I = np.eye(n)
    rows = [np.kron(I, B) + np.kron(B, I) @ commutation_matrix(n)]
    for g in gens:
        rows.append(np.kron(I, g) - np.kron(g.T, I))            # vec(gX - Xg), column-stacking convention
    ns = null_space(np.vstack(rows), rcond=1e-10)
    return [v.reshape(n, n, order='F') for v in ns.T]


def commutation_matrix(n):
    Kc = np.zeros((n * n, n * n))
    for i in range(n):
        for j in range(n):
            Kc[i + n * j, j + n * i] = 1
    return Kc


def lie_closure_dim(mats):
    vecs = np.array([m.ravel() for m in mats])
    return np.linalg.matrix_rank(vecs, tol=1e-8)


def describe_commutant(C):
    if not C:
        return 'dim 0'
    Kf = np.array([[np.trace(a @ b) for b in C] for a in C])
    w = np.linalg.eigvalsh(0.5 * (Kf + Kf.T))
    comp = int((w < -1e-8).sum()); nonc = int((w > 1e-8).sum()); nul = int((np.abs(w) <= 1e-8).sum())
    # derived algebra dimension
    br = [a @ b - b @ a for a in C for b in C]
    dder = lie_closure_dim(br) if br else 0
    return f'dim {len(C)}: trace form compact {comp}, non-compact {nonc}, null {nul}; derived algebra dim {dder}'


# ---------- enumerate multisets of total dimension 10 ---------------------------------------------------------------
names = ['10c', '9', '8', '6', '4v', '4s', '1']
types = []


def rec(start, left, cur):
    if left == 0:
        types.append(list(cur)); return
    for a in range(start, len(names)):
        d = DIM[names[a]]
        if d <= left:
            cur.append(names[a]); rec(a, left - d, cur); cur.pop()


rec(0, 10, [])
print(f'representation types of dimension 10: {len(types)}')
classes = []
n_orth = 0
for parts in types:
    J, K = build(parts)
    forms = invariant_forms(J + K)
    sigs = {}
    if forms:
        for _ in range(4000):
            c = rng.normal(size=len(forms))
            B = sum(ci * F for ci, F in zip(c, forms))
            s = signature(B)
            if s[2] == 0 and (s[0], s[1]) not in sigs:
                sigs[(s[0], s[1])] = B
    label = ' + '.join(parts)
    n_orth += bool(sigs)
    print(f'  {label:28s} invariant symmetric forms: {len(forms):2d}-dim; non-degenerate signatures found: {sorted(sigs)}')
    for s, B in sorted(sigs.items()):
        if s == (6, 4):
            classes.append((label, parts, B, J, K))
print(f'\ntypes admitting a non-degenerate invariant symmetric form (orthogonal types): {n_orth} of {len(types)}')

# signature (6,4) can be reached in inequivalent ways inside one type (the 4v + 4v + 1 + 1 and 4v + 1^6 types):
# enumerate them structurally by the signature on each isotypic block.
print('\n---- classes with signature (6,4): structural enumeration by isotypic blocks ----')
eta = np.diag([-1.0, 1, 1, 1])


def form_9():
    J, K = IRREPS['9']
    F = invariant_forms(J + K)
    assert len(F) == 1
    B = F[0]
    if signature(B)[0] < signature(B)[1]:
        B = -B
    return B                                                    # signature (6,3)


def form_6():
    J, K = IRREPS['6']
    F = invariant_forms(J + K)
    assert len(F) == 2
    return F[0]                                                 # all non-degenerate members are equivalent, (3,3)


def form_4s4s():
    J, K = build(['4s', '4s'])
    F = invariant_forms(J + K)
    for _ in range(200):
        c = rng.normal(size=len(F)); B = sum(ci * Fi for ci, Fi in zip(c, F))
        if signature(B)[2] == 0:
            return B, len(F)
    raise RuntimeError


B9 = form_9(); B6 = form_6(); B44, n44 = form_4s4s()
print('  block forms: 9 ->', signature(B9), ' 6 ->', signature(B6), ' 4s+4s ->', signature(B44), f'({n44}-dim family, all neutral)',
      ' 4v ->', signature(eta))
structural = [
    ('A  9 + 1            [(6,3) + (0,1)]   the fibre\'s own action (Sym^2 = traceless + trace)', ['9', '1'], block_diag(B9, -np.eye(1))),
    ('B  6 + 4v           [(3,3) + (3,1)]', ['6', '4v'], block_diag(B6, eta)),
    ('C  6 + 1^4          [(3,3) + (3,1)]', ['6', '1', '1', '1', '1'], block_diag(B6, np.diag([1.0, 1, 1, -1]))),
    ('D  4v + 4v + 1 + 1  [(3,1)+(3,1) + (0,2)]', ['4v', '4v', '1', '1'], block_diag(eta, eta, -np.eye(2))),
    ('E  4v + 4v + 1 + 1  [(3,1)+(1,3) + (2,0)]', ['4v', '4v', '1', '1'], block_diag(eta, -eta, np.eye(2))),
    ('F  4v + 1^6         [(3,1) + (3,3)]', ['4v'] + ['1'] * 6, block_diag(eta, np.diag([1.0, 1, 1, -1, -1, -1]))),
    ('G  4v + 1^6         [(1,3) + (5,1)]', ['4v'] + ['1'] * 6, block_diag(-eta, np.diag([1.0, 1, 1, 1, 1, -1]))),
    ('H  4s + 4s + 1 + 1  [(4,4) + (2,0)]   (a representation of SL(2,C), not of SO(1,3))', ['4s', '4s', '1', '1'], block_diag(B44, np.eye(2))),
]
for label, parts, B in structural:
    J, K = build(parts)
    assert signature(B) == (6, 4, 0), (label, signature(B))
    assert max(np.abs(X.T @ B + B @ X).max() for X in J + K) < 1e-9, label
    C = commutant(J + K, B)
    ev = np.linalg.eigvals(K[0])
    real_nonzero = int(np.sum((np.abs(ev.imag) < 1e-9) & (np.abs(ev.real) > 1e-9)))
    # rotations only: commutant of the image of so(3)
    C3 = commutant(J, B)
    print(f'  {label}\n       commutant of the image in so(6,4): {describe_commutant(C)}'
          f'\n       boost K1: {real_nonzero} real non-zero eigenvalues of 10 (max |Re| {np.abs(ev.real).max():.3f}) -> image in no compact subalgebra'
          f'\n       commutant of the rotations alone: {describe_commutant(C3)}')
print('\n  so(6)+so(4) has dimension 21 and trace form compact 21. No commutant above reaches dimension 21, and none is compact')
print('  except the abelian so(2)+so(2) of class D. No class has an invariant Cartan involution (every image contains boosts')
print('  with real non-zero eigenvalues; elements of a maximal compact subalgebra have purely imaginary eigenvalues).')

# ---------- the natural class in the report's own variables: rotation-invariant majorants of one observer ------------
print('\n---- natural action on Sym^2(R^4) with the DeWitt form at lambda = -1/2: rotation-invariant majorants ----')
basisS = []
for i in range(4):
    for j in range(i, 4):
        h = np.zeros((4, 4))
        if i == j:
            h[i, i] = 1
        else:
            h[i, j] = h[j, i] = 1 / np.sqrt(2)
        basisS.append(h)


def Gf(h, k, lam=-0.5):
    return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)


G = np.array([[Gf(a, b) for b in basisS] for a in basisS])
Jv, Kv = rep_vector()
def nat(A):                                                    # covariant h: h -> -(A^T h + h A)
    return np.array([[np.sum(b * (-(A.T @ c + c @ A))) for c in basisS] for b in basisS])
Jn = [nat(A) for A in Jv]; Kn = [nat(A) for A in Kv]
check_algebra(Jn, Kn, 'natural')
assert max(np.abs(X.T @ G + G @ X).max() for X in Jn + Kn) < 1e-12
print('  signature of G:', signature(G), '; commutant of the Lorentz image in so(6,4):', describe_commutant(commutant(Jn + Kn, G)))
Crot = commutant(Jn, G)
print('  commutant of the rotations of the observer e_0:', describe_commutant(Crot))
P = np.eye(10)                                                  # the delta-norm majorant in this orthonormal basis
assert np.abs(P @ np.linalg.inv(G) @ P - G).max() < 1e-12
X = Crot[0]
print('  its generator X: theta-odd part norm %.4f, theta-even part norm %.4f (theta(X) = -X^T here)' %
      (np.linalg.norm(0.5 * (X + X.T)), np.linalg.norm(0.5 * (X - X.T))))
from scipy.linalg import expm
for s in (0.0, 0.5, 1.0):
    g = expm(s * X / np.linalg.norm(X) * np.sqrt(2)); Ps = np.linalg.inv(g).T @ P @ np.linalg.inv(g)
    okm = np.abs(Ps @ np.linalg.inv(G) @ Ps - G).max(); okr = max(np.abs(R.T @ Ps + Ps @ R).max() for R in Jn)
    w, U = np.linalg.eigh(np.linalg.inv(Ps) @ G) if False else (None, None)
    # negative space of the involution G^-1 P_s: eigenvalue -1 of P_s^-1 G
    ev, EV = np.linalg.eig(np.linalg.inv(Ps) @ G)
    Vm = EV[:, np.abs(ev + 1) < 1e-8].real
    gvec = np.array([np.sum(b * eta) for b in basisS]); gvec /= np.linalg.norm(gvec)
    resid = np.linalg.norm(gvec - Vm @ np.linalg.lstsq(Vm, gvec, rcond=None)[0])
    print(f'  s = {s:3.1f}: P_s is a majorant (defect {okm:.1e}), rotation-invariant (defect {okr:.1e}), positive: {np.linalg.eigvalsh(0.5*(Ps+Ps.T)).min() > 0};'
          f' the conformal mode (h = eta) lies in its V_-: {resid < 1e-8}')
print('  => for one observer the rotation-invariant majorants form a ONE-parameter family; the delta-norm one (s = 0) is the')
print('     member whose negative space contains the Lorentz-invariant conformal mode. The observer-compatible majorants are')
print('     a 3 + 1 = 4-dimensional family, not a 3-dimensional orbit.')
