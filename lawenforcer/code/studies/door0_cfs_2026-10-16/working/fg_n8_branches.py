"""Door-0 CFS note, Sec. 3(b) (16 Oct 2026): the maximal branches of Finster-Gresnigt's Clifford-compatibility
condition (A_L - A_R)^2 = c 1 (FG arXiv:2609.24888, Lemma 3.2, Thm 4.2(a)) for N = 8 sectors (one PS generation
as C^8 = C^2(isospin) (x) C^4(colour, lepton as the 4th)), one generation, masses commuting with the potentials, no
chiral asymmetry.

Facts used (checked numerically below):
 - A Clifford subspace A of Herm(C^8) of odd dimension p = 2m+1 is a sum of k copies of one irreducible Cl(p)
   module (dimension 2^m) and l copies of the other (pseudoscalar of opposite sign), (k + l) 2^m = 8.
 - It can be enlarged by one more anticommuting Hermitian involution iff k = l (such an X must anticommute with the
   central pseudoscalar). Even-dimensional subspaces always enlarge by their pseudoscalar (FG Sec. 5.4.3).
 - For a maximal A, the Lie algebra g(A) = {(a + b + C, -a + b + C): a in A, b in spin(A), C in Comm(A)} (FG Thm
   4.2(a)) is closed, satisfies the condition, and is maximal: any larger algebra has axial span A' containing A,
   hence A' = A, hence lies in g(A). It is invariant under the swap (A_L, A_R) -> (A_R, A_L) (a -> -a).
Checks per branch: Clifford relations; enlargement space (max rank of anticommuting Hermitian X < 8 iff not
enlargeable); dim g; closure under i[.,.] (rank test; all brackets for dim <= 29, 800 sampled brackets above); the
condition on random elements; swap invariance; and for the Pauli branch with (k,l) = (4,0) the split
su(2)_L + su(2)_R + u(4)_V (the Pati-Salam form).
Added after the referee (16 Oct; referee findings M1 and m3):
 - CL's hypothesis (i) (Thm 5.3.2, p. 355: non-abelian purely left- or right-handed potentials) holds on exactly one
   branch, Pauli (4,0);
 - Clifford-enlargeable (k = l) subspaces can still carry Lie-maximal algebras: (4,4) [33-dim] and Pauli (2,2) [14-dim]
   are maximal (any extension's axial span would exceed 7 dimensions); Cl(5) (1,1) lies inside the Cl(7) branch.
Run (Codex CPython 3.12.14, numpy): <codex python> -I fg_n8_branches.py > fg_n8_branches_output.txt (ALL PASS)
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261016)
I2 = np.eye(2)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
TOL = 1e-9


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def irreps(p):
    """Generators of an irreducible Cl(p) module (p odd): returns list of Hermitian involutions."""
    if p == 1:
        return [np.array([[1.0 + 0j]])]
    if p == 3:
        return [s1, s2, s3]
    if p == 5:  # FG Sec. 5.4.1 choice
        return [kron(s1, s1), kron(s1, s2), kron(s1, s3), kron(s2, I2), kron(s3, I2)]
    if p == 7:
        g5 = irreps(5)
        return [kron(s1, g) for g in g5] + [kron(s2, np.eye(4)), kron(s3, np.eye(4))]
    raise ValueError(p)


def block(gens_plus, k, l):
    """k copies of the module, l copies of the opposite one (all generators negated: flips the pseudoscalar)."""
    out = []
    for g in gens_plus:
        blocks = [g] * k + [-g] * l
        n = sum(b.shape[0] for b in blocks)
        M = np.zeros((n, n), dtype=complex)
        i = 0
        for b in blocks:
            d = b.shape[0]
            M[i:i + d, i:i + d] = b
            i += d
        out.append(M)
    return out


def herm_basis(n):
    B = []
    for i in range(n):
        E = np.zeros((n, n), dtype=complex); E[i, i] = 1; B.append(E)
    for i, j in itertools.combinations(range(n), 2):
        E = np.zeros((n, n), dtype=complex); E[i, j] = E[j, i] = 1; B.append(E)
        F = np.zeros((n, n), dtype=complex); F[i, j] = -1j; F[j, i] = 1j; B.append(F)
    return B


HB = herm_basis(8)


def realvec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def solve_hermitian(constraint):
    """Real basis of Hermitian X with constraint(X) = 0 (constraint linear, returns list of matrices)."""
    cols = []
    for E in HB:
        cols.append(np.concatenate([realvec(c) for c in constraint(E)]))
    Mat = np.array(cols).T
    u, s, vt = np.linalg.svd(Mat)
    null = vt[(s > TOL).sum():]
    return [sum(c * E for c, E in zip(v, HB)) for v in null]


def span_rank(mats):
    if not mats:
        return 0
    return np.linalg.matrix_rank(np.array([realvec(M) for M in mats]), tol=1e-8)


def pairs_to_mats(pairs):
    return [np.block([[L, np.zeros((8, 8))], [np.zeros((8, 8)), R]]) for L, R in pairs]


results = []
ok_all = True
cases = [(1, 8, 0), (1, 7, 1), (1, 6, 2), (1, 5, 3), (1, 4, 4), (3, 4, 0), (3, 3, 1), (3, 2, 2), (5, 2, 0), (5, 1, 1),
         (7, 1, 0)]
for p, k, l in cases:
    G = block(irreps(p), k, l)
    # Clifford relations
    cliff = all(np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(8)) for a in range(p) for b in range(p))
    # enlargement: Hermitian X anticommuting with every generator
    Xs = solve_hermitian(lambda X: [X @ g + g @ X for g in G])
    maxrank = 0
    for _ in range(20):
        if not Xs:
            break
        X = sum(rng.normal() * Y for Y in Xs)
        maxrank = max(maxrank, np.linalg.matrix_rank(X, tol=1e-8))
    enlargeable = maxrank == 8
    # Lie algebra g(A)
    comm = solve_hermitian(lambda X: [X @ g - g @ X for g in G])
    biv = [1j * G[a] @ G[b] for a, b in itertools.combinations(range(p), 2)]
    gens = [(g, -g) for g in G] + [(b, b) for b in biv] + [(c, c) for c in comm]
    mats = pairs_to_mats(gens)
    dim = span_rank(mats)
    # closure: brackets stay in the span
    brk = [1j * (X @ Y - Y @ X) for X, Y in itertools.combinations(mats, 2)]
    closed = span_rank(mats + brk[:400]) == dim if brk else True
    if len(brk) > 400:
        sample = [brk[i] for i in rng.choice(len(brk), size=400, replace=False)]
        closed = closed and span_rank(mats + sample) == dim
    # condition on random elements of g
    cond = True
    for _ in range(10):
        coef = rng.normal(size=len(gens))
        L = sum(c * g[0] for c, g in zip(coef, gens)); R = sum(c * g[1] for c, g in zip(coef, gens))
        D = (L - R) @ (L - R)
        cond &= np.allclose(D, D[0, 0] * np.eye(8))
    # swap invariance: span of swapped generators equals span
    swapped = pairs_to_mats([(R, L) for L, R in gens])
    swap_inv = span_rank(mats + swapped) == dim
    maximal = (not enlargeable)
    row = dict(p=p, k=k, l=l, cliff=cliff, enlargeable=enlargeable, dim=dim, closed=closed, cond=cond,
               swap_inv=swap_inv, dim_comm=len(comm))
    results.append(row)
    expected_enl = (k == l)
    good = cliff and closed and cond and swap_inv and (enlargeable == expected_enl)
    ok_all &= good
    print('p=%d (k,l)=(%d,%d): Clifford %s | enlargeable %s (expected %s) | dim Comm %2d | dim g %2d | closed %s | '
          'condition %s | swap-invariant %s | %s'
          % (p, k, l, cliff, enlargeable, expected_enl, len(comm), dim, closed, cond, swap_inv,
             'maximal Clifford subspace -> g(A) maximal' if maximal
             else 'Clifford subspace enlargeable (Lie maximality checked below)'))

# Pati-Salam identification for the Pauli branch (p, k, l) = (3, 4, 0): C^8 = C^2 (x) C^4 with sigma_i (x) I_4
G = [kron(s, np.eye(4)) for s in (s1, s2, s3)]
comm = solve_hermitian(lambda X: [X @ g - g @ X for g in G])
left_only = [(g, np.zeros((8, 8))) for g in G]          # (a + b) with b = a-dual: purely left su(2)
right_only = [(np.zeros((8, 8)), g) for g in G]
vec = [(c, c) for c in comm]
gens = [(g, -g) for g in G] + [(g, g) for g in G] + vec
span_all = span_rank(pairs_to_mats(gens))
span_split = span_rank(pairs_to_mats(left_only + right_only + vec))
same = span_rank(pairs_to_mats(gens + left_only + right_only + vec)) == span_all == span_split
u4 = all(np.allclose(c, np.kron(I2, c[::2, ::2])) for c in comm) if False else None
comm_is_I2_u4 = span_rank(comm + [np.kron(I2, E) for E in herm_basis(4)]) == len(comm) == 16
print('Pauli (3,4,0): g = su(2)_L + su(2)_R + Comm, dim %d; equal to span of L-only + R-only + vector: %s; '
      'Comm = I_2 (x) u(4): %s' % (span_all, same, comm_is_I2_u4))
ok_all &= same and comm_is_I2_u4 and span_all == 22

maxi = [r for r in results if not r['enlargeable']]
print('Branches on maximal (non-enlargeable) Clifford subspaces: ' +
      '; '.join('p=%d (k,l)=(%d,%d) dim %d' % (r['p'], r['k'], r['l'], r['dim']) for r in maxi))

# ---- Added after the referee (16 Oct; referee M1 and m3) ----
# (1) CL's hypothesis (i) (CL Thm 5.3.2, p. 355): the dynamical algebra contains NON-ABELIAN purely left- or purely
#     right-handed potentials. For each branch: the purely-left part {X in g : A_R = 0} and whether it is non-abelian.
# (2) Lie maximality of the k = l branches (Clifford-enlargeable subspaces): any admissible extension needs an axial
#     element w (Hermitian, w^2 = 1, anticommuting with A); the axial span would then contain A, w and i[C, w] for all C
#     in Comm(A). If that span exceeds 7 = the largest Clifford subspace of Herm(C^8), no extension is admissible.
print('--- after the referee: hypothesis (i) and Lie maximality of the k = l branches ---')
only_pauli_40 = True
for p, k, l in cases:
    G = block(irreps(p), k, l)
    comm = solve_hermitian(lambda X: [X @ g - g @ X for g in G])
    biv = [1j * G[a] @ G[b] for a, b in itertools.combinations(range(p), 2)]
    gens = [(g, -g) for g in G] + [(b, b) for b in biv] + [(c, c) for c in comm]
    # purely-left part: coefficient vectors x with sum x_i A_R,i = 0
    R = np.array([realvec(gR) for _, gR in gens]).T
    u, s, vt = np.linalg.svd(R)
    null = vt[(s > 1e-9).sum():]
    left = [sum(c * g[0] for c, g in zip(v, gens)) for v in null]
    left = [Lm for Lm in left if np.linalg.norm(Lm) > 1e-9]
    dim_left = span_rank(left)
    nonabelian = any(np.linalg.norm(X @ Y - Y @ X) > 1e-8 for X, Y in itertools.combinations(left, 2))
    satisfies_i = nonabelian
    if satisfies_i and (p, k, l) != (3, 4, 0):
        only_pauli_40 = False
    line = 'p=%d (k,l)=(%d,%d): purely-left part dim %d, non-abelian %s -> hypothesis (i) %s' % (
        p, k, l, dim_left, nonabelian, 'SATISFIED' if satisfies_i else 'fails')
    if k == l:
        Xs = solve_hermitian(lambda X: [X @ g + g @ X for g in G])
        w = sum(rng.normal() * Y for Y in Xs)
        # make w an involution on its support: polar part (generic w is invertible when k = l)
        U_, S_, Vh_ = np.linalg.svd(w)
        w = U_ @ Vh_
        w = (w + w.conj().T) / 2
        axial = G + [w] + [1j * (C @ w - w @ C) for C in comm]
        span_ax = span_rank(axial)
        lie_max = span_ax > 7
        line += ' | w^2 = 1: %s | axial span with w: %d (> 7 means no admissible extension) -> Lie-maximal %s' % (
            np.allclose(w @ w, np.eye(8)), span_ax, lie_max)
        if lie_max:
            ok_all &= (p, k, l) in [(1, 4, 4), (3, 2, 2)]
        else:
            # span test inconclusive: check containment in the branch on the enlarged Clifford subspace A + w + pseudoscalar
            A6 = G + [w]
            om = np.eye(8, dtype=complex)
            for g in A6:
                om = om @ g
            om = (1j ** (len(A6) // 2)) * om
            om = (om + om.conj().T) / 2
            A7 = A6 + [om]
            cl7 = all(np.allclose(A7[a] @ A7[b] + A7[b] @ A7[a], 2 * (a == b) * np.eye(8))
                      for a in range(len(A7)) for b in range(len(A7)))
            comm7 = solve_hermitian(lambda X: [X @ g - g @ X for g in A7])
            biv7 = [1j * A7[a] @ A7[b] for a, b in itertools.combinations(range(len(A7)), 2)]
            g7 = pairs_to_mats([(g, -g) for g in A7] + [(b, b) for b in biv7] + [(c, c) for c in comm7])
            gA = pairs_to_mats(gens)
            contained = span_rank(g7 + gA) == span_rank(g7)
            line += ' | enlarged subspace Clifford (p=%d): %s; g(A) contained in g(A+w+omega) (dim %d): %s' % (
                len(A7), cl7, span_rank(g7), contained)
            ok_all &= cl7 and contained and (p, k, l) == (5, 1, 1)
    print(line)
print('Hypothesis (i) holds only on the Pauli (4,0) branch (the Pati-Salam form): %s' % only_pauli_40)
ok_all &= only_pauli_40
print('ALL PASS' if ok_all else 'FAILURES')
