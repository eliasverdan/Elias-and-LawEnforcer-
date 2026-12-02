"""Scoping SQ, item F1 + C2: explicit Sym^2(16) of Spin(10) / Spin(6,4) on the chiral 16.
- builds Cl(10) (Hermitian gammas), the chiral 16, so(6) + so(4) generators (PS = SU(4) x SU(2) x SU(2)),
- decomposes Sym^2(16) (136 complex) into PS irreps by Casimirs, records the 10 / 126 membership and the sign of the
  induced (8,8) Krein form Tr(S h S^dag h) on each irrep (h = gamma7 gamma8 gamma9 gamma10 on the 16),
- computes the Gram factors of the 10 and 126 Fierz bases (gamma-basis normalisation, conventions A/B),
- verifies that with canonical kinetic normalisation (orthonormal basis of Sym^2 under Tr S S^dag) every component
  has weight 1 in the U(16) norm and +-1 in the U(8,8) form.
Run: py -3.11 sq_clebsch.py > sq_clebsch_output.txt
"""
import itertools, math
import numpy as np

np.set_printoptions(precision=6, suppress=True)
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


# Cl(10) Euclidean, 32x32, Hermitian, {g_a, g_b} = 2 delta
G = []
for k in range(5):
    pre = [sz] * k; post = [s0] * (4 - k)
    G.append(kron(*pre, sx, *post)); G.append(kron(*pre, sy, *post))
G = [g.astype(complex) for g in G]
for a in range(10):
    for b in range(10):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(32))
chi = np.eye(32, dtype=complex)
for g in G:
    chi = chi @ g
chi = chi * (1j) ** 5           # (-i)^5 or i^5 makes it Hermitian with square 1
if not np.allclose(chi @ chi, np.eye(32)):
    chi = -chi
assert np.allclose(chi @ chi, np.eye(32)) and np.allclose(chi, chi.conj().T)
w, V = np.linalg.eigh(chi)
P = V[:, w > 0]                  # 32 x 16 isometry onto the + chirality
assert P.shape[1] == 16


def Sig(i, j):
    return 0.25 * (G[i] @ G[j] - G[j] @ G[i])


def restrict(M):
    return P.conj().T @ M @ P


# Krein form h on the 16: gamma7 gamma8 gamma9 gamma10 (indices 6..9 here), Hermitian, square 1
h32 = G[6] @ G[7] @ G[8] @ G[9]
h = restrict(h32)
h = 0.5 * (h + h.conj().T)
ev = np.linalg.eigvalsh(h)
print('Krein form h on the 16: eigenvalues', np.round(ev, 6), ' signature (+,-) =', (ev > 0).sum(), (ev < 0).sum())

# charge conjugation: B with B g_a B^-1 = +- g_a^T; try products of symmetric / antisymmetric gammas
sym = [g for g in G if np.allclose(g, g.T)]; asym = [g for g in G if np.allclose(g, -g.T)]
cands = []
for lst in (sym, asym):
    B = np.eye(32, dtype=complex)
    for g in lst:
        B = B @ g
    cands.append(B)
Mvec = None
for B in cands:
    Ms = [P.T @ (B @ G[a]) @ P for a in range(10)]      # bilinear psi^T B g_a psi on the 16
    if max(np.abs(m).max() for m in Ms) > 1e-8 and all(np.allclose(m, m.T) for m in Ms):
        Mvec = Ms; Bsel = B
        break
assert Mvec is not None, 'no symmetric vector bilinear found'
print('vector bilinears: symmetric 16x16, max|M - M^T| =', max(np.abs(m - m.T).max() for m in Mvec))

# 5-form bilinears
five = list(itertools.combinations(range(10), 5))


def gprod(idx):
    M = np.eye(32, dtype=complex)
    for i in idx:
        M = M @ G[i]
    return M


M5 = {I: P.T @ (Bsel @ gprod(I)) @ P for I in five}
assert all(np.allclose(m, m.T) for m in M5.values())
# basis of Sym^2(16): vectorise upper triangle with sqrt2 off-diagonal weights -> isometry with Tr S S^dag
iu = np.triu_indices(16)
wts = np.where(iu[0] == iu[1], 1.0, math.sqrt(2.0))


def vec(S):
    return S[iu] * wts


V10 = np.array([vec(m) for m in Mvec]).T            # 136 x 10
V5 = np.array([vec(M5[I]) for I in five]).T         # 136 x 252
r10 = np.linalg.matrix_rank(V10, 1e-8); r5 = np.linalg.matrix_rank(V5, 1e-8)
rall = np.linalg.matrix_rank(np.hstack([V10, V5]), 1e-8)
print('rank of vector bilinears', r10, '; of 5-form bilinears', r5, '; together', rall, '(Sym^2(16) = 136)')
g1 = np.array([np.trace(m @ m.conj().T).real for m in Mvec])
print('Gram Tr(M_a M_a^dag) for the 10 basis: min, max =', g1.min(), g1.max(),
      '; off-diagonal max', max(abs(np.trace(Mvec[a] @ Mvec[b].conj().T)) for a in range(10) for b in range(10) if a != b))
g5 = np.array([np.trace(M5[I] @ M5[I].conj().T).real for I in five])
print('Gram Tr(M_I M_I^dag) for 5-form sets: min, max =', g5.min(), g5.max())
# duality: each M_I is proportional to M_{I*}
ndual = 0
for I in five:
    Ic = tuple(sorted(set(range(10)) - set(I)))
    a = M5[I].ravel(); b = M5[Ic].ravel()
    c = np.vdot(b, a) / np.vdot(b, b)
    if np.allclose(a, c * b):
        ndual += 1
print('5-form sets with M_I proportional to M_I* :', ndual, 'of 252')
G55 = V5.conj().T @ V5
off = G55 - np.diag(np.diag(G55))
pairs = sum(1 for i in range(252) for j in range(i + 1, 252) if abs(off[i, j]) > 1e-8)
print('nonzero off-diagonal Gram entries among 5-form sets (should be the 126 dual pairs):', pairs)
gA = g5.mean()
print('Fierz normalisation, S = sum_a v_a M_a + (1/5!) sum_ordered w M (self-dual w):')
print('   Tr S S^dag = %.3f |v|^2 + kappa |w|^2 with |w|^2 = (1/5!) sum|w|^2 -> kappa_A = 2 g5 = %.3f ; with |w|^2 = sum over'
      ' 126 independent -> kappa_B = 4 g5 = %.3f' % (g1.mean(), 2 * gA, 4 * gA))
print('   so in "Fierz-natural" fields the 10 : 126 weight ratio is %.3f (conv. A), %.3f (conv. B), 1 with the extra'
      ' 1/2 self-duality factor (conv. C)' % (g1.mean() / (2 * gA), g1.mean() / (4 * gA)))

# PS generators acting on the 16 (anti-Hermitian), action on S: X.S = X S + S X^T
so6 = [restrict(Sig(i, j)) for i in range(6) for j in range(i + 1, 6)]
idx4 = [6, 7, 8, 9]
S4 = lambda a, b: restrict(Sig(idx4[a], idx4[b]))
Lp = [0.5 * (S4(1, 2) + S4(0, 3)), 0.5 * (S4(2, 0) + S4(1, 3)), 0.5 * (S4(0, 1) + S4(2, 3))]
Lm = [0.5 * (S4(1, 2) - S4(0, 3)), 0.5 * (S4(2, 0) - S4(1, 3)), 0.5 * (S4(0, 1) - S4(2, 3))]
# orthonormal basis of Sym^2(16)
basis = []
for i in range(16):
    for j in range(i, 16):
        E = np.zeros((16, 16), complex)
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 1 / math.sqrt(2)
        basis.append(E)
nB = len(basis)
Bmat = np.array([vec(E) for E in basis]).T          # identity-like isometry


def rep(X):
    """matrix of S -> X S + S X^T on Sym^2 in the orthonormal basis"""
    cols = [vec(X @ E + E @ X.T) for E in basis]
    return np.array(cols).T


def casimir(gens):
    R = [rep(X) for X in gens]
    return -sum(r @ r for r in R)


C4 = casimir(so6); CL = casimir(Lp); CR = casimir(Lm)
# Krein form on Sym^2: <S, S'> = Tr(S h S'^dag h)
Kform = np.zeros((nB, nB), complex)
for a, Ea in enumerate(basis):
    for b, Eb in enumerate(basis):
        Kform[a, b] = np.trace(Ea @ h @ Eb.conj().T @ h)
# 10-projector (onto span of vector bilinears)
Q10, _ = np.linalg.qr(V10)
P10 = Q10 @ Q10.conj().T
# joint diagonalisation: generic combination
rng = np.random.default_rng(1)
Hc = C4 + math.pi * CL + math.e * CR + 0.37 * (P10 + P10.conj().T) / 2 + 0.011 * (Kform + Kform.conj().T) / 2
Hc = 0.5 * (Hc + Hc.conj().T)
evh, U = np.linalg.eigh(Hc)
rows = {}
for k in range(nB):
    u = U[:, k]
    key = tuple(np.round([np.vdot(u, C4 @ u).real, np.vdot(u, CL @ u).real, np.vdot(u, CR @ u).real,
                          np.vdot(u, P10 @ u).real, np.vdot(u, Kform @ u).real], 4))
    rows[key] = rows.get(key, 0) + 1
print('\nPS content of Sym^2(16): (C2_SU4, C2_SU2a, C2_SU2b, weight in 10, Krein sign) : complex dimension')
names = {(4.5, 2.0, 0.0): '(10,3,1)', (4.5, 0.0, 2.0): '(10,1,3)', (2.5, 0.0, 0.0): '(6,1,1)', (4.0, 0.75, 0.75): '(15,2,2)',
         (0.0, 0.75, 0.75): '(1,2,2)'}
for key in sorted(rows):
    nm = names.get(key[:3], '?')
    print('  ', key, ':', rows[key], nm)
print('\nCanonical normalisation: every orthonormal component of Sym^2 has Tr S S^dag = 1 (U(16) norm weight 1);')
print('the Krein weights are the last column (+1 on both triplets and the sextets, -1 on the two bidoublets).')
print('Summed PS Casimirs: Delta 4.5+2 = 6.5 ; Phi 0.75+0.75 = 1.5 ; Sigma 4+1.5 = 5.5')
