# Scoping GP (18 Nov 2026): algebra behind the existence argument for the gauge connection.
# Exploratory, not registered. Run: py -3.11 gp_check.py > gp_check_output.txt
# (1) Which generators of spin(6,4) are anti-Hermitian on S+ for the positive form: expect the 21 of K.
# (2) Commutant of K in gl(16): expect dimension 2 (two irreducibles).
# (3) Anomalies of the two commutant U(1)s with the simple factors of K.
# (4) The normaliser of spin(6,4) + scalars inside u(16): expect K + u(1), dimension 22.
import itertools, numpy as np
np.set_printoptions(linewidth=140, suppress=True)

s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
# ten Hermitian gamma matrices of Cl(10), squares +1
G = []
for k in range(5):
    G.append(kron(*([sz] * k + [sx] + [s0] * (4 - k))))
    G.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
chi = kron(sz, sz, sz, sz, sz)
for a in range(10):
    for b in range(10):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * np.eye(32) * (a == b))
    assert np.allclose(chi @ G[a] + G[a] @ chi, 0)
# signature (6,4): directions 0..5 positive, 6..9 negative. Gamma matrices of Cl(6,4): g_a = G_a (a<6), i G_a (a>=6).
eps = [1] * 6 + [-1] * 4
g = [G[a] if a < 6 else 1j * G[a] for a in range(10)]
for a in range(10):
    assert np.allclose(g[a] @ g[a], eps[a] * np.eye(32))
P = (np.eye(32) + chi) / 2
w, v = np.linalg.eigh(chi)
B = v[:, w > 0]                     # 32 x 16, orthonormal basis of S+
def res(M): return B.conj().T @ M @ B
gens = {}
for a, b in itertools.combinations(range(10), 2):
    gens[(a, b)] = res(g[a] @ g[b] / 2)   # real-form generators of spin(6,4) on S+
print('(1) generators of spin(6,4) on S+, by Hermiticity for the positive form')
nah = [k for k, M in gens.items() if np.allclose(M, -M.conj().T)]
nh = [k for k, M in gens.items() if np.allclose(M, M.conj().T)]
print('    anti-Hermitian:', len(nah), ' Hermitian:', len(nh), ' of', len(gens))
print('    anti-Hermitian ones are exactly the block-diagonal pairs:',
      set(nah) == {k for k in gens if (k[0] < 6) == (k[1] < 6)})
# real span of all 45: which real combinations are anti-Hermitian? (linear algebra, not just the basis)
keys = list(gens)
A = np.array([np.concatenate([(gens[k] + gens[k].conj().T).real.ravel(), (gens[k] + gens[k].conj().T).imag.ravel()]) for k in keys]).T
rank = np.linalg.matrix_rank(A, tol=1e-10)
print('    dimension of the anti-Hermitian subspace of the real span:', len(keys) - rank)

K = [gens[k] for k in nah]
print('(2) commutant of K in gl(16)')
rows = []
for M in K:
    rows.append(np.kron(M, np.eye(16)) - np.kron(np.eye(16), M.T))
C = np.vstack(rows)
sv = np.linalg.svd(C, compute_uv=False)
print('    dimension:', int(np.sum(sv < 1e-10)))

print('(3) the two irreducibles and the anomalies of their phases')
so6 = [gens[k] for k in nah if k[1] < 6]
so4 = [gens[k] for k in nah if k[0] >= 6]
# split so(4) = su(2)_L + su(2)_R by self-duality: J = (S67 +- S89)/..., etc.
S = lambda a, b: gens[(a, b)]
L = [(S(6, 7) + S(8, 9)) / 2, (S(6, 8) - S(7, 9)) / 2, (S(6, 9) + S(7, 8)) / 2]
R = [(S(6, 7) - S(8, 9)) / 2, (S(6, 8) + S(7, 9)) / 2, (S(6, 9) - S(7, 8)) / 2]
casL = -sum(M @ M for M in L); casR = -sum(M @ M for M in R)
print('    Casimir eigenvalues, one su(2):', sorted(set(np.round(np.linalg.eigvalsh(casL), 6))),
      ' the other:', sorted(set(np.round(np.linalg.eigvalsh(casR), 6))))
PL = casL / 0.75; PR = casR / 0.75       # projectors on (4,2,1) and (4bar,1,2)
assert np.allclose(PL @ PL, PL) and np.allclose(PL + PR, np.eye(16))
print('    ranks of the two blocks:', int(round(np.trace(PL).real)), int(round(np.trace(PR).real)))
def tr(M): return np.trace(M).real
T6 = so6[0]; TL = L[0]; TR = R[0]
for name, Q in [('phase of (4,2,1) only', PL), ('phase of (4bar,1,2) only', PR), ('overall phase', PL + PR), ('relative phase', PL - PR)]:
    print(f'    {name:26s}: Tr Q = {tr(Q):5.1f}  Tr Q^3 = {tr(Q@Q@Q):5.1f}  Tr Q T_su4^2 = {tr(-Q@T6@T6):6.3f}'
          f'  Tr Q T_L^2 = {tr(-Q@TL@TL):6.3f}  Tr Q T_R^2 = {tr(-Q@TR@TR):6.3f}')
print('    a combination x*P_L + y*P_R is free of the two su(2)^2 anomalies only if x = 0 and y = 0.')

print('(4) normaliser of spin(6,4) + C.1 inside u(16)')
# unknown X = sum_k c_k gens[k] + z 1 with complex c, z (this is the normaliser of so(10,C) in gl(16)).
# Conditions: X anti-Hermitian; [X, real-form generator] in the REAL span of the real-form generators.
basis = [gens[k] for k in keys] + [np.eye(16, dtype=complex)]
n = len(basis)
Gm = np.array([b.ravel() for b in basis]).T          # 256 x 46, complex, full column rank
pinv = np.linalg.pinv(Gm)
# real unknowns: Re c, Im c (2n). Constraints linear over R.
cons = []
for j in range(2 * n):
    c = np.zeros(n, complex); c[j % n] = 1 if j < n else 1j
    X = sum(ci * b for ci, b in zip(c, basis))
    col = []
    ah = X + X.conj().T
    col += [ah.real.ravel(), ah.imag.ravel()]
    for k in keys:
        comm = X @ gens[k] - gens[k] @ X
        coef = pinv @ comm.ravel()
        col += [coef.imag]                               # must be a real combination
    cons.append(np.concatenate(col))
Cm = np.array(cons).T
sv = np.linalg.svd(Cm, compute_uv=False)
print('    real dimension:', int(np.sum(sv < 1e-9)) + max(0, 2 * n - len(sv)), '(expected 21 + 1)')
