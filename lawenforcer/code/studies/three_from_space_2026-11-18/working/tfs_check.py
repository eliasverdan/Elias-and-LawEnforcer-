# Scoping TFS, 18 Nov 2026 (side session). Is there a natural three-fold multiplicity of the half-spin 16 that comes
# from the three spatial directions of an observer?
# Run: py -3.11 tfs_check.py > tfs_check_output.txt
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])
def Gf(h, hp): return np.trace(eta @ h @ eta @ hp) - 0.5 * np.trace(eta @ h) * np.trace(eta @ hp)
idx = [(i, j) for i in range(4) for j in range(i, 4)]
E = []
for (i, j) in idx:
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; E.append(M)
def coords(h): return np.array([h[i, j] for (i, j) in idx])
Gram = np.array([[Gf(a, b) for b in E] for a in E])
def act(X):                       # action of a Lorentz generator X (on covectors) on V, as a 10x10 matrix in the basis E
    return np.array([coords(X @ e + e @ X.T) for e in E]).T
def rot(i, j):
    X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; return X
L = [act(rot(2, 3)), act(rot(3, 1)), act(rot(1, 2))]
for A in L: assert np.allclose(A.T @ Gram + Gram @ A, 0)
print('1. V under the rotations of an observer')
Cas = -sum(A @ A for A in L)
w, U = np.linalg.eig(Cas); w = np.round(w.real, 6)
for val in sorted(set(w)):
    cols = U[:, w == val].real
    q, _ = np.linalg.qr(cols); g = q.T @ Gram @ q; ev = np.linalg.eigvalsh((g + g.T) / 2)
    j = (-1 + np.sqrt(1 + 4 * val)) / 2
    print(f'   spin {j:.0f}: dimension {cols.shape[1]}, signature of G_(-1/2) on it: ({(ev > 1e-9).sum()},{(ev < -1e-9).sum()})')
# orthonormal basis and Clifford algebra Cl(6,4)
w, O = np.linalg.eigh(Gram); F = O / np.sqrt(abs(w)); sg = np.sign(w)      # columns of F: orthonormal vectors (in E coords)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]            # gam_c^2 = sg_c
def lift(A):                      # spin lift of A in so(V,G): [lift(A), c(v)] = c(A v)
    a = F.T @ Gram @ A @ F        # a_cd = G(f_c, A f_d), antisymmetric
    assert np.allclose(a, -a.T)
    return 0.25 * sum(sg[c] * sg[d] * a[c, d] * gam[c] @ gam[d] for c in range(10) for d in range(10))
def cl(vc): return sum((F.T @ Gram @ vc)[c] * sg[c] * gam[c] for c in range(10))
v = np.random.default_rng(0).normal(size=10)
for A in L:
    R = lift(A); assert np.allclose(R @ cl(v) - cl(v) @ R, cl(A @ v))
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0])
ew, ev = np.linalg.eigh((chi + chi.conj().T) / 2); P = ev[:, ew > 0]          # half-spin module, 16
def comm_dim(ops, n):             # dimension of the commutant of a set of n x n matrices
    I = np.eye(n); M = np.vstack([np.kron(I, o) - np.kron(o.T, I) for o in ops])
    s = np.linalg.svd(M, compute_uv=False); return int((s < 1e-9 * s[0]).sum())
print('2. The half-spin 16 under the same rotations')
R16 = [P.conj().T @ lift(A) @ P for A in L]
C = -sum(r @ r for r in R16); cw = np.round(np.linalg.eigvals(C).real, 5)
for val in sorted(set(cw)):
    print(f'   Casimir {val}: spin {(-1 + np.sqrt(1 + 4 * val)) / 2:.1f}, total dimension {(cw == val).sum()}')
print('   commutant of the rotations on the 16 (complex dimension):', comm_dim(R16, 16), ' = sum of squared multiplicities')
print('3. Commutants: where a family index could act')
# all of so(6,4) and the compact subalgebra k = so(6)+so(4)
gens = []
for c in range(10):
    for d in range(c + 1, 10):
        gens.append((c, d, 0.5 * gam[c] @ gam[d]))
all16 = [P.conj().T @ g @ P for (_, _, g) in gens]
pos = [c for c in range(10) if sg[c] > 0]; neg = [c for c in range(10) if sg[c] < 0]
k16 = [P.conj().T @ g @ P for (c, d, g) in gens if (c in pos) == (d in pos)]
print('   generators: so(6,4)', len(all16), '; compact so(6)+so(4)', len(k16))
print('   commutant of so(6,4) on the 16:', comm_dim(all16, 16), '(1 = scalars only: no room for a family index)')
print('   commutant of so(6)+so(4) on the 16:', comm_dim(k16, 16), '(2 = one scalar on each of (4,2,1) and (4bar,1,2))')
# centraliser of the rotations inside so(6,4), and inside so(6)
def so_basis(n):
    out = []
    for c in range(n):
        for d in range(c + 1, n):
            M = np.zeros((n, n)); M[c, d] = 1; M[d, c] = -1; out.append(M)
    return out
Lo = [F.T @ Gram @ A @ F for A in L]                     # antisymmetric forms a_cd
S = np.diag(sg)
def cent_dim(basis_idx):
    # elements X = S a (a antisymmetric, supported on basis_idx) commuting with the rotations S a_i
    B = []
    for c in basis_idx:
        for d in basis_idx:
            if c < d:
                a = np.zeros((10, 10)); a[c, d] = 1; a[d, c] = -1; B.append(S @ a)
    Ri = [S @ a for a in Lo]
    M = np.array([np.concatenate([(b @ r - r @ b).ravel() for r in Ri]) for b in B]).T
    s = np.linalg.svd(M, compute_uv=False); return len(B) - int((s > 1e-9).sum())
print('   centraliser of the rotations in so(6,4): dimension', cent_dim(range(10)))
print('4. Colour and the rotations')
# does the rotation algebra, restricted to the positive six, preserve a complex structure there (i.e. lie in some u(3))?
ap = [a[np.ix_(pos, pos)] for a in Lo]; an = [a[np.ix_(neg, neg)] for a in Lo]
mixed = max(abs(a[np.ix_(pos, neg)]).max() for a in Lo)
print('   rotations preserve the eigenbasis split into positive six and negative four: mixing =', round(float(mixed), 9))
Cp = -sum(a @ a for a in ap); print('   Casimir on the positive six:', sorted(np.round(np.linalg.eigvalsh(Cp), 4)))
Cn = -sum(a @ a for a in an); print('   Casimir on the negative four:', sorted(np.round(np.linalg.eigvalsh(Cn), 4)))
# antisymmetric J on the six commuting with the rotations
B = so_basis(6); M = np.array([np.concatenate([(b @ a - a @ b).ravel() for a in ap]) for b in B]).T
s = np.linalg.svd(M, compute_uv=False)
print('   antisymmetric maps of the six commuting with all rotations:', len(B) - int((s > 1e-9).sum()), '(0 = no invariant complex structure: the rotations lie in no colour su(3))')
M = np.array([np.concatenate([(b @ ap[2] - ap[2] @ b).ravel()]) for b in B]).T
s = np.linalg.svd(M, compute_uv=False)
print('   the same for the rotations about one axis only:', len(B) - int((s > 1e-9).sum()))
print('5. Candidates for a three built from space: spin content of (Weyl spinor) x M under the physical rotations')
for name, js in [('spatial vectors R^3', [1]), ('self-dual two-forms', [1]), ('shift components h_0i', [1]), ('spatial metrics Sym^2 R^3', [0, 2]), ('traceless spatial metrics', [2])]:
    out = []
    for j in js:
        out += [abs(j - 0.5), j + 0.5] if j > 0 else [0.5]
    print(f'   M = {name}: spins {sorted(out)}; number of spin-1/2 fields {out.count(0.5)}')
