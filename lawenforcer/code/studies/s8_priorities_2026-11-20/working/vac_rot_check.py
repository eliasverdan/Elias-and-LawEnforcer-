# vac_rot_check.py  (20 Nov 2026, main session; S8 follow-up Task 2, Priority 2)
#
# PURPOSE. Verify by explicit matrices the consequence of S8 Proposition scope:prop:vertical(iv) to be used in the new
# S8 remark on the vacuum: under the rotations of an observer the fibre of the half-spinor bundle S_E^+ of
# (E = Sym^2 T*X, G_{-1/2}) is two copies of spin two plus spin one, with no invariant vector; so no spinor line of the
# fibre (pure or not) is rotation invariant.  Cross-check: the SO(3)-invariant part of Sym^2 of the right-handed carrier
# (the Majorana block) and the ranks of its elements (record: EMJ DISPOSITIONS M1, "2-dimensional with rank-8, rank-5
# and rank-3 elements; never rank one").
#
# EXPECTED (written before the first run):
#  E1  G_{-1/2} on V = Sym^2(R^{1,3}) has signature (6,4); the observer's V_+ (5 traceless spatial + lapse-like mode)
#      is positive, V_- (3 shifts + conformal mode) negative, and they are G-orthogonal.
#  E2  The rotation generators act block-diagonally (so(6)+so(4)) and G-antisymmetrically; weights on V_+: +-2, +-1, 0, 0;
#      on V_-: +-1, 0, 0.
#  E3  On S^+ and on S^- (16 each): Casimir eigenvalues j(j+1) = 6 (multiplicity 10) and 2 (multiplicity 6), i.e.
#      2 x spin 2 + 2 x spin 1; NO spin 0; joint kernel of the three generators = 0.
#  E4  On each Pati-Salam block (4,2,1) and (4bar,1,2) (8 each): spin 2 + spin 1, joint kernel 0.
#  E5  SO(3)-invariant subspace of Sym^2(C^8) of the right-handed block: complex dimension 2; no element of rank one;
#      generic rank 8; special combinations of lower rank exist (5 and 3 per the record).
#
# Run: py -3.11 vac_rot_check.py > vac_rot_check_output.txt

import itertools
import numpy as np

np.set_printoptions(precision=6, suppress=True, linewidth=150)
tol = 1e-9

# ---------- the fibre V = Sym^2(R^4)*, eta = diag(-1,1,1,1), observer u = e_0 ----------
eta = np.diag([-1.0, 1.0, 1.0, 1.0])
etainv = np.linalg.inv(eta)


def G(h, k, lam=-0.5):
    A = etainv @ h
    B = etainv @ k
    return np.trace(A @ B) + lam * np.trace(A) * np.trace(B)


def E(i, j):
    m = np.zeros((4, 4))
    m[i, j] += 1.0
    m[j, i] += 1.0
    if i == j:
        m[i, i] = 1.0
    return m


# observer polarisation (BIG Sec. 5 / S8 Def. type:polarisation): V_+ = 5 traceless spatial + lapse-like
# diag(1,1/3,1/3,1/3); V_- = 3 shifts h_0i + conformal mode eta.
Vplus_raw = [E(1, 2), E(1, 3), E(2, 3), np.diag([0, 1.0, -1.0, 0]), np.diag([0, 1.0, 1.0, -2.0]),
             np.diag([1.0, 1 / 3, 1 / 3, 1 / 3])]
Vminus_raw = [E(0, 1), E(0, 2), E(0, 3), eta.copy()]


def gram(basis):
    return np.array([[G(a, b) for b in basis] for a in basis])


def orthonormalise(basis, sign):
    out = []
    for v in basis:
        w = v.copy()
        for o in out:
            w = w - sign * G(w, o) * o
        n = sign * G(w, w)
        assert n > tol, "wrong sign in block"
        out.append(w / np.sqrt(n))
    return out


Vp = orthonormalise(Vplus_raw, +1)
Vm = orthonormalise(Vminus_raw, -1)
basis = Vp + Vm
Gm = gram(basis)
print("E1  Gram matrix of the adapted basis (should be diag(+1 x6, -1 x4)):")
print(np.round(Gm, 12))
eig = np.linalg.eigvalsh(gram(Vplus_raw + Vminus_raw))
print("    signature of G_{-1/2}:", int(np.sum(eig > tol)), "positive,", int(np.sum(eig < -tol)), "negative")
E1 = np.allclose(Gm, np.diag([1] * 6 + [-1] * 4), atol=1e-12)
print("    E1 holds:", E1)

# coordinates of a symmetric matrix in the adapted basis: h = sum c_a e_a, c_a = eps_a G(h, e_a)
eps = np.array([1] * 6 + [-1] * 4, dtype=float)


def coords(h):
    return np.array([eps[a] * G(h, basis[a]) for a in range(10)])


# rotation generators on R^4 (fixing e_0): (J_k)_{ij} = -eps_{kij} on spatial indices
def rot_gen(k):
    J = np.zeros((4, 4))
    i, j = [(2, 3), (3, 1), (1, 2)][k]
    J[i, j] = -1.0
    J[j, i] = 1.0
    return J


def induced(J):
    # action of exp(tJ) on covariant 2-tensors: h -> L^{-T} h L^{-1}; derivative: -(J^T h + h J)
    M = np.zeros((10, 10))
    for a in range(10):
        h = basis[a]
        dh = -(J.T @ h + h @ J)
        M[:, a] = coords(dh)
    return M


Jv = [induced(rot_gen(k)) for k in range(3)]
blockdiag = all(np.allclose(M[:6, 6:], 0) and np.allclose(M[6:, :6], 0) for M in Jv)
Ganti = all(np.allclose(M.T @ np.diag(eps) + np.diag(eps) @ M, 0) for M in Jv)
comm_ok = np.allclose(Jv[0] @ Jv[1] - Jv[1] @ Jv[0], Jv[2])
print("\nE2  rotations block-diagonal in V_+ + V_-:", blockdiag, "; G-antisymmetric:", Ganti,
      "; [J1,J2] = J3:", comm_ok)
wp = np.sort(np.round(np.linalg.eigvals(Jv[2][:6, :6]).imag, 9))
wm = np.sort(np.round(np.linalg.eigvals(Jv[2][6:, 6:]).imag, 9))
print("    weights of J_z on V_+:", wp, " on V_-:", wm)
E2 = blockdiag and Ganti and comm_ok and np.allclose(wp, [-2, -1, 0, 0, 1, 2]) and np.allclose(wm, [-1, 0, 0, 1])
print("    E2 holds:", E2)

# ---------- Clifford algebra Cl(10) (Euclidean form suffices for the compact so(6)+so(4)) ----------
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


gam = []
for k in range(5):
    pre = [sz] * k
    post = [I2] * (4 - k)
    gam.append(kron_list(pre + [sx] + post))
    gam.append(kron_list(pre + [sy] + post))
Id32 = np.eye(32, dtype=complex)
cliff_ok = all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * Id32) for a in range(10) for b in range(10))
print("\nClifford relations (Euclidean, 32 x 32):", cliff_ok)
# the compact part of so(6,4) acts through Spin(6) x Spin(4); in the adapted orthonormal basis its elements are
# antisymmetric block-wise, and the half-spin modules restrict as from Spin(10).  (For the negative block one may use
# gamma'_a = i gamma_a; the bivectors of a single block are then unchanged up to an overall sign that cancels in X_ab
# gamma_a gamma_b with the index raised by G.)


def spin_rep(X):
    S = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b in range(10):
            S += 0.25 * X[a, b] * gam[a] @ gam[b]
    return S


Sj = [spin_rep(M) for M in Jv]
rep_ok = np.allclose(Sj[0] @ Sj[1] - Sj[1] @ Sj[0], Sj[2])
print("spin representation is a homomorphism ([S1,S2] = S3):", rep_ok)

Gamma = kron_list([sz] * 5)  # chirality = (-i)^5 gamma_1...gamma_10 for this choice
chk = (-1j) ** 5 * np.linalg.multi_dot(gam)
print("chirality equals (-i)^5 gamma_1..gamma_10:", np.allclose(chk, Gamma))
Gamma6 = (-1j) ** 3 * np.linalg.multi_dot(gam[:6])  # product of the six V_+ gammas
print("Gamma6^2 = 1:", np.allclose(Gamma6 @ Gamma6, Id32), "; commutes with rotations:",
      all(np.allclose(Gamma6 @ S - S @ Gamma6, 0) for S in Sj))


def eigspace(P, val):
    w, v = np.linalg.eigh(P)
    return v[:, np.abs(w - val) < 1e-8]


def analyse(Bas, name):
    # restrict the three generators to the subspace with orthonormal columns Bas
    R = [Bas.conj().T @ S @ Bas for S in Sj]
    leak = max(np.linalg.norm(S @ Bas - Bas @ r) for S, r in zip(Sj, R))
    Cas = -sum(r @ r for r in R)
    ev = np.sort(np.round(np.linalg.eigvalsh((Cas + Cas.conj().T) / 2), 8))
    vals, counts = np.unique(ev, return_counts=True)
    stack = np.vstack(R)
    sv = np.linalg.svd(stack, compute_uv=False)
    kern = int(np.sum(sv < 1e-9)) + max(0, Bas.shape[1] - len(sv))
    wz = np.sort(np.round(np.linalg.eigvals(R[2]).imag, 8))
    print(f"  {name}: dim {Bas.shape[1]}, invariance leak {leak:.1e}")
    print(f"    Casimir eigenvalues j(j+1) with multiplicities: {dict(zip(vals.tolist(), counts.tolist()))}")
    print(f"    weights of J_z: {wz.tolist()}")
    print(f"    dimension of the rotation-invariant subspace: {kern}")
    return dict(zip(vals.tolist(), counts.tolist())), kern, R


print("\nE3/E4  decomposition under the observer's rotations")
Splus = eigspace(Gamma, 1.0)
Sminus = eigspace(Gamma, -1.0)
cp, kp, _ = analyse(Splus, "S^+")
cm, km, _ = analyse(Sminus, "S^-")
E3 = (cp == {2.0: 6, 6.0: 10}) and (cm == {2.0: 6, 6.0: 10}) and kp == 0 and km == 0
print("  E3 holds:", E3)
# Pati-Salam blocks inside S^+: eigenspaces of Gamma6 restricted to S^+
G6p = Splus.conj().T @ Gamma6 @ Splus
w6, v6 = np.linalg.eigh((G6p + G6p.conj().T) / 2)
blocks = {}
for val in (1.0, -1.0):
    blocks[val] = Splus @ v6[:, np.abs(w6 - val) < 1e-8]
res4 = []
for val in (1.0, -1.0):
    c, k, R = analyse(blocks[val], f"S^+ block Gamma6 = {val:+.0f}")
    res4.append(c == {2.0: 3, 6.0: 5} and k == 0)
E4 = all(res4)
print("  E4 holds:", E4)

# which block is the right-handed carrier? Gamma4 = product of the V_- gammas splits Spin(4) chirality; the block on
# which su(2)_L (self-dual part of so(4) on V_-) acts trivially is (4bar,1,2) (convention-dependent naming).
# For E5 we only need one of the two blocks; both are checked.


def sym2_invariants(R):
    # basis of symmetric 8x8 complex matrices H with r H + H r^T = 0 for all three generators
    n = R[0].shape[0]
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    basisH = []
    for (i, j) in idx:
        H = np.zeros((n, n), dtype=complex)
        H[i, j] = 1
        H[j, i] = 1
        basisH.append(H)
    rows = []
    for r in R:
        cols = [(r @ H + H @ r.T).reshape(-1) for H in basisH]
        rows.append(np.array(cols).T)
    A = np.vstack(rows)
    u, s, vh = np.linalg.svd(A)
    null = vh[np.sum(s > 1e-9):].conj()
    inv = [sum(c * H for c, H in zip(vec, basisH)) for vec in null]
    return inv


print("\nE5  rotation-invariant symmetric bilinears (Majorana-type) on each block")
E5 = True
for val in (1.0, -1.0):
    Bas = blocks[val]
    R = [Bas.conj().T @ S @ Bas for S in Sj]
    inv = sym2_invariants(R)
    print(f"  block Gamma6 = {val:+.0f}: dimension of the invariant subspace of Sym^2(C^8) = {len(inv)}")
    if len(inv) != 2:
        E5 = False
        continue
    H1, H2 = inv
    print("    ranks of the two basis elements:", np.linalg.matrix_rank(H1, tol=1e-8), np.linalg.matrix_rank(H2, tol=1e-8))
    # ranks along the pencil a H1 + b H2: degenerate points are the generalised eigenvalues of (H1, -H2); multiple
    # roots are clustered and the rank is read from relative singular values.
    import scipy.linalg as sla
    tv = sla.eigvals(H1, -H2)
    finite = [t for t in tv if np.isfinite(t) and abs(t) < 1e8]
    n_inf = len(tv) - len(finite)
    clusters = []
    for t in finite:
        for c in clusters:
            if abs(t - np.mean(c)) < 1e-2 * max(1.0, abs(np.mean(c))):
                c.append(t)
                break
        else:
            clusters.append([t])

    def relrank(M):
        s = np.linalg.svd(M, compute_uv=False)
        return int(np.sum(s > 1e-4 * s[0])), s

    report = []
    ranks_found = []
    for c in clusters:
        t = np.mean(c)
        rk, s = relrank(H1 + t * H2)
        ranks_found.append(rk)
        report.append((np.round(t, 6), len(c), rk))
    if n_inf:
        rk, s = relrank(H2)
        ranks_found.append(rk)
        report.append(("inf", n_inf, rk))
    print("    degenerate points of the pencil (parameter, root multiplicity, rank there):", report)
    rng = np.random.default_rng(1)
    generic = [relrank(H1 + complex(*rng.normal(size=2)) * H2)[0] for _ in range(5)]
    print("    generic ranks:", generic)
    minrank = min(ranks_found + generic)
    print("    smallest rank on the invariant subspace:", minrank)
    if minrank <= 1:
        E5 = False
print("  E5 holds (dimension 2, no rank-one element):", E5)

print("\nSUMMARY: E1", E1, "| E2", E2, "| E3", E3, "| E4", E4, "| E5", E5)
