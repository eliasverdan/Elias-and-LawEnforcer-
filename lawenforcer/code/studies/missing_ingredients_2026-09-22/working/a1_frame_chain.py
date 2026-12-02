"""A1 check: how the spacetime frame chain SO(1,3) > SO(3)_n > SO(2)_u sits inside
so(6,4) acting on V = Sym^2(R^{1,3}) with the DeWitt form at lambda = -1/2, and how it
relates to PS = so(6)+so(4), U(3)xU(2) = stab(J_u), SM = s(u(3)+u(2)).
Self-contained (numpy only). Scratchpad script; touches nothing in the repo."""
import itertools, numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=160)
lam = -0.5
eta = np.diag([1., -1, -1, -1])

def G(h, k):
    return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)

def E(a, b):
    m = np.zeros((4, 4)); m[a, b] += 1; m[b, a] += 1
    return m / 2

s2 = np.sqrt(2)
# adapted G-orthonormal basis: V+ (6) then V- (4)
Bp = [
    (E(1, 1) - E(2, 2)) / 1 * (1 / s2) * 1,   # h11-h22 (hel 2 wrt z)
    2 * E(1, 2) / s2,                          # h12      (hel 2)
    2 * E(1, 3) / s2,                          # h13      (hel 1)
    2 * E(2, 3) / s2,                          # h23      (hel 1)
    np.diag([0, 1., 1, -2]) / np.sqrt(6),      # axial shear (hel 0)
    np.diag([1., 1 / 3, 1 / 3, 1 / 3]) * np.sqrt(3) / 2,  # lapse-like (hel 0)
]
Bm = [
    2 * E(0, 1) / s2, 2 * E(0, 2) / s2,        # transverse shifts (hel 1)
    2 * E(0, 3) / s2,                          # longitudinal shift (hel 0)
    eta / 2,                                   # conformal (hel 0)
]
B = Bp + Bm
names = ['h11-h22', 'h12', 'h13', 'h23', 'axial', 'lapse', 'sh_x', 'sh_y', 'sh_z', 'conf']
Gm = np.array([[G(a, b) for b in B] for a in B])
print('Gram (should be diag(+1x6,-1x4)):', np.round(np.diag(Gm), 12), ' offdiag max', np.abs(Gm - np.diag(np.diag(Gm))).max())
Gd = np.diag(np.diag(Gm))

def op_matrix(f):
    """matrix of linear map f on V in basis B (G-orthonormal)."""
    M = np.zeros((10, 10))
    for j, bj in enumerate(B):
        fb = f(bj)
        for i, bi in enumerate(B):
            M[i, j] = G(bi, fb) / Gm[i, i]
    return M

def lor(X):
    return op_matrix(lambda h: -(X.T @ h + h @ X))

def rot(i, j):
    X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; return X

def boost(i):
    X = np.zeros((4, 4)); X[0, i] = 1; X[i, 0] = 1; return X

Lx, Ly, Lz = lor(rot(2, 3)), lor(rot(3, 1)), lor(rot(1, 2))
Kx, Ky, Kz = lor(boost(1)), lor(boost(2)), lor(boost(3))
Lor = [Lx, Ly, Lz, Kx, Ky, Kz]
for M in Lor:
    assert np.abs(M.T @ Gd + Gd @ M).max() < 1e-12  # in so(V,G)
R = np.diag([1.] * 6 + [-1.] * 4)

# basis of so(V,G): X = Gd^{-1} A, A antisymmetric
def so_basis():
    out = []
    for i in range(10):
        for j in range(i + 1, 10):
            A = np.zeros((10, 10)); A[i, j] = 1; A[j, i] = -1
            out.append(np.linalg.solve(Gd, A))
    return out
SO = so_basis()

def null_combos(basis, conds):
    """subspace of span(basis) satisfying linear conditions conds(X)->array == 0."""
    cols = [np.concatenate([np.ravel(c) for c in conds(X)]) for X in basis]
    A = np.array(cols).T
    u, s, vt = np.linalg.svd(A)
    rank = (s > 1e-9).sum()
    ker = vt[rank:]
    return [sum(c * X for c, X in zip(v, basis)) for v in ker]

def comm(a, b):
    return a @ b - b @ a

PS = null_combos(SO, lambda X: [comm(X, R)])
print('dim ps =', len(PS))
print('rotations in ps:', [np.abs(comm(L, R)).max() < 1e-12 for L in (Lx, Ly, Lz)],
      ' boosts in ps:', [np.abs(comm(K, R)).max() < 1e-12 for K in (Kx, Ky, Kz)])

# SO(3) content: Casimir on V+ and V-
C2 = -(Lx @ Lx + Ly @ Ly + Lz @ Lz)
print('SO(3) Casimir eigenvalues j(j+1) on V+:', np.round(np.sort(np.linalg.eigvals(C2[:6, :6]).real), 6))
print('SO(3) Casimir eigenvalues j(j+1) on V-:', np.round(np.sort(np.linalg.eigvals(C2[6:, 6:]).real), 6))

print('commutant of so(3)_n in so(6,4): dim', len(null_combos(SO, lambda X: [comm(X, L) for L in (Lx, Ly, Lz)])))
print('commutant of so(3)_n in ps     : dim', len(null_combos(PS, lambda X: [comm(X, L) for L in (Lx, Ly, Lz)])))
print('commutant of so(1,3) in so(6,4): dim', len(null_combos(SO, lambda X: [comm(X, L) for L in Lor])))
print('commutant of L_z in ps         : dim', len(null_combos(PS, lambda X: [comm(X, Lz)])))
print('helicities of L_z (eigvals/i):', np.round(np.sort(np.linalg.eigvals(Lz).imag), 6))

# framed complex structures J_u (u = z): polar part of L_z on nonzero-helicity planes, 90deg rotation with sign on zero planes
def Jframe(sp, sm):
    J = np.zeros((10, 10))
    # polar part on the nonzero planes of each block
    for blk in (slice(0, 6), slice(6, 10)):
        M = Lz[blk, blk]
        w, v = np.linalg.eig(-M @ M)
        # -M^2 is PSD on the block (M antisymmetric in orthonormal basis)
        P = np.zeros_like(M)
        for k in range(len(w)):
            if abs(w[k]) > 1e-9:
                vk = np.real(v[:, k]); P += np.outer(vk, vk) / (np.sqrt(abs(w[k])) * (vk @ vk))
        J[blk, blk] = M @ P
    # zero planes: (axial=4, lapse=5) and (sh_z=8, conf=9)
    J[5, 4], J[4, 5] = sp, -sp
    J[9, 8], J[8, 9] = sm, -sm
    return J

def tr_C(X, J):
    """complex trace of X (commuting with J) on (V,J): (tr X - i tr JX)/2; return complex."""
    return 0.5 * (np.trace(X) - 1j * np.trace(J @ X))

results = {}
for sp, sm in itertools.product((1, -1), (1, -1)):
    J = Jframe(sp, sm)
    ok = (np.abs(J @ J + np.eye(10)).max() < 1e-10, np.abs(J.T @ Gd @ J - Gd).max() < 1e-10,
          np.abs(comm(J, R)).max() < 1e-12, np.abs(comm(J, Lz)).max() < 1e-12)
    U32 = null_combos(PS, lambda X: [comm(X, J)])
    SM = null_combos(U32, lambda X: [np.array([np.trace(J @ X)])])  # complex-traceless (tr X = 0 automatically)
    trL = tr_C(Lz, J)
    trJ = tr_C(J, J)
    so3_in_U = null_combos([Lx, Ly, Lz], lambda X: [comm(X, J)])
    so3_in_SM = null_combos(so3_in_U, lambda X: [np.array([np.trace(J @ X)])]) if so3_in_U else []
    print(f'J signs ({sp:+d},{sm:+d}): J^2=-1,G-compat,[J,R]=0,[J,Lz]=0 -> {ok}; dim stab_ps(J)={len(U32)}, dim SM=s(u3+u2)={len(SM)};'
          f' tr_C(L_z)={trL:.4f}, tr_C(J)={trJ:.4f}, ratio={trL/trJ:.4f}; dim so3_n cap u(3)+u(2)={len(so3_in_U)}, cap SM={len(so3_in_SM)}')
    results[(sp, sm)] = (J, U32, SM)

J, U32, SM = results[(1, 1)]

def stab_dims(v, label):
    St = null_combos(PS, lambda X: [X @ v])
    StU = null_combos(U32, lambda X: [X @ v])
    StSM = null_combos(SM, lambda X: [X @ v])
    print(f'{label:52s}: dim stab in ps={len(St):2d}, in u(3)+u(2)={len(StU):2d}, in SM={len(StSM):2d}')

e = np.eye(10)
print('\n--- congruence dictionary directions (JN3): which internal symmetry survives, frame axis u = z ---')
stab_dims(e[5] / np.sqrt(3) - e[9], 'FRW expansion (lapse/sqrt3 - conformal)')
stab_dims(e[9], 'conformal mode alone')
stab_dims(e[5], 'lapse-like alone')
stab_dims(e[8], 'acceleration along axis (longitudinal shift)')
stab_dims(e[6], 'acceleration transverse to axis (sh_x)')
stab_dims(e[4], 'axisymmetric shear about axis (axial)')
stab_dims(e[0], 'transverse shear h11-h22 (helicity 2)')
stab_dims(e[4] + e[9] + 0.3 * e[5], 'Bianchi-I-like: axial shear + expansion')
stab_dims(np.zeros(10), 'S = 0 (Killing congruence)')

# Lorentz-invariant and SO(3)-invariant tensors in Lambda^k V (possible condensate directions)
def wedge_rep(M, k):
    idx = list(itertools.combinations(range(10), k)); pos = {t: i for i, t in enumerate(idx)}
    D = np.zeros((len(idx), len(idx)))
    for c, t in enumerate(idx):
        for slot in range(k):
            a = t[slot]
            for b in range(10):
                if abs(M[b, a]) < 1e-14: continue
                new = list(t); new[slot] = b
                if len(set(new)) < k: continue
                perm = np.argsort(new); sign = np.linalg.det(np.eye(k)[perm])
                D[pos[tuple(sorted(new))], c] += M[b, a] * round(sign)
    return D

print('\n--- invariant k-forms on V (condensate directions compatible with the symmetry) ---')
for k in (1, 2, 3, 4, 5):
    for label, gens in (('so(1,3)', Lor), ('so(3)_n', [Lx, Ly, Lz]), ('so(2)_u', [Lz])):
        Ds = [wedge_rep(M, k) for M in gens]
        A = np.vstack(Ds)
        s = np.linalg.svd(A, compute_uv=False)
        n0 = A.shape[1] - (s > 1e-9).sum()
        print(f'  Lambda^{k} V: dim of {label}-invariants = {n0}')
