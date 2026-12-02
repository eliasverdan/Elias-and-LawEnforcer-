"""s1_stab.py - referee, items 1, 3, 4, 5, 7(i), 8 and parts of 9: stabilisers, channels, small checks. Own code (numpy).
X = (4b,1,2) (x hidden index). Real Lie algebra su(4)+su(2)_R(+hidden) acts on X; stabiliser = kernel of theta -> theta.X.
'PS image' = dimension of the projection of the stabiliser to su(4)+su(2)_R: the group that acts on the families.
Exact Standard Model on the families <=> PS image = 9 (su(3)+u(1)_Y; su(2)_L adds 3 trivially) and it contains Y.
EXPECTATIONS (before running):
 E1  Z2 cone, product vev nu: stabiliser 9, contains Y, B-L and T3R broken. Entangled rank-2 vev: 6, colour broken.
 E2  SU(2)' ONE doublet: rank-1 vev -> PS image 10 (extra U(1)); rank-2 lepton vev -> image contains no Y-direction
     with a B-L part (acts as T3R); so no vev gives exactly G_SM (report's claim).
 E3  MY OWN: SU(2)' with TWO doublet flavours (= SO(4)' with one factor left global), X^i_a = nu delta^i_a:
     PS image 9 with Y, SU(2)' completely broken. So 'SO(4)' is the smallest' is not right as worded.
 E4  SO(n)' vector, n = 2,3,4, X_a = nu delta_a1: PS image 9, hidden stabiliser so(n-1).
 E5  MY OWN: SU(2)' spin-3/2 (pseudo-real, quartic symmetric invariant), generic w: PS image 9, hidden 0;
     but b' = 22/3 - 40/3 = -6 < 0 (computed in s2), so it is not free.
 E6  Dimension-five mass matrix on the product vev: rank 1 (c10), zero (c6).
 E7  SM-invariant bilinears of Qc = (4b,1,2): exactly one in Sym^2 (nu nu), none in Lambda^2.
 E8  R3 channel table = report's; bidoublet beats sextet iff g4^2 >= (3/5) gR^2 (Lead B).
 E9  Alignment energy sum_a Tr(T_a S T_a^T S^dag) of an antisymmetric unitary S (6 x 6) under so(6): constant.
"""
import numpy as np
from fractions import Fraction as Fr
from ref_lib import su4_C2, su2_C2

rng = np.random.default_rng(7)


def su_gens(n):
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 1; g.append(1j * a / 2)
            a = np.zeros((n, n), complex); a[i, j] = -1j; a[j, i] = 1j; g.append(1j * a / 2)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        for i in range(k):
            a[i, i] = 1
        a[k, k] = -k
        g.append(1j * a / np.sqrt(2 * k * (k + 1)))
    return g


def so_gens(n):
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = 1; a[j, i] = -1; g.append(a)
    return g


def spin_gens(two_j):
    d = two_j + 1
    m = np.array([two_j / 2 - k for k in range(d)])
    jp = np.zeros((d, d), complex)
    for k in range(1, d):
        jv = two_j / 2
        jp[k - 1, k] = np.sqrt(jv * (jv + 1) - m[k] * (m[k] + 1))
    jx = (jp + jp.conj().T) / 2
    jy = (jp - jp.conj().T) / (2j)
    jz = np.diag(m).astype(complex)
    return [1j * jx, 1j * jy, 1j * jz]


G4 = su_gens(4)          # on the 4; on the 4b: conj
G2 = su_gens(2)
BL4b = np.diag([-1 / 3, -1 / 3, -1 / 3, 1.0])          # B-L on the 4b (lepton = index 3, B-L = +1)
T3R = np.diag([0.5, -0.5])


def analyse(label, X, hidden):
    """X has shape (4, 2, k...) ; hidden = list of anti-Hermitian matrices acting on axis 2 (may be empty)"""
    cols = []
    for g in G4:
        cols.append(np.tensordot(g.conj(), X, axes=(1, 0)))
    for g in G2:
        cols.append(np.moveaxis(np.tensordot(g, X, axes=(1, 1)), 0, 1))
    for g in hidden:
        cols.append(np.moveaxis(np.tensordot(g, X, axes=(1, 2)), 0, 2))
    M = np.array([np.concatenate([c.real.ravel(), c.imag.ravel()]) for c in cols]).T
    u, s, vt = np.linalg.svd(M)
    rank = int((s > 1e-9).sum())
    null = vt[rank:]
    nps = 18
    img = np.linalg.matrix_rank(null[:, :nps], tol=1e-9) if len(null) else 0
    hid_only = len(null) - img
    # is Y (and B-L, T3R separately) in the PS image?
    def vec_of(d4, d2):
        v = np.zeros(nps)
        for a, g in enumerate(G4):
            v[a] = np.real(np.trace((1j * d4).conj() .conj().T @ g.conj()) ) if False else 0
        return v
    def in_image(gen4b, gen2):
        # coordinates of the element acting as i*gen4b on the 4b index and i*gen2 on the doublet
        v = np.zeros(nps)
        for a, g in enumerate(G4):
            v[a] = -2 * np.real(np.trace(g.conj() @ (1j * gen4b)))
        for a, g in enumerate(G2):
            v[15 + a] = -2 * np.real(np.trace(g @ (1j * gen2)))
        # check reconstruction
        rec4 = sum(v[a] * G4[a].conj() for a in range(15))
        assert np.allclose(rec4, 1j * gen4b), 'reconstruction'
        if len(null) == 0:
            return False
        A = null[:, :nps].T
        res = np.linalg.lstsq(A, v, rcond=None)
        return bool(np.linalg.norm(A @ res[0] - v) < 1e-8)
    Y = in_image(BL4b / 2, T3R)
    BL = in_image(BL4b, 0 * T3R)
    T3 = in_image(0 * BL4b, T3R)
    # colour su(3) unbroken?
    col = all(np.linalg.norm(np.tensordot(g.conj(), X, axes=(1, 0))) < 1e-9 for g in G4
              if abs(g[3]).sum() + abs(g[:, 3]).sum() < 1e-12)
    print(' %-62s stab %2d | PS image %2d | hidden-only %d | Y %s, B-L %s, T3R %s | colour %s' % (
        label, len(null), img, hid_only, Y, BL, T3, 'ok' if col else 'BROKEN'))


def vev(k, entries):
    X = np.zeros((4, 2, k), complex) if k else np.zeros((4, 2), complex)
    for (a, i, h), v in entries.items():
        if k:
            X[a, i, h] = v
        else:
            X[a, i] = v
    return X


print('E1  Z2 cone (no hidden group)')
analyse('product vev nu (lepton, T3R = -1/2)', vev(0, {(3, 1, 0): 1}), [])
analyse('entangled rank-2: lepton x down + quark x up', vev(0, {(3, 1, 0): 1, (0, 0, 0): 1}), [])
print("E2  SU(2)' one doublet")
H2 = su_gens(2)
analyse('rank 1: nu x e1', vev(2, {(3, 1, 0): 1}), H2)
analyse('rank 2, leptons: nu x e1 + e x e2', vev(2, {(3, 1, 0): 1, (3, 0, 1): 1}), H2)
analyse('rank 2, leptons unequal: nu x e1 + 0.6 e x e2', vev(2, {(3, 1, 0): 1, (3, 0, 1): 0.6}), H2)
analyse('rank 2: nu x e1 + quark x e2', vev(2, {(3, 1, 0): 1, (0, 1, 1): 1}), H2)
print("E3  SU(2)' two doublet flavours (flavour index = extra axis, not gauged)")
X = np.zeros((4, 2, 2, 2), complex); X[3, 1, 0, 0] = 1; X[3, 1, 1, 1] = 1
analyse('X^i_a = nu delta^i_a', X, H2)
X = np.zeros((4, 2, 2, 2), complex); X[3, 1, 0, 0] = 1; X[3, 1, 1, 1] = 0.7
analyse('X^i_a = nu diag(1, 0.7)', X, H2)
print("E4  SO(n)' vector")
for n in (2, 3, 4):
    analyse('n = %d: X_a = nu delta_a1' % n, vev(n, {(3, 1, 0): 1}), so_gens(n))
print("E5  SU(2)' spin 3/2")
J = spin_gens(3)
w = rng.normal(size=4) + 1j * rng.normal(size=4)
X = np.zeros((4, 2, 4), complex); X[3, 1, :] = w
analyse('nu x generic w', X, J)
X = np.zeros((4, 2, 4), complex); X[3, 1, 0] = 1; X[3, 1, 3] = 1
analyse('nu x (x^3 + y^3)', X, J)
X = np.zeros((4, 2, 4), complex); X[3, 1, 0] = 1
analyse('nu x highest weight', X, J)

print('E6  dimension-five operator on the product vev (8 x 8 Majorana matrix of psi = (4b,1,2))')
x = np.zeros((4, 2), complex); x[3, 1] = 1
xs = x.conj().ravel()
M10 = np.outer(xs, xs)
eps = np.array([[0, 1], [-1, 0]])
A = np.einsum('ak,bl,kl->ab', x.conj(), x.conj(), eps)        # antisymmetric colour tensor of X^dag X^dag
M6 = np.einsum('ab,ij->aibj', A, eps).reshape(8, 8)
print('   rank of c10 term:', np.linalg.matrix_rank(M10), '  norm of c6 term:', np.linalg.norm(M6),
      '  massive state = nu^c:', bool(abs(M10[7, 7]) > 0 and abs(M10).sum() == abs(M10[7, 7])))
xe = np.zeros((4, 2), complex); xe[3, 1] = 1; xe[0, 0] = 1
print('   on the entangled vev: rank c10 =', np.linalg.matrix_rank(np.outer(xe.conj().ravel(), xe.conj().ravel())),
      ' rank c6 =', np.linalg.matrix_rank(np.einsum('ab,ij->aibj', np.einsum('ak,bl,kl->ab', xe.conj(), xe.conj(), eps), eps).reshape(8, 8)))

print('E7  SM-invariant bilinears of Qc = (4b,1,2)')
gens = []
for g in G4:
    if abs(g[3]).sum() + abs(g[:, 3]).sum() < 1e-12:
        gens.append(np.kron(g.conj(), np.eye(2)))
gens.append(np.kron(1j * BL4b / 2, np.eye(2)) + np.kron(np.eye(4), 1j * T3R))
ops = [np.kron(g, np.eye(8)) + np.kron(np.eye(8), g) for g in gens]
S = np.zeros((64, 64));
for i in range(8):
    for j in range(8):
        S[i * 8 + j, j * 8 + i] = 1
for name, proj in (('Sym^2', (np.eye(64) + S) / 2), ('Lambda^2', (np.eye(64) - S) / 2)):
    M = np.vstack([o @ proj for o in ops] + [np.eye(64) - proj])
    s = np.linalg.svd(M, compute_uv=False)
    print('   %-9s SM-invariant vectors: %d' % (name, int((s < 1e-9).sum())))

print('E8  R3 channels: Delta C2 = C2(r1) + C2(r2) - C2(composite), positive = attractive (coefficient of g^2/2 ...)')
C4 = {'1': Fr(0), '4': su4_C2(1, 0, 0), '6': su4_C2(0, 1, 0), '10': su4_C2(2, 0, 0), '15': su4_C2(1, 0, 1)}
for nmx, c4, d1, d2, dc in (('Q Qc -> (1,2,2)', '1', (2, 1), (1, 2), (2, 2)), ('Qc Qc -> (6,1,1)', '6', (1, 2), (1, 2), (1, 1)),
                           ('Qc Qc -> (6,1,3)', '6', (1, 2), (1, 2), (1, 3)), ('Qc Qc -> (10b,1,1)', '10', (1, 2), (1, 2), (1, 1)),
                           ('Qc Qc -> (10b,1,3)', '10', (1, 2), (1, 2), (1, 3)), ('Q Qc -> (15,2,2)', '15', (2, 1), (1, 2), (2, 2))):
    s4 = 2 * C4['4'] - C4[c4]
    sL = su2_C2(d1[0]) + su2_C2(d2[0]) - su2_C2(dc[0])
    sR = su2_C2(d1[1]) + su2_C2(d2[1]) - su2_C2(dc[1])
    print('   %-20s SU(4) %5s  SU(2)_L %5s  SU(2)_R %5s   equal couplings: %s' % (nmx, s4, sL, sR, s4 + sL + sR))
print('   bidoublet 15/4 g4^2 against sextet 5/4 g4^2 + 3/2 gR^2: equal at gR^2/g4^2 =', (Fr(15, 4) - Fr(5, 4)) / Fr(3, 2),
      ' i.e. bidoublet iff g4^2 >= (3/5) gR^2')
b4, b2 = Fr(32, 3), Fr(10, 3)
print('   N = 3, no scalars: b =', b4, b2, ' exponent coefficient 2 pi (1/b2 - 1/b4) =', float(2 * np.pi * (1 / b2 - 1 / b4)),
      ' SU(2) first iff alpha2/alpha4 >', b4 / b2)
for inv in (10, 20, 25, 30, 40):
    print('     alpha_U = 1/%d: Lambda4/Lambda2 = %.2e' % (inv, np.exp(2 * np.pi * inv * float(1 / b2 - 1 / b4))))

print('E9  alignment of an antisymmetric condensate of (6,1,1;2): F = -sum_a Tr(T_a S T_a^T S^dag), T_a in so(6)')
T6 = so_gens(6)
Jm = np.kron(np.eye(3), np.array([[0, 1], [-1, 0]]))
vals = []
for trial in range(6):
    Z = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    U, _ = np.linalg.qr(Z)
    S_ = Jm if trial == 0 else U @ Jm @ U.T
    F = -sum(np.trace(t @ S_ @ t.T @ S_.conj().T) for t in T6).real
    cols = [t @ S_ + S_ @ t.T for t in T6]
    st = 15 - np.linalg.matrix_rank(np.array([np.concatenate([c.real.ravel(), c.imag.ravel()]) for c in cols]).T, tol=1e-9)
    vals.append((round(F, 9), st))
print('   (F, stabiliser dimension in so(6)) at J and five random points:', vals)

print('E10 Appelquist-Shrock channel compared by the Pati-Salam tie-break (my computation):')
print('   (5;4,2,1) x (5b;4b,1,2) -> (1;1,2,2): ETC Delta C2 = 24/5, PS', 2 * C4['4'], 'g4^2')
print('   (5;1,1,1) x (5b;4b,1,2) -> (1;4b,1,2): ETC Delta C2 = 24/5, PS 0  (singlet x r -> r)')
