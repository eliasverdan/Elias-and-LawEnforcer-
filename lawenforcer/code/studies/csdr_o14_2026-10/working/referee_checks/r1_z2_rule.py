"""Referee check r1: how N's Z2 acts on CSDR scalars (Addendum 1's rule).

Independent of the note's modules. Three checks:
  A. Clifford lift of the antipodal element: omega = Gamma_(6) Gamma_(4) in Cl(10).
     Is it central in spin(6)+spin(4)?  How does Ad(omega) act on V (vectors) and on the coset generators (T)?
  B. Geometry: the isotropy group of p in N = (S^5 x S^3)/Z2 inside SO(6) x SO(4), acting on T_p N
     (computed from the embedding N -> Sym^2(R^10), u -> u u^T). Is any element -1 on T?
  C. Wang descent on S^3 = (SU(2) x SU(2))/SU(2)_diag with an explicit global section:
     pull back the S-invariant connection by the antipodal map and test descent with a constant twist tau.
  D. Consequences for M1 (tau = J) and M2 (tau = diag(i 1_4, -i 1_36)): which scalars are tau-even.
"""
import itertools
import numpy as np

rng = np.random.default_rng(7)
out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


# ------------------------------------------------------------------ A. Clifford
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron_all(ms):
    M = np.array([[1.0 + 0j]])
    for m in ms:
        M = np.kron(M, m)
    return M


G = []
for k in range(5):
    for P in (X, Y):
        G.append(kron_all([Z] * k + [P] + [I2] * (4 - k)))
anti = max(np.abs(G[i] @ G[j] + G[j] @ G[i] - 2 * (i == j) * np.eye(32)).max() for i in range(10) for j in range(10))
say(f'A. Cl(10): max |{{G_i,G_j}} - 2 delta_ij| = {anti:.1e}')
Sig = {(i, j): 0.25 * (G[i] @ G[j] - G[j] @ G[i]) for i in range(10) for j in range(10) if i < j}
omega = kron_all([np.eye(2)] * 5).astype(complex)
for i in range(10):
    omega = omega @ G[i]          # Gamma_(6) Gamma_(4) = G0...G5 G6...G9
oinv = np.linalg.inv(omega)
blk6, blk4 = range(6), range(6, 10)
same = [(i, j) for (i, j) in Sig if (i in blk6 and j in blk6) or (i in blk4 and j in blk4)]
mixed = [(i, j) for (i, j) in Sig if (i, j) not in same]
c_same = max(np.abs(omega @ Sig[k] - Sig[k] @ omega).max() for k in same)
c_mix = max(np.abs(omega @ Sig[k] + Sig[k] @ omega).max() for k in mixed)
say(f'   omega commutes with all 21 generators of spin(6)+spin(4): max |[omega, S_ij]| = {c_same:.1e}')
say(f'   (it anticommutes with the 24 mixed bivectors, which are not in s: max |{{omega,S}}| = {c_mix:.1e})')
vec = max(np.abs(omega @ G[i] @ oinv + G[i]).max() for i in range(10))
say(f'   Ad(omega) on the vector rep V = R^10: -1 (max |omega G_i omega^-1 + G_i| = {vec:.1e})  -> omega lifts the antipodal map')
# base point x0 = e5 (block 6), y0 = e9 (block 4); coset generators S_{a5}, S_{alpha 9}
m_gens = [Sig[(a, 5)] for a in range(5)] + [Sig[(al, 9)] for al in range(6, 9)]
r_gens = [Sig[(i, j)] for i in range(5) for j in range(i + 1, 5)] + [Sig[(i, j)] for i in range(6, 9) for j in range(i + 1, 9)]
on_T_plus = max(np.abs(omega @ P @ oinv - P).max() for P in m_gens)
on_T_minus = max(np.abs(omega @ P @ oinv + P).max() for P in m_gens)
say(f'   Ad(omega) on the 8 coset generators (T = (5,1)+(1,3)): max |Ad P - P| = {on_T_plus:.1e}, max |Ad P + P| = {on_T_minus:.2f}')
say('   => the lift of the antipodal element acts as +1 on T (it is central in S), not as -1.')

# ------------------------------------------------------------------ B. geometry of N
say('')
say('B. Isotropy of p = [(x0, y0)] in N inside SO(6) x SO(4), acting on T_p N (embedding u -> u u^T)')


def rand_O(n, det):
    Q, R = np.linalg.qr(rng.standard_normal((n, n)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.sign(np.linalg.det(Q)) != det:
        Q[:, 0] *= -1
    return Q


x0 = np.zeros(10); x0[5] = 1.0
y0 = np.zeros(10); y0[9] = 1.0
u0 = (x0 + y0) / np.sqrt(2)
P0 = np.outer(u0, u0)
basis_du = [np.eye(10)[a] for a in range(5)] + [np.eye(10)[al] for al in range(6, 9)]
Tb = [np.outer(u0, d) + np.outer(d, u0) for d in basis_du]
Tmat = np.array([t.ravel() for t in Tb]).T


def iso_action(g):
    cols = []
    for t in Tb:
        c, res, *_ = np.linalg.lstsq(Tmat, (g @ t @ g.T).ravel(), rcond=None)
        assert np.linalg.norm(Tmat @ c - (g @ t @ g.T).ravel()) < 1e-10
        cols.append(c)
    return np.array(cols).T


dets = set()
minus_one_found = False
for trial in range(400):
    eps = 1 if trial % 2 == 0 else -1
    h6 = rand_O(5, 1 if eps == 1 else -1)
    h4 = rand_O(3, 1 if eps == 1 else -1)
    g6 = np.zeros((6, 6)); g6[:5, :5] = h6; g6[5, 5] = eps
    g4 = np.zeros((4, 4)); g4[:3, :3] = h4; g4[3, 3] = eps
    g = np.zeros((10, 10)); g[:6, :6] = g6; g[6:, 6:] = g4
    assert abs(np.linalg.det(g6) - 1) < 1e-10 and abs(np.linalg.det(g4) - 1) < 1e-10
    assert np.allclose(g @ P0 @ g.T, P0)          # g fixes the point of N
    A = iso_action(g)
    d5, d3 = np.linalg.det(A[:5, :5]), np.linalg.det(A[5:, 5:])
    dets.add((eps, int(round(d5)), int(round(d3))))
    if np.allclose(A, -np.eye(8)):
        minus_one_found = True
say(f'   400 random isotropy elements (both components): (component, det on T5, det on T3) = {sorted(dets)}')
say(f'   any element acting as -1 on T: {minus_one_found}')
gc = -np.eye(10)
say(f'   the antipodal element (-1_6, -1_4) acts on T_p N as the identity: {np.allclose(iso_action(gc), np.eye(8))}')
say('   => every isotropy element acts through SO(5) x SO(3) on T; -1_5 (det -1) never occurs.')

# ------------------------------------------------------------------ C. Wang descent on S^3
say('')
say('C. Explicit descent on S^3 = (SU(2)_L x SU(2)_R)/SU(2)_diag, global section s(u) = (u, 1)')
tau_su2 = [-0.5j * s for s in (X, Y, Z)]


def su2_rand():
    q = rng.standard_normal(4); q /= np.linalg.norm(q)
    return np.array([[q[0] + 1j * q[3], q[2] + 1j * q[1]], [-q[2] + 1j * q[1], q[0] - 1j * q[3]]])


def tangent(u):
    c = rng.standard_normal(3)
    return u @ sum(ci * t for ci, t in zip(c, tau_su2))       # v = u * X, X in su(2)


def coords_su2(Xm):
    return np.array([np.real(np.trace(Xm @ t.conj().T)) / 0.5 for t in tau_su2])


# M1-type data: G = sp(32) on C^2 x C^16; rho(X) = X (x) 1; phi(X) = X (x) Sigma, Sigma real symmetric 16x16
def J16():
    return np.block([[np.zeros((8, 8)), -np.eye(8)], [np.eye(8), np.zeros((8, 8))]])


J = J16()
S_rand = rng.standard_normal((16, 16)); S_rand = (S_rand + S_rand.T) / 2
S_even = (S_rand + J @ S_rand @ J.T) / 2          # commutes with J: the u(8) currents
S_odd = (S_rand - J @ S_rand @ J.T) / 2           # anticommutes with J: the Majorana carrier


def A_conn(u, v, Sigma):
    Yv = np.linalg.inv(u) @ v                       # s^{-1} ds = (u^-1 v, 0) = 1/2 (Y,Y) + 1/2 (Y,-Y)
    return 0.5 * np.kron(Yv, np.eye(16)) + 0.5 * np.kron(Yv, Sigma)


pull = 0.0
for _ in range(50):
    u = su2_rand(); v = tangent(u)
    pull = max(pull, np.abs(A_conn(-u, -v, S_rand) - A_conn(u, v, S_rand)).max())
say(f'   pull-back by the antipodal map u -> -u: max |(sigma^*A)_u(v) - A_u(v)| = {pull:.1e}  (sigma^*A = A)')
tau = np.kron(np.eye(2), J)                         # the twist rho(z~) = J (i on C^8)
for name, S in (('currents (J-even part)', S_even), ('carrier (J-odd part)', S_odd)):
    res = 0.0
    for _ in range(50):
        u = su2_rand(); v = tangent(u)
        res = max(res, np.abs(A_conn(-u, -v, S) - tau @ A_conn(u, v, S) @ np.linalg.inv(tau)).max())
    say(f'   descent with constant twist tau = 1 (x) J, Sigma = {name}: max |sigma^*A - tau A tau^-1| = {res:.2e}')
say('   => the field descends to N iff tau commutes with phi: the scalars on N are the Ad(tau)-EVEN part (Wang).')

# ------------------------------------------------------------------ D. consequences
say('')
say('D. Even/odd split of the note\'s scalar spaces under its twists')
sym = []
for i in range(16):
    for j in range(i, 16):
        S = np.zeros((16, 16)); S[i, j] = S[j, i] = 1.0
        sym.append(S)
E = np.array([((S + J @ S @ J.T) / 2).ravel() for S in sym])
O = np.array([((S - J @ S @ J.T) / 2).ravel() for S in sym])
say(f'   M1 (Sym^2 R^16, 136): Ad(J)-even rank {np.linalg.matrix_rank(E)} (u(8) currents), Ad(J)-odd rank {np.linalg.matrix_rank(O)} (carrier)')
# M2: B in Hom(C^12, C^4) off-diagonal block, Y in the 36 x 36 block; tau = diag(i 1_4, -i 1_36)
t2 = np.diag(np.concatenate([1j * np.ones(4), -1j * np.ones(36)]))
Bm = np.zeros((40, 40), complex); Bm[:4, 4:] = rng.standard_normal((4, 36)); Bm[4:, :4] = -Bm[:4, 4:].conj().T
Ym = np.zeros((40, 40), complex); Yh = rng.standard_normal((36, 36)) + 1j * rng.standard_normal((36, 36)); Ym[4:, 4:] = Yh - Yh.conj().T
say(f'   M2: Ad(tau) B = -B: {np.allclose(t2 @ Bm @ t2.conj().T, -Bm)}; Ad(tau) Y = +Y: {np.allclose(t2 @ Ym @ t2.conj().T, Ym)}')
say('   => with the correct (even) rule the family twist removes the CARRIER and keeps the currents (incl. (1,1,3)),')
say('      the opposite of Addendum 1: M1-Z2 and M2-Z2 are NO-CARRIER on N, not AGAINST.')
# consistency: tau^2 = rho(z~^2) = rho(-1 in Spin(5)); M1/M2 have no S^5 sector, so rho(-1 in Spin(5)) = 1
say(f'   tau^2 for M1\'s twist: tau^2 = -1: {np.allclose(tau @ tau, -np.eye(32))}; M1 as built needs tau^2 = rho(-1 in Spin(5)) = 1.')
say('   Commutant of PS on R^16 = C^8 is {a + bJ}; with tau^2 = 1 this forces tau = +-1 -> every scalar even -> M1 on N = M1 on S5 x S3.')

open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
