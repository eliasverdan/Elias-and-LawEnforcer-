"""jor_setup.py -- shared finite-space construction for Test JOR (31 Oct 2026).

Two independent realisations of the record's one-family finite space are provided:

 (E) the explicit basis of RS sec. finitegeom (restatement.tex l.1142-1158): H_F = C^16 (+) C^16 (particles, antiparticles),
     each C^4 (colour, index 3 = lepton) (x) C^4 (weak slots L1, L2, R1, R2);
     pi(xL, xR, y) = diag(1_4 (x) diag(xL, xR), y (x) 1_4) extended complex-linearly to M2(C)+M2(C)+M4(C);
     J = swap particles/antiparticles o complex conjugation; gamma_F = +1 on particle-L and antiparticle-R slots;
     D_E(phi, H) = [[A, M], [M^dag, conj A]], A = 1_4 (x) [[0, phi], [phi^dag, 0]], M = T H T^T.
 (C) the record's Clifford module, copied from indefinite_trace_lemma_2026-10-28/working/referee_checks/
     rc1_independent_construction.py (R1-R2): Jordan-Wigner Cl(6,4) generators conjugated by a random unitary,
     J = C o conj solved from C conj(G_a) = G_a C, chi_+ = i G1..G6, chi_- = G7..G10, sectors, PS generators.

Jordan action (BF 1910.11888 eqs. (15)-(17): Hermitian algebra elements act on psi by anticommutation, i.e. by the
symmetrised left + right action):   Lj(a) = (pi(a) + J pi(a) J^-1) / 2,  a in J = H2(C)_L + H2(C)_R + H4(C).
"""
import numpy as np

TOL = 1e-9
I2 = np.eye(2, dtype=complex)
I4 = np.eye(4, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def mx(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


def span_dim(mats, rel=1e-9):
    A = np.array([np.r_[np.real(m).ravel(), np.imag(m).ravel()] for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > rel * s[0])) if s[0] > 0 else 0


def herm_basis(n):
    """orthonormal (Frobenius) basis of n x n Hermitian matrices, identity first."""
    B = [np.eye(n, dtype=complex) / np.sqrt(n)]
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1 / np.sqrt(2); B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -1j / np.sqrt(2); E[j, i] = 1j / np.sqrt(2); B.append(E)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        B.append(np.diag(d / np.linalg.norm(d)).astype(complex))
    return B


# ===================================================================== (E) explicit basis
N = 32
I16 = np.eye(16, dtype=complex)
Cswap = np.block([[np.zeros((16, 16)), I16], [I16, np.zeros((16, 16))]]).astype(complex)


def Jop(Xm):
    """J X J^-1 for J = Cswap o conj."""
    return Cswap @ np.conj(Xm) @ Cswap


def Jv(v):
    return Cswap @ np.conj(v)


def pidx(i, s):
    return 4 * i + s


wslot_sign_p = np.array([1, 1, -1, -1])     # particles: L slots +1, R slots -1
gF = np.diag(np.r_[np.tile(wslot_sign_p, 4), np.tile(-wslot_sign_p, 4)]).astype(complex)
_isL = np.tile([1, 1, 0, 0], 4).astype(float)
_isR = 1 - _isL
P = {'L': np.diag(np.r_[_isL, np.zeros(16)]).astype(complex), 'R': np.diag(np.r_[_isR, np.zeros(16)]).astype(complex),
     'Lb': np.diag(np.r_[np.zeros(16), _isL]).astype(complex), 'Rb': np.diag(np.r_[np.zeros(16), _isR]).astype(complex)}
chi_p = P['L'] + P['R'] - P['Lb'] - P['Rb']          # particle / antiparticle


def pi_E(xL, xR, y):
    w = np.zeros((4, 4), complex); w[:2, :2] = xL; w[2:, 2:] = xR
    out = np.zeros((32, 32), complex)
    out[:16, :16] = np.kron(I4, w)
    out[16:, 16:] = np.kron(y, I4)
    return out


def Lj_E(xL, xR, y):
    p = pi_E(xL, xR, y)
    return 0.5 * (p + Jop(p))


# T: C^8 = C^4 (colour) (x) C^2 (right weak, index 0 = up/nu, 1 = down/e) -> right slots of C^16
T = np.zeros((16, 8), complex)
for i in range(4):
    for al in range(2):
        T[pidx(i, 2 + al), 2 * i + al] = 1.0


def D_E(phi, H):
    A = np.kron(I4, np.block([[np.zeros((2, 2)), phi], [phi.conj().T, np.zeros((2, 2))]]))
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, np.conj(A)]])


# Jordan algebra J = H2(C)_L + H2(C)_R + H4(C): real basis (24 elements) as triples (xL, xR, y)
hb2, hb4 = herm_basis(2), herm_basis(4)
Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
Jbasis = [(b, Z2, Z4) for b in hb2] + [(Z2, b, Z4) for b in hb2] + [(Z2, Z2, b) for b in hb4]
Jblock = [0] * 4 + [1] * 4 + [2] * 16


def jprod(a, b):
    return tuple(0.5 * (a[k] @ b[k] + b[k] @ a[k]) for k in range(3))


def jvec(a):
    """coordinates of a Jordan element in Jbasis (real)."""
    return np.array([np.real(np.trace(bk[0].conj().T @ a[0]) + np.trace(bk[1].conj().T @ a[1])
                             + np.trace(bk[2].conj().T @ a[2])) for bk in Jbasis])


L_ops = [Lj_E(*a) for a in Jbasis]

# A_PS = H_L + H_R + M4(C) (real dim 40) and its anti-Hermitian PS Lie algebra (21)
quat = [I2, 1j * X, 1j * Y, 1j * Z]
APS_basis = ([(q, Z2, Z4) for q in quat] + [(Z2, q, Z4) for q in quat]
             + [(Z2, Z2, E) for E in [np.eye(4)[:, [i]] @ np.eye(4)[[j], :] * c for i in range(4) for j in range(4)
                                     for c in (1, 1j)]])
su2 = [1j * X / 2, 1j * Y / 2, 1j * Z / 2]
su4 = [1j * b for b in hb4[1:]]
PS_E = ([pi_E(g, Z2, Z4) + Jop(pi_E(g, Z2, Z4)) for g in su2] + [pi_E(Z2, g, Z4) + Jop(pi_E(Z2, g, Z4)) for g in su2]
        + [pi_E(Z2, Z2, g) + Jop(pi_E(Z2, Z2, g)) for g in su4])

# reference points on Sym^2(C^8); C^8 index = 2*i + al (colour i, right weak al)
e4, e1, e3 = np.eye(4)[3], np.eye(4)[0], np.eye(4)[2]
up, dn = np.eye(2)[0], np.eye(2)[1]


def vec8(c, r):
    return np.kron(c, r).astype(complex)


def unit(H):
    return H / np.sqrt(np.real(np.trace(H @ H.conj().T)))


e_nu = vec8(e4, up)
REF = {
    'D5': unit(np.outer(e_nu, e_nu)),
    'E': unit(np.outer((vec8(e4, up) + vec8(e1, dn)) / np.sqrt(2), (vec8(e4, up) + vec8(e1, dn)) / np.sqrt(2))),
    'S8': unit(np.eye(8, dtype=complex)),
    'Sinv_dec': unit(np.kron(np.outer(e4, e4), np.eye(2))),                 # colour rank 1, weak invertible
    'Trank2_col': unit(np.kron(np.outer(e3, e3) + np.outer(e4, e4), np.outer(up, up))),
    'ent_dec': unit(np.kron(np.outer(e4, e4) + np.outer(e1, e1), np.outer(up, up)) +
                    np.kron(np.outer(e4, e1) + np.outer(e1, e4), np.outer(dn, dn))),
    'sextet': unit(np.kron(np.outer(e4, e1) - np.outer(e1, e4), np.outer(up, dn) - np.outer(dn, up))),
}


def P10(H):
    t = H.reshape(4, 2, 4, 2)
    return ((t + t.transpose(2, 1, 0, 3)) / 2).reshape(8, 8)


def P6(H):
    t = H.reshape(4, 2, 4, 2)
    return ((t - t.transpose(2, 1, 0, 3)) / 2).reshape(8, 8)


def sym_basis():
    """real basis of Sym^2(C^8): 72 elements."""
    B = []
    for i in range(8):
        for j in range(i, 8):
            E = np.zeros((8, 8), complex); E[i, j] = E[j, i] = 1
            B.append(E); B.append(1j * E)
    return B


def rand_sym(rng, scale=1.0):
    Xm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return scale * (Xm + Xm.T) / 2


def rand_unitary(rng, n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


# ===================================================================== (C) the record's Clifford module (rc1 R1-R2)
def clifford_module(seed=777):
    rng = np.random.default_rng(seed)
    JW = []
    for k in range(5):
        pre = [Z] * k
        post = [I2] * (4 - k)
        JW.append(kron(*(pre + [X] + post)))
        JW.append(kron(*(pre + [Y] + post)))
    U0 = rand_unitary(rng, 32)
    pos = [U0 @ JW[j] @ U0.conj().T for j in range(4, 10)]
    neg = [U0 @ (1j * JW[j]) @ U0.conj().T for j in range(0, 4)]
    G = pos + neg
    Id = np.eye(32)
    chp = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
    chm = G[6] @ G[7] @ G[8] @ G[9]
    gf = chp @ chm
    rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]
    gram = sum(r.conj().T @ r for r in rows)
    ev, evec = np.linalg.eigh(gram)
    C = evec[:, 0].reshape(32, 32, order='F')
    C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / 32)
    Ci = np.linalg.inv(C)
    Pc = {'L': (Id + chp) @ (Id + chm) / 4, 'R': (Id + chp) @ (Id - chm) / 4,
          'Lb': (Id - chp) @ (Id + chm) / 4, 'Rb': (Id - chp) @ (Id - chm) / 4}
    so6 = [0.5 * G[a] @ G[b] for a in range(6) for b in range(a + 1, 6)]
    PLw, PRw = (Id + chm) / 2, (Id - chm) / 2
    suL = [0.5 * G[6] @ G[b] @ PLw for b in range(7, 10)]
    suR = [0.5 * G[6] @ G[b] @ PRw for b in range(7, 10)]
    return dict(G=G, C=C, Ci=Ci, chp=chp, chm=chm, gF=gf, P=Pc, so6=so6, suL=suL, suR=suR,
                Jop=lambda Xm: C @ np.conj(Xm) @ Ci)
