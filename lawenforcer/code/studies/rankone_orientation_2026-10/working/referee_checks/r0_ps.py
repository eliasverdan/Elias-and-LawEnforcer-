"""Referee's own Pati-Salam arena module (independent of ro_common.py and of P2's code).

Conventions (deliberately different from the test's):
- C^8 = C^2_R (x) C^4_colour, index k = 4*a + I, with a = 0 (R-up), 1 (R-down) and I = 0,1,2 (quarks), 3 (lepton).
- Sym^2(C^8) carries the Frobenius real inner product <A, B> = Re tr(A^dag B); coordinates u are orthonormal for it
  (so |u|^2 = tr H^dag H, unlike the test's |q|^2 = 2 tr H^dag H).
- su(4) generators: generalised Gell-Mann set, then rotated by a seeded random SO(15) matrix (any orthonormal basis
  gives the same Casimirs and spectra); su(2)_R: Pauli/2.  U = exp(i eps X) acts as H -> U H U^T.
Import-safe: nothing runs on import except the construction of the bases (deterministic, seeded).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

PI2 = np.pi**2
PI16 = 16*PI2


def k8(I, a):
    """my C^8 index for colour I, R-slot a"""
    return 4*a + I


# ---------------- orthonormal real basis of Sym^2(C^8) ----------------
_basis = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1.0, 1j):
            B = np.zeros((8, 8), complex)
            if i == j:
                B[i, i] = ph
            else:
                B[i, j] = B[j, i] = ph/np.sqrt(2)
            _basis.append(B)
SYMB = np.array(_basis)          # (72, 8, 8)


def H_of_u(u):
    return np.tensordot(u, SYMB, axes=1)


def u_of_H(H):
    return np.real(np.einsum('kij,ij->k', SYMB.conj(), H))


def ip(A, B):
    return float(np.real(np.trace(A.conj().T @ B)))


# ---------------- generators ----------------
def _gellmann(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 0.5; out.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; out.append(M)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1.0; d[k] = -k
        out.append(np.diag(d/np.sqrt(2*k*(k+1))).astype(complex))
    return out


_rng0 = np.random.default_rng(424242)
_G4 = _gellmann(4)
_O, _ = np.linalg.qr(_rng0.normal(size=(15, 15)))
T4 = [sum(_O[a, b]*_G4[b] for b in range(15)) for a in range(15)]      # rotated su(4) basis, tr T T = delta/2
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
T2 = [s/2 for s in SIG]
I2 = np.eye(2); I4 = np.eye(4)
# acting on C^8 = C^2_R (x) C^4:
GEN_SU4 = [np.kron(I2, T) for T in T4]
GEN_SU2R = [np.kron(T, I4) for T in T2]
GENS = GEN_SU4 + GEN_SU2R                 # 18 Hermitian generators acting on H
GROUP = [0]*15 + [2]*3                    # 0: su(4), 2: su(2)_R  (su(2)_L does not act on H)


def act(X, H):
    """infinitesimal action of exp(i eps X) on H -> U H U^T"""
    return 1j*(X @ H + H @ X.T)


def theta_matrix(X):
    """real 72 x 72 matrix of H -> i(XH + HX^T) in the orthonormal coordinates (antisymmetric)"""
    th = np.zeros((72, 72))
    for l in range(72):
        th[:, l] = u_of_H(act(X, SYMB[l]))
    return th


THETA = np.array([theta_matrix(X) for X in GENS])


def casimir(gvec=(1.0, 1.0, 1.0)):
    """C2 = - sum_X g_X^2 theta_X^2 (positive) on the 72 real H coordinates"""
    w = np.array([gvec[GROUP[i]]**2 for i in range(len(GENS))])
    return -np.einsum('x,xab,xbc->ac', w, THETA, THETA)


# projectors onto (10,1,3) and (6,1,1) by explicit (anti)symmetrisation in colour
def _p6_of_H(H):
    # H indices (a I),(b J) -> antisymmetrise I <-> J
    T = H.reshape(2, 4, 2, 4)
    A = 0.5*(T - T.transpose(0, 3, 2, 1))
    return A.reshape(8, 8)


P6 = np.zeros((72, 72))
for _l in range(72):
    P6[:, _l] = u_of_H(_p6_of_H(SYMB[_l]))
P10 = np.eye(72) - P6


# ---------------- rank-one points ----------------
def h_of_delta(delta):
    """h = x e(lepton, up) + y e(colour 0, down), x >= y, x^2 y^2 = delta"""
    y2 = (1 - np.sqrt(max(0.0, 1 - 4*delta)))/2
    x, y = np.sqrt(1 - y2), np.sqrt(y2)
    h = np.zeros(8, complex); h[k8(3, 0)] = x; h[k8(0, 1)] = y
    return h


def rank_one(delta, w=1.0):
    h = h_of_delta(delta)
    return w*np.outer(h, h)


def random_rank_one(rng, w=1.0):
    h = rng.normal(size=8) + 1j*rng.normal(size=8); h /= np.linalg.norm(h)
    return w*np.outer(h, h), h


def schmidt_delta(h):
    """delta = x^2 y^2 from the 4x2 (colour x R) matrix of h"""
    M = h.reshape(2, 4).T            # rows colour I, cols slot a
    s = np.linalg.svd(M, compute_uv=False)
    return float((s[0]*s[1])**2)


# ---------------- vector masses from the a4 kinetic term b tr|D H|^2 ----------------
def vector_mass2(H, b, gvec):
    """M^2_XY = 2 b g_X g_Y Re tr[(d_X H)^dag (d_Y H)] (canonical gauge fields, -1/4 F^2)"""
    dH = [act(X, H) for X in GENS]
    gx = np.array([gvec[GROUP[i]] for i in range(len(GENS))])
    M = np.array([[2*b*gx[i]*gx[j]*ip(dH[i], dH[j]) for j in range(len(GENS))] for i in range(len(GENS))])
    return M


# ---------------- the record's D_E, own index ordering ----------------
# particle states: slot s in (L1, L2, R1, R2) = (0, 1, 2, 3), colour I: index 4*s + I; antiparticles + 16.
def D_E(phi, H):
    A = np.zeros((16, 16), complex)
    for I in range(4):
        for i in range(2):
            for j in range(2):
                A[4*i + I, 4*(2+j) + I] = phi[i, j]
                A[4*(2+j) + I, 4*i + I] = np.conj(phi[i, j])
    M = np.zeros((16, 16), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b_ in range(2):
                    M[4*(2+a) + I, 4*(2+b_) + J] = H[k8(I, a), k8(J, b_)]
    D = np.zeros((32, 32), complex)
    D[:16, :16] = A; D[:16, 16:] = M; D[16:, :16] = M.conj().T; D[16:, 16:] = A.conj()
    return D


def cw(m2, mu2, c):
    """sum m^4 (ln(m^2/mu^2) - c) over m^2 > 0 (zeros dropped); negative m^2 -> real part with |m^2| in the log"""
    out = 0.0
    for x in np.atleast_1d(m2):
        x = float(x)
        if abs(x) < 1e-300:
            continue
        out += x*x*(np.log(abs(x)/mu2) - c)
    return out
