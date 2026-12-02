"""psg_common.py -- shared construction for Test PSG (31 Oct 2026).  Imported only by the PSG scripts in this folder.

Basis (RS sec:finitegeom l.1142-1158; P1 p1_graded.DE): H_F = C^16 (+) C^16 (particles, antiparticles), particle index
4*i + w with colour i = 0..3 and weak slot w = (L1, L2, R1, R2).  J = swap o conj.  Majorana block
D(H) = [[0, M], [M^dag, 0]], M = T H T^T, T: C^8 = C^4 (x) C^2 (index 2i+a) -> right slots.  D5: H = s e_nu e_nu^T,
e_nu = e_4 (x) e_up (index 6).  PS generators rho(T) = diag(p, conj p), p = c (x) 1_4 + 1_4 (x) diag(l, r), acting on H
by H -> A H + H A^T, A = c (x) 1_2 + 1_4 (x) r.  Standard normalisation tr_fund(t t^dag) = 1/2 for every factor.
Algebra A_PS = H_R + H_L + M_4(C): pi(m, q_L, q_R) = diag(1_4 (x) diag(q_L, q_R), m (x) 1_4) (RS l.1146).
"""
import numpy as np

def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a:
        out = np.kron(out, x)
    return out

def dag(A):
    return A.conj().T

def mx(a):
    return float(np.max(np.abs(a)))

def Emat(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M

# ---------------- generators (antihermitian, tr t t^dag = 1/2 on the fundamental)
def sun_std(n):
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            g.append(0.5 * (Emat(n, i, j) - Emat(n, j, i)))
            g.append(0.5j * (Emat(n, i, j) + Emat(n, j, i)))
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        g.append(1j * np.diag(d) / np.sqrt(2 * k * (k + 1)))
    return g

SU4 = sun_std(4)
SU2 = sun_std(2)
Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)

T16 = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T16[4 * i + 2 + a, 2 * i + a] = 1

def finitegen(c, l, r):
    p = kron(c, np.eye(4)) + kron(np.eye(4), np.block([[l, Z2], [Z2, r]]))
    return np.block([[p, np.zeros_like(p)], [np.zeros_like(p), p.conj()]])

RHO4 = [finitegen(c, Z2, Z2) for c in SU4]
RHOL = [finitegen(Z4, l, Z2) for l in SU2]
RHOR = [finitegen(Z4, Z2, r) for r in SU2]
RHO_PS = RHO4 + RHOL + RHOR                                    # 21 generators on H_F
A4 = [kron(c, np.eye(2)) for c in SU4]                          # action on H's index (2i+a)
AR = [kron(np.eye(4), r) for r in SU2]
A_ACT = A4 + AR                                                 # 18 generators that act on H (su(2)_L acts trivially)
A_ACT_ARR = np.array(A_ACT)

def D_of(H, phi=None):
    M = T16 @ H @ T16.T
    if phi is None:
        A = np.zeros((16, 16), complex)
    else:
        h = np.block([[Z2, phi], [dag(phi), Z2]]); A = kron(np.eye(4), h)
    return np.block([[A, M], [dag(M), A.conj()]])

SWAP = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)

def Jconj(X):           # J X J^-1 for J = SWAP o conj
    return SWAP @ np.conj(X) @ SWAP

def sector_diag(pL, pR, aL, aR):
    v = np.zeros(32)
    for i in range(4):
        for w in range(4):
            v[4 * i + w] = pL if w < 2 else pR
            v[16 + 4 * i + w] = aL if w < 2 else aR
    return np.diag(v).astype(complex)

P_L, P_R, P_Lb, P_Rb = sector_diag(1, 0, 0, 0), sector_diag(0, 1, 0, 0), sector_diag(0, 0, 1, 0), sector_diag(0, 0, 0, 1)
GAMMA_F = sector_diag(1, -1, -1, 1)
CHI_P = sector_diag(1, 1, -1, -1)
CHI_M = sector_diag(1, -1, 1, -1)

def pi_alg(m, qL, qR):
    return np.block([[kron(np.eye(4), np.block([[qL, Z2], [Z2, qR]])), np.zeros((16, 16))],
                     [np.zeros((16, 16)), kron(m, np.eye(4))]])

QUAT = [np.eye(2, dtype=complex), 1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]),
        1j * np.array([[1, 0], [0, -1]])]

def alg_onb():
    """HS-orthonormal real basis of pi(A_PS): 4 (H_R) + 4 (H_L) + 32 (M_4(C) as a real space)."""
    out = []
    for q in QUAT:
        X = pi_alg(Z4, Z2, q); out.append(X / np.sqrt(np.real(np.trace(dag(X) @ X))))
        X = pi_alg(Z4, q, Z2); out.append(X / np.sqrt(np.real(np.trace(dag(X) @ X))))
    for i in range(4):
        for j in range(4):
            for ph in (1, 1j):
                X = pi_alg(ph * Emat(4, i, j), Z2, Z2); out.append(X / np.sqrt(np.real(np.trace(dag(X) @ X))))
    return out

# ---------------- the action on H, Casimir projections, purities
def act(A, H):
    return A @ H + H @ A.T

def deltas(H):
    return np.einsum('aij,jk->aik', A_ACT_ARR, H) + np.einsum('ij,akj->aik', H, A_ACT_ARR)

def N_of(H):
    Dl = deltas(H)
    return np.real(np.einsum('aij,bij->ab', Dl.conj(), Dl))

K_GAUGE = 4.0                     # tr_{H_F}(rho_a^dag rho_a), one family, every factor (checked in c2_c3)
def MV2(H):
    """canonical vector mass^2 matrix (18 x 18): (3/(2k)) mu = (3/k) N, k = 4."""
    return (3.0 / K_GAUGE) * N_of(H)

def weak_swap(H):
    h = H.reshape(4, 2, 4, 2)
    return h.transpose(0, 3, 2, 1).reshape(8, 8)

def P6(H):
    return 0.5 * (H - weak_swap(H))

def P10(H):
    return 0.5 * (H + weak_swap(H))

def sextet_fraction(H):
    return float(np.linalg.norm(P6(H)) ** 2 / np.linalg.norm(H) ** 2)

def purities(H):
    G = H @ dag(H); t = np.real(np.trace(G)); rho = G / t
    r4 = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4); rB = np.einsum('iaib->ab', r4)
    return float(np.real(np.trace(rho @ rho))), float(np.real(np.trace(rA @ rA))), float(np.real(np.trace(rB @ rB)))

def takagi2(H):
    """squared Takagi values (= eigenvalues of H H^dag), descending"""
    return np.sort(np.clip(np.linalg.eigvalsh(H @ dag(H)), 0, None))[::-1]

# ---------------- reference points (unit norm)
def e(i, n):
    v = np.zeros(n, complex); v[i] = 1; return v

def ref_points():
    c = [e(i, 4) for i in range(4)]; up, dn = e(0, 2), e(1, 2)
    eps = np.array([[0, 1], [-1, 0]], complex) / np.sqrt(2)
    out = {}
    v = np.kron(c[3], up); out['D5'] = np.outer(v, v)
    w = (np.kron(c[3], up) + np.kron(c[0], dn)) / np.sqrt(2); out['E'] = np.outer(w, w)
    out['S8'] = np.eye(8, dtype=complex) / np.sqrt(8)
    out['S-inv decuplet'] = np.kron(np.outer(c[3], c[3]), np.eye(2) / np.sqrt(2))
    out['rank-2 colour T'] = np.kron((np.outer(c[3], c[3]) + np.outer(c[0], c[0])) / np.sqrt(2), np.outer(up, up))
    v1 = (np.kron(c[0], up) + np.kron(c[1], dn)) / np.sqrt(2); v2 = (np.kron(c[2], up) + np.kron(c[3], dn)) / np.sqrt(2)
    out['entangled decuplet'] = (np.outer(v1, v1) + np.outer(v2, v2)) / np.sqrt(2)
    A = np.zeros((4, 4), complex); A[0, 1], A[1, 0], A[2, 3], A[3, 2] = 0.5, -0.5, 0.5, -0.5
    out['sextet Pf!=0'] = np.kron(A, eps) / np.linalg.norm(np.kron(A, eps))
    A2 = np.zeros((4, 4), complex); A2[0, 1], A2[1, 0] = 1, -1
    out['sextet rank-2'] = np.kron(A2, eps) / np.linalg.norm(np.kron(A2, eps))
    return out

# ---------------- real parametrisation of Sym^2(C^8): 72 real coordinates, orthonormal in Re tr(X^dag Y)
def sym_basis():
    B = []
    for i in range(8):
        for j in range(i, 8):
            M = np.zeros((8, 8), complex)
            if i == j:
                M[i, i] = 1
            else:
                M[i, j] = M[j, i] = 1 / np.sqrt(2)
            B.append(M); B.append(1j * M)
    return np.array(B)

SYMB = sym_basis()

def H_of_x(x):
    return np.einsum('k,kij->ij', x, SYMB)

def x_of_H(H):
    return np.real(np.einsum('kij,ij->k', SYMB.conj(), H))

def rand_H(rng):
    Xm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H = (Xm + Xm.T) / 2
    return H / np.linalg.norm(H)

# ---------------- cutoffs: F(m) = int_0^inf u f(u+m) du, F'(m) = -int_m^inf f
def _h(x):
    return np.where(x > 0, np.exp(-1.0 / np.where(x > 0, x, 1.0)), 0.0)

STEP_U0, STEP_U1 = 0.5, 1.5
def f_step(u):
    x = (STEP_U1 - np.asarray(u, float)) / (STEP_U1 - STEP_U0)
    return _h(x) / (_h(x) + _h(1 - x))

_ug = np.linspace(0, STEP_U1, 30001)
_fg = f_step(_ug)
def _cum_tail(y, x):
    # int_x^U1 y dx by cumulative trapezoid from the right (grid fine: error ~1e-10)
    seg = 0.5 * (y[1:] + y[:-1]) * np.diff(x)
    tail = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    return tail
_I0 = _cum_tail(_fg, _ug)
_I1 = _cum_tail(_ug * _fg, _ug)

from scipy.interpolate import CubicHermiteSpline
_S0 = CubicHermiteSpline(_ug, _I0, -_fg)            # I0(m) = int_m^U1 f,   I0' = -f
_S1 = CubicHermiteSpline(_ug, _I1, -_ug * _fg)      # I1(m) = int_m^U1 v f, I1' = -m f
_S0d, _S1d = _S0.derivative(), _S1.derivative()

def _stepF(m):
    m = np.asarray(m, float); mc = np.clip(m, 0, STEP_U1)
    return np.where(m >= STEP_U1, 0.0, _S1(mc) - mc * _S0(mc))

def _stepdF(m):       # exact derivative of the interpolant (so value and gradient are consistent)
    m = np.asarray(m, float); mc = np.clip(m, 0, STEP_U1)
    return np.where(m >= STEP_U1, 0.0, _S1d(mc) - _S0(mc) - mc * _S0d(mc))

CUTOFFS = {
    'exp':   dict(f=lambda u: np.exp(-np.asarray(u, float)),
                  F=lambda m: np.exp(-np.asarray(m, float)),
                  dF=lambda m: -np.exp(-np.asarray(m, float))),
    'cubic': dict(f=lambda u: (1 + np.asarray(u, float)) ** -3,
                  F=lambda m: 0.5 / (1 + np.asarray(m, float)),
                  dF=lambda m: -0.5 / (1 + np.asarray(m, float)) ** 2),
    'step':  dict(f=f_step, F=_stepF, dF=_stepdF),
}

def pi_f(fun, q, n=4001):
    xi = np.linspace(0, 1, n); a = xi * (1 - xi)
    return np.trapezoid(4 * a * fun(a * q), xi)

def pi_V(fun, q, n=4001):
    xi = np.linspace(0, 1, n); a = xi * (1 - xi)
    return np.trapezoid((1.5 + 2 * a) * fun(a * q), xi)

# ---------------- the exact constant-field potential of S_w and its gradient
def Sw_parts(H, cut):
    """returns (V_F, V_V) with V_F = sum_k F(sigma_k^2), V_V = 3 sum_mu F(mu) (Lambda = 1)."""
    F = CUTOFFS[cut]['F']
    x = np.clip(np.linalg.eigvalsh(H @ dag(H)), 0, None)
    mu = np.clip(np.linalg.eigvalsh(MV2(H)), 0, None)
    return float(np.sum(F(x))), float(3 * np.sum(F(mu)))

def Sw_val_grad(H, w, cut):
    F, dF = CUTOFFS[cut]['F'], CUTOFFS[cut]['dF']
    G = H @ dag(H)
    x, U = np.linalg.eigh(G); x = np.clip(x, 0, None)
    V1 = np.sum(F(x))
    Z1 = (U * dF(x)) @ dag(U) @ H
    Dl = deltas(H)
    Nm = np.real(np.einsum('aij,bij->ab', Dl.conj(), Dl))
    mu, W = np.linalg.eigh((3.0 / K_GAUGE) * Nm); mu = np.clip(mu, 0, None)
    V2 = 3 * np.sum(F(mu))
    Phi = (W * dF(mu)) @ W.T
    Kb = np.einsum('ab,aij->bij', Phi, Dl)
    Y = -(np.einsum('bij,bjk->ik', A_ACT_ARR, Kb) + np.einsum('bij,bkj->ik', Kb, A_ACT_ARR))
    Z2 = (3.0 / K_GAUGE) * Y
    Z = Z1 + 3 * w * Z2
    return V1 + w * V2, Z

def grad_x(Z):
    return 2 * np.real(np.einsum('kij,ij->k', SYMB.conj(), Z))
