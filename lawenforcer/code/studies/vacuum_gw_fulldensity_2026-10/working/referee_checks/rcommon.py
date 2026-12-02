"""Referee helpers: an independent, matrix-level construction of the tree potential on the 80 fields.

Nothing here uses the test's quartic tensors (lam_spec, lam_X, lam_XF) or its plane/portal code. The inputs are the
record's basis and Yukawa builder (ro_common: Hbasis, Cb, PSModel.build_Y, D_E) and the record's constants (g, b, yM).

Fields x in R^80: x[:72] = q (H = sum q_A Hbasis_A), x[72:] = p (Phi = sum p_A Cb_A). M(x) = sum_A x_A Y_A (16 x 16 Weyl).
  V_spec(x) = b Tr (M^dag M)^2                         (the full trace; checked against Tr D_E^4 in r2)
  X_H(x)    = -(1/b) (S - T^2/8),  G = H H^dag          (the record's exchange per unit kappa, H only)
  X_FD(x)   = -b [Tr J^2 - (Tr J)^2/8],  J = (M^dag M)_RR  (the full-density exchange per unit kappa)
  V(x)      = (1/2) x.M2.x + V_spec + kappa X           (tree level)
"""
import sys
import pathlib
RO = pathlib.Path(__file__).resolve().parents[3] / 'rankone_orientation_2026-10' / 'working'
if str(RO) not in sys.path:
    sys.path.insert(0, str(RO))
import ro_common as RC  # noqa: E402  (inserts scripts/_deps before numpy)
import numpy as np  # noqa: E402

G = 0.53513                       # the record's g (e2e_common.G_COUP)
GSQ = G*G
B = 1/(8*GSQ)                     # b
YM = np.sqrt(8)*G                 # yM
YD = G                            # yD = g at mu0
HB = np.array(RC.Hbasis)          # (72, 8, 8)
CB = np.array(RC.Cb)              # (8, 2, 2)
MODEL = RC.PSModel('complex')
THETA = np.array(MODEL.theta)     # (21, 80, 80)
GRP = np.array(MODEL.grp)


def choose_Y(seed=7):
    """The record's gauge-invariant conjugation choice (as gw_common.setup_engine does), recomputed here."""
    rng = np.random.default_rng(seed)
    res = {}
    for cpj in (False, True):
        for ch in (False, True):
            res[(cpj, ch)] = RC.invariance_residual(MODEL.build_Y(YD, YM, cpj, ch), MODEL.theta, MODEL.tauF, rng)
    ok = [k for k, v in res.items() if v < 1e-9]
    return ok[0], res


CHOICE, RESID = choose_Y()
Y0 = MODEL.build_Y(YD, YM, *CHOICE)                  # (80, 16, 16)
YF = Y0.reshape(80, 256)
PI_R = np.zeros((16, 16))
PI_R[8:, 8:] = np.eye(8)


def H_of(q):
    return np.tensordot(q, HB, axes=(0, 0))


def Phi_of(p):
    return np.tensordot(p, CB, axes=(0, 0))


def q_of_H(H):
    return 2*np.real(np.einsum('aij,ij->a', np.conj(HB), H))


def e8(i):
    v = np.zeros(8, complex)
    v[i] = 1.0
    return v


XD5 = np.concatenate([q_of_H(np.outer(e8(6), e8(6))), np.zeros(8)])      # (lepton, R up): unit T, |XD5| = sqrt 2
XD5R = np.concatenate([q_of_H(np.outer(e8(7), e8(7))), np.zeros(8)])     # (lepton, R down)
E_U = np.zeros(80)
E_U[72] = 1.0                                                            # Re Phi[0, 0]
PHI_U = [72 + i for i in (0, 1, 4, 5)]                                   # Cb = E(2, a, 0) (phi), i E(2, a, 0)
PHI_D = [72 + i for i in (2, 3, 6, 7)]


def Mw(x):
    return np.tensordot(x, Y0, axes=(0, 0))


def pieces(x):
    """(Tr P^2, Tr J^2, Tr J_L^2, 2 Tr O O^dag, Tr J, S, T) at x, from the matrices."""
    M = Mw(x)
    P = M.conj().T @ M
    J, JL, O = P[8:, 8:], P[:8, :8], P[:8, 8:]
    H = H_of(x[:72])
    Gm = H @ H.conj().T
    tr = lambda Z: float(np.real(np.trace(Z)))  # noqa: E731
    return tr(P @ P), tr(J @ J), tr(JL @ JL), 2*tr(O @ O.conj().T), tr(J), tr(Gm @ Gm), tr(Gm)


def V_spec(x):
    return B*pieces(x)[0]


def X_H(x):
    _, _, _, _, _, S, T = pieces(x)
    return -(S - T*T/8)/B


def X_FD(x):
    _, J2, _, _, TJ, _, _ = pieces(x)
    return -B*(J2 - TJ*TJ/8)


def V4(x, kap, model):
    return V_spec(x) + kap*(X_H(x) if model == 'Honly' else X_FD(x))


# ---------------------------------------------------------------- batched value and gradient (for the multi-starts)
def V4_grad_batch(X, kap, model, extra_phi4=0.0):
    """V_4 and its gradient for the columns of X (80, n). extra_phi4: a declared delta (Tr Phi^dag Phi)^2 = delta |p|^4."""
    n = X.shape[1]
    M = np.tensordot(X.T, Y0, axes=(1, 0))                       # (n, 16, 16)
    Md = np.conj(np.swapaxes(M, 1, 2))
    P = Md @ M                                                   # M^dag M
    trP2 = np.real(np.einsum('nij,nji->n', P, P))
    V = B*trP2
    # d/dx_A b Tr P^2 = 4 b Re Tr(P M^dag Y_A)
    W = 4*B*(P @ Md)                                             # (n, 16, 16)
    if model == 'FD':
        J = P[:, 8:, 8:]
        TJ = np.real(np.einsum('nii->n', J))
        J2 = np.real(np.einsum('nij,nji->n', J, J))
        V = V - kap*B*(J2 - TJ*TJ/8)
        Jh = np.zeros_like(P)
        Jh[:, 8:, 8:] = J
        Wx = (4*Jh - (TJ/2)[:, None, None]*PI_R[None]) @ Md        # d X_FD/dx_A = -b Re Tr((4 Jhat - TJ/2 Pi_R) M^dag Y_A)
        W = W - kap*B*Wx
    Gr = np.real(np.einsum('nij,aji->an', W, Y0))                 # Re Tr(W Y_A)
    if model == 'Honly':
        Q = X[:72]
        H = np.tensordot(Q.T, HB, axes=(1, 0))                    # (n, 8, 8)
        Hd = np.conj(np.swapaxes(H, 1, 2))
        Gm = H @ Hd
        S = np.real(np.einsum('nij,nji->n', Gm, Gm))
        T = np.real(np.einsum('nii->n', Gm))
        V = V - kap*(S - T*T/8)/B
        # dS/dq_A = 4 Re Tr(H^dag G B_A), dT/dq_A = q_A
        dS = 4*np.real(np.einsum('nij,aji->an', Hd @ Gm, HB))
        Gr[:72] = Gr[:72] - kap*(dS - (T/4)[None, :]*Q)/B
    if extra_phi4:
        p2 = np.sum(X[72:]**2, axis=0)
        V = V + extra_phi4*p2*p2
        Gr[72:] = Gr[72:] + 4*extra_phi4*p2[None, :]*X[72:]
    return V, Gr


def tree_batch(X, kap, model, M2diag, extra_phi4=0.0):
    V, Gr = V4_grad_batch(X, kap, model, extra_phi4)
    MX = M2diag[:, None]*X
    return V + 0.5*np.sum(X*MX, axis=0), Gr + MX


# ---------------------------------------------------------------- portals by polarisation (exact for an even quartic)
def portal_matrix(Vfun, xH):
    """K (8 x 8) with V(xH + e) - V(xH) - V(e) = (1/2) e.K.e for e in the phi space (V even in phi, quartic)."""
    base = Vfun(xH)
    K = np.zeros((8, 8))
    cross = {}

    def c(e):
        return Vfun(xH + e) - base - Vfun(e)
    for i in range(8):
        ei = np.zeros(80)
        ei[72 + i] = 1.0
        cross[i] = c(ei)
        K[i, i] = 2*cross[i]
    for i in range(8):
        for j in range(i + 1, 8):
            e = np.zeros(80)
            e[72 + i] = e[72 + j] = 1.0
            K[i, j] = K[j, i] = c(e) - cross[i] - cross[j]
    return K


# ---------------------------------------------------------------- charges and the unbroken algebra
B_MINUS_L = (2*np.sqrt(6)/3)*THETA[14]            # T15 = diag(1,1,1,-3)/sqrt24 -> B - L = diag(1/3,1/3,1/3,-1)
T3L, T3R = THETA[17], THETA[20]
Q_EM = T3L + T3R + 0.5*B_MINUS_L
Q_PR = T3L + T3R - 0.5*B_MINUS_L


def unbroken(x, g=(G, G, G), tol=1e-9):
    """Massless vectors at x (the null space of the 80 x 21 matrix [g_X theta_X x]) and the EM tests."""
    w = np.array(g)[GRP]
    Mv = np.array([w[X]*(THETA[X] @ x) for X in range(21)]).T      # (80, 21)
    s = np.linalg.svd(Mv, compute_uv=False)
    n0 = int(np.sum(s < tol*max(s.max(), 1e-300)))
    nx = max(float(np.linalg.norm(x)), 1e-300)
    return dict(massless_vectors=21 - int(np.sum(s >= tol*max(s.max(), 1e-300))), sv_small=sorted(s)[:12],
                Q_EM_violation=float(np.linalg.norm(Q_EM @ x))/nx, Q_prime_violation=float(np.linalg.norm(Q_PR @ x))/nx,
                n_zero_sv=n0)
