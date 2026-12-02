"""SU16 referee helpers: an independent, matrix-level construction of the tree potential on the 80 fields.

Nothing here uses the test's quartic tensors (lam_spec, lam_X16), its plane/portal code or its starts. The inputs are the
record's basis and Yukawa builder (ro_common: Hbasis, Cb, PSModel.build_Y, D_E, su, the generators theta) and the
record's constants (g = 0.53513, b = 1/(8 g^2), yM = sqrt(8) g, yD = g, r_w = (m_N/Lambda) sqrt(b)), re-typed here.

Fields x in R^80: x[:72] = q (H = sum q_A Hbasis_A), x[72:] = p (Phi = sum p_A Cb_A). M(x) = sum_A x_A Y0_A (16 x 16 Weyl,
rows/columns 0-7 left-handed, 8-15 the conjugates of the right-handed fields), P = M^dag M.
Quartic family (b-units are NOT assumed; coefficients are absolute):
  V4 = a2 Tr P^2 + a11 (Tr P)^2 + aO 2 Tr(P_LR P_LR^dag) + dl |p|^4
The su(16) model: a2 = b (1 - kappa), a11 = b kappa/16, aO = 0, dl = 0.
Tree potential: V = (1/2) mH2 |q|^2 + (1/2) mphi2 |p|^2 + V4.
"""
import os
import sys
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')      # tiny matrices: threading only adds overhead
os.environ.setdefault('OMP_NUM_THREADS', '1')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
RO = NOTES / 'rankone_orientation_2026-10' / 'working'
if str(RO) not in sys.path:
    sys.path.insert(0, str(RO))
import ro_common as RC  # noqa: E402  (inserts scripts/_deps before numpy)
import numpy as np  # noqa: E402

G = 0.53513
GSQ = G*G
B = 1/(8*GSQ)
YM = np.sqrt(8)*G
YD = G
W_MN = 1.479e14/9.766e14
RHO = W_MN*np.sqrt(B)                  # e2e's r_w, the D5 vev parameter of the tree check
HB = np.array(RC.Hbasis)               # (72, 8, 8)
CB = np.array(RC.Cb)                   # (8, 2, 2)
MODEL = RC.PSModel('complex')
THETA = np.array(MODEL.theta)          # (21, 80, 80)
GRP = np.array(MODEL.grp)
PH = np.zeros((80, 80))
PH[:72, :72] = np.eye(72)
PPHI = np.eye(80) - PH


def choose_Y(seed=7):
    rng = np.random.default_rng(seed)
    res = {}
    for cpj in (False, True):
        for ch in (False, True):
            res[(cpj, ch)] = RC.invariance_residual(MODEL.build_Y(YD, YM, cpj, ch), MODEL.theta, MODEL.tauF, rng)
    ok = [k for k, v in res.items() if v < 1e-9]
    return ok[0], res


CHOICE, RESID = choose_Y()
Y0 = MODEL.build_Y(YD, YM, *CHOICE)    # (80, 16, 16)
PL = np.zeros((16, 16))
PL[:8, :8] = np.eye(8)
PR = np.eye(16) - PL


def e8(i):
    v = np.zeros(8, complex)
    v[i] = 1.0
    return v


def q_of_H(H):
    return 2*np.real(np.einsum('aij,ij->a', np.conj(HB), H))


def H_of(q):
    return np.tensordot(q, HB, axes=(0, 0))


def Phi_of(p):
    return np.tensordot(p, CB, axes=(0, 0))


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


def x_of(H=None, Phi=None):
    x = np.zeros(80)
    if H is not None:
        x[:72] = q_of_H(H)
    if Phi is not None:
        x[72:] = np.real(np.einsum('aij,ij->a', np.conj(CB), Phi))        # Re Tr(Cb_A^dag Phi) (Cb orthonormal)
    return x


# index 2*c + r: colour-lepton c (3 = lepton), R index r (0 = up)
XD5 = x_of(H=np.outer(e8(6), e8(6)))                             # unit T, |XD5| = sqrt 2
XD5R = x_of(H=np.outer(e8(7), e8(7)))                            # R-down
hE = (e8(0) + e8(3))/np.sqrt(2)
XE = x_of(H=np.outer(hE, hE))                                    # rank one, entangled (R marginal 1/2, 1/2)
XSP = x_of(H=unitT(np.eye(8, dtype=complex)))                    # spread, rank 8
XC4 = x_of(H=unitT(sum(np.outer(e8(2*c), e8(2*c)) for c in range(4))))
PHI_U = [72 + i for i in (0, 1, 4, 5)]                           # Phi[:, 0] (R up)
PHI_D = [72 + i for i in (2, 3, 6, 7)]                           # Phi[:, 1] (R down)
E_U = np.zeros(80)
E_U[72] = 1.0
E_D = np.zeros(80)
E_D[74] = 1.0
E_UNI = np.zeros(80)
E_UNI[72] = E_UNI[78] = 1/np.sqrt(2)                             # Phi = 1_2/sqrt 2


def su16_coeffs(kap):
    return dict(a2=B*(1 - kap), a11=B*kap/16, aO=0.0, dl=0.0)


def Mw(x):
    return np.tensordot(x, Y0, axes=(0, 0))


def Pm(x):
    M = Mw(x)
    return M.conj().T @ M


def invariants(x):
    """Matrix invariants at x: Tr P^2, Tr P, Tr J^2, Tr J, Tr J_L^2, Tr J_L, 2 Tr(O O^dag), Tr G^2, Tr G (G = the
    H-only density M_H^dag M_H), S = Tr (H H^dag)^2, T = Tr H H^dag (Pot80's H), |p|^2."""
    P = Pm(x)
    J, JL, O = P[8:, 8:], P[:8, :8], P[:8, 8:]
    xh = x.copy()
    xh[72:] = 0
    Pg = Pm(xh)[8:, 8:]
    H = H_of(x[:72])
    Gm = H @ H.conj().T
    tr = lambda Z: float(np.real(np.trace(Z)))  # noqa: E731
    return dict(TrP2=tr(P @ P), TrP=tr(P), TrJ2=tr(J @ J), TrJ=tr(J), TrJL2=tr(JL @ JL), TrJL=tr(JL),
                TrO2=2*tr(O @ O.conj().T), TrG2=tr(Pg @ Pg), TrG=tr(Pg), S=tr(Gm @ Gm), T=tr(Gm),
                p2=float(x[72:] @ x[72:]))


def V4(x, c):
    iv = invariants(x)
    return (c['a2']*iv['TrP2'] + c['a11']*iv['TrP']**2 + c.get('aO', 0.0)*iv['TrO2']
            + c.get('dl', 0.0)*iv['p2']**2)


def V4_basis(x, name):
    iv = invariants(x)
    if name.startswith('(') and name.endswith(')^2'):
        return iv[name[1:-3]]**2
    return iv[name]


Y0F = Y0.reshape(80, 256)
Y0TF = np.ascontiguousarray(np.swapaxes(Y0, 1, 2)).reshape(80, 256)


def V4_grad_batch(X, c):
    """V4 and its gradient for the columns of X (80, n)."""
    n = X.shape[1]
    M = (X.T @ Y0F).reshape(n, 16, 16)                           # (n, 16, 16)
    Md = np.conj(np.swapaxes(M, 1, 2))
    P = Md @ M
    trP2 = np.real(np.einsum('nij,nji->n', P, P))
    trP = np.real(np.einsum('nii->n', P))
    W = 4*c['a2']*P + (4*c['a11']*trP)[:, None, None]*np.eye(16)[None]
    V = c['a2']*trP2 + c['a11']*trP*trP
    aO = c.get('aO', 0.0)
    if aO:
        O = P[:, :8, 8:]
        trO2 = 2*np.real(np.einsum('nij,nij->n', O, np.conj(O)))
        V = V + aO*trO2
        Wh = np.zeros_like(P)
        Wh[:, :8, 8:] = P[:, :8, 8:]
        Wh[:, 8:, :8] = P[:, 8:, :8]
        W = W + 2*aO*2*Wh                                        # d(2 Tr O O^dag) = 2 * 2 Re Tr(What M^dag Y)
    Gr = np.real(Y0TF @ (W @ Md).reshape(n, 256).T)              # Re Tr(W M^dag Y_A) = Re sum_ij (W M^dag)_ij Y_A,ji
    dl = c.get('dl', 0.0)
    if dl:
        p2 = np.sum(X[72:]**2, axis=0)
        V = V + dl*p2*p2
        Gr[72:] = Gr[72:] + 4*dl*p2[None, :]*X[72:]
    return V, Gr


def tree_batch(X, c, mH2, mphi2):
    V, Gr = V4_grad_batch(X, c)
    q2 = np.sum(X[:72]**2, axis=0)
    p2 = np.sum(X[72:]**2, axis=0)
    V = V + 0.5*mH2*q2 + 0.5*mphi2*p2
    Gr = Gr.copy()
    Gr[:72] += mH2*X[:72]
    Gr[72:] += mphi2*X[72:]
    return V, Gr


def tree_point(x, c, mH2, mphi2):
    V, Gr = tree_batch(x[:, None], c, mH2, mphi2)
    return float(V[0]), Gr[:, 0]


def V4f(x, c):
    """V4 from one matrix product (fast path; equals V4)."""
    V, _ = V4_grad_batch(x[:, None], c)
    return float(V[0])


def phi_hess(xH, c, s=1e-2):
    """d^2 V4/dphi dphi at (xH, phi = 0): the 4-point stencil on the analytic gradient (exact for a cubic gradient)."""
    E = np.zeros((80, 8))
    E[72:, :] = np.eye(8)
    acc = np.zeros((80, 8))
    for sgn, w in ((2, -1), (1, 8), (-1, -8), (-2, 1)):
        _, Gr = V4_grad_batch(xH[:, None] + sgn*s*E, c)
        acc += w*Gr
    K = (acc/(12*s))[72:, :]
    return (K + K.T)/2


def portal_matrix(Vfun, xH):
    """K (8 x 8) with V(xH + e) - V(xH) - V(e) = (1/2) e.K.e for e in the phi space (V a quartic even in phi)."""
    base = Vfun(xH)
    K = np.zeros((8, 8))
    cross = {}

    def cc(e):
        return Vfun(xH + e) - base - Vfun(e)
    for i in range(8):
        ei = np.zeros(80)
        ei[72 + i] = 1.0
        cross[i] = cc(ei)
        K[i, i] = 2*cross[i]
    for i in range(8):
        for j in range(i + 1, 8):
            e = np.zeros(80)
            e[72 + i] = e[72 + j] = 1.0
            K[i, j] = K[j, i] = cc(e) - cross[i] - cross[j]
    return K


IU = [i - 72 for i in PHI_U]
ID = [i - 72 for i in PHI_D]


def portal_summary(K):
    eu, ed = np.linalg.eigvalsh(K[np.ix_(IU, IU)]), np.linalg.eigvalsh(K[np.ix_(ID, ID)])
    return dict(k_u=float(np.mean(eu)), k_d=float(np.mean(ed)), spread=float(max(np.ptp(eu), np.ptp(ed))),
                mixing=float(np.max(np.abs(K[np.ix_(IU, ID)]))), eig=np.linalg.eigvalsh(K).tolist())


def hessian(x, c, mH2, mphi2, s=None):
    """Exact Hessian of the (quartic) tree potential: the 4-point first-derivative stencil applied to the analytic
    gradient is exact for a cubic gradient (up to rounding)."""
    s = (1e-3*max(np.linalg.norm(x), 1e-3)) if s is None else s
    E = np.eye(80)
    cols = []
    for sgn, w in ((2, -1), (1, 8), (-1, -8), (-2, 1)):
        _, Gr = tree_batch(x[:, None] + sgn*s*E, c, mH2, mphi2)
        cols.append(w*Gr)
    Hm = sum(cols)/(12*s)
    return (Hm + Hm.T)/2


# ---------------------------------------------------------------- gauge algebra and charges
B_MINUS_L = (2*np.sqrt(6)/3)*THETA[14]           # T15 = diag(1,1,1,-3)/sqrt24 -> B - L = diag(1/3,1/3,1/3,-1)
T3L, T3R = THETA[17], THETA[20]
Q_EM = T3L + T3R + 0.5*B_MINUS_L
R_GEN = [18, 19, 20]
L_GEN = [15, 16, 17]


def unbroken(x, tol=1e-9):
    """Unbroken algebra at x: the null space of the 80 x 21 matrix [theta_X x]; dimension and the rank of its
    projection on each factor (su(4), su(2)_L, su(2)_R)."""
    A = np.array([THETA[X] @ x for X in range(21)]).T
    U, s, Vt = np.linalg.svd(A)
    rank = int(np.sum(s > tol*s[0]))
    N = Vt[rank:].T
    per = {nm: int(np.linalg.matrix_rank(N[GRP == g], tol=1e-8)) if N.shape[1] else 0
           for g, nm in ((0, 'su4'), (1, 'su2L'), (2, 'su2R'))}
    return dict(dim=21 - rank, per_factor=per, sv=s.tolist(), N=N)


def expm_gen(X, th):
    from scipy.linalg import expm
    return expm(th*THETA[X])
