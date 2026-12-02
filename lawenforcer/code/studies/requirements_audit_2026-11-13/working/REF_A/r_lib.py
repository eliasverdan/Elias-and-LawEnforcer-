"""r_lib.py -- referee's own library for checking REPORT_A (Test II-3F). Written independently of A/a_lib.py.

Conventions (deliberately different from A's):
  - H_F = (+)_f C^32, index = f*32 + sec*8 + c*2 + w, family OUTERMOST; sector order SEC = (pL, aL, pR, aR);
    colour c = 0,1,2 quarks, 3 lepton; weak w = 0 (T3 = +1/2), 1 (T3 = -1/2).
  - A_F = H_L (+) H_R (+) M4(C): q_L on the pL weak index, q_R on the pR weak index, m on the aL and aR colour index.
  - J X J^-1 = C conj(X) C^T, C swaps p <-> a at equal (chirality, c, w, f).  gamma: pL +1, pR -1, aL -1, aR +1.
  - Dirac block K = X[pR, pL] as a 3*8 x 3*8 matrix with rows (f, c, a) of pR and columns (f, c, alpha) of pL
    (family outermost).  X[pL,pR] = K^dag, X[aR,aL] = conj K, X[aL,aR] = K^T.  Majorana MR = X[aR,pR] (symmetric).
  - The density rho(D) = (1/4 pi^2) sum_i F(lambda_i^2) (Lambda = 1), heat kernel F(m) = exp(-m).
Second derivatives of rho are computed with the Daleckii-Krein formula on the full 96 x 96 operator (no closed form).
"""
import math
import numpy as np

SEC = ('pL', 'aL', 'pR', 'aR')
NF = 3
N1 = 32


def idx(f, sec, c, w):
    return f * N1 + SEC.index(sec) * 8 + c * 2 + w


def sec_indices(sec, nf=NF):
    return np.array([idx(f, sec, c, w) for f in range(nf) for c in range(4) for w in range(2)])


IPL, IPR, IAL, IAR = (sec_indices(s) for s in ('pL', 'pR', 'aL', 'aR'))
DIM = N1 * NF


def kidx(f, c, w):
    """index of (f, c, w) inside a sector block (family outermost)."""
    return f * 8 + c * 2 + w


def quat(a, b, c, d):
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


QB = [quat(*v) for v in np.eye(4)]


def alg_basis():
    """Real basis of pi(A_F) as 96 x 96 matrices: 32 for M4(C), 4 for H_L, 4 for H_R."""
    out = []
    I2, I4 = np.eye(2), np.eye(4)
    for r in range(4):
        for s in range(4):
            for z in (1.0, 1j):
                m = np.zeros((4, 4), complex); m[r, s] = z
                P = np.zeros((DIM, DIM), complex)
                for f in range(NF):
                    for sec in ('aL', 'aR'):
                        ii = [idx(f, sec, c, w) for c in range(4) for w in range(2)]
                        P[np.ix_(ii, ii)] = np.kron(m, I2)
                out.append(P)
    for which in ('pL', 'pR'):
        for q in QB:
            P = np.zeros((DIM, DIM), complex)
            for f in range(NF):
                ii = [idx(f, which, c, w) for c in range(4) for w in range(2)]
                P[np.ix_(ii, ii)] = np.kron(I4, q)
            out.append(P)
    return np.array(out)


def Cmat():
    C = np.zeros((DIM, DIM))
    for f in range(NF):
        for (p, a) in (('pL', 'aL'), ('pR', 'aR')):
            for c in range(4):
                for w in range(2):
                    C[idx(f, a, c, w), idx(f, p, c, w)] = 1.0
                    C[idx(f, p, c, w), idx(f, a, c, w)] = 1.0
    return C.astype(complex)


CM = Cmat()
GAMMA = np.zeros(DIM)
for _s, _g in (('pL', 1), ('pR', -1), ('aL', -1), ('aR', 1)):
    GAMMA[sec_indices(_s)] = _g


def Jc(X):
    return CM @ np.conj(X) @ CM.T


def Smap(X):
    Xs = 0.5 * (X + np.conj(np.swapaxes(X, -1, -2)))
    return Xs + Jc(Xs)


def operator(K=None, MR=None, ML=None):
    D = np.zeros((DIM, DIM), complex)
    if K is not None:
        D[np.ix_(IPR, IPL)] = K
        D[np.ix_(IPL, IPR)] = K.conj().T
        D[np.ix_(IAR, IAL)] = K.conj()
        D[np.ix_(IAL, IAR)] = K.T
    if MR is not None:
        D[np.ix_(IAR, IPR)] += MR
        D[np.ix_(IPR, IAR)] += MR.conj().T
    if ML is not None:
        D[np.ix_(IAL, IPL)] += ML
        D[np.ix_(IPL, IAL)] += ML.conj().T
    return D


def blocks(X):
    return (X[..., IPR[:, None], IPL[None, :]], X[..., IAR[:, None], IPR[None, :]],
            X[..., IAL[:, None], IPL[None, :]])


def rv(M):
    M = np.asarray(M)
    return np.concatenate([M.real.reshape(M.shape[:-2] + (-1,)), M.imag.reshape(M.shape[:-2] + (-1,))], axis=-1)


def coords(X):
    """HS-isometric real coordinates of odd Hermitian J-real X: (2K, sqrt2 MR, sqrt2 ML)."""
    K, MR, ML = blocks(X)
    return np.concatenate([2 * rv(K), math.sqrt(2) * rv(MR), math.sqrt(2) * rv(ML)], axis=-1)


def from_coords(v):
    n = 24 * 24
    K = (v[:n] + 1j * v[n:2 * n]).reshape(24, 24) / 2
    MR = (v[2 * n:3 * n] + 1j * v[3 * n:4 * n]).reshape(24, 24) / math.sqrt(2)
    ML = (v[4 * n:5 * n] + 1j * v[5 * n:6 * n]).reshape(24, 24) / math.sqrt(2)
    return operator(K=K, MR=MR, ML=ML)


def rowspace(R, rel=1e-9):
    U, s, Vt = np.linalg.svd(np.asarray(R), full_matrices=False)
    r = int(np.sum(s > rel * s[0])) if len(s) and s[0] > 0 else 0
    gap = float(s[r - 1] / s[r]) if 0 < r < len(s) and s[r] > 0 else None
    return Vt[:r].T.copy(), r, gap


def sine(Q, Qp):
    if Qp.shape[1] == 0:
        return 0.0
    return float(np.linalg.svd(Qp - Q @ (Q.T @ Qp), compute_uv=False)[0])


# ---------- Yukawa data -> K (family outermost) ----------
def K_from(colour_weak_family):
    """colour_weak_family[c][a][alpha] = 3x3 family matrix (or None); returns K with rows (f,c,a), cols (f',c',alpha)
    for colour-diagonal entries."""
    K = np.zeros((24, 24), complex)
    for c in range(4):
        for a in range(2):
            for al in range(2):
                Y = colour_weak_family[c][a][al]
                if Y is None:
                    continue
                for f in range(NF):
                    for g in range(NF):
                        K[kidx(f, c, a), kidx(g, c, al)] += Y[f, g]
    return K


def K_general(mu, W):
    """K = mu (colour 4x4) (x) W (weak 2x2 (x) family 3x3, ordered (a, f) x (alpha, g)), placed family-outermost."""
    T = np.einsum('cd,afbg->fcagdb', mu, W.reshape(2, 3, 2, 3))   # (f, c, a ; g, d, alpha)
    return T.reshape(24, 24)


def W_of(q, Y):
    """weak 2x2 (x) family: rows (a, f), cols (alpha, g)."""
    return np.kron(q, Y)


def K_SM(Yu, Yd, Ynu, Ye):
    Z = None
    cwf = [[[Yu, Z], [Z, Yd]] for _ in range(3)] + [[[Ynu, Z], [Z, Ye]]]
    return K_from(cwf)


def herm4():
    out = []
    for i in range(4):
        m = np.zeros((4, 4), complex); m[i, i] = 1; out.append(m)
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1 / math.sqrt(2); out.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j / math.sqrt(2); m[j, i] = 1j / math.sqrt(2); out.append(m)
    return out


def analytic_V(Yu, Yd, Ynu, Ye):
    """REPORT_A's claimed V, rebuilt in this file's conventions."""
    Ya, Yb = Yu - Ynu, Yd - Ye
    Ypp, Ypm = (Ya + Yb) / 2, (Ya - Yb) / 2
    Ylp, Ylm = (Ynu + Ye) / 2, (Ynu - Ye) / 2
    mats = []
    for mu in herm4():
        for q in QB:
            mats.append(K_general(mu, W_of(q, Ypp)))
            mats.append(K_general(mu, W_of(1j * q, Ypm)))
    for q in QB:
        mats.append(K_general(np.eye(4), W_of(q, Ylp)))
        mats.append(K_general(np.eye(4), W_of(1j * q, Ylm)))
    return np.array(mats)


def orthoK(Ks, rel=1e-9):
    """G-orthonormal real basis (as K matrices) of the real span of Ks (G = Re Tr K^dag K)."""
    Ks = np.asarray(Ks)
    Q, r, gap = rowspace(rv(Ks), rel)
    n = 576
    return np.array([(Q[:n, i] + 1j * Q[n:, i]).reshape(24, 24) for i in range(r)])


def gram(Ks):
    F = Ks.reshape(len(Ks), -1)
    return np.real(F.conj() @ F.T)


# ---------- density Hessian (Daleckii-Krein) ----------
def gprime(x):          # g(x) = F(x^2) = exp(-x^2)
    return -2 * x * np.exp(-x * x)


def gsecond(x):
    return (-2 + 4 * x * x) * np.exp(-x * x)


def dd1(lam):
    """matrix of first divided differences of g' at the eigenvalues."""
    L1, L2 = np.meshgrid(lam, lam, indexing='ij')
    diff = L1 - L2
    out = np.empty_like(L1)
    close = np.abs(diff) < 1e-7
    out[~close] = (gprime(L1[~close]) - gprime(L2[~close])) / diff[~close]
    out[close] = gsecond(0.5 * (L1[close] + L2[close]))
    return out


def hessian_form(D0, Xs):
    """Real symmetric matrix H_ab = d^2/ds dt rho(D0 + s X_a + t X_b) at 0, rho = (1/4pi^2) sum g(lambda)."""
    lam, U = np.linalg.eigh(0.5 * (D0 + D0.conj().T))
    W = dd1(lam)
    Xt = np.array([U.conj().T @ X @ U for X in Xs])
    n = len(Xs)
    H = np.zeros((n, n))
    flat = Xt.reshape(n, -1)
    Wf = W.reshape(-1)
    # sum_ij W_ij Re( Xa_ij conj(Xb_ij) )
    H = np.real((flat * Wf[None, :]) @ flat.conj().T)
    return H / (4 * math.pi ** 2)


def density(D):
    ev = np.linalg.eigvalsh(0.5 * (D + D.conj().T))
    return float(np.sum(np.exp(-ev ** 2))) / (4 * math.pi ** 2)


def gen_eig(B, G, tol=1e-12):
    ev, V = np.linalg.eigh(G)
    keep = ev > tol * ev.max()
    Wm = V[:, keep] / np.sqrt(ev[keep])
    lam, Z = np.linalg.eigh(Wm.T @ B @ Wm)
    return lam, Wm @ Z


# ---------- colour sectors by the su(3) Casimir (independent of A's projections) ----------
def gellmann3():
    l = []
    for i in range(3):
        for j in range(i + 1, 3):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1; l.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j; m[j, i] = 1j; l.append(m)
    m = np.zeros((4, 4), complex); m[0, 0], m[1, 1] = 1, -1; l.append(m)
    m = np.zeros((4, 4), complex); m[0, 0] = m[1, 1] = 1 / math.sqrt(3); m[2, 2] = -2 / math.sqrt(3); l.append(m)
    return [x / 2 for x in l]          # T_a, tr T_a T_b = delta/2


def colour_op(T):
    """T acting on the colour index of a sector block (family outermost): 24 x 24."""
    return np.kron(np.eye(NF), np.kron(T, np.eye(2)))


TC = [colour_op(T) for T in gellmann3()]


def casimir_su3(Ks):
    """Matrix of the su(3) Casimir sum_a ad(T_a)^2 on the real span of the G-orthonormal Ks."""
    n = len(Ks)
    C = np.zeros((n, n))
    out = np.zeros_like(Ks)
    for T in TC:
        A1 = np.array([T @ k - k @ T for k in Ks])
        out = out + np.array([T @ a - a @ T for a in A1])
    F1 = Ks.reshape(n, -1)
    F2 = out.reshape(n, -1)
    C = np.real(F1.conj() @ F2.T)
    return 0.5 * (C + C.T)


def hypercharge_op():
    """Y on a pR row index (T3R + (B-L)/2) and on a pL column index ((B-L)/2): returns (yR, yL) diagonal vectors."""
    yR, yL = np.zeros(24), np.zeros(24)
    for f in range(NF):
        for c in range(4):
            bl = 1 / 3 if c < 3 else -1.0
            for w in range(2):
                t3 = 0.5 if w == 0 else -0.5
                yR[kidx(f, c, w)] = t3 + bl / 2
                yL[kidx(f, c, w)] = bl / 2
    return yR, yL


YR, YL = hypercharge_op()


def nuR_rows():
    return [kidx(f, 3, 0) for f in range(NF)]


def top_entry(K):
    """K[(f=3, c=0, R-up), (f=3, c=0, L-up)]: t_R - t_L entry (Y_u diagonal in the data)."""
    return K[kidx(2, 0, 0), kidx(2, 0, 0)]


def row_block(K, c, a):
    """rows (f, c, a), columns (g, c, alpha) for alpha = 0, 1: nf x 2nf (SU(2)_L-invariant read-out)."""
    rows = [kidx(f, c, a) for f in range(NF)]
    cols = [kidx(g, c, al) for al in range(2) for g in range(NF)]
    return K[np.ix_(rows, cols)]


def neutral_block(K, c, a):
    rows = [kidx(f, c, a) for f in range(NF)]
    cols = [kidx(g, c, a) for g in range(NF)]
    return K[np.ix_(rows, cols)]
