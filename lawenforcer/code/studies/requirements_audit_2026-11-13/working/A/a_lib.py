"""a_lib.py -- Test II-3F (requirements audit, 13 Nov 2026, Agent A). Self-contained numpy library.

Conventions (chosen to match the record's abstract CC basis, SR/scripts/dip_common.py l.1364-1444 and l.1498-1916, so
that the record's V2 can be compared directly):
  - one family: H = C^32, sectors pL (0-7), pR (8-15), aL (16-23), aR (24-31); inside a sector index 2c + al with
    colour c = 0, 1, 2 (quarks), 3 (lepton) and weak al = 0 (T3 = +1/2, 'up'), 1 ('down');
  - nf families: index s*nf + f (kron(one-family, 1_nf));
  - pi(m, qL, qR): particles carry qL / qR on the weak index, antiparticles carry m on the colour index;
  - J X J^-1 = C conj(X) C^T, C swaps p <-> a;
  - Dirac block K = D[pR, pL] (rows (c, a, f) of pR, columns (c, al, f) of pL), D[pL, pR] = K^dag,
    D[aR, aL] = conj K, D[aL, aR] = K^T; Majorana-R block MR = D[aR, pR] (symmetric), D[pR, aR] = MR^dag;
  - the D5 vacuum: MR = w kron(outer(z, z), F), z = e_lepton (x) e_up (the nu_R slot), F complex symmetric 3 x 3.
  - the K-matrix index is (colour, weak, family): K = sum kron(mu_colour, kron(W_weak, Y_family)); in K the weak
    2 x 2 matrix has rows = R-weak index a and columns = L-weak index al.

The fluctuation spans are computed directly (V1: S(a [D, b]); V2: V1 + S((J a J^-1)[A, J b J^-1]), the record's
definitions, dip_common.v1_coords / v2_coords) and compared with the analytic form derived in REPORT_A sec. 2:
   V = Herm(4) (x)_R [ H (x) Y_+' + iH (x) Y_-' ]  (+)  1_4 (x)_R [ H (x) Y_+^l + iH (x) Y_-^l ],
   Y_pm' = ((Y_u - Y_nu) pm (Y_d - Y_e))/2,  Y_pm^l = (Y_nu pm Y_e)/2  (K convention: Y in the (R-up, L-up) slot etc.)
"""
import math
import numpy as np

PI = math.pi
SQ2 = math.sqrt(2.0)
I2, I4 = np.eye(2), np.eye(4)
E_UP, E_DN = np.diag([1.0, 0.0]), np.diag([0.0, 1.0])
SECT = (('p', 'L'), ('p', 'R'), ('a', 'L'), ('a', 'R'))
SECT_NAMES = ('pL', 'pR', 'aL', 'aR')
LEP = 3                      # lepton colour
P_Q = np.diag([1.0, 1.0, 1.0, 0.0])
P_L = np.diag([0.0, 0.0, 0.0, 1.0])
T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2.0 * math.sqrt(6.0))   # the record's T15_COLOUR (dip_common l.2011)


def quat(v):
    """a 1 + b i sigma3 + c i sigma2 + d i sigma1 (the record's quat, dip_common l.1376)."""
    a, b, c, d = v
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


QB = [quat(v) for v in np.eye(4)]          # real basis of H


def herm4_basis():
    """Orthonormal real basis of Hermitian 4x4 matrices (tr(A B) = delta): 16 elements."""
    out = []
    for i in range(4):
        m = np.zeros((4, 4), complex); m[i, i] = 1.0; out.append(m)
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1 / SQ2; out.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j / SQ2; m[j, i] = 1j / SQ2; out.append(m)
    return out


def abstract_idx(s, chi, c, al):
    return SECT.index((s, chi)) * 8 + 2 * c + al


def pi_rep(m, qL, qR):
    P = np.zeros((32, 32), complex)
    blocks = {('p', 'L'): np.kron(I4, qL), ('p', 'R'): np.kron(I4, qR),
              ('a', 'L'): np.kron(m, I2), ('a', 'R'): np.kron(m, I2)}
    for k, sc in enumerate(SECT):
        P[8 * k:8 * k + 8, 8 * k:8 * k + 8] = blocks[sc]
    return P


def one_family():
    N = 32
    Jm = np.zeros((N, N))
    for (s, chi) in SECT:
        s2 = 'a' if s == 'p' else 'p'
        for c in range(4):
            for al in range(2):
                Jm[abstract_idx(s2, chi, c, al), abstract_idx(s, chi, c, al)] = 1.0
    Z4, Z2 = np.zeros((4, 4)), np.zeros((2, 2))
    basis = []
    for r_ in range(4):
        for c_ in range(4):
            for z in (1.0, 1j):
                m = np.zeros((4, 4), complex); m[r_, c_] = z
                basis.append(pi_rep(m, Z2, Z2))
    basis += [pi_rep(Z4, q, Z2) for q in QB]
    basis += [pi_rep(Z4, Z2, q) for q in QB]
    gam = np.zeros(N)
    for k in range(N):
        gam[k] = {('p', 'L'): 1, ('p', 'R'): -1, ('a', 'L'): -1, ('a', 'R'): 1}[SECT[k // 8]]
    return dict(C=Jm.astype(complex), basis=np.array(basis), gamma=gam)


class Geom:
    def __init__(self, nf):
        one = one_family()
        self.nf = nf
        self.n = 32 * nf
        k = lambda A: np.kron(A, np.eye(nf))
        self.C = k(one['C'])
        self.basis = np.array([k(b) for b in one['basis']])
        self.gamma = np.kron(one['gamma'], np.ones(nf))
        n8 = 8 * nf
        self.sl = {nm: slice(i * n8, (i + 1) * n8) for i, nm in enumerate(SECT_NAMES)}
        self.n8 = n8

    def J(self, X):
        return self.C @ np.conj(X) @ self.C.T

    def S_map(self, X):
        Xsa = 0.5 * (X + np.conj(np.swapaxes(X, -1, -2)))
        return Xsa + self.J(Xsa)

    def U_PQ(self, g):
        return np.diag(np.exp(1j * g * self.gamma))

    def operator(self, K=None, MR=None):
        sl = self.sl
        D = np.zeros((self.n, self.n), complex)
        if K is not None:
            D[sl['pR'], sl['pL']] = K
            D[sl['pL'], sl['pR']] = K.conj().T
            D[sl['aR'], sl['aL']] = K.conj()
            D[sl['aL'], sl['aR']] = K.T
        if MR is not None:
            D[sl['aR'], sl['pR']] = MR
            D[sl['pR'], sl['aR']] = MR.conj().T
        return D

    def Kblock(self, X):
        return X[..., self.sl['pR'], self.sl['pL']]

    def MRblock(self, X):
        return X[..., self.sl['aR'], self.sl['pR']]

    def MLblock(self, X):
        return X[..., self.sl['aL'], self.sl['pL']]

    # ---- spans ----
    def v1_generators(self, D):
        """All S(a [D, b]) for a, b over the 40-element real basis of pi(A_F) (the record's V1 generators)."""
        A = self.basis
        Db = D @ A - A @ D
        out = []
        for i in range(len(A)):
            out.append(self.S_map(A[i] @ Db))
        return np.concatenate(out, axis=0)

    def v2_samples(self, V1ops, nsamp, rng):
        """S((J a J^-1)[A, J b J^-1]) for random A in span(V1ops) and random a, b in the basis."""
        JA = self.J(self.basis)
        out = []
        r1 = len(V1ops)
        for _ in range(nsamp):
            z = rng.standard_normal(r1)
            A = np.tensordot(z, V1ops, axes=1)
            Ja = JA[rng.integers(0, len(JA))]
            Jb = JA[rng.integers(0, len(JA))]
            out.append(self.S_map(Ja @ (A @ Jb - Jb @ A)))
        return np.array(out)


# ---- real coordinates of operators / K-matrices ----
def rvec(M):
    M = np.asarray(M)
    return np.concatenate([M.real.reshape(M.shape[:-2] + (-1,)), M.imag.reshape(M.shape[:-2] + (-1,))], axis=-1)


def odd_coords(geom, X):
    """Real coordinates of a stack of odd Hermitian J-real operators: (K, MR, ML) blocks (complete for such X)."""
    return np.concatenate([rvec(geom.Kblock(X)), rvec(geom.MRblock(X)), rvec(geom.MLblock(X))], axis=-1)


def odd_coords_hs(geom, X):
    """Hilbert-Schmidt-isometric real coordinates (2 K, sqrt2 MR, sqrt2 ML): ||coords||^2 = Tr(X^dag X) for odd
    Hermitian J-real X (K appears in 4 blocks, MR and ML in 2 each); the record's menu coordinates are also isometric."""
    return np.concatenate([2.0 * rvec(geom.Kblock(X)), SQ2 * rvec(geom.MRblock(X)), SQ2 * rvec(geom.MLblock(X))],
                          axis=-1)


def orth_rows(R, rel=1e-10):
    """Orthonormal basis (columns) of the row space of R; returns (Q, singular values, rank)."""
    U, s, Vt = np.linalg.svd(np.asarray(R, float), full_matrices=False)
    if len(s) == 0 or s[0] == 0:
        return np.zeros((R.shape[1], 0)), s, 0
    r = int(np.sum(s > rel * s[0]))
    return Vt[:r].T.copy(), s, r


def principal_sine(Q, Qp):
    """Sine of the largest principal angle between span(Qp) and span(Q) (Q, Qp orthonormal columns)."""
    if Qp.shape[1] == 0:
        return 0.0
    R = Qp - Q @ (Q.T @ Qp)
    return float(np.linalg.svd(R, compute_uv=False)[0])


def outside(Q, v):
    nv = np.linalg.norm(v)
    return 0.0 if nv == 0 else float(np.linalg.norm(v - Q @ (Q.T @ v)) / nv)


# ---- Yukawa data -> K and the analytic V ----
def K_of(Yu, Yd, Ynu, Ye):
    """D_F Dirac block (K convention): quarks (Y_u, Y_d), leptons (Y_nu, Y_e) in the (R-up, L-up), (R-dn, L-dn) slots."""
    return (np.kron(P_Q, np.kron(E_UP, Yu) + np.kron(E_DN, Yd))
            + np.kron(P_L, np.kron(E_UP, Ynu) + np.kron(E_DN, Ye)))


def analytic_V(Yu, Yd, Ynu, Ye):
    """Spanning set (list of K matrices) of V = Herm(4) (x) [H Y+' + iH Y-'] + 1_4 (x) [H Y+^l + iH Y-^l]."""
    Ypp = 0.5 * ((Yu - Ynu) + (Yd - Ye))
    Ypm = 0.5 * ((Yu - Ynu) - (Yd - Ye))
    Ylp = 0.5 * (Ynu + Ye)
    Ylm = 0.5 * (Ynu - Ye)
    mats, tags = [], []
    for mi, mu in enumerate(herm4_basis()):
        for qi, q in enumerate(QB):
            mats.append(np.kron(mu, np.kron(q, Ypp))); tags.append(('h4', mi, 'H', qi))
            mats.append(np.kron(mu, np.kron(1j * q, Ypm))); tags.append(('h4', mi, 'iH', qi))
    for qi, q in enumerate(QB):
        mats.append(np.kron(I4, np.kron(q, Ylp))); tags.append(('lep', 0, 'H', qi))
        mats.append(np.kron(I4, np.kron(1j * q, Ylm))); tags.append(('lep', 0, 'iH', qi))
    return np.array(mats), tags


# ---- block helpers on K (24 x 24 for nf = 3): index (c, a/al, f) ----
def kidx(c, w, f, nf):
    return (2 * c + w) * nf + f


def colour_blocks(K, nf):
    """K[c_row, c_col] as (8? no) -> returns array (4, 4, 2nf, 2nf) of colour blocks (weak (x) family inside)."""
    m = 2 * nf
    return K.reshape(4, m, 4, m).transpose(0, 2, 1, 3)


def from_colour_blocks(B, nf):
    m = 2 * nf
    return B.transpose(0, 2, 1, 3).reshape(4 * m, 4 * m)


def project_colour_singlet(K, nf):
    """Orthogonal (Hilbert-Schmidt) projection onto the SU(3)_c-singlet part: colour-diagonal, equal quark blocks."""
    B = colour_blocks(K, nf)
    out = np.zeros_like(B)
    q = (B[0, 0] + B[1, 1] + B[2, 2]) / 3.0
    for c in range(3):
        out[c, c] = q
    out[3, 3] = B[3, 3]
    return from_colour_blocks(out, nf)


def project_octet(K, nf):
    """Projection onto the colour-octet part: quark-quark block minus its trace part."""
    B = colour_blocks(K, nf)
    out = np.zeros_like(B)
    q = (B[0, 0] + B[1, 1] + B[2, 2]) / 3.0
    for c in range(3):
        for d in range(3):
            out[c, d] = B[c, d] - (q if c == d else 0)
    return from_colour_blocks(out, nf)


def project_lq(K, nf):
    """Projection onto the leptoquark (quark-lepton off-diagonal colour) part."""
    B = colour_blocks(K, nf)
    out = np.zeros_like(B)
    for c in range(3):
        out[c, 3] = B[c, 3]
        out[3, c] = B[3, c]
    return from_colour_blocks(out, nf)


def nuR_rows(K, nf):
    """The nu_R rows of K: rows (lepton, R-up, f), f = 0..nf-1 (nf x 8nf)."""
    rows = [kidx(LEP, 0, f, nf) for f in range(nf)]
    return K[..., rows, :]


# ---- the spectral density and its exact quadratic form at the D5 vacuum ----
def cutoff(name):
    """(f, F, Fprime, f2) for a positive cutoff; F(m) = int_m^inf (v - m) f(v) dv, F'(m) = -int_m^inf f."""
    if name == 'heat':
        f = lambda u: np.exp(-u)
        F = lambda m: np.exp(-m)
        Fp = lambda m: -np.exp(-m)
        f2 = 1.0
    elif name == 'cm3':                     # completely monotone (1+u)^-3
        f = lambda u: (1.0 + u) ** -3
        F = lambda m: 0.5 / (1.0 + m)
        Fp = lambda m: -0.5 / (1.0 + m) ** 2
        f2 = 0.5
    else:
        raise ValueError(name)
    return f, F, Fp, f2


def density(D, F):
    """(1/4 pi^2) sum over spec(D^2) of F (Lambda = 1)."""
    ev = np.linalg.eigvalsh(0.5 * (D + D.conj().T))
    return float(np.sum(F(ev ** 2))) / (4 * PI * PI)


def takagi_like(F):
    """SVD of F: F = sum s_k u_k p_k^dag; returns s, P (columns p_k = right singular vectors), U (left)."""
    U, s, Vh = np.linalg.svd(F)
    return s, Vh.conj().T, U


def box_beta(s, w, cut, order='exact'):
    """beta_k = F'(w^2 s_k^2) - F'(0) = int_0^{w^2 s^2} f (exact) or f(0) w^2 s^2 (leading order); Lambda = 1."""
    f, Fc, Fp, f2 = cutoff(cut)
    x = (w * np.asarray(s)) ** 2
    if order == 'lo':
        return f(0.0) * x
    return Fp(x) - Fp(0.0)


def quad_form_closed(Ks, nf, F, w, cut, order='exact'):
    """Closed-form quadratic form of the density in the Dirac block at the D5 vacuum (REPORT_A sec. 3):
       Q(K) = (1/pi^2) [ -f2 Tr(K^dag K) + sum_k beta_k ||K^dag p_k||^2 ].
    Returns the real symmetric matrices (Kform = Re Tr(K_i^dag K_j), Bform = sum_k beta_k Re <K_i^dag p_k, K_j^dag p_k>)
    on the real span of the given K matrices (no 1/pi^2)."""
    Ks = np.asarray(Ks)
    n = len(Ks)
    flat = Ks.reshape(n, -1)
    G = np.real(flat.conj() @ flat.T)
    s, P, U = takagi_like(F)
    beta = box_beta(s, w, cut, order)
    R = nuR_rows(Ks, nf)                     # (n, nf, 8nf)
    B = np.zeros((n, n))
    for k in range(nf):
        v = np.einsum('f,nfj->nj', P[:, k].conj(), R)       # p_k^dag R : row vector; ||K^dag p||^2 = ||R^dag p||^2
        B += beta[k] * np.real(v.conj() @ v.T)
    return G, B, beta


def gen_eig(B, G, tol=1e-12):
    """Generalised eigenproblem B x = lam G x on the span where G > 0 (G symmetric PSD)."""
    ev, V = np.linalg.eigh(G)
    keep = ev > tol * ev.max()
    W = V[:, keep] / np.sqrt(ev[keep])
    lam, Z = np.linalg.eigh(W.T @ B @ W)
    return lam, W @ Z


# ---- Yukawa read-out ----
def yukawa_blocks(K, nf):
    """For a K matrix: the (R-up, L-up) and (R-dn, L-dn) family blocks for quark colour 0 and the lepton colour, and
    the off-diagonal weak blocks (charged components)."""
    out = {}
    for name, c in (('q', 0), ('l', LEP)):
        for wn, (a, al) in (('uu', (0, 0)), ('dd', (1, 1)), ('ud', (0, 1)), ('du', (1, 0))):
            rows = [kidx(c, a, f, nf) for f in range(nf)]
            cols = [kidx(c, al, f, nf) for f in range(nf)]
            out[name + wn] = K[np.ix_(rows, cols)]
    return out
