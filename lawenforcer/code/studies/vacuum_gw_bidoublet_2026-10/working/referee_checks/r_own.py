"""Referee's own 80-field one-loop potential (no bd_common, gw_common, e2e_common or ro_common code is used here).

Fields x in R^80: x[:72] = q with H = sum_A q_A Hb_A (own natural basis of Sym^2(C^8): E_ii/sqrt2 and (E_ij + E_ji)/2,
times 1 and i; Re tr(Hb_A^dag Hb_B) = delta_AB/2, so |q|^2 = 2 |H|_F^2), x[72:] = phi with Phi = sum_A phi_A Cb_A
(Cb = E_ab times 1 and i; |phi| = |Phi|_F). These coordinates are the record's (checked in r2 against the stored states).

V_eff(x; mu) = (1/2) x.M2.x + lam(x,x,x,x)/24 + V_s + V_v + V_F + wall, with
 - V_s = sum f(eig S, 1, 3/2), S = M2 + (1/2) lam.(x x)   (80 x 80; a negative eigenvalue enters as x^2 (ln|x|/mu^2 - 3/2));
 - V_v = sum f(eig M_V^2, 3, 5/6), M_V^2_XY = g_X g_Y <d_X x, d_Y x>, own generators (Gram-Schmidt of seeded random
   traceless Hermitian matrices, tr T_a T_b = delta_ab/2) acting as H -> U H U^T on C^4 (x) C^2_R, Phi -> U_L Phi U_R^dag;
 - V_F = sum f(eig M M^dag, -2, 3/2), M = [[0, D], [D^T, yM H]], D = (yD/sqrt2) 1_4 (x) conj(Phi) (16 Weyl), with yM and
   yD read off the run Yukawa tensor (r2 checks that Y(t) has exactly this two-coupling form);
 - wall = K sum (eig(M0 M0^dag) - 1)_+^2, M0 at the matching-scale couplings yM0 = sqrt8 g0, yD0 = g0, K = 1e4.
f(m2, n, C) = n m2^2 (ln(|m2|/mu^2) - C)/(64 pi^2). The quartic uses every nonzero entry of lam (no threshold).
"""
import sys
import numpy as np
import scipy.sparse as sp

P64 = 64*np.pi**2
G0 = 0.53513
YM0 = np.sqrt(8)*G0
YD0 = G0
K_WALL = 1e4


def E(n, i, j):
    M = np.zeros((n, n), complex)
    M[i, j] = 1
    return M


def h_basis():
    out = []
    for i in range(8):
        for j in range(i, 8):
            M = np.zeros((8, 8), complex)
            if i == j:
                M[i, i] = 1/np.sqrt(2)
            else:
                M[i, j] = M[j, i] = 0.5
            out.append(M)
            out.append(1j*M)
    return np.array(out)


HB = h_basis()                                     # (72, 8, 8)
CB = np.array([E(2, a, b)*ph for a in range(2) for b in range(2) for ph in (1, 1j)])   # (8, 2, 2)


def H_of(q):
    return np.tensordot(q, HB, axes=(0, 0))


def Phi_of(p):
    return np.tensordot(p, CB, axes=(0, 0))


def q_of(H):
    return 2*np.real(np.einsum('aij,ij->a', np.conj(HB), H))


def p_of(Phi):
    return np.real(np.einsum('aij,ij->a', np.conj(CB), Phi))


def herm_basis(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n*n - 1:
        X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        X = (X + X.conj().T)/2
        X -= np.trace(X)/n*np.eye(n)
        for Yb in out:
            X -= 2*np.real(np.trace(Yb @ X))*Yb
        nr = np.sqrt(2*np.real(np.trace(X @ X)))
        if nr > 1e-8:
            out.append(X/nr)
    return out


def generators(sign_phiR=-1, conjR=False):
    """21 real 80 x 80 matrices th_X with d_X x = th_X x, and their group index (0 SU(4), 1 SU(2)_L, 2 SU(2)_R).
    Default: H -> U H U^T, Phi -> U_L Phi U_R^dag (d Phi = -i T_L Phi; d Phi = +i Phi T_R).
    sign_phiR/conjR: alternatives for the test of the representation in r2."""
    I2, I4 = np.eye(2), np.eye(4)
    out, grp = [], []

    def mat(dH, dP):
        th = np.zeros((80, 80))
        for B in range(72):
            th[:72, B] = q_of(dH(HB[B]))
            th[72:, B] = 0.0
        for B in range(8):
            th[72:, 72 + B] = p_of(dP(CB[B]))
        return th
    for T in herm_basis(4, 2101):
        tE = -1j*np.kron(T, I2)
        out.append(mat(lambda H, tE=tE: tE @ H + H @ tE.T, lambda P: 0*P))
        grp.append(0)
    for T in herm_basis(2, 2102):
        tL = -1j*T
        out.append(mat(lambda H: 0*H, lambda P, tL=tL: tL @ P))
        grp.append(1)
    for T in herm_basis(2, 2103):
        tE = -1j*np.kron(I4, T)
        tR = -1j*(T.conj() if conjR else T)
        out.append(mat(lambda H, tE=tE: tE @ H + H @ tE.T, lambda P, tR=tR: sign_phiR*(P @ tR)))
        grp.append(2)
    return np.array(out), np.array(grp)


TH, GRP = generators()


def yukawa_tensor(yM, yD):
    """Own Y_A (16 x 16) with M = sum_A x_A Y_A of the form in the module docstring."""
    Y = np.zeros((80, 16, 16), complex)
    for A in range(72):
        Y[A, 8:, 8:] = yM*HB[A]
    for A in range(8):
        D = (yD/np.sqrt(2))*np.kron(np.eye(4), np.conj(CB[A]))
        Y[72 + A, :8, 8:] = D
        Y[72 + A, 8:, :8] = D.T
    return Y


def couplings_of(Y):
    """yM and yD from a Yukawa tensor of the two-coupling form, and the residual of that form (relative)."""
    yM = float(np.real(np.vdot(yukawa_tensor(1.0, 0.0)[:72], Y[:72]))/np.real(np.vdot(yukawa_tensor(1.0, 0.0)[:72],
                                                                                         yukawa_tensor(1.0, 0.0)[:72])))
    YD1 = yukawa_tensor(0.0, 1.0)[72:]
    yD = float(np.real(np.vdot(YD1, Y[72:]))/np.real(np.vdot(YD1, YD1)))
    res = float(np.max(np.abs(Y - yukawa_tensor(yM, yD)))/np.max(np.abs(Y)))
    return yM, yD, res


def fcw(e, mu2, n, C, clip):
    e = np.asarray(e, float)
    if clip:
        e = np.clip(e, 0, None)
    a = np.abs(e)
    out = np.zeros_like(e)
    m = a > 1e-300
    out[m] = n*e[m]**2*(np.log(a[m]/mu2) - C)/P64
    return out


def dfcw(e, mu2, n, C, clip):
    e = np.asarray(e, float)
    if clip:
        e = np.clip(e, 0, None)
    a = np.abs(e)
    out = np.zeros_like(e)
    m = a > 1e-300
    out[m] = n*e[m]*(2*np.log(a[m]/mu2) - 2*C + 1)/P64
    return out


class Own:
    def __init__(self, lam, yM, yD, g, t, M2=None, wall=True, L=None):
        self.L = L if L is not None else sp.csr_matrix(np.ascontiguousarray(lam).reshape(6400, 6400))
        self.LT = self.L.T.tocsr()
        self.Y = yukawa_tensor(yM, yD)
        self.Y0 = yukawa_tensor(YM0, YD0)
        self.Yf = self.Y.reshape(80, 256)
        self.Y0f = self.Y0.reshape(80, 256)
        g = np.asarray(g, float)
        self.wTH = g[GRP][:, None, None]*TH                       # (21, 80, 80)
        self.wTHf = self.wTH.reshape(21*80, 80)
        self.mu2 = float(np.exp(2*t))
        self.M2 = np.zeros((80, 80)) if M2 is None else np.asarray(M2, float)
        self.wall = wall
        self.V0 = float(np.sum(fcw(np.linalg.eigvalsh(self.M2), self.mu2, 1.0, 1.5, False)))

    def batch(self, X, parts=False):
        X = np.asarray(X, float)
        if X.ndim == 1:
            X = X[:, None]
        n = X.shape[1]
        XX = np.einsum('an,bn->abn', X, X).reshape(6400, n)
        LQ = np.asarray(self.L @ XX)                              # (6400, n): lam_{ab cd} x_c x_d
        LQr = LQ.reshape(80, 80, n)
        M2X = self.M2 @ X
        Vt = np.einsum('kn,kn->n', XX, LQ)/24 + 0.5*np.einsum('an,an->n', X, M2X)
        Gt = np.einsum('abn,bn->an', LQr, X)/6 + M2X
        # scalars
        S = self.M2[None] + np.moveaxis(LQr, 2, 0)/2               # (n, 80, 80)
        e, U = np.linalg.eigh(S)
        Vs = fcw(e, self.mu2, 1.0, 1.5, False).sum(axis=1)
        Wm = np.einsum('nai,ni,nbi->nab', U, dfcw(e, self.mu2, 1.0, 1.5, False), U)
        GW_ = np.asarray(self.LT @ Wm.reshape(n, 6400).T)          # (6400, n): sum_ab W_ab lam_{ab ed}
        Gs = np.einsum('edn,dn->en', GW_.reshape(80, 80, n), X)
        # vectors
        A = np.einsum('xab,bn->nxa', self.wTH, X)                  # (n, 21, 80)
        MV = A @ np.swapaxes(A, 1, 2)
        e, U = np.linalg.eigh(MV)
        Vv = fcw(e, self.mu2, 3.0, 5/6, True).sum(axis=1)
        F = np.einsum('nxi,ni,nyi->nxy', U, dfcw(e, self.mu2, 3.0, 5/6, True), U)
        B = F @ A                                                  # (n, 21, 80)
        Gv = 2*np.einsum('xae,nxa->en', self.wTH, B)
        # fermions
        M = np.einsum('an,aij->nij', X, self.Y)
        K = M @ np.conj(np.swapaxes(M, 1, 2))
        e, U = np.linalg.eigh(K)
        Vf = fcw(e, self.mu2, -2.0, 1.5, True).sum(axis=1)
        Fm = np.einsum('nik,nk,njk->nij', U, dfcw(e, self.mu2, -2.0, 1.5, True), np.conj(U))
        FM = Fm @ M
        Gf = 2*np.real(np.einsum('nij,aij->an', FM, np.conj(self.Y)))
        V = Vt + Vs + Vv + Vf
        G = Gt + Gs + Gv + Gf
        Vw = np.zeros(n)
        if self.wall:
            M0 = np.einsum('an,aij->nij', X, self.Y0)
            K0 = M0 @ np.conj(np.swapaxes(M0, 1, 2))
            e, U = np.linalg.eigh(K0)
            xp = np.clip(e - 1.0, 0, None)
            Vw = K_WALL*np.sum(xp**2, axis=1)
            Fw = np.einsum('nik,nk,njk->nij', U, 2*K_WALL*xp, np.conj(U))
            Gw = 2*np.real(np.einsum('nij,aij->an', Fw @ M0, np.conj(self.Y0)))
            V = V + Vw
            G = G + Gw
        if parts:
            return V, G, dict(tree=Vt, scal=Vs, vec=Vv, ferm=Vf, wall=Vw)
        return V, G

    def __call__(self, x):
        V, G = self.batch(x)
        return float(V[0]), G[:, 0]

    def hess_block(self, x, idx, rel=1e-5):
        """Central differences of the analytic gradient (own), symmetrised; idx a list of coordinates."""
        idx = list(idx)
        h = rel*float(np.linalg.norm(x))
        cols = []
        for a in idx:
            e_ = np.zeros(80)
            e_[a] = h
            cols += [x + e_, x - e_]
        _, G = self.batch(np.array(cols).T)
        Hm = np.array([(G[:, 2*j] - G[:, 2*j + 1])/(2*h) for j in range(len(idx))]).T[idx, :]
        return (Hm + Hm.T)/2


# ---------------------------------------------------------------- classification (own)
def light_R_dir(H):
    """Eigen-decomposition (ascending) of the colour trace B_c of H H^dag (2 x 2 in the weak-R index). For a rank-one H
    the column U[:, 0] (smaller eigenvalue) is the R slot that H leaves empty: the light-R direction of Phi."""
    G = H @ H.conj().T
    Bc = sum(G[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    w, U = np.linalg.eigh(Bc)
    return U, w


def classify(x):
    q, p = x[:72], x[72:]
    n2 = float(x @ x)
    H = H_of(q)
    s = np.linalg.svd(H, compute_uv=False)
    Phi = Phi_of(p)
    sp_ = np.linalg.svd(Phi, compute_uv=False)
    out = dict(norm=float(np.sqrt(n2)), phi_share=float(p @ p)/n2, H_sv=(s/max(s[0], 1e-300)).round(5).tolist()[:5],
               phi_sv=sp_.tolist())
    if s[0] > 1e-12*np.sqrt(n2):
        U, sv, Vh = np.linalg.svd(H)
        v = U[:, 0].reshape(4, 2)
        sw = np.linalg.svd(v, compute_uv=False)**2
        out['rank_one'] = bool(s[1]/s[0] < 1e-4)
        out['schmidt_delta'] = float(sw[0]*sw[1]/np.sum(sw)**2)
        G = H @ H.conj().T
        A = np.einsum('iaja->ij', G.reshape(4, 2, 4, 2))
        out['colour_marg'] = np.sort(np.linalg.eigvalsh(A)/np.trace(G).real)[::-1].round(4).tolist()
        Hm = H.reshape(4, 2, 4, 2)
        out['sextet_frac'] = float(np.sum(np.abs((Hm - Hm.transpose(2, 1, 0, 3))/2)**2)/np.sum(np.abs(H)**2))
        Uw, w = light_R_dir(H)
        if p @ p > 0:
            out['phi_in_light_R'] = float(np.linalg.norm(Phi @ Uw[:, 0])**2/np.linalg.norm(Phi)**2)
    out['fermion_max_Y0'] = float(np.linalg.svd(np.einsum('a,aij->ij', x, yukawa_tensor(YM0, YD0)),
                                                compute_uv=False)[0])
    return out


def h_type(c):
    if c.get('rank_one') and c.get('schmidt_delta', 1) < 1e-6:
        return 'D5orb'
    hs = c['H_sv']
    if len(hs) >= 5 and min(hs[:4]) > 0.999 and hs[4] < 1e-3 and c['colour_marg'][3] > 0.249:
        return 'C4'
    return 'other'
