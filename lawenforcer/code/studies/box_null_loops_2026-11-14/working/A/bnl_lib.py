"""bnl_lib.py -- Test BNL (14 Nov 2026), Agent A: one-loop Coleman-Weinberg Hessian on the box-null sector at D5.

Conventions (a_lib's, AUD/working/A/a_lib.py docstring): one family H = C^32, sectors pL, pR, aL, aR; inside a sector
index (2c + al)*nf + f (colour c = 0,1,2 quarks, 3 lepton; weak al = 0 up, 1 down; family f innermost).
Dirac block K = D[pR, pL]; Majorana block M = D[aR, pR] (symmetric). D5: M0 = c_M phi_w Hbasis_w (x) Fhat, Hbasis_w =
E_66/sqrt2 (the nu_R slot z = e_lepton (x) e_up, index 6), Fhat = F/|F|.

Fields (real coordinates, orthonormal):
  Dirac a:    K = sum_a phi_a K_a (K_a G-orthonormal, Re Tr K_a^dag K_b = delta), Yukawa block k_a = c_D K_a;
  Majorana A: H = sum_A phi_A Hbasis_A (x) Fhat (P2's 72-element Sym^2(C^8) basis, |Hbasis_A|^2 = 1/2, so the
              coordinate metric is 2|H|^2), Yukawa block m_A = c_M Hbasis_A (x) Fhat.
  CCM / universal normalisation: c_D = sqrt2 g, c_M = sqrt8 g (Tr_HF D_a^2 = 8 g^2 for every field).
  P2 Part B (one-family control): c_D = g, c_M = sqrt8 g.
Tree potential (P2's convention, fermion-induced tensor): V = Tr_HF(D^4)/(16 g^2)
   = [Tr((K^dag K)^2)/4 + Tr(K^dag M^dag M K)/2 + Tr((M^dag M)^2)/8]/g^2   (K, M the Yukawa blocks).
Gauge: U = pi(u) J pi(u) J^-1, D -> U D U^dag:  dK = -i[conj(T4) (x) 1, K] + i (1 (x) T_R) K - i K (1 (x) T_L),
  dM = i (V' M + M V'^T), V' = T4 (x) 1 - 1 (x) conj(T_R); generators tr T^2 = 1/2; one coupling g.
  M_V^2_XY = g^2 [Re Tr(d_X K^dag d_Y K) + 2 Re Tr(d_X H^dag d_Y H)] (unit coordinates).
One-loop: V1 = sum_species w Tr f(M^2): scalars w = 1, vectors w = 3 (Landau), fermions -Tr_HF f(D^2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import math
import numpy as np

DEPS = str(_REPO / "code/scripts/_deps")
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
import scipy.special as sps

PI = math.pi
SQ2 = math.sqrt(2.0)
PI16 = 16 * PI * PI
G_R = 0.540761338153
LEP = 3
I2, I4 = np.eye(2), np.eye(4)
E_UP, E_DN = np.diag([1.0, 0.0]), np.diag([0.0, 1.0])
P_Q = np.diag([1.0, 1.0, 1.0, 0.0])
P_L = np.diag([0.0, 0.0, 0.0, 1.0])
T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2.0 * math.sqrt(6.0))


def quat(v):
    a, b, c, d = v
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


QB = [quat(v) for v in np.eye(4)]


def herm4_basis():
    out = []
    for i in range(4):
        m = np.zeros((4, 4), complex); m[i, i] = 1.0; out.append(m)
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1 / SQ2; out.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j / SQ2; m[j, i] = 1j / SQ2; out.append(m)
    return out


def su(n):
    """p2_common.su: Hermitian generators, tr T_a T_b = delta/2."""
    def E(i, j):
        M = np.zeros((n, n), complex); M[i, j] = 1; return M
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            out.append((E(i, j) + E(j, i)) / 2); out.append((-1j * E(i, j) + 1j * E(j, i)) / 2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return out


def kidx(c, w, f, nf):
    return (2 * c + w) * nf + f


def hbasis8():
    """P2's Sym^2(C^8) real basis (p2_common.py l.98-102): 72 elements, |H_A|_HS^2 = 1/2; index (i, j>=i, phase)."""
    out, tags = [], []
    for i in range(8):
        for j in range(i, 8):
            B = np.zeros((8, 8), complex); B[i, j] += 1
            if j != i:
                B[j, i] += 1
            c = 1 / SQ2 if i == j else 0.5
            for ph in (1, 1j):
                out.append(ph * c * B); tags.append((i, j, ph))
    return np.array(out), tags


HB8, HB8_TAGS = hbasis8()
IW = HB8_TAGS.index((6, 6, 1))          # the D5 direction E_66/sqrt2


def rvec(M):
    M = np.asarray(M)
    return np.concatenate([M.real.reshape(M.shape[:-2] + (-1,)), M.imag.reshape(M.shape[:-2] + (-1,))], axis=-1)


def orthoK(Ks, rel=1e-9):
    """G-orthonormal real basis (Re Tr K_i^dag K_j = delta) of the real span of Ks."""
    Ks = np.asarray(Ks)
    R = rvec(Ks)
    U, s, Vt = np.linalg.svd(R, full_matrices=False)
    r = int(np.sum(s > rel * s[0]))
    N = Ks.shape[1] * Ks.shape[2]
    Q = Vt[:r]
    return (Q[:, :N] + 1j * Q[:, N:]).reshape(r, Ks.shape[1], Ks.shape[2])


def gram(A, B=None):
    B = A if B is None else B
    return np.real(np.einsum('aij,bij->ab', np.conj(A), B))


# ------------------------------------------------------------------------------------------------ arenas
def arena_V_mats(Yu, Yd, Ynu, Ye):
    """a_lib.analytic_V: V = Herm(4) (x) [H Y+' + iH Y-'] (+) 1_4 (x) [H Y+^l + iH Y-^l]."""
    Ypp = 0.5 * ((Yu - Ynu) + (Yd - Ye)); Ypm = 0.5 * ((Yu - Ynu) - (Yd - Ye))
    Ylp = 0.5 * (Ynu + Ye); Ylm = 0.5 * (Ynu - Ye)
    mats = []
    for mu in herm4_basis():
        for q in QB:
            mats.append(np.kron(mu, np.kron(q, Ypp))); mats.append(np.kron(mu, np.kron(1j * q, Ypm)))
    for q in QB:
        mats.append(np.kron(I4, np.kron(q, Ylp))); mats.append(np.kron(I4, np.kron(1j * q, Ylm)))
    return np.array(mats)


def arena_F_mats(Yu, Yd, Ynu, Ye):
    """REF_A r4_iv_free.py l.155-173 (part B) in a_lib's index convention: F = 1_4 (x) W(Y1,Y2) (+) Herm_0(4) (x)
    W(Y3,Y4), W(Ya,Yb) = H (Ya+Yb)/2 + iH (Ya-Yb)/2, family matrices from the data with one common composition."""
    TQ, TL = T15[0, 0], T15[3, 3]
    Y1 = (TL * Yu - TQ * Ynu) / (TL - TQ); Y3 = (Yu - Ynu) / (TQ - TL)
    Y2 = (TL * Yd - TQ * Ye) / (TL - TQ); Y4 = (Yd - Ye) / (TQ - TL)
    mats = []
    for q in QB:
        mats.append(np.kron(I4, np.kron(q, (Y1 + Y2) / 2))); mats.append(np.kron(I4, np.kron(1j * q, (Y1 - Y2) / 2)))
    for mu in herm4_basis():
        mu0 = mu - np.trace(mu) / 4 * I4
        if np.linalg.norm(mu0) < 1e-12:
            continue
        for q in QB:
            mats.append(np.kron(mu0, np.kron(q, (Y3 + Y4) / 2)))
            mats.append(np.kron(mu0, np.kron(1j * q, (Y3 - Y4) / 2)))
    return np.array(mats)


def K_SM(Yu, Yd, Ynu, Ye):
    return (np.kron(P_Q, np.kron(E_UP, Yu) + np.kron(E_DN, Yd)) + np.kron(P_L, np.kron(E_UP, Ynu) + np.kron(E_DN, Ye)))


# ------------------------------------------------------------------------------------------------ gauge action
def generators(nf):
    """List of (name, group, action on K, action on M) for su(4) (15), su(2)_L (3), su(2)_R (3)."""
    If = np.eye(nf)
    gens = []
    for T in su(4):
        A = np.kron(np.conj(T), np.kron(I2, If))
        Vp = np.kron(T, np.kron(I2, If))
        gens.append(('su4', 0, A, None, None, Vp))
    for T in su(2):
        L = np.kron(I4, np.kron(T, If))
        gens.append(('su2L', 1, None, None, L, None))
    for T in su(2):
        R = np.kron(I4, np.kron(T, If))
        Vp = -np.kron(I4, np.kron(np.conj(T), If))
        gens.append(('su2R', 2, None, R, None, Vp))
    return gens


def dK(gen, K):
    """Infinitesimal gauge variation of K-blocks (works on stacks (..., n, n))."""
    nm, grp, A, R, L, Vp = gen
    if grp == 0:
        return -1j * (A @ K - K @ A)
    if grp == 1:
        return -1j * (K @ L)
    return 1j * (R @ K)


def dM(gen, M):
    nm, grp, A, R, L, Vp = gen
    if grp == 1:
        return np.zeros_like(M)
    return 1j * (Vp @ M + M @ np.swapaxes(Vp, -1, -2))


# ------------------------------------------------------------------------------------------------ dense H_F (tests, fermions)
def sector_slices(nf):
    n8 = 8 * nf
    return {nm: slice(i * n8, (i + 1) * n8) for i, nm in enumerate(('pL', 'pR', 'aL', 'aR'))}


def operator(nf, K=None, M=None):
    sl = sector_slices(nf)
    shape = (K if K is not None else M).shape[:-2]
    n = 32 * nf
    D = np.zeros(shape + (n, n), complex)
    if K is not None:
        D[..., sl['pR'], sl['pL']] = K
        D[..., sl['pL'], sl['pR']] = np.conj(np.swapaxes(K, -1, -2))
        D[..., sl['aR'], sl['aL']] = np.conj(K)
        D[..., sl['aL'], sl['aR']] = np.swapaxes(K, -1, -2)
    if M is not None:
        D[..., sl['aR'], sl['pR']] += M
        D[..., sl['pR'], sl['aR']] += np.conj(np.swapaxes(M, -1, -2))
    return D


# ------------------------------------------------------------------------------------------------ one-loop functions
class Scheme:
    """Per-real-dof one-loop function f(X), X = mass^2 (dimensionful). Provides f'(X), f''(X) for X >= 0.
    kind: 'ms' (mu2, c), 'P1', 'P3a', 'P4' (cutoff Lam2)."""

    def __init__(self, kind, mu2=None, c=1.5, Lam2=None, label=None):
        self.kind, self.mu2, self.c, self.Lam2 = kind, mu2, c, Lam2
        self.label = label or kind

    def fp(self, X):
        X = np.maximum(np.asarray(X, float), 0.0)
        out = np.zeros_like(X)
        if self.kind == 'ms':
            nz = X > 0
            out[nz] = X[nz] * (2 * np.log(X[nz] / self.mu2) - 2 * self.c + 1) / (64 * PI * PI)
            return out
        L2 = self.Lam2
        x = X / L2
        if self.kind == 'P1':
            nz = x > 0
            out[:] = 1.0
            out[nz] = x[nz] * np.log(x[nz] / (1 + x[nz])) + 1.0
            return L2 * out / (32 * PI * PI)
        if self.kind == 'P3a':
            # g = -E3(x)/(32 pi^2) -> g' = E2(x)/(32 pi^2); E2(0) = 1
            return L2 * sps.expn(2, x) / (32 * PI * PI)
        if self.kind == 'P4':
            def gp(y):
                o = np.zeros_like(y); nz = y > 0
                o[nz] = y[nz] * (np.log(y[nz]) - 1.0)
                return o / (32 * PI * PI)
            return L2 * (gp(x) - 2 * gp(x + 1) + gp(x + 2))
        raise ValueError(self.kind)

    def fpp(self, X, floor):
        """f''(X); X below floor is replaced by floor (IR guard; the couplings of such pairs are checked to vanish)."""
        X = np.maximum(np.asarray(X, float), floor)
        if self.kind == 'ms':
            return (2 * np.log(X / self.mu2) - 2 * self.c + 3) / (64 * PI * PI)
        x = X / self.Lam2
        if self.kind == 'P1':
            return (np.log(x / (1 + x)) + 1 / (1 + x)) / (32 * PI * PI)
        if self.kind == 'P3a':
            return -sps.exp1(x) / (32 * PI * PI)
        if self.kind == 'P4':
            return (np.log(x) - 2 * np.log(x + 1) + np.log(x + 2)) / (32 * PI * PI)
        raise ValueError(self.kind)

    def fp_shift(self, X):
        """f'(X) - f'(0), evaluated without the Lambda^2 constant (no catastrophic cancellation in differences)."""
        X = np.maximum(np.asarray(X, float), 0.0)
        if self.kind == 'ms':
            return self.fp(X)
        L2 = self.Lam2
        x = X / L2
        out = np.zeros_like(x)
        nz = x > 0
        if self.kind == 'P1':
            out[nz] = x[nz] * np.log(x[nz] / (1 + x[nz]))
        elif self.kind == 'P3a':
            out[nz] = np.expm1(-x[nz]) - x[nz] * sps.exp1(x[nz])
        elif self.kind == 'P4':
            xx = x[nz]
            g0 = xx * (np.log(xx) - 1.0)
            g1 = (xx + 1) * np.log1p(xx) - xx                       # gp(x+1) - gp(1)
            g2 = xx * np.log(2.0) + (xx + 2) * np.log1p(xx / 2) - xx  # gp(x+2) - gp(2)
            out[nz] = g0 - 2 * g1 + g2
        else:
            raise ValueError(self.kind)
        return L2 * out / (32 * PI * PI)

    def fp0(self):
        return float(self.fp(np.array([0.0]))[0])

    def fp_dd(self, X, Y, floor):
        """Divided difference of f': (f'(X) - f'(Y))/(X - Y) (constant-free numerator), f''((X+Y)/2) when close."""
        X = np.asarray(X, float); Y = np.asarray(Y, float)
        Xb, Yb = np.broadcast_arrays(X, Y)
        out = np.empty(Xb.shape)
        diff = Xb - Yb
        scale = np.maximum(np.maximum(np.abs(Xb), np.abs(Yb)), floor)
        close = np.abs(diff) <= 1e-7 * scale
        out[close] = self.fpp(0.5 * (Xb[close] + Yb[close]), floor)
        far = ~close
        out[far] = (self.fp_shift(Xb[far]) - self.fp_shift(Yb[far])) / diff[far]
        return out


def ferm_kernel(lam, sch, floor):
    """Divided differences of G'(lam), G(lam) = f(lam^2) (fermion weight -1 applied by the caller):
    G'(l) = 2 l f'(l^2); G''(l) = 2 f'(l^2) + 4 l^2 f''(l^2)."""
    lam = np.asarray(lam, float)
    c0 = sch.fp0()                                  # f'(0): the linear part 2 lam f'(0) has divided difference 2 f'(0)
    Gp = 2 * lam * sch.fp_shift(lam ** 2)
    L1, L2 = np.meshgrid(lam, lam, indexing='ij')
    G1, G2 = np.meshgrid(Gp, Gp, indexing='ij')
    diff = L1 - L2
    scale = np.maximum(np.maximum(np.abs(L1), np.abs(L2)), math.sqrt(floor))
    close = np.abs(diff) <= 1e-7 * scale
    out = np.empty_like(L1)
    out[~close] = 2 * c0 + (G1[~close] - G2[~close]) / diff[~close]
    lm = 0.5 * (L1[close] + L2[close])
    out[close] = 2 * c0 + 2 * sch.fp_shift(lm ** 2) + 4 * lm ** 2 * sch.fpp(lm ** 2, floor)
    return out


# ------------------------------------------------------------------------------------------------ the model
class Model:
    def __init__(self, Kunit, F, nf, g, cD, cM, phi_w=1.0, Hunit=None):
        """Kunit: (nD, 8nf, 8nf) G-orthonormal Dirac directions; F: nf x nf Majorana family matrix (normalised here)."""
        self.nf, self.g, self.cD, self.cM, self.phi_w = nf, g, cD, cM, phi_w
        self.Fhat = np.asarray(F, complex) / np.linalg.norm(F)
        self.KU = np.asarray(Kunit)
        self.nD = len(self.KU)
        self.HU = np.array([np.kron(h, self.Fhat) for h in HB8]) if Hunit is None else Hunit   # (72, 8nf, 8nf)
        self.nM = len(self.HU)
        self.k = cD * self.KU
        self.m = cM * self.HU
        self.M0 = phi_w * self.m[IW]
        self.gens = generators(nf)
        self._build()

    # ---- tree level
    def _build(self):
        g2 = self.g ** 2
        k, m, M0 = self.k, self.m, self.M0
        M0h = M0.conj().T
        A0 = M0h @ M0                                    # M0^dag M0
        B0 = M0 @ M0h
        # Dirac block of the tree mass matrix: (1/g^2) Re Tr(k_a^dag M0^dag M0 k_b)
        Ak = np.einsum('ij,bjk->bik', A0, k)
        self.B = gram(k, Ak) / g2
        self.B = 0.5 * (self.B + self.B.T)
        # Majorana block: (1/2g^2) Re[Tr(mA^dag mB M0^dag M0) + Tr(mA^dag M0 M0^dag mB) + Tr(mA^dag M0 mB^dag M0)]
        t1 = gram(m, np.einsum('bij,jk->bik', m, A0))
        t2 = gram(m, np.einsum('ij,bjk->bik', B0, m))
        X = np.einsum('ij,bkj,kl->bil', M0, np.conj(m), M0)       # M0 mB^dag M0  (mB^dag = conj(mB)^T)
        t3 = gram(m, X)
        self.MH = (t1 + t2 + t3) / (2 * g2)
        self.MH = 0.5 * (self.MH + self.MH.T)
        # third derivatives T[a, p, A] = (1/g^2) Re Tr(k_a^dag Z_A k_p), Z_A = mA^dag M0 + M0^dag mA
        Z = np.einsum('aji,jk->aik', np.conj(m), M0) + np.einsum('ij,ajk->aik', M0h, m)
        self.Z = Z
        ZK = np.einsum('Aij,pjk->Apik', Z, k)           # (nM, nD, n, n)
        self.T = np.real(np.einsum('aij,Apij->apA', np.conj(k), ZK)) / g2
        # vector sector
        self._vectors()
        # anomalous dimensions (16 pi^2 gamma), Landau gauge
        self.C2D = np.zeros((self.nD, self.nD))
        for gen in self.gens:
            dk = dK(gen, self.KU)
            self.C2D += gram(dk)
        Hw = self.HU[IW]
        self.C2w = sum(2 * float(np.real(np.vdot(dM(gen, Hw), dM(gen, Hw)))) for gen in self.gens)
        self.gamD = 2 * gram(k) - 3 * g2 * self.C2D
        self.gamw = float(np.real(np.vdot(m[IW], m[IW]))) - 3 * g2 * self.C2w

    def _vectors(self):
        g2 = self.g ** 2
        H0 = self.phi_w * self.HU[IW]
        dH0 = np.array([dM(gen, H0) for gen in self.gens])                    # (21, n, n)
        self.MV0 = g2 * 2 * gram(dH0)
        self.MV0 = 0.5 * (self.MV0 + self.MV0.T)
        self.dKU = np.array([dK(gen, self.KU) for gen in self.gens])           # (21, nD, n, n)
        # d_a d_b M_V[X, Y] = g^2 Re[Tr(dX K_a^dag dY K_b) + Tr(dX K_b^dag dY K_a)]
        nG = len(self.gens)
        flat = self.dKU.reshape(nG * self.nD, -1)
        # W[X, Y, a, b] = Re sum conj(dX K_a) dY K_b   (one BLAS product)
        Wf = np.real(np.conj(flat) @ flat.T).reshape(nG, self.nD, nG, self.nD)
        self.W = Wf.transpose(0, 2, 1, 3)
        self.ddMV = g2 * (self.W + self.W.transpose(0, 1, 3, 2))

    # ---- contractions
    def lam_contract(self, FD, FM):
        """sum_ij F_ij lambda_{ab ij} on the Dirac block a, b, with F = FD (+) FM (block diagonal)."""
        g2 = self.g ** 2
        k = self.k
        # Dirac^4 part: (2/g^2) Re[Tr(S1 ka^dag kb) + Tr(S2 ka kb^dag) + Tr(ka G(kb))]
        ev, U = np.linalg.eigh(0.5 * (FD + FD.T))
        e = np.einsum('ip,ijk->pjk', U, k)              # rotated blocks
        eh = np.conj(np.swapaxes(e, -1, -2))
        S1 = np.einsum('p,pij,pjk->ik', ev, eh, e)
        S2 = np.einsum('p,pij,pjk->ik', ev, e, eh)
        # Tr(S1 ka^dag kb) = Re <ka, kb S1>;  Tr(S2 ka kb^dag) = Re Tr(kb^dag S2 ka) = Re <kb, S2 ka>
        t1 = gram(k, k @ S1)
        t2 = gram(k, np.einsum('ij,bjk->bik', S2, k)).T
        # G(kb) = sum_p ev_p e_p^dag kb e_p^dag ;  row-major vec: vec(A X B) = (A (x) B^T) vec(X)
        n = k.shape[-1]
        Gmat = np.zeros((n * n, n * n), complex)
        for p in range(len(ev)):
            if ev[p] != 0.0:
                Gmat += ev[p] * np.kron(eh[p], np.conj(e[p]))
        Gk = (k.reshape(len(k), -1) @ Gmat.T)                     # rows: vec(G(kb))
        # t3[a, b] = Re Tr(ka G(kb)) = Re sum_ij (ka)_ij G(kb)_ji = Re vec(ka^T) . vec(G(kb))
        kt = np.swapaxes(k, -1, -2).reshape(len(k), -1)
        t3 = np.real(kt @ Gk.T)
        dirac = (2.0 / g2) * (t1 + t2 + t3)
        # Dirac^2 Majorana^2 part: (1/g^2) Re Tr(ka^dag Wcal kb), Wcal = 2 sum FM_AB mA^dag mB
        mh = np.conj(np.swapaxes(self.m, -1, -2))
        Ym = np.tensordot(FM, self.m, axes=([1], [0]))            # (A, n, n): sum_B FM_AB m_B
        Wcal = 2 * np.sum(mh @ Ym, axis=0)
        maj = gram(k, np.einsum('ij,bjk->bik', Wcal, k)) / g2
        out = dirac + maj
        return 0.5 * (out + out.T)

    def scalar_spectrum(self):
        evD, UD = np.linalg.eigh(self.B)
        evM, UM = np.linalg.eigh(self.MH)
        return evD, UD, evM, UM

    # ---- leading log pieces (16 pi^2 d/dt of the Dirac-block mass matrix)
    def beta_LL(self):
        g2 = self.g ** 2
        T = self.T
        sc_t = 2 * np.einsum('apA,bpA->ab', T, T)
        sc_s = self.lam_contract(self.B, self.MH)
        scal = sc_t + sc_s
        vec = 3 * np.einsum('xy,xyab->ab', self.MV0, self.ddMV)
        ferm = -8 * g2 * self.B
        gB = self.gamD @ self.B
        legs = gB + gB.T + 2 * self.gamw * self.B
        return dict(scal=0.5 * (scal + scal.T), scal_t=sc_t, scal_s=sc_s, vec=0.5 * (vec + vec.T),
                    ferm=ferm, legs=0.5 * (legs + legs.T))

    def lambda2_coeff(self):
        """d_a d_b STr M^2 (constant): scalar sum_i lambda_abii, fermion -8 Re Tr(ka^dag kb), vector 3 d_a d_b Tr M_V^2."""
        sc = self.lam_contract(np.eye(self.nD), np.eye(self.nM))
        fe = -8 * gram(self.k)
        ve = 3 * np.einsum('xxab->ab', self.ddMV)
        return dict(scal=sc, ferm=fe, vec=ve)

    # ---- full one-loop Hessians
    def vector_masses(self):
        return np.linalg.eigvalsh(self.MV0)

    def hess_scalar(self, sch, floor):
        evD, UD, evM, UM = self.scalar_spectrum()
        evD = np.where(np.abs(evD) < 1e-13 * max(1.0, np.abs(evD).max()), 0.0, evD)
        evM = np.where(np.abs(evM) < 1e-13 * max(1.0, np.abs(evM).max()), 0.0, evM)
        FD = UD @ np.diag(sch.fp(evD)) @ UD.T
        FM = UM @ np.diag(sch.fp(evM)) @ UM.T
        first = self.lam_contract(FD, FM)
        tt = np.einsum('pq,apA,AB->aqB', UD, self.T, UM, optimize=True)     # rotated (a, p', A')
        K1 = sch.fp_dd(evD[:, None], evM[None, :], floor)                  # (nD, nM)
        second = 2 * np.einsum('aqB,qB,bqB->ab', tt, K1, tt, optimize=True)
        # IR bookkeeping: couplings between pairs that are both below the floor
        lightD = np.abs(evD) <= floor
        lightM = np.abs(evM) <= floor
        ir = float(np.max(np.abs(tt[:, lightD][:, :, lightM]))) if lightD.any() and lightM.any() else 0.0
        out = first + second
        return 0.5 * (out + out.T), dict(first=first, second=second, ir_coupling_max=ir,
                                         n_light_D=int(lightD.sum()), n_light_M=int(lightM.sum()))

    def hess_vector(self, sch, floor):
        ev, U = np.linalg.eigh(self.MV0)
        ev = np.where(np.abs(ev) < 1e-13 * max(1.0, np.abs(ev).max()), 0.0, ev)
        Fv = U @ np.diag(sch.fp(ev)) @ U.T
        out = 3 * np.einsum('xy,xyab->ab', Fv, self.ddMV)
        return 0.5 * (out + out.T)

    # ---- cached versions (same formulas as hess_scalar / hess_vector / hess_fermion; equality checked in runs)
    def prepare_loop(self):
        evD, UD, evM, UM = self.scalar_spectrum()
        evD = np.where(np.abs(evD) < 1e-13 * max(1.0, np.abs(evD).max()), 0.0, evD)
        evM = np.where(np.abs(evM) < 1e-13 * max(1.0, np.abs(evM).max()), 0.0, evM)
        tt = np.einsum('pq,apA,AB->aqB', UD, self.T, UM, optimize=True)
        self._sc = (evD, UD, evM, UM, tt)
        D0 = operator(self.nf, M=self.M0)
        lam, U = np.linalg.eigh(D0)
        lam = np.where(np.abs(lam) < 1e-13 * max(1.0, np.abs(lam).max()), 0.0, lam)
        Uh = U.conj().T
        Dt = np.concatenate([Uh @ operator(self.nf, K=self.k[s:s + 16]) @ U for s in range(0, self.nD, 16)], axis=0)
        self._fe = (lam, Dt.reshape(self.nD, -1))
        evV, UV = np.linalg.eigh(self.MV0)
        evV = np.where(np.abs(evV) < 1e-13 * max(1.0, np.abs(evV).max()), 0.0, evV)
        self._ve = (evV, UV)

    def hess_cached(self, sch, schV, floor):
        evD, UD, evM, UM, tt = self._sc
        FD = UD @ np.diag(sch.fp(evD)) @ UD.T
        FM = UM @ np.diag(sch.fp(evM)) @ UM.T
        first = self.lam_contract(FD, FM)
        K1 = sch.fp_dd(evD[:, None], evM[None, :], floor)
        second = 2 * np.einsum('aqB,qB,bqB->ab', tt, K1, tt, optimize=True)
        HS = first + second
        evV, UV = self._ve
        Fv = UV @ np.diag(schV.fp(evV)) @ UV.T
        HV = 3 * np.einsum('xy,xyab->ab', Fv, self.ddMV)
        lam, flat = self._fe
        Kk = ferm_kernel(lam, sch, floor)
        HF = -np.real((flat * Kk.reshape(-1)[None, :]) @ flat.conj().T)
        sym = lambda X: 0.5 * (X + X.T)
        return sym(HS), sym(HV), sym(HF), dict(first=sym(first), second=sym(second))

    def hess_fermion(self, sch, floor, D0=None, Da=None):
        nf = self.nf
        D0 = operator(nf, M=self.M0) if D0 is None else D0
        lam, U = np.linalg.eigh(D0)
        lam = np.where(np.abs(lam) < 1e-13 * max(1.0, np.abs(lam).max()), 0.0, lam)
        Kk = ferm_kernel(lam, sch, floor)
        out = np.zeros((self.nD, self.nD))
        Uh = U.conj().T
        chunk = 16
        Dt_all = []
        for s in range(0, self.nD, chunk):
            Da_ = operator(nf, K=self.k[s:s + chunk])
            Dt_all.append(Uh @ Da_ @ U)
        Dt = np.concatenate(Dt_all, axis=0)
        flat = Dt.reshape(self.nD, -1)
        Kf = Kk.reshape(-1)
        out = -np.real((flat * Kf[None, :]) @ flat.conj().T)
        return 0.5 * (out + out.T)
