"""b_engine.py -- Test BNL, Agent B (beta-function method). Three-family generalisation of the record engine
ST2/p2_common.py (copied byte-identical as working/B/p2_common.py, sha256 c9d989b0...).

What is kept from P2 (ST2/p2_common.py l.26-87, Engine.beta): the one-loop beta of a real-scalar quartic
lam (V = lam q^4/24) with Weyl fermions (L = -1/2 q_A psi Y^A psi + h.c.) and gauge fields,
    beta = 3ch(lam.lam) + 12*3ch(VT) - 8*3ch(FT) + legs(gamma = GammaY - 3 C2S),
and P2's spectral boundary: lam_tree = 3ch(FT(Y))/g^2 (ST2/p2_t3_ew.py l.141).

What is new: the beta is evaluated by block contractions on a set E of scalar directions at a fixed vacuum q_w,
without the nS^4 tensor:
    M_ab      = (1/2) lam_{ab,cd} q^c q^d                       (P2's 'Majorana-induced mass', p2_t3_ew.py l.152)
    betaM_ab  = (1/2) beta_{ab,cd} q^c q^d, by piece:
      scal = (1/2) [ sum_ef lam_abef Lw_ef + 2 sum_ef lam_awef lam_bwef ],  Lw_ef = lam_ef,ww
      vec  = (1/2) 12 [ VT_ab,ww + 2 VT_aw,bw ],  VT_ac,bd = sum_xy g_x^2 g_y^2 Th^xy_ac Th^xy_bd,
             Th^xy = (theta_x^T theta_y + theta_y^T theta_x)/2
      ferm = (1/2) (-8) 3ch(FT)_ab,ww
      legs = (1/2) [ (gam Lw)_ab + (Lw gam)_ab + 2 lam_ab,(gam q),w ]
    lam_abcd = (1/g^2) [FT_abcd + FT_acbd + FT_adbc], FT_abcd = Re Tr(Q_ab Q_cd), Q_ab = (Ybar_a Y_b + Ybar_b Y_a)/2.

Conventions (a_lib's K convention, AUD/working/A/a_lib.py docstring): K = D[pR, pL], rows (c, a, f) of pR, columns
(c, alpha, f) of pL, index (2c + w)*nf + f (family innermost); colour c = 0,1,2 quarks, 3 lepton; weak 0 up, 1 down.
Majorana MR = D[aR, pR]; D5: MR = w kron(outer(z,z), F), z = lepton (x) up.
Weyl basis for the QFT: (pL, aR), 16 nf fields. The Weyl mass matrix is (1/2) psi^T M psi with
    M = [[0, K^T], [K, conj(MR)]]   (from <J psi, D psi> on H_F^+ = pL + aR; derived in REPORT_B sec. 1).
Gauge generators on fermions: pL -> tau_L, aR -> conj(tau_R) (P2's tauF, p2_common.py l.115-126).
Scalars: 72 real H coordinates (P2's Hbasis), N_A = cM Hbasis_A (x) conj(F)/||F||; nD real Dirac coordinates along
a G-orthonormal K basis (Re Tr K_A^dag K_B = delta), Weyl block [pL, aR] = cK K_A^T.
CCM normalisation: cK = sqrt2 g, cM = sqrt8 g  (then Re Tr Ybar_a Y_b = 4 g^2 delta_ab on all scalars).
P2's complex-bidoublet normalisation (p2_t3_ew.py l.131, l.134): cK = g, cM = sqrt8 g.
No file writes in this module.
"""
import sys, math, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import p2_common as P2          # byte-identical copy of the record module (import-safe, writes nothing)

PI16 = 16 * np.pi ** 2
SQ2 = math.sqrt(2.0)
I2, I4 = np.eye(2), np.eye(4)
LEP = 3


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


def kidx(c, w, f, nf):
    return (2 * c + w) * nf + f


# ------------------------------------------------------------------ arenas (K bases) ------------------------------
def rv(M):
    M = np.asarray(M)
    return np.concatenate([M.real.reshape(M.shape[:-2] + (-1,)), M.imag.reshape(M.shape[:-2] + (-1,))], axis=-1)


def orthoK(Ks, rel=1e-9):
    """G-orthonormal real basis (K matrices) of the real span of Ks (G = Re Tr K^dag K)."""
    Ks = np.asarray(Ks)
    n = Ks.shape[-1]
    U, s, Vt = np.linalg.svd(rv(Ks), full_matrices=False)
    r = int(np.sum(s > rel * s[0]))
    Q = Vt[:r]
    return np.array([(q[:n * n] + 1j * q[n * n:]).reshape(n, n) for q in Q])


def arena_V(Yu, Yd, Ynu, Ye):
    """V = Herm(4) (x) [H Y+' + iH Y-'] (+) 1_4 (x) [H Y+^l + iH Y-^l]  (AUD a_lib.analytic_V, same formula)."""
    Ypp = 0.5 * ((Yu - Ynu) + (Yd - Ye)); Ypm = 0.5 * ((Yu - Ynu) - (Yd - Ye))
    Ylp = 0.5 * (Ynu + Ye); Ylm = 0.5 * (Ynu - Ye)
    mats = []
    for mu in herm4_basis():
        for q in QB:
            mats.append(np.kron(mu, np.kron(q, Ypp))); mats.append(np.kron(mu, np.kron(1j * q, Ypm)))
    for q in QB:
        mats.append(np.kron(I4, np.kron(q, Ylp))); mats.append(np.kron(I4, np.kron(1j * q, Ylm)))
    return orthoK(mats)


T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2 * math.sqrt(6))
TQ, TL = T15[0, 0], T15[3, 3]


def F_family_matrices(Yu, Yd, Ynu, Ye):
    """REFEREE_A's composition (AUD/working/REF_A/r4_iv_free.py l.156-159): Y_u = Y1 + tq Y3, Y_nu = Y1 + tl Y3,
    Y_d = Y2 + tq Y4, Y_e = Y2 + tl Y4."""
    Y1 = (TL * Yu - TQ * Ynu) / (TL - TQ); Y3 = (Yu - Ynu) / (TQ - TL)
    Y2 = (TL * Yd - TQ * Ye) / (TL - TQ); Y4 = (Yd - Ye) / (TQ - TL)
    return Y1, Y2, Y3, Y4


def arena_F(Yu, Yd, Ynu, Ye):
    """F = 1_4 (x) W(Y1, Y2) (+) Herm_0(4) (x) W(Y3, Y4), W(Ya, Yb) = H (Ya+Yb)/2 + iH (Ya-Yb)/2 (r4 l.160-173)."""
    Y1, Y2, Y3, Y4 = F_family_matrices(Yu, Yd, Ynu, Ye)
    mats = []
    for q in QB:
        mats.append(np.kron(I4, np.kron(q, (Y1 + Y2) / 2))); mats.append(np.kron(I4, np.kron(1j * q, (Y1 - Y2) / 2)))
    for mu in herm4_basis():
        mu0 = mu - np.trace(mu) / 4 * np.eye(4)
        if np.linalg.norm(mu0) < 1e-12:
            continue
        for q in QB:
            mats.append(np.kron(mu0, np.kron(q, (Y3 + Y4) / 2))); mats.append(np.kron(mu0, np.kron(1j * q, (Y3 - Y4) / 2)))
    return orthoK(mats)


def arena_P2_bidoublet():
    """P2's colour-singlet complex bidoublet at nf = 1 in the K convention: K_A = kron(I4, C_A^dag)/2,
    C_A = E(2,a,b) * (1, i) in P2's order (p2_t3_ew.py l.102)."""
    Cb = [P2.E(2, a, b) * ph for a in range(2) for b in range(2) for ph in (1, 1j)]
    return np.array([np.kron(I4, C.conj().T) / 2 for C in Cb])


# ------------------------------------------------------------------ the model ---------------------------------------
class Model:
    def __init__(self, Kb, Fmat, nf, g, cK, cM, Ezz_index=2 * LEP + 0):
        self.nf = nf; self.n8 = 8 * nf; self.nF = 16 * nf
        self.Kb = np.asarray(Kb); self.nD = len(Kb); self.nS = 72 + self.nD
        self.g = float(g); self.g2 = self.g ** 2
        Fmat = np.atleast_2d(np.asarray(Fmat, complex))
        self.Fmat = Fmat; self.Ghat = np.conj(Fmat) / np.linalg.norm(Fmat)
        self.cK, self.cM = cK, cM
        # gauge generators (anti-Hermitian, on the pL and pR indices)
        If = np.eye(nf); Z = np.zeros((self.n8, self.n8), complex)
        gens = []
        for T in P2.su(4):
            tau = -1j * T; t = np.kron(np.kron(tau, I2), If); gens.append((t, t.copy(), 0, np.kron(tau, I2)))
        for T in P2.su(2):
            tau = -1j * T; gens.append((np.kron(np.kron(I4, tau), If), Z.copy(), 1, np.zeros((8, 8), complex)))
        for T in P2.su(2):
            tau = -1j * T; gens.append((Z.copy(), np.kron(np.kron(I4, tau), If), 2, np.kron(I4, tau)))
        self.grp = np.array([gg[2] for gg in gens], int)
        self.gvec = np.array([self.g, self.g, self.g])
        self.C2G = np.array([4.0, 2.0, 2.0])
        nS = self.nS
        th = np.zeros((len(gens), nS, nS)); tauF = np.zeros((len(gens), self.nF, self.nF), complex)
        for x, (tl, tr, gi, tE) in enumerate(gens):
            tauF[x, :self.n8, :self.n8] = tl
            tauF[x, self.n8:, self.n8:] = np.conj(tr)
            for B in range(72):
                d_ = tE @ P2.Hbasis[B] + P2.Hbasis[B] @ tE.T
                for A in range(72):
                    th[x, A, B] = 2 * np.real(np.trace(P2.Hbasis[A].conj().T @ d_))
            dK = np.array([tr @ K - K @ tl for K in self.Kb])
            th[x, 72:, 72:] = np.real(np.einsum('aij,bij->ab', self.Kb.conj(), dK))
            # closure residual of the arena under this generator
        self.theta = th; self.tauF = tauF
        # Yukawas
        Y = np.zeros((nS, self.nF, self.nF), complex)
        for A in range(72):
            Y[A, self.n8:, self.n8:] = cM * np.kron(P2.Hbasis[A], self.Ghat)
        for A, K in enumerate(self.Kb):
            Y[72 + A, :self.n8, self.n8:] = cK * K.T
            Y[72 + A, self.n8:, :self.n8] = cK * K
        self.Y = Y
        # vacuum: H = E_zz
        qw = np.zeros(nS); qw[:72] = P2.q_of_H(P2.E(8, Ezz_index, Ezz_index))[:72]
        self.qw = qw
        self.Yw = np.tensordot(qw, Y, axes=(0, 0))

    # ---- checks ----
    def closure_residual(self):
        """max over generators of |dK_B - projection on the arena| / |K_B|."""
        worst = 0.0
        flat = rv(self.Kb)
        for x in range(len(self.grp)):
            tl = self.tauF[x, :self.n8, :self.n8]; tr = np.conj(self.tauF[x, self.n8:, self.n8:])
            dK = rv(np.array([tr @ K - K @ tl for K in self.Kb]))
            proj = (dK @ flat.T) @ flat
            worst = max(worst, float(np.max(np.linalg.norm(dK - proj, axis=1))))
        return worst

    def invariance(self, rng):
        return P2.invariance_residual(self.Y, self.theta, self.tauF, rng)

    def GammaY(self):
        return np.real(np.einsum('aij,bij->ab', np.conj(self.Y), self.Y))

    def C2S(self):
        w = self.gvec[self.grp] ** 2
        return -np.einsum('x,xab,xbc->ac', w, self.theta, self.theta)

    def gamma(self):
        return self.GammaY() - 3 * self.C2S()


# ------------------------------------------------------------------ block contractions ------------------------------
def Qm(Ya, Yb):
    return (np.conj(Ya) @ Yb + np.conj(Yb) @ Ya) / 2


def tr_pair(A, B):
    """Re sum_ij A_a,ij B_b,ji for stacks A (na,n,n), B (nb,n,n) -> (na, nb)."""
    na, n, _ = A.shape; nb = B.shape[0]
    return np.real(A.reshape(na, n * n) @ np.swapaxes(B, 1, 2).reshape(nb, n * n).T)


def lam_set(YA, YB, Yx, Yy, g2):
    """lam_{a b x y} for a in stack YA, b in stack YB, fixed Yukawa matrices Yx, Yy (P2's tree convention)."""
    Qxy = Qm(Yx, Yy)
    YAc, YBc = np.conj(YA), np.conj(YB)
    t1 = 0.5 * (tr_pair(YAc, YB @ Qxy) + tr_pair(YBc, YA @ Qxy).T)
    Yxc, Yyc = np.conj(Yx), np.conj(Yy)
    UxA = YAc @ Yx + Yxc @ YA
    UyB = YBc @ Yy + Yyc @ YB
    UyA = YAc @ Yy + Yyc @ YA
    UxB = YBc @ Yx + Yxc @ YB
    t2 = 0.25 * tr_pair(UxA, UyB)
    t3 = 0.25 * tr_pair(UyA, UxB)
    return (t1 + t2 + t3) / g2


def beta_block(model, DE, chunk=16, verbose=False):
    """Tree mass M and the one-loop betaM pieces on the directions DE (rows: unit vectors in scalar space, |E| x nS),
    at the vacuum model.qw. Returns dict of |E| x |E| matrices (all with P2's 1/2)."""
    import time
    t0 = time.time()
    Y, g2, q = model.Y, model.g2, model.qw
    DE = np.atleast_2d(DE)
    YE = np.tensordot(DE, Y, axes=(1, 0))
    Yw = model.Yw
    nS = model.nS
    out = {}
    out['tree'] = 0.5 * lam_set(YE, YE, Yw, Yw, g2)
    # Lw = lam_{ef,ww} over all scalars
    Lw = lam_set(Y, Y, Yw, Yw, g2)
    Lw = 0.5 * (Lw + Lw.T)
    out['_Lw'] = Lw
    # scalar, part 1: sum_ef lam_abef Lw_ef via Lw = sum_k mu_k u_k u_k^T
    mu, U = np.linalg.eigh(Lw)
    Yu_all = np.tensordot(U.T, Y, axes=(1, 0))          # (nS, nF, nF): Y along eigenvector k
    R = np.tensordot(mu, Qm(Yu_all, Yu_all), axes=(0, 0))
    YEc = np.conj(YE)
    s1 = 0.5 * (tr_pair(YEc, YE @ R) + tr_pair(YEc, YE @ R).T)
    s23 = np.zeros((len(DE), len(DE)))
    for k0 in range(0, nS, chunk):
        Yu = Yu_all[k0:k0 + chunk]                        # (c, nF, nF)
        Uk = YEc[None] @ Yu[:, None] + np.conj(Yu)[:, None] @ YE[None]   # (c, |E|, nF, nF)
        for j in range(Uk.shape[0]):
            s23 += mu[k0 + j] * 0.5 * tr_pair(Uk[j], Uk[j])  # t2 + t3 = 2 * 0.25 tr(U U)
    scal1 = (s1 + s23) / g2
    if verbose:
        print('  scal1 %.1f s' % (time.time() - t0), flush=True)
    # scalar, part 2: 2 sum_ef lam_awef lam_bwef
    L = np.zeros((len(DE), nS, nS))
    for a in range(len(DE)):
        La = lam_set(Y, Y, YE[a], Yw, g2)
        L[a] = 0.5 * (La + La.T)
    scal2 = 2 * np.einsum('aef,bef->ab', L, L)
    if verbose:
        print('  scal2 %.1f s' % (time.time() - t0), flush=True)
    out['scal'] = 0.5 * (scal1 + scal2)
    out['scal_part1'] = 0.5 * scal1
    out['scal_part2'] = 0.5 * scal2
    # vector
    gx = model.gvec[model.grp]
    Zs = np.einsum('xst,at->xsa', model.theta, DE)       # theta_x DE^T : (x, nS, |E|)
    zw = np.einsum('xst,t->xs', model.theta, q)          # theta_x q
    nG = len(gx)
    vec = np.zeros((len(DE), len(DE)))
    for x in range(nG):
        for y in range(nG):
            ThE = 0.5 * (Zs[x].T @ Zs[y] + Zs[y].T @ Zs[x])
            Thw = float(zw[x] @ zw[y])
            ThEw = 0.5 * (Zs[x].T @ zw[y] + Zs[y].T @ zw[x])
            vec += (gx[x] ** 2) * (gx[y] ** 2) * (ThE * Thw + 2 * np.outer(ThEw, ThEw))
    out['vec'] = 0.5 * 12 * vec
    # fermion box: (1/2)(-8) 3ch(FT)_abww = -8 g2 * tree
    out['ferm'] = -8 * g2 * out['tree']
    # legs
    gam = model.gamma()
    gq = gam @ q
    Ygq = np.tensordot(gq, Y, axes=(0, 0))
    GL = DE @ gam @ Lw @ DE.T
    out['legs'] = 0.5 * (GL + GL.T + 2 * lam_set(YE, YE, Ygq, Yw, g2))
    out['total'] = out['scal'] + out['vec'] + out['ferm'] + out['legs']
    out['_seconds'] = time.time() - t0
    return out


# ------------------------------------------------------------------ sectors and read-outs ---------------------------
def gellmann3_on4():
    l = []
    for i in range(3):
        for j in range(i + 1, 3):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1; l.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j; m[j, i] = 1j; l.append(m)
    m = np.zeros((4, 4), complex); m[0, 0], m[1, 1] = 1, -1; l.append(m)
    m = np.zeros((4, 4), complex); m[0, 0] = m[1, 1] = 1 / math.sqrt(3); m[2, 2] = -2 / math.sqrt(3); l.append(m)
    return [x / 2 for x in l]


def casimir_su3(Kb, nf):
    TC = [np.kron(np.kron(T, I2), np.eye(nf)) for T in gellmann3_on4()]
    n = len(Kb)
    out = np.zeros_like(Kb)
    for T in TC:
        A1 = np.array([T @ k - k @ T for k in Kb])
        out = out + np.array([T @ a - a @ T for a in A1])
    C = np.real(np.einsum('aij,bij->ab', Kb.conj(), out))
    return 0.5 * (C + C.T)


def hypercharges(nf):
    """Y on a pR row index (T3R + (B-L)/2) and on a pL column index ((B-L)/2), a_lib index order."""
    yR, yL, t3L = np.zeros(8 * nf), np.zeros(8 * nf), np.zeros(8 * nf)
    for c in range(4):
        bl = 1 / 3 if c < 3 else -1.0
        for w in range(2):
            for f in range(nf):
                i = kidx(c, w, f, nf)
                yR[i] = (0.5 if w == 0 else -0.5) + bl / 2
                yL[i] = bl / 2
                t3L[i] = 0.5 if w == 0 else -0.5
    return yR, yL, t3L


def sector_bases(Kb, nf):
    """Coefficient matrices (rows: G-orthonormal combinations of the arena basis) for colour singlets, octets,
    triplets |Y| = 7/6 and triplets |Y| = 1/6."""
    C = casimir_su3(Kb, nf)
    ev, U = np.linalg.eigh(C)
    S = U[:, np.abs(ev) < 1e-8].T
    O = U[:, np.abs(ev - 3) < 1e-8].T
    Tr = U[:, np.abs(ev - 4 / 3) < 1e-8].T
    yR, yL, _ = hypercharges(nf)
    M7 = np.abs(np.abs(yR[:, None] - yL[None, :]) - 7 / 6) < 1e-9
    # within the triplets: the |Y| = 7/6 subspace = kernel of the non-7/6 entries
    KT = np.tensordot(Tr, Kb, axes=(1, 0))
    A = np.array([np.concatenate([k[~M7].real, k[~M7].imag]) for k in KT]).T
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > 1e-9 * s[0]))
    T7 = vt[r:] @ Tr
    T1 = vt[:r] @ Tr
    return dict(singlet=S, octet=O, lq76=T7, lq16=T1, casimir_values=sorted(set(np.round(ev, 8))))


def ycouplings(K, nf, g, VCKM):
    """II-3F read-out of a G-unit K (a_lib index): y = 2 g x; y_tt (up mass basis = flavour basis, Y_u diagonal),
    y_bb (V^dag . V), y_tautau (U_e = 1). Returns complex numbers (not abs)."""
    K = K / math.sqrt(np.real(np.trace(K.conj().T @ K)))
    up = np.array([[K[kidx(0, 0, f, nf), kidx(0, 0, h, nf)] for h in range(nf)] for f in range(nf)])
    dn = np.array([[K[kidx(0, 1, f, nf), kidx(0, 1, h, nf)] for h in range(nf)] for f in range(nf)])
    ee = np.array([[K[kidx(3, 1, f, nf), kidx(3, 1, h, nf)] for h in range(nf)] for f in range(nf)])
    dmass = VCKM.conj().T @ dn @ VCKM
    return 2 * g * up[2, 2], 2 * g * dmass[2, 2], 2 * g * ee[2, 2]


def level_max(Ks, fn):
    """max over G-unit real combinations of the K's (assumed G-orthonormal) of |fn(K)| for a C-valued linear fn."""
    T = np.array([fn(k) for k in Ks])
    A = np.vstack([T.real, T.imag])
    return float(np.linalg.svd(A, compute_uv=False)[0])
