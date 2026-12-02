"""ref_lib.py -- referee's own one-loop leading-log engine for Test BNL (written independently of A's bnl_lib.py and
B's b_engine.py; neither is imported or copied).

Imports (read-only, allowed by the referee brief): the record's tree-level arena helpers
  AUD/working/REF_A/r_lib.py (H_F index conventions, operator(), K_general, W_of, QB, herm4, orthoK, casimir_su3,
  hypercharge vectors, read-out helpers) and AUD/working/REF_A/r_data.py (data at m_R, textures, g_R).

Method (dense traces on H_F = C^96, no block formulas):
  * fields: real coordinates phi_s with D(phi) = D0 + sum_s phi_s D_s, D_s Hermitian on H_F, canonical:
      Tr_HF(D_s D_t) = 8 g^2 delta_st (Dirac:  D_s = operator(K = sqrt2 g K_s), K_s G-orthonormal;
                                       Majorana: D_A = operator(MR = sqrt8 g Fhat (x) Hb_A), Hb_A = P2's Sym^2(C^8)).
  * tree potential  V = Tr_HF D^4 / (16 g^2)  (P2's fermion-induced tensor), a2 mass left out (brief sec. 4).
  * scalar mass^2   M_S^2 = Hessian of V;  vectors M_V^2_XY = -(1/8) Tr_HF([T_X, D][T_Y, D]) (one g, Tr_fund T T = 1/2,
    gauge generators built from the algebra action, T_hat = T_alg - J T_alg J^-1); fermions STr_F M^4 = -Tr_HF D^4.
  * leading log (16 pi^2 dM/dt of the induced mass M_ab):
      beta_ab = (1/2) d_a d_b [Tr M_S^4 + 3 Tr M_V^4 - Tr_HF D^4]  at D5   +  legs,
      legs = gam M + M gam + 2 gam_w M,  16 pi^2 gam = Gamma^Y - 3 g^2 C2,  Gamma^Y_st = (1/2) Tr_HF D_s D_t.
    Scalar piece = S1 (s-channel, Tr M_S0^2 d_a d_b M_S^2) + S2 (t/u, Tr d_a M_S^2 d_b M_S^2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, pathlib
import numpy as np

AUDREF = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUDREF))
sys.dont_write_bytecode = True
import r_lib as L      # noqa: E402
import r_data as Dt    # noqa: E402

G = Dt.G_R
S6 = math.sqrt(6.0)
TQ, TL = 1 / (2 * S6), -3 / (2 * S6)
PI16 = 16 * math.pi ** 2


def trp(X, Y):
    """T[s, t] = Tr(X_s Y_t) for stacks X (n,d,d), Y (m,d,d), via one BLAS product."""
    n, m = len(X), len(Y)
    return X.reshape(n, -1) @ np.ascontiguousarray(Y.transpose(0, 2, 1)).reshape(m, -1).T


# ------------------------------------------------------------------ arenas
def Hb8():
    """P2's Sym^2(C^8) basis (72 complex symmetric 8x8, |Hb|^2 = 1/2), index (c, w) = 2c + w."""
    out = []
    for i in range(8):
        for j in range(i, 8):
            B = np.zeros((8, 8), complex)
            B[i, j] += 1
            if j != i:
                B[j, i] += 1
            c = 1 / math.sqrt(2) if i == j else 0.5
            for ph in (1, 1j):
                out.append(ph * c * B)
    return out


def F_basis(Ynu, Yu=None, Yd=None, Ye=None):
    """The record's F (REF_A r4_iv_free.py Part B): 1_4 (x) W(Y1,Y2) (+) Herm_0(4) (x) W(Y3,Y4)."""
    if Yu is None:
        Yu, Yd, Ye = Dt.base_yukawas()
    Y1 = (TL * Yu - TQ * Ynu) / (TL - TQ)
    Y3 = (Yu - Ynu) / (TQ - TL)
    Y2 = (TL * Yd - TQ * Ye) / (TL - TQ)
    Y4 = (Yd - Ye) / (TQ - TL)
    mats = []
    for q in L.QB:
        mats.append(L.K_general(np.eye(4), L.W_of(q, (Y1 + Y2) / 2)))
        mats.append(L.K_general(np.eye(4), L.W_of(1j * q, (Y1 - Y2) / 2)))
    for mu in L.herm4():
        mu0 = mu - np.trace(mu) / 4 * np.eye(4)
        if np.linalg.norm(mu0) < 1e-12:
            continue
        for q in L.QB:
            mats.append(L.K_general(mu0, L.W_of(q, (Y3 + Y4) / 2)))
            mats.append(L.K_general(mu0, L.W_of(1j * q, (Y3 - Y4) / 2)))
    return L.orthoK(np.array(mats))


def V_basis(Ynu, Yu=None, Yd=None, Ye=None):
    if Yu is None:
        Yu, Yd, Ye = Dt.base_yukawas()
    return L.orthoK(L.analytic_V(Yu, Yd, Ynu, Ye))


def maj_matrix(name):
    if name == 'seesaw':
        return np.diag([0.01, 0.1, 1.0]).astype(complex)
    if name == 'random':   # REF_A r2_box.py l.20-24 (seed 777)
        rng = np.random.default_rng(777)
        Zr = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        Qh, Rh = np.linalg.qr(Zr)
        Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
        return Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
    if name == 'democratic':   # II-3F a_run.py l.82
        return (np.ones((3, 3)) / 3 + np.diag([0.01, 0.02, 0.03])).astype(complex)
    if name == 'quasideg':
        return np.diag([0.8, 0.9, 1.0]).astype(complex)
    raise ValueError(name)


# ------------------------------------------------------------------ gauge generators on H_F
def su_n(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex) / math.sqrt(2 * k * (k + 1)))
    return out          # Tr T_a T_b = delta/2


def generators(nf=3):
    """21 PS generators on H_F (family outermost, r_lib index), T_hat = T_alg - Jc(T_alg). Returns (T, labels)."""
    dim = 32 * nf
    out, lab = [], []
    I2, I4 = np.eye(2), np.eye(4)
    for a, T in enumerate(su_n(4)):
        Ta = np.zeros((dim, dim), complex)
        for f in range(nf):
            for sec in ('aL', 'aR'):
                ii = [L.idx(f, sec, c, w) for c in range(4) for w in range(2)]
                Ta[np.ix_(ii, ii)] = np.kron(T, I2)
        out.append(Ta - L.Jc(Ta)); lab.append('su4_%d' % a)
    for which, nm in (('pL', 'L'), ('pR', 'R')):
        for a, T in enumerate(su_n(2)):
            Ta = np.zeros((dim, dim), complex)
            for f in range(nf):
                ii = [L.idx(f, which, c, w) for c in range(4) for w in range(2)]
                Ta[np.ix_(ii, ii)] = np.kron(I4, T)
            out.append(Ta - L.Jc(Ta)); lab.append('su2%s_%d' % (nm, a))
    return np.array(out), lab


# ------------------------------------------------------------------ model
class Model:
    """Dirac fluctuations (list of G-orthonormal K's) + Sym^2(C^8) (x) Fhat Majorana field, canonical, at D5."""

    def __init__(self, Ks, Fmaj, phi_w=1.0, g=G, nf=3, dirac_scale=None, maj_scale=None):
        self.g = g
        self.nf = nf
        self.Fhat = Fmaj / np.linalg.norm(Fmaj)
        self.Ks = np.asarray(Ks)
        ds = math.sqrt(2) * g if dirac_scale is None else dirac_scale
        ms = math.sqrt(8) * g if maj_scale is None else maj_scale
        self.nD = len(Ks)
        Dd = [L.operator(K=ds * K) for K in Ks]
        self.Hb = Hb8()
        Dh = [L.operator(MR=ms * np.kron(self.Fhat, H)) for H in self.Hb]
        self.Ds = np.array(Dd + Dh)
        self.nH = len(Dh)
        self.nS = len(self.Ds)
        # D5 direction = Hb index of E66/sqrt2 with phase 1
        E66 = np.zeros((8, 8), complex); E66[6, 6] = 1
        self.iw = self.nD + [k for k, H in enumerate(self.Hb) if np.allclose(H, E66 / math.sqrt(2))][0]
        self.phi_w = phi_w
        self.D0 = phi_w * self.Ds[self.iw]
        self.T, self.Tlab = generators(nf)
        self.DsD0 = self.Ds @ self.D0
        self.nrm = np.einsum('sij,sji->s', self.Ds, self.Ds).real   # Tr_HF D_s^2 (8 g^2 if canonical CCM)

    # ---- tree
    def hess(self, D, idx_a=None, idx_b=None):
        """Hessian of V = Tr D^4/(16 g^2) at D over fields (rows idx_a, cols idx_b)."""
        Da = self.Ds if idx_a is None else self.Ds[idx_a]
        Db = self.Ds if idx_b is None else self.Ds[idx_b]
        D2 = D @ D
        t1 = trp(Da, Db @ D2).real
        t2 = trp(Da @ D, Db @ D).real
        # 2 Re Tr(Ds Dt D^2) = Tr(Ds Dt D^2) + Tr(Dt Ds D^2) (real parts equal)
        t1s = trp(Da @ D2, Db).real
        return (t1 + t1s + t2) / (4 * self.g ** 2)

    def dhess(self, Dir, idx_s=None):
        """Directional derivative of the scalar Hessian along the field matrix Dir (exact: M_S^2 is quadratic)."""
        Ds = self.Ds if idx_s is None else self.Ds[idx_s]
        D0 = self.D0
        A = D0 @ Dir + Dir @ D0
        t1 = trp(Ds, Ds @ A).real
        t1s = trp(Ds @ A, Ds).real
        DsD0 = self.DsD0 if idx_s is None else Ds @ D0
        t2 = trp(Ds @ Dir, DsD0).real
        t2s = trp(DsD0, Ds @ Dir).real
        return (t1 + t1s + t2 + t2s) / (4 * self.g ** 2)

    # ---- gauge
    def comm(self, D):
        return np.einsum('xij,jk->xik', self.T, D) - np.einsum('ij,xjk->xik', D, self.T)

    def MV2(self, D):
        C = self.comm(D)
        return -np.einsum('xij,yji->xy', C, C).real / 8

    def closure(self):
        """max residual of i[T_X, D_s] outside span(D) and the generator matrices theta[X] (canonical coords)."""
        n = self.nS
        flat = self.Ds.reshape(n, -1)
        res = 0.0
        th = np.zeros((len(self.T), n, n))
        for X in range(len(self.T)):
            dD = 1j * (np.einsum('ij,sjk->sik', self.T[X], self.Ds) - np.einsum('sij,jk->sik', self.Ds, self.T[X]))
            c = np.einsum('tij,sji->ts', self.Ds, dD).real / self.nrm[:, None]     # coefficient of D_t in dD_s
            rec = np.einsum('ts,tij->sij', c, self.Ds)
            res = max(res, float(np.max(np.abs(rec - dD))))
            th[X] = c
        return res, th


# ------------------------------------------------------------------ leading log on a set of Dirac directions
def beta_pieces(m, idx, verbose=False):
    """16 pi^2 d/dt of the induced mass on the fields idx (indices into m.Ds). Returns dict of real matrices."""
    g = m.g
    D0 = m.D0
    Dn = m.Ds[idx]
    n = len(idx)
    out = {}
    MS0 = m.hess(D0)                       # 200 x 200
    out['MS0'] = MS0
    tree = MS0[np.ix_(idx, idx)]
    out['tree'] = tree
    # ---- S1: s-channel  sum_st MS0_st lam_abst
    mu, U = np.linalg.eigh(MS0)
    E = np.einsum('sk,sij->kij', U, m.Ds)              # eigen-field matrices
    Om = 2 * np.einsum('k,kij,kjl->il', mu, E, E)      # 2 sum mu_k E_k^2
    t_om = trp(Dn, Dn @ Om).real  # Re Tr(Da Db Om)
    t_cr = np.zeros((n, n))
    for k in range(len(mu)):
        if abs(mu[k]) < 1e-14:
            continue
        Xk = E[k] @ Dn @ E[k]
        t_cr += mu[k] * trp(Dn, Xk).real
    S1 = (t_om + t_cr) / (2 * g ** 2)
    S1 = 0.5 * (S1 + S1.T)
    # split S1 by the block of MS0 (H vs Dirac), using the block-diagonal parts of MS0
    for blk, sl in (('H', slice(m.nD, m.nS)), ('D', slice(0, m.nD))):
        M = np.zeros_like(MS0); M[sl, sl] = MS0[sl, sl]
        mu2, U2 = np.linalg.eigh(M)
        E2 = np.einsum('sk,sij->kij', U2, m.Ds)
        Om2 = 2 * np.einsum('k,kij,kjl->il', mu2, E2, E2)
        a1 = trp(Dn, Dn @ Om2).real
        a2 = np.zeros((n, n))
        for k in range(len(mu2)):
            if abs(mu2[k]) < 1e-14:
                continue
            Xk = E2[k] @ Dn @ E2[k]
            a2 += mu2[k] * trp(Dn, Xk).real
        out['S1_' + blk + '_om'] = a1 / (2 * g ** 2)
        out['S1_' + blk + '_cross'] = a2 / (2 * g ** 2)
    out['S1'] = S1
    out['MS0_offblock_max'] = float(np.max(np.abs(MS0[:m.nD, m.nD:])))
    # ---- S2: t/u channel  Tr(dM_a dM_b), dM_a exact from the quadratic Hessian
    dM = np.array([m.dhess(m.Ds[a]) for a in idx])        # n x 200 x 200
    S2 = np.einsum('ast,bst->ab', dM, dM)
    out['S2'] = 0.5 * (S2 + S2.T)
    # blocks of dM (Dirac-Dirac, H-H should vanish at D5 for Dirac a)
    out['dM_DD_max'] = float(np.max(np.abs(dM[:, :m.nD, :m.nD])))
    out['dM_HH_max'] = float(np.max(np.abs(dM[:, m.nD:, m.nD:])))
    # ---- vectors
    MV0 = m.MV2(D0)
    out['MV0'] = MV0
    mv, UV = np.linalg.eigh(MV0)
    Tt = np.einsum('xk,xij->kij', UV, m.T)
    vec2 = np.zeros((n, n))
    perbos = {}
    for k in range(len(mv)):
        if mv[k] < 1e-12 * max(1.0, mv.max()):
            continue
        Ck = np.einsum('ij,ajk->aik', Tt[k], Dn) - np.einsum('aij,jk->aik', Dn, Tt[k])
        nn = np.sqrt(np.outer(m.nrm[idx], m.nrm[idx]))
        trm = -trp(Ck, Ck).real * g ** 2 / nn      # = (1/2) d_a d_b MV2_kk  (MV2 = g^2 <theta phi, theta phi>)
        contrib = 3 * mv[k] * 2 * trm                          # 3 Tr(MV0 d_a d_b MV2)
        vec2 += contrib
        perbos[round(float(mv[k]), 10)] = perbos.get(round(float(mv[k]), 10), 0) + contrib
    # d_a MV2 at D5 (should vanish)
    C0 = m.comm(D0)
    dmv = 0.0
    for a in range(n):
        Ca = m.comm(Dn[a])
        dMV = -(np.einsum('xij,yji->xy', Ca, C0) + np.einsum('xij,yji->xy', C0, Ca)).real / 8
        dmv = max(dmv, float(np.max(np.abs(dMV))))
    out['dMV_max'] = dmv
    out['vec'] = vec2
    out['vec_by_mass'] = perbos
    out['MV0_eigs'] = mv
    # ---- fermions: -(1/2) d_a d_b Tr D^4 = -8 g^2 Hess
    out['ferm'] = -8 * g ** 2 * tree
    return out


def casimir_op(m, idx_all):
    """C2 on the fields idx_all: C2_st = -sum_X Tr([T_X,D_s][T_X,D_t]) / sqrt(n_s n_t)  (canonical metric)."""
    Dn = m.Ds[idx_all]
    n = len(idx_all)
    nn = np.sqrt(np.outer(m.nrm[idx_all], m.nrm[idx_all]))
    C2 = np.zeros((n, n))
    for X in range(len(m.T)):
        C = np.einsum('ij,ajk->aik', m.T[X], Dn) - np.einsum('aij,jk->aik', Dn, m.T[X])
        C2 += -trp(C, C).real / nn
    return 0.5 * (C2 + C2.T)


def legs(m, tree_full, C2_full, sub):
    """legs on the Dirac block: gam M + M gam + 2 gam_w M, restricted to 'sub' (indices within the Dirac block)."""
    g = m.g
    nD = len(C2_full)
    GamY = 0.5 * trp(m.Ds[:nD], m.Ds[:nD]).real          # Gamma^Y_st = Re Tr(Y_s^dag Y_t) = (1/2) Tr_HF D_s D_t
    gam = GamY - 3 * g ** 2 * C2_full
    # gamma_w of the D5 direction
    Cw = casimir_op(m, [m.iw])[0, 0]
    gw = 0.5 * m.nrm[m.iw] - 3 * g ** 2 * Cw
    Lg = gam @ tree_full + tree_full @ gam + 2 * gw * tree_full
    return Lg[np.ix_(sub, sub)], gw, Cw


# ------------------------------------------------------------------ sectors and read-out (own implementation)
def p15(K):
    perm = [np.array([L.kidx(f, c, w) for f in range(3) for w in range(2)]) for c in range(4)]
    K2 = K.copy()
    avg = sum(K[np.ix_(perm[c], perm[c])] for c in range(4)) / 4
    for c in range(4):
        K2[np.ix_(perm[c], perm[c])] -= avg
    return K2


def gram(Ks):
    F = Ks.reshape(len(Ks), -1)
    return np.real(F.conj() @ F.T)


def sectors(Ks):
    """Coefficient bases (over the G-orthonormal Ks) of the colour singlets, octets, |Y|=7/6 and |Y|=1/6 triplets."""
    C = L.casimir_su3(Ks)
    ev, U = np.linalg.eigh(C)
    out = {}
    out['sing'] = U[:, np.abs(ev) < 1e-8]
    out['oct'] = U[:, np.abs(ev - 3) < 1e-8]
    trip = U[:, np.abs(ev - 4 / 3) < 1e-8]
    # hypercharge: Y K = YR K - K YL (diagonal) ; |Y| on the triplets: build Y^2 form
    Ych = L.YR[:, None] - L.YL[None, :]
    Kt = np.tensordot(trip.T, Ks, axes=1)
    Y2 = np.array([[np.real(np.sum(np.conj(a) * (Ych ** 2) * b)) for b in Kt] for a in Kt])
    e2, V2 = np.linalg.eigh(Y2)
    out['lq76'] = trip @ V2[:, np.abs(e2 - 49 / 36) < 1e-8]
    out['lq16'] = trip @ V2[:, np.abs(e2 - 1 / 36) < 1e-8]
    return out


def couplings(K):
    """(y_tt, y_bb (mass basis), y_tautau) of one G-unit K, II-3F convention y = 2 g_R x (complex)."""
    yt = 2 * Dt.G_R * L.top_entry(K)
    d = Dt.VCKM.conj().T @ (2 * Dt.G_R * L.neutral_block(K, 0, 1)) @ Dt.VCKM
    e = 2 * Dt.G_R * L.neutral_block(K, 3, 1)
    return yt, d[2, 2], e[2, 2]


def level_readout(Kcl):
    """max |coupling| over the real span of a cluster of G-orthonormal K's."""
    vals = np.array([couplings(k) for k in Kcl])          # (m, 3) complex
    res = []
    for j in range(3):
        v = vals[:, j]
        res.append(float(np.linalg.svd(np.vstack([v.real, v.imag]), compute_uv=False)[0]))
    return res


def clusters(lam, Z, tol):
    order = np.argsort(lam)
    lam, Z = lam[order], Z[:, order]
    cl = []
    i = 0
    while i < len(lam):
        j = i + 1
        while j < len(lam) and abs(lam[j] - lam[i]) <= tol:
            j += 1
        cl.append((float(np.mean(lam[i:j])), Z[:, i:j]))
        i = j
    return cl
