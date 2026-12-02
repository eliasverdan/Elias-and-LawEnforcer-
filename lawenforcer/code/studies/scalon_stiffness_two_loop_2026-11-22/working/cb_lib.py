"""Computation CB library: the effective potential V0 + V1 + V2 on the (n_D5, r_h) plane (PROTOCOL_CB.txt s.1.2-1.4).
Machinery only; no decisive output of its own.

Normalisation (Martin, hep-ph/0111209, (1.1)): V = V0 + V1/(16 pi^2) + V2/(16 pi^2)^2, all in units of mu (Q2 = 1).
 - V1 (the record's convention, glhs_lib.V1_heavy_E / ha_heavy.PlaneH): heavy modes only, subspaces fixed at the vacuum
   (s0, 0).
 - V2: Martin (4.1)-(4.11) in mass eigenbases at each field point. A term is dropped when ALL its lines are light
   (PROTOCOL s.1.3).
Shared two-loop assembly (also used by the O(N) toy):
   v2_scalar(m2, O, T, Qfun, light) = V_SSS + V_SS;  V_SSS = (1/12) sum lambda_ijk^2 f_SSS;  V_SS = (1/8) sum
   lambda^iijj J_i J_j, done as (1/8)[Q(A, A) - Q(A_L, A_L)] with A = O diag(J) O^T.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twoloop_funcs as TF   # noqa: E402  (the loop-function library, tested separately)

K16 = 16 * math.pi ** 2


def J1(x):
    return TF.J(x, 1.0)


# ------------------------------------------------------------------------------------------- shared scalar assembly
def rotate3(T, O):
    """lambda_ijk = sum_abk T_abk O_ai O_bj O_kk'."""
    X = np.tensordot(T, O, axes=([2], [0]))                    # a b k'
    X = np.tensordot(X, O, axes=([1], [0]))                    # a k' j
    X = np.tensordot(X, O, axes=([0], [0]))                    # k' j i
    return X.transpose(2, 1, 0)


REL_ZERO = 1e-24      # couplings^2 below REL_ZERO x (largest coupling^2 of that term) are numerical zeros and skipped


def v_sss(m2, lam, light, chunk=400000):
    """(1/12) sum_ijk lam_ijk^2 f_SSS(m_i, m_j, m_k), skipping all-light triples; symmetric reduction i <= j <= k."""
    n = len(m2)
    tot = 0.0
    m2c = np.clip(m2, 0.0, None)                               # tachyonic tree masses would need |m2|; flagged below
    thr = REL_ZERO * float(np.max(lam * lam)) if lam.size else 0.0
    for a in range(n):
        jj, kk = np.triu_indices(n - a, 0)
        jj = jj + a; kk = kk + a
        ii = np.full(jj.shape, a)
        l2 = lam[ii, jj, kk] ** 2
        keep = l2 > max(thr, 1e-300)
        if light is not None:
            keep &= ~(light[ii] & light[jj] & light[kk])
        if not keep.any():
            continue
        ii, jj, kk, l2 = ii[keep], jj[keep], kk[keep], l2[keep]
        mult = np.where((ii == jj) & (jj == kk), 1.0, np.where((ii == jj) | (jj == kk), 3.0, 6.0))
        f = TF.f_SSS(m2c[ii], m2c[jj], m2c[kk], 1.0)
        tot += float(np.sum(mult * l2 * f))
    return tot / 12.0


def v_ss(m2, O, Qfun, light):
    Jm = J1(np.clip(m2, 0.0, None))
    A = (O * Jm) @ O.T
    full = Qfun(A, A)
    if light is not None and light.any() and np.any(Jm[light] != 0.0):
        OL = O[:, light]; AL = (OL * Jm[light]) @ OL.T
        lo = Qfun(AL, AL)
    else:
        lo = 0.0
    return (full - lo) / 8.0


# ------------------------------------------------------------------------------------------- the PS plane potential
class PlanePotential:
    """V0 + V1 + V2 on phi = s n + h r for the record's GL-S content at one scale (units of mu)."""

    def __init__(self, cp, c, g, fam, r, E, mt2, two_loop=True):
        self.cp = cp; hs = cp.hs; self.hs = hs; S = cp.S; C = cp.C; B = cp.B
        self.c = np.asarray(c, float); self.g = g; self.fam = fam; self.r = np.asarray(r, float); self.mt2 = mt2
        self.two_loop = two_loop
        n = np.array(S.nD5, float); n /= np.linalg.norm(n); self.n = n
        r_ = self.r
        PTS7 = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2)]
        Bv = np.array([B.val(a * n + b * r_) for a, b in PTS7])
        Mm = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in PTS7], float)
        self.v4, *_ = np.linalg.lstsq(Mm, Bv @ self.c, rcond=None)
        self.Hn = np.tensordot(self.c, S.H_D5, axes=1)
        self.Hr = np.tensordot(self.c, np.array(B.hess(r_)), axes=1)
        Hs = np.tensordot(self.c, np.array(B.hess(n + r_)), axes=1)
        self.Hx = 0.5 * (Hs - self.Hn - self.Hr)
        self.E1 = hs.E_hess(E); self.eE = float(r_ @ self.E1 @ r_)
        self.PD = np.zeros(C.n); self.PD[hs.H.DOUB] = 1.0
        gv = np.array([g[k] for k in ('4', 'L', 'R')])[cp.fac]; self.gv = gv
        gg = {0: g['4'], 1: g['L'], 2: g['R']}
        Vn = C.mass2(n, gg); Vr = C.mass2(r_, gg); Vs = C.mass2(n + r_, gg)
        self.Vn, self.Vr, self.Vx = Vn, Vr, 0.5 * (Vs - Vn - Vr)
        self.Fn = []; self.Fr = []; self.Yb = []
        for cpf in fam:
            self.Fn.append(sum(cpf[k] * S.M.ys[k](n) for k in S.names))
            self.Fr.append(sum(cpf[k] * S.M.ys[k](r_) for k in S.names))
        eye = np.eye(C.n)
        for cpf in fam:                                          # dM_F / dphi_a for every real coordinate a
            self.Yb.append(np.array([sum(cpf[k] * S.M.ys[k](eye[a]) for k in S.names) for a in range(C.n)]))
        self.FG = [Gm for _, Gm in S.M.fg] if hasattr(S.M, 'fg') else None
        if two_loop:
            self.Tn = cp.third_tensor(self.c, n)
            self.Tr = cp.third_tensor(self.c, r_)
        self.heavy_set = False

    # ---------------- mass matrices on the plane
    def Ms(self, s, h):
        M = s * s * self.Hn + h * h * self.Hr + 2 * s * h * self.Hx + s * s * self.E1
        M[np.diag_indices_from(M)] += self.mt2 * self.PD
        return M

    def Mv(self, s, h):
        return s * s * self.Vn + h * h * self.Vr + 2 * s * h * self.Vx

    def V0(self, s, h):
        a = self.v4
        return (a[0] * s ** 4 + a[1] * s ** 3 * h + a[2] * s * s * h * h + a[3] * s * h ** 3 + a[4] * h ** 4
                + 0.5 * s * s * h * h * self.eE + 0.5 * self.mt2 * h * h)

    # ---------------- heavy / light subspaces at the vacuum
    def set_vacuum(self, s0):
        cp = self.cp; C = self.cp.C; n = self.n
        Tn = C.t @ n
        U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
        rank = int((sv > 1e-9 * sv.max()).sum())
        unbroken = U[:, rank:]
        Tu = np.einsum('ga,gij->aij', unbroken, C.t)
        ew = np.array([Tu[a] @ self.r for a in range(Tu.shape[0])])
        L = np.concatenate([Tn.T, n[:, None], self.r[:, None], ew.T], axis=1)
        UL, sL, _ = np.linalg.svd(L, full_matrices=False)
        self.UL = UL[:, sL > 1e-9 * sL.max()]
        w, V = np.linalg.eigh(np.eye(C.n) - self.UL @ self.UL.T)
        self.Qs = V[:, w > 0.5]
        Mv = self.Mv(s0, 0.0)
        wv, Vv = np.linalg.eigh(Mv)
        self.Qv = Vv[:, wv > 1e-8 * s0 * s0]
        self.ULv = Vv[:, wv <= 1e-8 * s0 * s0]
        self.Qf = []
        for Fn in self.Fn:
            A = (s0 * Fn) @ (s0 * Fn).conj().T
            wf, Uf = np.linalg.eigh(A); self.Qf.append(Uf[:, wf > 1e-8 * s0 * s0])
        self.heavy_set = True
        self.s0 = s0

    # ---------------- one loop (heavy only)
    def V1(self, s, h):
        Ms = self.Ms(s, h)
        if self.heavy_set:
            ms = np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs)
            mv = np.linalg.eigvalsh(self.Qv.T @ self.Mv(s, h) @ self.Qv)
            mf = []
            for Fn, Fr, Q in zip(self.Fn, self.Fr, self.Qf):
                if Q.shape[1]:
                    MF = s * Fn + h * Fr
                    mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
            mf = np.array(mf)
        else:
            ms = np.linalg.eigvalsh(Ms); mv = np.linalg.eigvalsh(self.Mv(s, h))
            mf = np.array([])

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
        return (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2)) / (4 * K16)

    # ---------------- two loop
    def bases(self, s, h, full):
        """(m2, O, lightS, mv2, Nv, lightV, tachyon) for V2.
        full=True: the full tree mass eigenbases with the actual masses; no state is light (controls V3, treatment (b)).
        full=False, the matching mode (deviation D3): heavy scalars diagonalise Qs^T Ms Qs and heavy vectors
        Qv^T Mv Qv (the record's heavy-only V1 subspaces); light scalars span UL and light vectors ULv, with m^2 = 0;
        the light-heavy blocks are dropped (leading order of the hard-region expansion). tachyon: the most negative
        (heavy, in matching mode) scalar m^2."""
        Ms = self.Ms(s, h); Mv = self.Mv(s, h)
        if full:
            m2, O = np.linalg.eigh(Ms)
            mv2, Nv = np.linalg.eigh(Mv)
            return (m2, O, np.zeros(len(m2), bool), np.clip(mv2, 0.0, None), Nv, np.zeros(len(mv2), bool),
                    float(min(0.0, m2.min())))
        wh, Vh = np.linalg.eigh(self.Qs.T @ Ms @ self.Qs)
        nl = self.UL.shape[1]
        O = np.concatenate([self.Qs @ Vh, self.UL], axis=1)
        m2 = np.concatenate([wh, np.zeros(nl)])
        lightS = np.concatenate([np.zeros(len(wh), bool), np.ones(nl, bool)])
        wv, Wv = np.linalg.eigh(self.Qv.T @ Mv @ self.Qv)
        nlv = self.ULv.shape[1]
        Nv = np.concatenate([self.Qv @ Wv, self.ULv], axis=1)
        mv2 = np.concatenate([np.clip(wv, 0.0, None), np.zeros(nlv)])
        lightV = np.concatenate([np.zeros(len(wv), bool), np.ones(nlv, bool)])
        return m2, O, lightS, mv2, Nv, lightV, float(min(0.0, wh.min()))

    def fermion_basis(self, s, h, full):
        """fermion masses and Takagi basis per family; in matching mode every fermion is light, so massless (D3)."""
        out = []
        for fi in range(len(self.Fn)):
            MF = s * self.Fn[fi] + h * self.Fr[fi]
            if full:
                out.append(self.cp.takagi(MF))
            else:
                out.append((np.zeros(MF.shape[0]), np.eye(MF.shape[0], dtype=complex)))
        return out

    def V2(self, s, h, parts=False, full=False):
        """per-state reference implementation. full=True: no light subtraction (every term kept, actual masses); used by
        control V3 (the RG relation holds for the full V). full=False: the matching mode of deviation D3."""
        cp = self.cp; C = cp.C
        phi = s * self.n + h * self.r
        m2, O, lightS, mv2, Nv, lightV, tachyon = self.bases(s, h, full)
        res = {}
        # scalars
        T = s * self.Tn + h * self.Tr
        lam = rotate3(T, O)
        res['SSS'] = v_sss(m2, lam, lightS)
        res['SS'] = v_ss(m2, O, lambda A1, A2: cp.quartic_AA(self.c, A1, A2), lightS)
        # vectors
        gv = self.gv; t = cp.t
        tg = gv[:, None, None] * t                               # g_A t_A
        U_a = np.einsum('Aa,Aij->aij', Nv, tg)                    # sum_A N_Aa g_A t_A, per vector eigenstate a
        UO = np.matmul(U_a, O)                                    # (u_a O)
        # V_VS: g^aaii = 2 |u_a O_i|^2
        gaaii = 2.0 * np.einsum('aik,aik->ak', UO, UO)
        Jv = J1(mv2); Js = J1(np.clip(m2, 0.0, None))
        fvs = TF.f_VS(mv2[:, None] * np.ones_like(m2)[None, :], np.clip(m2, 0, None)[None, :] * np.ones_like(mv2)[:, None], 1.0)
        maskVS = ~(lightV[:, None] & lightS[None, :])
        res['VS'] = 0.25 * float(np.sum(gaaii * fvs * maskVS))
        # V_SSV: g^aij = (O^T u_a O)_ij
        gaij = np.matmul(O.T, UO)                                 # O^T u_a O
        tot = 0.0
        m2c = np.clip(m2, 0.0, None)
        X = m2c[:, None] * np.ones((1, len(m2c))); Y = X.T
        thr = max(REL_ZERO * float(np.max(gaij ** 2)), 1e-300)
        for a in range(len(mv2)):
            G2 = gaij[a] ** 2
            mask = G2 > thr
            if lightV[a]:
                mask &= ~(lightS[:, None] & lightS[None, :])
            if not mask.any():
                continue
            f = TF.f_SSV(X[mask], Y[mask], np.full(int(mask.sum()), mv2[a]), 1.0)
            tot += float(np.sum(G2[mask] * f))
        res['SSV'] = 0.25 * tot
        # V_VVS: g^abi = d m^2_ab / d phi_i
        P = t @ phi                                               # (A, n): t_A phi
        GAB = (gv[:, None, None] * gv[None, :, None]) * (np.einsum('Aji,Bj->ABi', t, P) + np.einsum('Bji,Aj->ABi', t, P))
        X_ = np.tensordot(GAB, O, axes=([2], [0]))                # A B k
        X_ = np.tensordot(Nv, X_, axes=([0], [0]))                # a B k
        gabi = np.tensordot(Nv, X_, axes=([0], [1])).transpose(1, 0, 2)   # a b k  (= einsum Aa,Bb,ABi,ik->abk)
        tot = 0.0
        thr = max(REL_ZERO * float(np.max(gabi ** 2)), 1e-300)
        for a in range(len(mv2)):
            for b in range(len(mv2)):
                G2 = gabi[a, b] ** 2
                mask = G2 > thr
                if lightV[a] and lightV[b]:
                    mask &= ~lightS
                if not mask.any():
                    continue
                k = int(mask.sum())
                f = TF.f_VVS(np.full(k, mv2[a]), np.full(k, mv2[b]), m2c[mask], 1.0)
                tot += float(np.sum(G2[mask] * f))
        res['VVS'] = 0.25 * tot
        # V_gauge
        fg_ = cp.f * gv[:, None, None]
        gabc = np.einsum('Aa,Bb,Cc,ABC->abc', Nv, Nv, Nv, fg_, optimize=True)
        A3, B3, C3 = np.meshgrid(np.arange(len(mv2)), np.arange(len(mv2)), np.arange(len(mv2)), indexing='ij')
        G2 = gabc ** 2
        mask = (G2 > max(REL_ZERO * float(np.max(G2)), 1e-300)) & ~(lightV[A3] & lightV[B3] & lightV[C3])
        res['gauge'] = (1 / 12) * float(np.sum(G2[mask] * TF.f_gauge(mv2[A3[mask]], mv2[B3[mask]], mv2[C3[mask]], 1.0))) if mask.any() else 0.0
        # fermions (all light at f = 1e-5; only terms with a heavy boson are kept)
        heavyS = ~lightS; heavyV = ~lightV
        ffs = ffbs = ffv = ffbv = 0.0
        fb = self.fermion_basis(s, h, full)
        for fi in range(len(self.Fn)):
            mF, W = fb[fi]
            mF2 = mF ** 2
            if heavyS.any():
                Yk = np.einsum('aIJ,ak->kIJ', self.Yb[fi], O[:, heavyS])          # M_F(O_k), heavy k
                yk = np.einsum('Ii,kIJ,Jj->kij', W.conj(), Yk, W.conj(), optimize=True)   # W^dag Y W*
                xI = mF2[None, :, None] * np.ones_like(yk.real); yJ = mF2[None, None, :] * np.ones_like(yk.real)
                zk = m2c[heavyS][:, None, None] * np.ones_like(yk.real)
                ffs += 0.5 * float(np.sum(np.abs(yk) ** 2 * TF.f_FFS(xI, yJ, zk, 1.0)))
                ffbs += 0.5 * float(np.real(np.sum(yk ** 2 * (mF[None, :, None] * mF[None, None, :])
                                                   * TF.f_FFbarS(xI, yJ, zk, 1.0))))
            if heavyV.any() and self.FG is not None:
                Ga = np.einsum('Aa,A,AIJ->aIJ', Nv[:, heavyV], gv, np.array(self.FG))
                ga = np.einsum('Ii,aIJ,Jj->aij', W, Ga, W.conj(), optimize=True)    # W^T G W*
                xI = mF2[None, :, None] * np.ones_like(ga.real); yJ = mF2[None, None, :] * np.ones_like(ga.real)
                za = mv2[heavyV][:, None, None] * np.ones_like(ga.real)
                ffv += 0.5 * float(np.sum(np.abs(ga) ** 2 * TF.f_FFV(xI, yJ, za, 1.0)))
                ffbv += 0.5 * float(np.real(np.sum(ga ** 2 * (mF[None, :, None] * mF[None, None, :])
                                                   * TF.f_FFbarV(xI, yJ, za, 1.0))))
        res['FFS'] = ffs; res['FFbarS'] = ffbs; res['FFV'] = ffv; res['FFbarV'] = ffbv
        tot2 = sum(res.values())
        if parts:
            res['tachyon_min_m2'] = tachyon
            res['n_light_S'] = int(lightS.sum()); res['n_light_V'] = int(lightV.sum())
            return tot2 / K16 ** 2, res
        return tot2 / K16 ** 2

    # ---------------- two loop, summed over mass levels (rev. 22 Nov, for speed)
    def V2g(self, s, h, parts=False, full=False):
        """V2 with every sum taken over mass LEVELS: states whose clipped m^2 agree to LEVEL_TOL x max|m^2| (and share the
        light flag) form one level; the couplings squared are summed over each level's members first, and each loop
        function is evaluated once per level combination. Same terms, masks and normalisation as V2; equal to V2 to
        rounding when the levels are exact degeneracies (checked by cb_v2g_check.py)."""
        cp = self.cp
        phi = s * self.n + h * self.r
        m2, O, lightS, mv2, Nv, lightV, tachyon = self.bases(s, h, full)
        m2c = np.clip(m2, 0.0, None)
        MS, LS_, PS = levels(m2c, lightS)
        res = {}
        # SSS
        T = s * self.Tn + h * self.Tr
        lam = rotate3(T, O)
        G = group3(lam * lam, PS, PS, PS)
        res['SSS'] = sym_sum3(G, MS, LS_, TF.f_SSS) / 12.0
        res['SS'] = v_ss(m2, O, lambda A1, A2: cp.quartic_AA(self.c, A1, A2), lightS)
        # vectors
        MV, LV, PV = levels(mv2, lightV)
        gv = self.gv; t = cp.t
        tg = gv[:, None, None] * t
        U_a = np.einsum('Aa,Aij->aij', Nv, tg)
        UO = np.matmul(U_a, O)
        gaaii = 2.0 * np.einsum('aik,aik->ak', UO, UO)
        Gvs = PV @ gaaii @ PS.T                                          # (LV, LS)
        mask = (Gvs > thr_of(Gvs)) & ~(LV[:, None] & LS_[None, :])
        AA, BB = np.nonzero(mask)
        res['VS'] = 0.25 * float(np.sum(Gvs[AA, BB] * TF.f_VS(MV[AA], MS[BB], 1.0))) if len(AA) else 0.0
        gaij = np.matmul(O.T, UO)
        G = group3(gaij ** 2, PV, PS, PS)                                # (LV, LS, LS)
        mask = (G > thr_of(G)) & ~(LV[:, None, None] & LS_[None, :, None] & LS_[None, None, :])
        AA, II, JJ = np.nonzero(mask)
        res['SSV'] = 0.25 * float(np.sum(G[AA, II, JJ] * TF.f_SSV(MS[II], MS[JJ], MV[AA], 1.0))) if len(AA) else 0.0
        P = t @ phi
        GAB = (gv[:, None, None] * gv[None, :, None]) * (np.einsum('Aji,Bj->ABi', t, P) + np.einsum('Bji,Aj->ABi', t, P))
        X_ = np.tensordot(GAB, O, axes=([2], [0]))
        X_ = np.tensordot(Nv, X_, axes=([0], [0]))
        gabi = np.tensordot(Nv, X_, axes=([0], [1])).transpose(1, 0, 2)
        G = group3(gabi ** 2, PV, PV, PS)                                # (LV, LV, LS)
        mask = (G > thr_of(G)) & ~(LV[:, None, None] & LV[None, :, None] & LS_[None, None, :])
        AA, BB, KK = np.nonzero(mask)
        res['VVS'] = 0.25 * float(np.sum(G[AA, BB, KK] * TF.f_VVS(MV[AA], MV[BB], MS[KK], 1.0))) if len(AA) else 0.0
        fg_ = cp.f * gv[:, None, None]
        gabc = np.einsum('Aa,Bb,Cc,ABC->abc', Nv, Nv, Nv, fg_, optimize=True)
        G = group3(gabc ** 2, PV, PV, PV)
        mask = (G > thr_of(G)) & ~(LV[:, None, None] & LV[None, :, None] & LV[None, None, :])
        AA, BB, CC = np.nonzero(mask)
        res['gauge'] = (1 / 12) * float(np.sum(G[AA, BB, CC] * TF.f_gauge(MV[AA], MV[BB], MV[CC], 1.0))) if len(AA) else 0.0
        # fermions (all light at f = 1e-5; only terms with a heavy boson are kept)
        heavyS = ~lightS; heavyV = ~lightV
        MSh, _, PSh = levels(m2c[heavyS], np.zeros(int(heavyS.sum()), bool))
        MVh, _, PVh = levels(mv2[heavyV], np.zeros(int(heavyV.sum()), bool))
        ffs = ffbs = ffv = ffbv = 0.0
        fb = self.fermion_basis(s, h, full)
        for fi in range(len(self.Fn)):
            mF, W = fb[fi]
            MF2, _, PF = levels(mF ** 2, np.zeros(len(mF), bool))
            mFl = np.sqrt(MF2)
            if heavyS.any():
                Yk = np.einsum('aIJ,ak->kIJ', self.Yb[fi], O[:, heavyS])
                yk = np.einsum('Ii,kIJ,Jj->kij', W.conj(), Yk, W.conj(), optimize=True)
                Ga = group3(np.abs(yk) ** 2, PSh, PF, PF)
                Gb = group3(np.real(yk ** 2), PSh, PF, PF)
                KK, II, JJ = np.nonzero(np.abs(Ga) > thr_of(np.abs(Ga)))
                if len(KK):
                    ffs += 0.5 * float(np.sum(Ga[KK, II, JJ] * TF.f_FFS(MF2[II], MF2[JJ], MSh[KK], 1.0)))
                    ffbs += 0.5 * float(np.sum(Gb[KK, II, JJ] * mFl[II] * mFl[JJ] * TF.f_FFbarS(MF2[II], MF2[JJ], MSh[KK], 1.0)))
            if heavyV.any() and self.FG is not None:
                Gm = np.einsum('Aa,A,AIJ->aIJ', Nv[:, heavyV], gv, np.array(self.FG))
                ga = np.einsum('Ii,aIJ,Jj->aij', W, Gm, W.conj(), optimize=True)
                Ga = group3(np.abs(ga) ** 2, PVh, PF, PF)
                Gb = group3(np.real(ga ** 2), PVh, PF, PF)
                AA, II, JJ = np.nonzero(np.abs(Ga) > thr_of(np.abs(Ga)))
                if len(AA):
                    ffv += 0.5 * float(np.sum(Ga[AA, II, JJ] * TF.f_FFV(MF2[II], MF2[JJ], MVh[AA], 1.0)))
                    ffbv += 0.5 * float(np.sum(Gb[AA, II, JJ] * mFl[II] * mFl[JJ] * TF.f_FFbarV(MF2[II], MF2[JJ], MVh[AA], 1.0)))
        res['FFS'] = ffs; res['FFbarS'] = ffbs; res['FFV'] = ffv; res['FFbarV'] = ffbv
        tot2 = sum(res.values())
        if parts:
            res['tachyon_min_m2'] = tachyon
            res['n_light_S'] = int(lightS.sum()); res['n_light_V'] = int(lightV.sum())
            res['n_levels_S'] = int(len(MS)); res['n_levels_V'] = int(len(MV))
            return tot2 / K16 ** 2, res
        return tot2 / K16 ** 2

    def V(self, s, h, two=True):
        v = self.V0(s, h) + self.V1(s, h)
        if two and self.two_loop:
            v += self.V2g(s, h) if USE_LEVELS else self.V2(s, h)
        return v


USE_LEVELS = True     # production uses V2g; V2 (per state) is kept as its reference
LEVEL_TOL = 1e-10


def levels(m2c, light, tol=None):
    """mass levels: (level m^2, level light flag, membership matrix P (levels x states))."""
    tol = LEVEL_TOL if tol is None else tol
    n = len(m2c)
    if n == 0:
        return np.zeros(0), np.zeros(0, bool), np.zeros((0, 0))
    scale = max(float(np.max(np.abs(m2c))), 1e-300)
    order = np.argsort(m2c, kind='stable')
    gid = np.empty(n, int); g = -1; last_m = None; last_l = None
    mem = []; fl = []
    for i in order:
        if g < 0 or m2c[i] - last_m > tol * scale or bool(light[i]) != last_l:
            g += 1; mem.append([]); fl.append(bool(light[i])); last_l = bool(light[i])
        mem[g].append(float(m2c[i])); last_m = m2c[i]; gid[i] = g
    P = np.zeros((g + 1, n)); P[gid, np.arange(n)] = 1.0
    return np.array([np.mean(v) for v in mem]), np.array(fl), P


def group3(X, P1, P2, P3):
    """sum over level members: G_abc = sum_ijk P1_ai P2_bj P3_ck X_ijk."""
    Y = np.tensordot(X, P3, axes=([2], [1]))          # i j c
    Y = np.tensordot(Y, P2, axes=([1], [1]))          # i c b
    Y = np.tensordot(P1, Y, axes=([1], [0]))          # a c b
    return Y.transpose(0, 2, 1)


def thr_of(G):
    return max(REL_ZERO * float(np.max(np.abs(G))) if G.size else 0.0, 1e-300)


def sym_sum3(G, M, light, f):
    """sum_abc G_abc f(M_a, M_b, M_c) for a symmetric G, over a <= b <= c with multiplicities; all-light triples dropped."""
    L = len(M)
    tot = 0.0
    thr = thr_of(G)
    for a in range(L):
        bb, cc = np.triu_indices(L - a, 0)
        bb = bb + a; cc = cc + a
        aa = np.full(bb.shape, a)
        g = G[aa, bb, cc]
        keep = (g > thr) & ~(light[aa] & light[bb] & light[cc])
        if not keep.any():
            continue
        aa, bb, cc, g = aa[keep], bb[keep], cc[keep], g[keep]
        mult = np.where((aa == bb) & (bb == cc), 1.0, np.where((aa == bb) | (bb == cc), 3.0, 6.0))
        tot += float(np.sum(mult * g * f(M[aa], M[bb], M[cc], 1.0)))
    return tot
