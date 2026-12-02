"""Test GL-C machinery: the general two-loop beta functional of the quartic couplings, in functional form.

Source formula: Luo, Wang, Xiao, Phys. Rev. D 67, 065019 (2003), hep-ph/0211440, eq. (sca4) of the arXiv source
(section "The scalar quartic couplings"), which corrects Machacek & Vaughn, Nucl. Phys. B222 (1983) 83, B236 (1984)
221, B249 (1985) 70. Conventions there: real scalars, V = lambda_abcd phi^4/4!, Weyl fermions with
L = -1/2 (Y^a_jk psi_j psi_k phi_a + h.c.), kappa = 1/2, D phi = d phi - i g theta^A V phi (theta^A Hermitian,
imaginary antisymmetric), beta = beta^I/(16pi^2) + beta^II/(16pi^2)^2, t = ln mu.

Functional form (F(phi) = beta_abcd phi^4/4!; derivation in working/GLC_PROTOCOL.txt s.3). With V2 = V''(phi),
V3 = V'''(phi), M = M_F(phi) = sum_a Y^a phi_a, u_A = t_A phi (t_A = i theta^A, real antisymmetric), P_AB = u_A.u_B:
  -Lbar^3              -> -1/2 V2_ef V3_egh V3_fgh
  -4k Lbar^{2Y}        -> -2k tr(V2 V2 Y2S)
  8k Hbar^lambda       ->  4k V2_ef Re tr(M Y^e* M Y^f*)
  4k(H^Y+2Hbar^Y+2H^3) ->  4k [tr(Y2F (M^+M)^2) + 2 Re tr(Y^e M^+ Y^e M^+ M M^+) + tr(M M^+ Y^e M^+ M Y^e*)]
  2 g^2 Lbar^{2S}      ->  tr(V2 V2 C2S)
  -6 g^2 L^{2g}        -> -3 sum_A g_A^2 tr(t_A V2 t_A V2)
  4k g^2 (H^S - H^F)   ->  4k [Re tr(M(C2S phi) M^+ M M^+) - tr(C2F (M M^+)^2) - tr(C2F (M^+ M)^2)]
  +5/2 g^4 A^lambda    -> -5/2 sum_AB g_A^2 g_B^2 tr(V2 {t_A,t_B}) P_AB
  +1/2 g^4 Abar^lam    ->  1/4 sum_AB g_A^2 g_B^2 w_AB.V2.w_AB,  w_AB = {t_A,t_B} phi
  -4k g^4 (B^Y - 10 Bbar^Y), B^Y -> 1/2 sum g_A^2 g_B^2 P_AB [tr(tF_A* tF_B* M M^+) + tr(M tF_A tF_B M^+)],
                             Bbar^Y -> 1/2 sum g_A^2 g_B^2 P_AB tr(tF_A* M tF_B M^+)
  g^6 K8 A             ->  1/2 sum_AB g_A^4 g_B^2 K8_{f(A)} P_AB^2,  K8 = 161/6 C2(G) - 32/3 k S2(F) - 7/3 S2(S)
  -15/2 g^6 A^S        -> -15/2 (C2S phi).grad A,  A(phi) = 1/2 sum g_A^2 g_B^2 P_AB^2
  27 g^6 A^g           ->  27/2 sum_f g_f^6 f^ACE f^BDE P_AB P_CD
  wave-function terms (sum_i Q(i) lambda_abcd) -> (Q phi).grad V, with
    Q = 1/2 Lambda^2(S) - k [3 H^2(S) + 2 Hbar^2(S)] + 10 k Y^{2F}(S) - sum_f g_f^4 K7_f C2S_f + 3/2 C2S^2,
    K7 = 35/3 C2(G) - 10/3 k S2(F) - 11/12 S2(S).
Product groups: g^2 theta theta -> sum_A g_A^2 theta^A theta^A; the bracket K8 attaches to one gauge line, K7 to the
Casimir's own factor; A^g lives inside one simple factor. This generalisation is tested on the Standard Model
(sm_twoloop_control.py) against Buttazzo et al., arXiv:1307.3536, appendix A.
Fermions are passed per family (lists of blocks): every Yukawa term is a trace of block-diagonal matrices.
"""
import math
import numpy as np

PI = math.pi
K16 = 16 * PI * PI
KAPPA = 0.5


class GaugeData:
    """t: (NA, n, n) real antisymmetric scalar generators (delta phi = t_A phi); factor: (NA,) labels;
    tF: (NA, nf, nf) Hermitian fermion generators for ONE family; nfam: number of identical families (for S2(F)).
    C2G: dict factor -> C2(G). S2S per factor = -tr(t_A t_A) (real scalars), S2F = nfam tr(tF_A tF_A)."""
    def __init__(self, t, factor, tF, C2G, nfam):
        self.t = np.asarray(t, float); self.factor = np.asarray(factor); self.tF = np.asarray(tF, complex)
        self.NA, self.n = self.t.shape[0], self.t.shape[1]
        self.factors = sorted(set(self.factor.tolist()))
        self.C2G = dict(C2G); self.nfam = nfam
        self.S2S = {}; self.S2F = {}
        for f in self.factors:
            sel = np.where(self.factor == f)[0]
            self.S2S[f] = float(np.mean([-np.trace(self.t[A] @ self.t[A]) for A in sel]))
            self.S2F[f] = float(nfam * np.mean([np.real(np.trace(self.tF[A] @ self.tF[A])) for A in sel]))
        # structure constants from the (faithful) fermion generators: [T_A, T_B] = i f_ABC T_C (Hermitian T);
        # the same f gives [theta_A, theta_B] = i f theta_C on the scalars, i.e. [t_A, t_B] = -f_ABC t_C.
        self.fstruct = {}
        for f in self.factors:
            sel = np.where(self.factor == f)[0]
            if self.C2G[f] == 0:
                self.fstruct[f] = (sel, None)
                continue
            G = np.array([[np.real(np.trace(self.tF[A] @ self.tF[B])) for B in sel] for A in sel])
            Ginv = np.linalg.inv(G)
            F = np.zeros((len(sel),) * 3)
            for i, A in enumerate(sel):
                for j, B in enumerate(sel):
                    Cm = self.tF[A] @ self.tF[B] - self.tF[B] @ self.tF[A]
                    proj = np.array([np.trace(self.tF[C] @ Cm) for C in sel])
                    F[i, j] = np.real(-1j * (Ginv @ proj))
            self.fstruct[f] = (sel, F)
        self.tt = np.einsum('aij,bjk->abik', self.t, self.t)
        NA, n = self.NA, self.n
        self.ttT_flat = self.tt.transpose(0, 1, 3, 2).reshape(NA * NA, n * n)          # rows: (t_a t_c)^T flattened
        self.tt2_flat = (self.tt + self.tt.transpose(1, 0, 2, 3)).reshape(NA * NA * n, n)  # {t_a, t_c} stacked

    def check_fstruct(self):
        worst = 0.0
        for f in self.factors:
            sel, F = self.fstruct[f]
            if F is None:
                continue
            Cm = np.einsum('acd,bcd->ab', F, F)
            worst = max(worst, np.abs(Cm - self.C2G[f] * np.eye(len(sel))).max() / self.C2G[f])
        return worst


def scalar_casimir(gd, gA):
    C = -np.einsum('a,aij,ajk->ik', gA ** 2, gd.t, gd.t)
    Cf = {f: -np.einsum('aij,ajk->ik', gd.t[gd.factor == f], gd.t[gd.factor == f]) for f in gd.factors}
    return C, Cf


def fermion_casimir(gd, gA):
    return np.einsum('a,aij,ajk->ik', gA ** 2, gd.tF, gd.tF)


def yukawa_invariants(Yf, C2F, diag_only=False):
    """Scalar-index invariants (n x n), summed over families, and per-family Y2(F) = sum_a Y^a+ Y^a.
    Yf: list over families of (n, nf, nf) complex symmetric Yukawa tensors (couplings included).
    diag_only: H2S, Hb2S, Y2FS returned as diagonal matrices (exact when they are multiples of the identity on each
    irreducible field, Schur; checked in controls_prefreeze.py against the full matrices)."""
    n = Yf[0].shape[0]
    out = dict(Y2S=np.zeros((n, n)), H2S=np.zeros((n, n)), Hb2S=np.zeros((n, n)), Y2FS=np.zeros((n, n)), Y2F=[])
    for Y in Yf:
        Yc = Y.conj()
        out['Y2S'] += 0.5 * np.real(np.einsum('aij,bij->ab', Yc, Y) + np.einsum('bij,aij->ab', Yc, Y))
        P1 = np.einsum('cij,cjk->ik', Y, Yc)
        P2 = np.einsum('cij,cjk->ik', Yc, Y)
        out['Y2F'].append(P2)
        if np.abs(Y).max() == 0:
            continue
        if diag_only:
            out['H2S'] += np.diag(0.5 * np.real(np.einsum('aij,ajk,ki->a', Y, Yc, P1, optimize=True)
                                                + np.einsum('aij,ajk,ki->a', Yc, Y, P2, optimize=True)))
            Z1 = np.einsum('aij,cjk->acik', Y, Yc, optimize=True)
            Z2 = np.einsum('aij,cjk->acik', Yc, Y, optimize=True)
            out['Hb2S'] += np.diag(0.5 * np.real(np.einsum('acik,acki->a', Z1, Z1, optimize=True)
                                                 + np.einsum('acik,acki->a', Z2, Z2, optimize=True)))
            out['Y2FS'] += np.diag(np.real(np.einsum('ij,ajk,aki->a', C2F, Y, Yc, optimize=True)))
            continue
        out['H2S'] += 0.5 * np.real(np.einsum('aij,bjk,ki->ab', Y, Yc, P1, optimize=True)
                                    + np.einsum('aij,bjk,ki->ab', Yc, Y, P2, optimize=True))
        Z1 = np.einsum('aij,cjk->acik', Y, Yc, optimize=True)
        Z2 = np.einsum('aij,cjk->acik', Yc, Y, optimize=True)
        out['Hb2S'] += 0.5 * np.real(np.einsum('acik,bcki->ab', Z1, Z1, optimize=True)
                                     + np.einsum('acik,bcki->ab', Z2, Z2, optimize=True))
        out['Y2FS'] += 0.5 * np.real(np.einsum('ij,ajk,bki->ab', C2F, Y, Yc, optimize=True)
                                     + np.einsum('ij,bjk,aki->ab', C2F, Y, Yc, optimize=True))
    return out


def functional_terms(phis, V2s, V3s, gd, gA, Yf, inv, C2S, C2F, return_parts=False):
    """Same as functional_terms_ref, with the heavy contractions written as BLAS products (equality checked in
    controls_prefreeze.py K9 and sm_twoloop_control.py run 2)."""
    k = KAPPA
    nb, n = phis.shape
    NA = gd.NA
    parts = {}
    def add(name, val):
        parts[name] = parts.get(name, 0.0) + val
    if V3s is not None:
        V3r = V3s.reshape(nb, n, n * n)
        Yv = np.matmul(V2s, V3r)
        add('Lbar3', -0.5 * np.einsum('bek,bek->b', V3r, Yv, optimize=True))
    VV = np.matmul(V2s, V2s)
    add('L2Y', -2 * k * np.einsum('bik,ki->b', VV, inv['Y2S'], optimize=True))
    add('L2S', np.einsum('bik,ki->b', VV, C2S, optimize=True))
    tFc = gd.tF.conj()
    U = np.einsum('aij,bj->bai', gd.t, phis, optimize=True)
    P = np.matmul(U, U.transpose(0, 2, 1))
    g2 = gA ** 2; gg = np.outer(g2, g2)
    Qphi = phis @ C2S.T
    for fam, Y in enumerate(Yf):
        if np.abs(Y).max() == 0:
            continue
        nf = Y.shape[1]
        Yc = Y.conj()
        M = np.tensordot(phis, Y, axes=([1], [0]))
        Md = np.conj(np.transpose(M, (0, 2, 1)))
        A_e = np.matmul(M[:, None, :, :], Yc[None, :, :, :])                   # (B, n, nf, nf): M Y^e*
        AT = np.transpose(A_e, (0, 1, 3, 2))
        G_ef = np.matmul(A_e.reshape(nb, n, nf * nf), AT.reshape(nb, n, nf * nf).transpose(0, 2, 1))
        add('Hlam', 4 * k * np.einsum('bef,bef->b', V2s, np.real(G_ef), optimize=True))
        MdM = Md @ M; MMd = M @ Md
        t1 = np.einsum('ij,bjk,bki->b', inv['Y2F'][fam], MdM, MdM, optimize=True)
        S_e = np.einsum('eij,bjk,ekl->bil', Y, Md, Y, optimize=True)
        t2 = np.einsum('bij,bjk,bki->b', S_e, Md, MMd, optimize=True)
        Zc = np.einsum('eij,bjk,ekl->bil', Yc, MMd, Y, optimize=True)
        t3 = np.einsum('bij,bji->b', Zc, MdM, optimize=True)
        add('H6', 4 * k * np.real(t1 + 2 * t2 + t3))
        Mq = np.tensordot(Qphi, Y, axes=([1], [0]))
        hs = np.real(np.einsum('bij,bjk,bkl,bli->b', Mq, Md, M, Md, optimize=True))
        hf = np.real(np.einsum('ij,bjk,bki->b', C2F, MMd, MMd, optimize=True)
                     + np.einsum('ij,bjk,bki->b', C2F, MdM, MdM, optimize=True))
        add('HSF', 4 * k * (hs - hf))
        MMd_ = M @ Md
        T2c = np.matmul(tFc[:, None], tFc[None, :])                             # (NA, NA, nf, nf): tF_a* tF_c*
        by1 = np.einsum('acxy,byx->bac', T2c, MMd_, optimize=True)              # tr(tF_a* tF_c* M M^+)
        T2 = np.matmul(gd.tF[:, None], gd.tF[None, :])                          # tF_a tF_c
        MdM_ = Md @ M
        by2 = np.einsum('acjk,bkj->bac', T2, MdM_, optimize=True)               # tr(M tF_a tF_c M^+) = tr(tF_a tF_c M^+ M)
        X1 = np.matmul(tFc[None, :], M[:, None])                                # (B, NA, nf, nf): tF_a* M
        X2 = np.matmul(gd.tF[None, :], Md[:, None])                             # (B, NA, nf, nf): tF_c M^+
        bb = np.matmul(X1.reshape(nb, NA, nf * nf), np.transpose(X2, (0, 1, 3, 2)).reshape(nb, NA, nf * nf).transpose(0, 2, 1))
        BY = 0.5 * np.einsum('ac,bac,bac->b', gg, P, by1 + by2, optimize=True)
        BbY = 0.5 * np.einsum('ac,bac,bac->b', gg, P, bb, optimize=True)
        add('BY', -4 * k * np.real(BY - 10 * BbY))
    TV = np.matmul(gd.t[None], V2s[:, None])
    add('L2g', -3 * np.einsum('a,ba->b', g2, np.einsum('baij,baji->ba', TV, TV, optimize=True), optimize=True))
    R = (V2s.reshape(nb, n * n) @ gd.ttT_flat.T).reshape(nb, NA, NA)
    add('Alam', -2.5 * np.einsum('ac,bac,bac->b', gg, 2 * R, P, optimize=True))
    Wv = (gd.tt2_flat @ phis.T).reshape(NA, NA, n, nb).transpose(3, 0, 1, 2).reshape(nb, NA * NA, n)
    Zw = np.matmul(Wv, V2s)
    add('Abarlam', 0.25 * (np.einsum('bxi,bxi->bx', Zw, Wv, optimize=True) @ gg.reshape(-1)))
    K8 = {f: 161 / 6 * gd.C2G[f] - 32 / 3 * k * gd.S2F[f] - 7 / 3 * gd.S2S[f] for f in gd.factors}
    K8A = np.array([K8[f] for f in gd.factor])
    add('A6', 0.5 * np.einsum('a,c,bac->b', g2 ** 2 * K8A, g2, P ** 2, optimize=True))
    Uq = np.einsum('aij,bj->bai', gd.t, Qphi, optimize=True)
    Pq = np.matmul(Uq, U.transpose(0, 2, 1))
    add('AS', -15.0 * np.einsum('ac,bac,bac->b', gg, P, Pq, optimize=True))
    ag = np.zeros(nb)
    for f in gd.factors:
        sel, F = gd.fstruct[f]
        if F is None:
            continue
        Pf = P[:, sel][:, :, sel]
        ag = ag + gA[sel[0]] ** 6 * np.einsum('ace,bde,xab,xcd->x', F, F, Pf, Pf, optimize=True)
    add('Ag', 13.5 * ag)
    total = sum(parts.values())
    return (total, parts) if return_parts else total


def functional_terms_ref(phis, V2s, V3s, gd, gA, Yf, inv, C2S, C2F, return_parts=False):
    """Two-loop functional (without wave-function terms) x (16 pi^2)^2 at a batch of points phis (B, n);
    V2s (B, n, n); V3s (B, n, n, n) or None (then -Lbar^3 is skipped). Reference implementation (validated on the
    SM against Buttazzo et al. in sm_twoloop_control_run1)."""
    k = KAPPA
    nb = phis.shape[0]
    parts = {}
    def add(name, val):
        parts[name] = parts.get(name, 0.0) + val
    if V3s is not None:
        n = phis.shape[1]
        V3r = V3s.reshape(nb, n, n * n)
        Yv = np.einsum('bef,bfk->bek', V2s, V3r, optimize=True)
        add('Lbar3', -0.5 * np.einsum('bek,bek->b', V3r, Yv, optimize=True))
    add('L2Y', -2 * k * np.einsum('bij,bjk,ki->b', V2s, V2s, inv['Y2S'], optimize=True))
    tFc = gd.tF.conj()
    U = np.einsum('aij,bj->bai', gd.t, phis, optimize=True)
    P = np.einsum('bai,bci->bac', U, U, optimize=True)
    g2 = gA ** 2; gg = np.outer(g2, g2)
    Qphi = phis @ C2S.T
    for fam, Y in enumerate(Yf):
        if np.abs(Y).max() == 0:
            continue
        Yc = Y.conj()
        M = np.einsum('ba,aij->bij', phis, Y, optimize=True)
        Md = np.conj(np.transpose(M, (0, 2, 1)))
        A_e = np.einsum('bij,ejk->beik', M, Yc, optimize=True)
        G_ef = np.einsum('beik,bfki->bef', A_e, A_e, optimize=True)
        add('Hlam', 4 * k * np.einsum('bef,bef->b', V2s, np.real(G_ef), optimize=True))
        MdM = Md @ M; MMd = M @ Md
        t1 = np.einsum('ij,bjk,bki->b', inv['Y2F'][fam], MdM, MdM, optimize=True)
        S_e = np.einsum('eij,bjk,ekl->bil', Y, Md, Y, optimize=True)
        t2 = np.einsum('bij,bjk,bki->b', S_e, Md, MMd, optimize=True)
        Zc = np.einsum('eij,bjk,ekl->bil', Yc, MMd, Y, optimize=True)
        t3 = np.einsum('bij,bji->b', Zc, MdM, optimize=True)
        add('H6', 4 * k * np.real(t1 + 2 * t2 + t3))
        Mq = np.einsum('ba,aij->bij', Qphi, Y, optimize=True)
        hs = np.real(np.einsum('bij,bjk,bkl,bli->b', Mq, Md, M, Md, optimize=True))
        hf = np.real(np.einsum('ij,bjk,bki->b', C2F, MMd, MMd, optimize=True)
                     + np.einsum('ij,bjk,bki->b', C2F, MdM, MdM, optimize=True))
        add('HSF', 4 * k * (hs - hf))
        by1 = np.einsum('aij,cjk,bkl,bli->bac', tFc, tFc, M, Md, optimize=True)
        by2 = np.einsum('bij,ajk,ckl,bli->bac', M, gd.tF, gd.tF, Md, optimize=True)
        bb = np.einsum('aij,bjk,ckl,bli->bac', tFc, M, gd.tF, Md, optimize=True)
        BY = 0.5 * np.einsum('ac,bac,bac->b', gg, P, by1 + by2, optimize=True)
        BbY = 0.5 * np.einsum('ac,bac,bac->b', gg, P, bb, optimize=True)
        add('BY', -4 * k * np.real(BY - 10 * BbY))
    add('L2S', np.einsum('bij,bjk,ki->b', V2s, V2s, C2S, optimize=True))
    TV = np.einsum('aij,bjk->baik', gd.t, V2s, optimize=True)
    add('L2g', -3 * np.einsum('a,baij,baji->b', g2, TV, TV, optimize=True))
    R = np.einsum('bij,acji->bac', V2s, gd.tt, optimize=True)
    add('Alam', -2.5 * np.einsum('ac,bac,bac->b', gg, 2 * R, P, optimize=True))
    Wv = np.einsum('acij,bj->baci', gd.tt + np.transpose(gd.tt, (1, 0, 2, 3)), phis, optimize=True)
    add('Abarlam', 0.25 * np.einsum('ac,baci,bij,bacj->b', gg, Wv, V2s, Wv, optimize=True))
    K8 = {f: 161 / 6 * gd.C2G[f] - 32 / 3 * k * gd.S2F[f] - 7 / 3 * gd.S2S[f] for f in gd.factors}
    K8A = np.array([K8[f] for f in gd.factor])
    add('A6', 0.5 * np.einsum('a,c,bac->b', g2 ** 2 * K8A, g2, P ** 2, optimize=True))
    Uq = np.einsum('aij,bj->bai', gd.t, Qphi, optimize=True)
    Pq = np.einsum('bai,bci->bac', Uq, U, optimize=True)
    add('AS', -15.0 * np.einsum('ac,bac,bac->b', gg, P, Pq, optimize=True))
    ag = np.zeros(nb)
    for f in gd.factors:
        sel, F = gd.fstruct[f]
        if F is None:
            continue
        Pf = P[:, sel][:, :, sel]
        ag = ag + gA[sel[0]] ** 6 * np.einsum('ace,bde,xab,xcd->x', F, F, Pf, Pf, optimize=True)
    add('Ag', 13.5 * ag)
    total = sum(parts.values())
    return (total, parts) if return_parts else total


def wavefunction_Q(gd, gA, inv, Lam2S, C2S, C2Sf):
    """Two-loop wave-function matrix Q (n x n); the term is (Q phi).grad V."""
    k = KAPPA
    K7 = {f: 35 / 3 * gd.C2G[f] - 10 / 3 * k * gd.S2F[f] - 11 / 12 * gd.S2S[f] for f in gd.factors}
    gf = {f: gA[np.where(gd.factor == f)[0][0]] for f in gd.factors}
    Q = 0.5 * Lam2S - k * (3 * inv['H2S'] + 2 * inv['Hb2S']) + 10 * k * inv['Y2FS'] + 1.5 * C2S @ C2S
    for f in gd.factors:
        Q = Q - gf[f] ** 4 * K7[f] * C2Sf[f]
    return Q


def one_loop_functional(phis, V2s, gd, gA, Yf):
    """16 pi^2 x one-loop functional without wave-function terms: 1/2 tr V2^2 + 3/2 tr M_V^4 - tr(M M^+)^2.
    (Wave-function matrix at one loop: Y2S - 3 C2S.)"""
    U = np.einsum('aij,bj->bai', gd.t, phis); P = np.einsum('bai,bci->bac', U, U)
    gg = np.outer(gA ** 2, gA ** 2)
    out = 0.5 * np.einsum('bij,bji->b', V2s, V2s) + 1.5 * np.einsum('ac,bac->b', gg, P ** 2)
    for Y in Yf:
        M = np.einsum('ba,aij->bij', phis, Y); MMd = M @ np.conj(np.transpose(M, (0, 2, 1)))
        out = out - np.real(np.einsum('bij,bji->b', MMd, MMd))
    return out


def gauge_two_loop_coeffs(gd, Yf):
    """Two-loop gauge coefficients (product group; MV I / LWX eq. (gague2)) in the form
    16pi^2 dg_a/dt = -b_a g_a^3,  (16pi^2)^2 dg_a/dt = g_a^3 [sum_c Bm[a,c] g_c^2 - Y4_a],
    with Y4_a = 2k (1/d(G_a)) tr[C2_a(F) Y^b Y^b+] summed over families (unit gauge couplings in C2_a(F)).
    Returns (b, Bm, Y4) with factors ordered as gd.factors."""
    k = KAPPA
    fs = gd.factors
    b = {}; Bm = np.zeros((len(fs), len(fs))); Y4 = {}
    # Casimirs per factor on scalars (matrix) and fermions (matrix); representations may be reducible, so the
    # products C2_c(R) S2_a(R) are evaluated as traces: sum over the rep of [C2_c (x) T_a T_a].
    for i, fa in enumerate(fs):
        sa = np.where(gd.factor == fa)[0]
        A0 = sa[0]
        thS = gd.t[A0]; thF = gd.tF[A0]                    # one generator of factor a
        b[fa] = 11 / 3 * gd.C2G[fa] - 4 / 3 * k * gd.S2F[fa] - 1 / 6 * gd.S2S[fa]
        for j, fc in enumerate(fs):
            Cs = -np.einsum('aij,ajk->ik', gd.t[gd.factor == fc], gd.t[gd.factor == fc])
            Cf = np.einsum('aij,ajk->ik', gd.tF[gd.factor == fc], gd.tF[gd.factor == fc])
            trS = np.trace(Cs @ (-(thS @ thS)))                # sum_R C2_c(R) S2_a(R), real scalars
            trF = gd.nfam * np.real(np.trace(Cf @ (thF @ thF)))  # Weyl fermions
            v = k * 4 * trF + 2 * trS
            if i == j:
                v += -34 / 3 * gd.C2G[fa] ** 2 + k * 20 / 3 * gd.C2G[fa] * gd.S2F[fa] + 1 / 3 * gd.C2G[fa] * gd.S2S[fa]
            Bm[i, j] = v
        dG = len(sa)
        Cfa = np.einsum('aij,ajk->ik', gd.tF[sa], gd.tF[sa])
        Y4[fa] = 2 * k / dG * sum(np.real(np.trace(Cfa @ np.einsum('bij,bjk->ik', Y, Y.conj()))) for Y in Yf)
    return b, Bm, Y4
