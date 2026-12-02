"""Referee (GL-C): an independent INDEX-FORM implementation of the general two-loop beta function of the quartic
couplings, Luo, Wang, Xiao, hep-ph/0211440 (v3), eqs. (38)-(61) and the two-loop scalar anomalous dimension eq. (23)
(Landau gauge), for real scalars, Weyl fermions (kappa = 1/2) and a product gauge group. Written from the paper (PDF,
read 6 Nov 2026), not from glc/twoloop.py. Every Sigma_perms is done explicitly over the 24 permutations.

Conventions (LWX): V = lambda_abcd phi^4/4!; L_Y = -1/2 (Y^a_jk psi_j psi_k phi_a + h.c.); D phi = d phi - i g theta^A V phi
with theta^A Hermitian (imaginary antisymmetric); fermion generators t^A Hermitian.
Couplings are absorbed: Th[A] = g_A theta^A (scalars), Tf[A] = g_A t^A (fermions). The explicit group invariants
C2(G), S2(F), S2(S) of each simple factor multiply one gauge line (K8) or the Casimir of their own factor (K7).
The wave-function terms sum_i X(i) lambda_abcd are taken in matrix form: X_ae lambda_ebcd + (3 more slots).
"""
import itertools
import numpy as np

KAPPA = 0.5
OPT = ("greedy", 2 ** 31)    # numpy caps intermediates at the largest input unless a limit is given
PERMS = list(itertools.permutations(range(4)))


def sp(T):
    """sum over the 24 permutations of the four indices of a 4-index tensor"""
    return sum(np.transpose(T, p) for p in PERMS)


def slots(X, lam):
    """sum_i X(i) lambda_abcd in matrix form"""
    return (np.einsum('ae,ebcd->abcd', X, lam) + np.einsum('be,aecd->abcd', X, lam)
            + np.einsum('ce,abed->abcd', X, lam) + np.einsum('de,abce->abcd', X, lam))


class Model:
    """theta: (NA, n, n) unit-coupling scalar generators (Hermitian, imaginary antisymmetric);
    tF: (NA, nf, nf) unit-coupling fermion generators (Hermitian) on ALL Weyl fermions (all families);
    factor: (NA,) labels; C2G: dict factor -> C2(G)."""
    def __init__(self, theta, tF, factor, C2G):
        self.theta = np.asarray(theta, complex); self.tF = np.asarray(tF, complex)
        self.factor = np.asarray(factor); self.C2G = dict(C2G)
        self.factors = sorted(set(self.factor.tolist()), key=str)
        self.S2S = {}; self.S2F = {}; self.f = {}
        for fct in self.factors:
            sel = np.where(self.factor == fct)[0]
            A = sel[0]
            self.S2S[fct] = float(np.real(np.trace(self.theta[A] @ self.theta[A])))
            self.S2F[fct] = float(np.real(np.trace(self.tF[A] @ self.tF[A])))
            # orthogonality / equal norm checks
            Gs = np.array([[np.trace(self.tF[a] @ self.tF[b]) for b in sel] for a in sel])
            assert np.abs(Gs - self.S2F[fct] * np.eye(len(sel))).max() < 1e-10, 'fermion generators not orthonormal'
            if self.C2G[fct] != 0:
                F = np.zeros((len(sel),) * 3)
                for i, a in enumerate(sel):
                    for j, b in enumerate(sel):
                        Cm = self.tF[a] @ self.tF[b] - self.tF[b] @ self.tF[a]
                        for k, c in enumerate(sel):
                            F[i, j, k] = np.real(-1j * np.trace(Cm @ self.tF[c]) / self.S2F[fct])
                chk = np.einsum('acd,bcd->ab', F, F)
                assert np.abs(chk - self.C2G[fct] * np.eye(len(sel))).max() < 1e-10, 'C2(G) check failed'
                self.f[fct] = (sel, F)

    def beta(self, lam, Y, gA, loops=2, parts=False):
        """lam (n,n,n,n) real symmetric; Y (n, nf, nf) complex symmetric in the fermion indices (couplings included);
        gA (NA,). Returns (16pi^2) beta^I and (16pi^2)^2 beta^II as 4-index tensors."""
        k = KAPPA
        th = self.theta; tF = self.tF
        Th = gA[:, None, None] * th; Tf = gA[:, None, None] * tF
        n = lam.shape[0]
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))                      # Y^{+a}
        C2S = np.real(np.einsum('aij,ajk->ik', Th, Th))
        C2Sf = {fct: np.real(np.einsum('aij,ajk->ik', th[self.factor == fct], th[self.factor == fct])) for fct in self.factors}
        C2F = np.einsum('aij,ajk->ik', Tf, Tf)
        Y2S = 0.5 * np.real(np.einsum('aij,bji->ab', Yd, Y) + np.einsum('bij,aji->ab', Yd, Y))
        Y2F = np.einsum('aij,ajk->ik', Yd, Y)                           # Y^{+a} Y^a
        anti = np.einsum('Aij,Bjk->ABik', Th, Th) + np.einsum('Bij,Ajk->ABik', Th, Th)   # {Th^A, Th^B}
        anti = np.real(anti)
        out = {}
        # ---------------- one loop (38)-(43)
        L2 = 0.125 * sp(np.einsum('abef,efcd->abcd', lam, lam))
        YYd = np.einsum('aij,bjk->abik', Y, Yd)                         # Y^a Y^{+b}
        H = 0.25 * sp(np.real(np.einsum('abik,cdki->abcd', YYd, YYd)))
        LY = slots(Y2S, lam)
        LS = slots(C2S, lam)
        A = 0.125 * sp(np.einsum('ABab,ABcd->abcd', anti, anti))
        b1 = L2 - 8 * k * H + 2 * k * LY - 3 * LS + 3 * A
        if loops == 1:
            return b1
        # ---------------- two loops (44)-(61), (23)
        Lam2S = np.einsum('acde,bcde->ab', lam, lam) / 6
        H2S = 0.5 * np.real(np.einsum('aij,bjk,ckl,cli->ab', Y, Yd, Y, Yd, optimize=OPT)
                            + np.einsum('aij,bjk,ckl,cli->ab', Yd, Y, Yd, Y, optimize=OPT))
        Hb2S = 0.5 * np.real(np.einsum('aij,cjk,bkl,cli->ab', Y, Yd, Y, Yd, optimize=OPT)
                             + np.einsum('aij,cjk,bkl,cli->ab', Yd, Y, Yd, Y, optimize=OPT))
        Y2FS = 0.5 * np.real(np.einsum('ij,ajk,bki->ab', C2F, Y, Yd, optimize=OPT)
                             + np.einsum('ij,bjk,aki->ab', C2F, Y, Yd, optimize=OPT))
        K7 = {f_: 35 / 3 * self.C2G[f_] - 10 / 3 * k * self.S2F[f_] - 11 / 12 * self.S2S[f_] for f_ in self.factors}
        K8 = {f_: 161 / 6 * self.C2G[f_] - 32 / 3 * k * self.S2F[f_] - 7 / 3 * self.S2S[f_] for f_ in self.factors}
        gf = {f_: gA[np.where(self.factor == f_)[0][0]] for f_ in self.factors}
        Xwf = 0.5 * Lam2S - k * (3 * H2S + 2 * Hb2S) + 10 * k * Y2FS + 1.5 * C2S @ C2S
        for f_ in self.factors:
            Xwf = Xwf - gf[f_] ** 4 * K7[f_] * C2Sf[f_]
        out['wf'] = slots(Xwf, lam)
        out['Lbar3'] = -0.25 * sp(np.einsum('abef,cegh,dfgh->abcd', lam, lam, lam, optimize=OPT))
        out['L2Y'] = -4 * k * 0.125 * sp(np.einsum('fg,abef,cdeg->abcd', Y2S, lam, lam, optimize=OPT))
        G1 = np.einsum('cij,ejk,dkl,fli->cedf', Y, Yd, Y, Yd, optimize=OPT)
        G2 = np.einsum('cij,ejk,dkl,fli->cedf', Yd, Y, Yd, Y, optimize=OPT)
        out['Hlam'] = 8 * k * 0.125 * sp(np.real(np.einsum('abef,cedf->abcd', lam, G1 + G2)))
        HY = sp(np.einsum('ij,ajk,bkl,clm,dmi->abcd', Y2F, Yd, Y, Yd, Y, optimize=OPT))
        Zab1 = np.einsum('eij,ajk,ekl,blm->abim', Y, Yd, Y, Yd, optimize=OPT)      # Y^e Y^+a Y^e Y^+b
        Zab2 = np.einsum('eij,ajk,ekl,blm->abim', Yd, Y, Yd, Y, optimize=OPT)      # Y^+e Y^a Y^+e Y^b
        HbY = 0.5 * sp(np.einsum('abim,cdmi->abcd', Zab1, np.einsum('cij,djk->cdik', Y, Yd))
                       + np.einsum('abim,cdmi->abcd', Zab2, np.einsum('cij,djk->cdik', Yd, Y)))
        Ucd = np.einsum('eij,cjk,dkl,elm->cdim', Y, Yd, Y, Yd, optimize=OPT)        # Y^e Y^+c Y^d Y^+e
        H3 = 0.5 * sp(np.einsum('abim,cdmi->abcd', YYd, Ucd))
        out['H6'] = 4 * k * np.real(HY + 2 * HbY + 2 * H3)
        out['L2S'] = 2 * 0.125 * sp(np.einsum('fg,abef,cdeg->abcd', C2S, lam, lam, optimize=OPT))
        out['L2g'] = -6 * 0.125 * sp(np.real(np.einsum('abef,cdgh,Aeg,Afh->abcd', lam, lam, Th, Th, optimize=OPT)))
        HS = slots(C2S, H)
        HF = sp(np.einsum('ij,ajk,bkl,clm,dmi->abcd', C2F, Y, Yd, Y, Yd, optimize=OPT)
                + np.einsum('aij,jk,bkl,clm,dmi->abcd', Y, C2F, Yd, Y, Yd, optimize=OPT))
        out['HSF'] = 4 * k * np.real(HS - HF)
        out['Alam'] = 2.5 * 0.25 * sp(np.einsum('abef,ABef,ABcd->abcd', lam, anti, anti, optimize=OPT))
        out['Abarlam'] = 0.5 * 0.25 * sp(np.einsum('abef,ABce,ABdf->abcd', lam, anti, anti, optimize=OPT))
        Tfc = np.conj(Tf)
        BY = 0.25 * sp(np.einsum('ABab,Aij,Bjk,ckl,dli->abcd', anti, Tfc, Tfc, Y, Yd, optimize=OPT)
                       + np.einsum('ABab,cij,Ajk,Bkl,dli->abcd', anti, Y, Tf, Tf, Yd, optimize=OPT))
        BbY = 0.25 * sp(np.einsum('ABab,Aij,cjk,Bkl,dli->abcd', anti, Tfc, Y, Tf, Yd, optimize=OPT))
        out['BY'] = -4 * k * np.real(BY - 10 * BbY)
        # g^6: K8 on one gauge line, summed over ordered pairs (A on the corrected line)
        K8A = np.array([gA[a] ** 2 * K8[self.factor[a]] for a in range(len(gA))])
        out['A6'] = 0.125 * sp(np.einsum('A,ABab,ABcd->abcd', K8A, anti, anti, optimize=OPT))
        out['AS'] = -7.5 * slots(C2S, A)
        Ag = np.zeros_like(lam)
        for f_, (sel, F) in self.f.items():
            an = anti[np.ix_(sel, sel)]
            Ag = Ag + gf[f_] ** 2 * 0.125 * sp(np.einsum('ACE,BDE,ABab,CDcd->abcd', F, F, an, an, optimize=OPT))
        out['Ag'] = 27 * Ag
        b2 = sum(out.values())
        return (b1, b2, out) if parts else (b1, b2)


def real_gen(T):
    """complex vector z = (x + i y)/sqrt2 with delta z = i T z -> real antisymmetric t on (x, y) with delta phi = t phi;
    theta = -i t (Hermitian, imaginary antisymmetric)."""
    d = T.shape[0]
    t = np.zeros((2 * d, 2 * d))
    for col in range(2 * d):
        e = np.zeros(2 * d); e[col] = 1.0
        z = (e[:d] + 1j * e[d:]) / np.sqrt(2)
        dz = 1j * T @ z
        t[:, col] = np.concatenate([np.sqrt(2) * dz.real, np.sqrt(2) * dz.imag])
    return t


def su_gens(N):
    """Hermitian generators of su(N) in the fundamental, tr = 1/2"""
    G = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; G.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; G.append(m)
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(l):
            m[i, i] = 1.0
        m[l, l] = -l
        G.append(m / np.sqrt(2 * l * (l + 1)))
    return G
