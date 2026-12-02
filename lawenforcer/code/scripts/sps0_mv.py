"""sps0_mv.py -- Test SPS-0 beta engine (RESULTS_2026-10-26_test_sps0.md).
General one-loop (Yukawa, quartic) and two-loop (gauge) beta functions in Machacek-Vaughn conventions,
for a single simple gauge group. Weyl fermions psi_i (left-handed), real scalars phi_a.
  L = -1/2 Y^a_ij psi_i psi_j phi_a + h.c. ;  V = 1/4! lam_abcd phi_a phi_b phi_c phi_d
  fermion generators T^A (Hermitian, on fermion space); scalar generators th^A (Hermitian, purely imaginary).
All beta functions are 16pi^2 * d/dt at one loop; gauge: beta_g = -g^3/(16pi^2) b0 - g^5/(16pi^2)^2 b1
 - g^3/(16pi^2)^2 * 2 kappa Y4, Y4 = Tr[C2(F) Y2(F)]/d(G), kappa = 1/2.
"""
import numpy as np
import itertools

KAPPA = 0.5


class Theory:
    def __init__(self, TF, TS, CA, Ys, lams, fmult=1):
        self.fm = fmult   # flavour multiplicity: every fermion trace is multiplied by fm (identical flavour blocks)
        self.TF = [np.asarray(t, complex) for t in TF]      # list over A of (nF x nF)
        self.TS = [np.asarray(t, complex) for t in TS]      # list over A of (nS x nS), imaginary Hermitian
        self.dG = len(TF)
        self.CA = CA
        self.Ys = Ys            # list of (name, Y tensor: array (nS, nF, nF)) structures
        self.lams = lams        # list of (name, lam tensor (nS,)*4) structures
        self.nF = self.TF[0].shape[0]
        self.nS = self.TS[0].shape[0]
        self.C2F = sum(t @ t for t in self.TF)
        self.C2S = sum(t @ t for t in self.TS).real

    # ---- group-theory pieces -------------------------------------------------------------------------------------
    def b0(self):
        S2F = self.fm * np.trace(self.C2F).real / self.dG      # sum over Weyl reps of S2(F)
        S2S_real = np.trace(self.C2S) / self.dG       # sum over real scalars of S2
        return 11.0 / 3 * self.CA - 2.0 / 3 * S2F - 1.0 / 6 * S2S_real

    def b1(self):
        S2C2F = self.fm * np.trace(self.C2F @ self.C2F).real / self.dG
        S2F = self.fm * np.trace(self.C2F).real / self.dG
        S2C2S = np.trace(self.C2S @ self.C2S) / self.dG
        S2S = np.trace(self.C2S) / self.dG
        # Weyl: 2 S2 (C2F + 5/3 CA); real scalars: 1/2 * S2 (4 C2S + 2/3 CA)  (complex = 2 real)
        return (34.0 / 3 * self.CA ** 2 - 2 * (S2C2F + 5.0 / 3 * self.CA * S2F)
                - 0.5 * (4 * S2C2S + 2.0 / 3 * self.CA * S2S))

    # ---- assemble couplings ----------------------------------------------------------------------------------------
    def Y(self, ycoef):
        return sum(c * T for c, (_, T) in zip(ycoef, self.Ys))

    def L(self, lcoef):
        return sum(c * T for c, (_, T) in zip(lcoef, self.lams))

    # ---- beta tensors ----------------------------------------------------------------------------------------------
    def beta_Y(self, g, Y):
        nS = self.nS
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))           # Y^{dagger a}
        Y2F = np.einsum('aij,ajk->ik', Yd, Y)               # sum_a Y^{a dag} Y^a
        Y2S = self.fm * KAPPA * np.real(np.einsum('aij,bji->ab', Yd, Y) + np.einsum('bij,aji->ab', Yd, Y))
        out = np.empty_like(Y)
        Y2Ft = Y2F.T                                         # Y2(F)^dagger-transpose convention
        for a in range(nS):
            t1 = 0.5 * (Y2Ft @ Y[a] + Y[a] @ Y2F)
            t2 = 2 * np.einsum('bij,jk,bkl->il', Y, Yd[a], Y)
            t3 = np.einsum('b,bij->ij', Y2S[:, a], Y)
            t4 = -3 * g ** 2 * (self.C2F.T @ Y[a] + Y[a] @ self.C2F)
            out[a] = t1 + t2 + t3 + t4
        return out

    def beta_L(self, g, Y, lam):
        nS = self.nS
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))
        L2 = (np.einsum('abef,efcd->abcd', lam, lam) + np.einsum('acef,efbd->abcd', lam, lam)
              + np.einsum('adef,efbc->abcd', lam, lam))
        Y2S = self.fm * KAPPA * np.real(np.einsum('aij,bji->ab', Yd, Y) + np.einsum('bij,aji->ab', Yd, Y))
        LY = (np.einsum('ai,ibcd->abcd', Y2S, lam) + np.einsum('bi,aicd->abcd', Y2S, lam)
              + np.einsum('ci,abid->abcd', Y2S, lam) + np.einsum('di,abci->abcd', Y2S, lam))
        # H_abcd = 1/4 sum_perm Tr(Y^a Y^{dag b} Y^c Y^{dag d})
        T4 = np.real(np.einsum('aij,bjk,ckl,dli->abcd', Y, Yd, Y, Yd))
        H = np.zeros_like(lam)
        for p in itertools.permutations(range(4)):
            H += np.transpose(T4, p)
        H *= 0.25 * self.fm
        LS = (np.einsum('ai,ibcd->abcd', self.C2S, lam) + np.einsum('bi,aicd->abcd', self.C2S, lam)
              + np.einsum('ci,abid->abcd', self.C2S, lam) + np.einsum('di,abci->abcd', self.C2S, lam))
        # A_abcd = 1/8 sum_perm {th^A, th^B}_ab {th^A, th^B}_cd
        anti = np.array([[ (tA @ tB + tB @ tA).real for tB in self.TS] for tA in self.TS])  # (A,B,nS,nS)
        A0 = np.einsum('ABab,ABcd->abcd', anti, anti)
        A = np.zeros_like(lam)
        for p in itertools.permutations(range(4)):
            A += np.transpose(A0, p)
        A /= 8.0
        return L2 - 8 * KAPPA * H + 2 * KAPPA * LY - 3 * g ** 2 * LS + 3 * g ** 4 * A

    def beta_g(self, g, Y):
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))
        Y2F = np.einsum('aij,ajk->ik', Yd, Y)
        Y4 = self.fm * np.trace(self.C2F @ Y2F).real / self.dG
        k = 16 * np.pi ** 2
        return -g ** 3 / k * self.b0() - g ** 5 / k ** 2 * self.b1() - g ** 3 / k ** 2 * 2 * KAPPA * Y4

    # ---- projections onto structures --------------------------------------------------------------------------------
    def project_Y(self, bY):
        A = np.array([T.ravel() for _, T in self.Ys]).T
        c, res, *_ = np.linalg.lstsq(A, bY.ravel(), rcond=None)
        resid = np.linalg.norm(A @ c - bY.ravel()) / max(np.linalg.norm(bY.ravel()), 1e-300)
        return c, resid

    def project_L(self, bL):
        A = np.array([T.ravel() for _, T in self.lams]).T
        c, res, *_ = np.linalg.lstsq(A, bL.ravel(), rcond=None)
        resid = np.linalg.norm(A @ c - bL.ravel()) / max(np.linalg.norm(bL.ravel()), 1e-300)
        return c, resid


def sym4_from_poly(nS, Vfun, rng, nsamp=None):
    """Build the fully symmetric lam_abcd with V(phi) = 1/24 lam phi^4 from a quartic polynomial Vfun via
    polarisation: lam_abcd = d^4 V / dphi_a dphi_b dphi_c dphi_d (exact for a quartic, computed by finite
    differences on the multilinear form)."""
    lam = np.zeros((nS,) * 4)
    E = np.eye(nS)
    # 4th derivative of a homogeneous quartic: use the polarisation identity
    for idx in itertools.combinations_with_replacement(range(nS), 4):
        a, b, c, d = idx
        val = 0.0
        for s in itertools.product((0, 1), repeat=4):
            sign = (-1) ** (4 - sum(s))
            v = s[0] * E[a] + s[1] * E[b] + s[2] * E[c] + s[3] * E[d]
            val += sign * Vfun(v)
        for p in set(itertools.permutations(idx)):
            lam[p] = val
    return lam
