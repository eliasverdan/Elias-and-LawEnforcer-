# Generic one-loop machinery (independent derivation, Landau gauge, MS-bar):
#   16pi^2 dV/dt = 1/2 tr (V'')^2 + 3/2 tr M_V^4 - tr (M_F M_F^dag)^2 + x.Gamma.grad V
#   Gamma = Gamma_Y - 3 sum_A g_A^2 C_2^A ,   Gamma_Y_ij = Re tr(Y_i^dag Y_j),   C_2^A = -theta_A^2
# (derived from mu-independence of the one-loop effective potential
#   V1 = 1/(64pi^2) [ sum_S m^4(ln m^2/mu^2 - 3/2) + 3 sum_V M^4 (ln - 5/6) - 2 sum_Weyl m^4 (ln - 3/2) ]
#  plus the Landau-gauge scalar anomalous dimension 16pi^2 gamma = Y_2(S) - 3 g^2 C_2(S).)
# Conventions: real scalars x_i with kinetic term 1/2 (dx)^2; gauge action delta x = theta_A x (theta real antisymmetric,
# coupling NOT included); Weyl fermions with L = -1/2 psi^T M_F(x) psi + h.c., M_F(x) = sum_i x_i Y_i (symmetric).
import numpy as np

def vector_M2(x, thetas, gs):
    v = np.array([g*(th @ x) for th, g in zip(thetas, gs)])
    return v @ v.T

def beta_V_pieces(x, hess, grad, thetas, gs, Ys):
    """returns dict of the four pieces of 16pi^2 dV/dt at field point x."""
    H = hess(x)
    sc = 0.5*np.sum(H*H)
    M2 = vector_M2(x, thetas, gs)
    vec = 1.5*np.sum(M2*M2)
    MF = np.tensordot(x, Ys, axes=1)
    MM = MF @ MF.conj().T
    fer = -np.real(np.trace(MM @ MM))
    GamY = np.real(np.einsum('iab,jab->ij', Ys.conj(), Ys))
    C2 = sum(-(g**2)*(th @ th) for th, g in zip(thetas, gs))
    Gam = GamY - 3*C2
    an = x @ Gam @ grad(x)
    return dict(scalar=sc, vector=vec, fermion=fer, anom=an, total=sc+vec+fer+an)

def beta_Y(Ys, thetas, gs, tF):
    """one-loop Yukawa beta (Machacek-Vaughn form, two-component fermions, kappa=1/2):
    16pi^2 beta(Y^a) = 1/2 [Y^b Y^b+ Y^a + Y^a Y^b+ Y^b] + 2 Y^b Y^a+ Y^b + Y^b Y2S^{ab} - 3 g^2 (C2F^T Y^a + Y^a C2F)
    tF: list of hermitian fermion generators (psi -> exp(i alpha t) psi), same order as thetas/gs."""
    Yd = Ys.conj().transpose(0, 2, 1)
    Y2a = np.einsum('bij,bjk->ik', Ys, Yd)      # Y^b Y^b+
    Y2b = np.einsum('bij,bjk->ik', Yd, Ys)      # Y^b+ Y^b
    Y2S = np.real(np.einsum('aij,bji->ab', Yd, Ys))   # 1/2 tr(Ya+ Yb + Yb+ Ya)
    C2F = sum((g**2)*(t @ t) for t, g in zip(tF, gs))
    out = 0.5*(np.einsum('ij,ajk->aik', Y2a, Ys) + np.einsum('aij,jk->aik', Ys, Y2b))
    # 2 Y^b Y^a+ Y^b
    for a in range(len(Ys)):
        tmp = np.matmul(Ys, Yd[a][None])            # (b,i,k)
        out[a] += 2*np.einsum('bik,bkl->il', tmp, Ys)
    out = out + np.einsum('ab,bij->aij', Y2S, Ys)
    out = out - 3*(np.einsum('ij,ajk->aik', C2F.T, Ys) + np.einsum('aij,jk->aik', Ys, C2F))
    return out
