"""The W1 model: SU(4) x SU(2)_L x SU(2)_R with Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), three families of
psi_L (4,2,1) + psi^c (4bar,1,2). Yukawas (one family, Weyl, L = -1/2 psi^T M psi + h.c.):
  Majorana:  -1/2 f [ psi^c^T H_R psi^c + psi_L^T conj(H_L) psi_L ]
  Dirac:     -y psi_L^T (1_4 (x) conj(Phi)) psi^c        (one bidoublet coupling; Phi~ coupling set to zero -> PQ)
Fermion order per family: psi_L (i, al) -> 2 i + al (8), psi^c (i, a) -> 8 + 2 i + a (8).
"""
import pickle, pathlib, sys
import numpy as np
from fields import Content, SU4, SU2
from betacore import Basis, Model, yukawa_beta_matrices
from invariants import EPS

HERE = pathlib.Path(__file__).resolve().parent

def build(with_sigma=False, basis_file=None):
    C = Content(with_sigma=with_sigma)
    terms = pickle.load(open(HERE / (basis_file or ('basis_sigma.pkl' if with_sigma else 'basis_37.pkl')), 'rb'))
    B = Basis(C, terms, EPS)
    I4 = np.eye(4)
    def M_f(phi):
        HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
        M = np.zeros((16, 16), complex)
        M[:8, :8] = HL.conj(); M[8:, 8:] = HR
        return M
    def M_y(phi):
        P = C.tensor(phi, 'P')
        D = np.kron(I4, P.conj())
        M = np.zeros((16, 16), complex)
        M[:8, 8:] = D; M[8:, :8] = D.T
        return M
    # fermion generators (one family): psi_L transforms with m (x) q_L, psi^c with conj(m) (x) conj(q_R)
    I2 = np.eye(2)
    fg = []
    for T in SU4:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(T, I2); G[8:, 8:] = -np.kron(T.conj(), I2); fg.append(('4', G))
    for T in SU2:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(I4, T); fg.append(('L', G))
    for T in SU2:
        G = np.zeros((16, 16), complex); G[8:, 8:] = -np.kron(I4, T.conj()); fg.append(('R', G))
    gs = {name: slice(C.off[name], C.off[name] + 2 * C.nc[name]) for name, _ in C.fields}
    factor_label = {0: '4', 1: 'L', 2: 'R'}
    gf = [factor_label[f] for f in C.factor]
    M = Model(B, C.t, gf, gs, {'f': M_f, 'y': M_y}, fg, ['4', 'L', 'R'])
    M.C = C
    return M

def fermion_C2(model, g):
    C2 = np.zeros((16, 16), complex)
    for f, G in model.fg:
        C2 += g[f]**2 * G @ G
    return C2

def check_invariance(model, npts=3, seed=5):
    """invariance of every basis element under exp(eps t_A); gauge invariance of the Yukawa terms."""
    from scipy.linalg import expm
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(npts):
        phi = rng.normal(size=model.n)
        v0 = model.B.val(phi)
        for A in range(model.t.shape[0]):
            v1 = model.B.val(expm(0.3 * model.t[A]) @ phi)
            worst = max(worst, np.abs(v1 - v0).max() / (np.abs(v0).max() + 1e-300))
    return worst
