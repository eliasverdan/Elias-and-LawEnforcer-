"""Test FG model: W1 betacore Model on an fg_fields Content, Yukawa structures as GL-S (f Majorana on R, L; y on Phi;
s on Sigma if present); the sextet has no Yukawa."""
import sys, pathlib, pickle
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fg_fields as ff
from betacore import Basis, Model, fit_onto, yukawa_beta_matrices   # W1, read-only

def build(tag):
    names = list(tag)
    C = ff.Content(names)
    terms = pickle.load(open(HERE / f'basis_{tag}.pkl', 'rb'))
    B = Basis(C, terms, ff.EPS)
    I4 = np.eye(4)
    def M_f(phi):
        HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
        M = np.zeros((16, 16), complex); M[:8, :8] = HL.conj(); M[8:, 8:] = HR
        return M
    def M_y(phi):
        D = np.kron(I4, C.tensor(phi, 'P').conj())
        M = np.zeros((16, 16), complex); M[:8, 8:] = D; M[8:, :8] = D.T
        return M
    def M_s(phi):
        S = C.tensor(phi, 'S')
        D = S.conj().transpose(0, 2, 1, 3).reshape(8, 8)
        M = np.zeros((16, 16), complex); M[:8, 8:] = D; M[8:, :8] = D.T
        return M
    I2 = np.eye(2); fg = []
    for T in ff.SU4:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(T, I2); G[8:, 8:] = -np.kron(T.conj(), I2); fg.append(('4', G))
    for T in ff.SU2:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(I4, T); fg.append(('L', G))
    for T in ff.SU2:
        G = np.zeros((16, 16), complex); G[8:, 8:] = -np.kron(I4, T.conj()); fg.append(('R', G))
    gs = {name: slice(C.off[name], C.off[name] + 2 * C.nc[name]) for name, _ in C.fields}
    gf = [{0: '4', 1: 'L', 2: 'R'}[f] for f in C.factor]
    ys = {'f': M_f, 'y': M_y}
    if 'S' in names:
        ys['s'] = M_s
    M = Model(B, C.t, gf, gs, ys, fg, ['4', 'L', 'R'])
    M.C = C
    return M

def fermion_C2(model, g):
    C2 = np.zeros((16, 16), complex)
    for f, G in model.fg:
        C2 += g[f]**2 * G @ G
    return C2
