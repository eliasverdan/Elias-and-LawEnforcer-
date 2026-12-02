"""Test BS machinery: the extended content (R, L, P, S, X; Test FG's fg_fields, imported read-only) with a parity map,
and the W1 betacore model on the extended basis (record's 191 terms first, then the sextet terms).
Parity (W1's): D_R <-> D_L, Phi -> Phi^dag, Sigma[i,j,al,a] -> conj(Sigma)[j,i,a,al], X -> X (L-R singlet; W1's
parity has no colour conjugation). Yukawa structures as GL-S (f, y, s); the sextet has no Yukawa."""
import sys, pathlib, pickle
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
FIB = NOTES / 'fibre_group_start_2026-11-25' / 'working' / 'fibre'
GLHE = NOTES / 'gl_mechanisms_2026-11-06' / 'glhe'
GLS = NOTES / 'gl_mechanisms_2026-11-06' / 'gls'
W1 = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
for p in (str(FIB), str(GLS), str(W1)):
    if p not in sys.path:
        sys.path.append(p)
import fg_fields as ff                    # noqa: E402 (read-only; extends W1's invariants tables in memory)
from betacore import Basis, Model         # noqa: E402 (W1, read-only)

NAMES = ('R', 'L', 'P', 'S', 'X')
BASIS_X = HERE / 'basis_bsx.pkl'
BASIS_191 = GLHE / 'basis_191.pkl'
MX = HERE / 'm_x'                          # fit folder (gls_fit_sigma.npz + meta, the names GLS expects)


class ContentX(ff.Content):
    def __init__(self, names=NAMES):
        super().__init__(names)

    def parity(self, phi):
        parts = {'R': self.tensor(phi, 'L'), 'L': self.tensor(phi, 'R'), 'P': self.tensor(phi, 'P').conj().T}
        if 'S' in self.nc:
            parts['S'] = np.einsum('jiba->ijab', self.tensor(phi, 'S').conj())
        if 'X' in self.nc:
            parts['X'] = self.tensor(phi, 'X')
        return self.assemble(parts)


def pq_charge(slots):
    return ff.pq_charge(slots)


def build(with_sigma=True, basis_file=None, names=NAMES):
    """drop-in for gls_model.build: the extended model (content names, basis file default basis_bsx.pkl)."""
    C = ContentX(names)
    terms = pickle.load(open(basis_file or BASIS_X, 'rb'))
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
    ys = {'f': M_f, 'y': M_y, 's': M_s}
    M = Model(B, C.t, gf, gs, ys, fg, ['4', 'L', 'R'])
    M.C = C
    return M


def sextet_indices(terms):
    """indices of the terms involving X; and of those that are PQ-charged."""
    ix = [m for m, b in enumerate(terms) if any(f == 'X' for f, _ in b[0])]
    ixq = [m for m in ix if ff.pq_charge(terms[m][0]) != 0]
    return ix, ixq
