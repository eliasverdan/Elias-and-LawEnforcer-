"""Test BS, content BS2 (machinery): two complex sextets Y = X_R, Z = X_L (6,1,1) completing Sym^2(C^8) with D_R, D_L:
the full symmetric 8x8 block H_R^full[(i,a),(j,b)] = H_R + Y[i,j] eps[a,b]/sqrt2 (orthonormal coordinates; the sextet
part is antisymmetric in colour and in SU(2)_R, so an SU(2)_R singlet transforming as U Y U^T), likewise H_L^full with
Z. The Majorana coupling f acts on the full block: M_f = diag(conj(H_L^full), H_R^full). Charges: Y, Z carry U(1)_X = 1
like the decuplets (fermion number); PQ: Y 0 (as D_R), Z 2 (as D_L). Parity: D_R <-> D_L, Y <-> Z, Phi -> Phi^dag,
Sigma as W1. The record's 191 terms come first; the sextet terms (any PQ, X-neutral) are appended.
W1 / Test FG modules are imported read-only; their slot tables are extended in memory only."""
import sys, pathlib, pickle, itertools
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs_model as bm
ff = bm.ff; w1i = ff.w1i
from betacore import Basis, Model         # noqa: E402 (W1, read-only)

for _nm in ('Y', 'Z'):
    ff.NC[_nm] = 6; ff.BASIS[_nm] = ff.EX
    w1i.IDX[_nm] = [('c', 1), ('c', 1)]; w1i.XCH[_nm] = 1
PQ2 = {'R': 0, 'L': 2, 'P': 1, 'S': 1, 'Y': 0, 'Z': 2}
NAMES = ('R', 'L', 'P', 'S', 'Y', 'Z')
BASIS_X = HERE / 'basis_bs2.pkl'
BASIS_191 = bm.BASIS_191
GLHE = bm.GLHE
MX = HERE / 'm_x2'
EPS2 = np.array([[0.0, 1.0], [-1.0, 0.0]]) / np.sqrt(2)


def pq_charge(slots):
    return sum((-1 if cj else 1) * PQ2[f] for f, cj in slots)


class Content2(ff.Content):
    def __init__(self, names=NAMES):
        super().__init__(names)

    def _gens(self):
        """Test FG's generator code with Y, Z acting as the sextet (colour only)."""
        I2 = np.eye(2); I4 = np.eye(4)
        gens = []; fac = []
        for A in range(15):
            gens.append(('4', ff.SU4[A])); fac.append(0)
        for A in range(3):
            gens.append(('L', ff.SU2[A])); fac.append(1)
        for A in range(3):
            gens.append(('R', ff.SU2[A])); fac.append(2)
        self.factor = np.array(fac)
        t = np.zeros((21, self.n, self.n))
        for A, (kind, T) in enumerate(gens):
            for name, nc in self.fields:
                o = self.off[name]
                for col in range(2 * nc):
                    e = np.zeros(self.n); e[o + col] = 1.0
                    F = self.tensor(e, name)
                    if name in ('R', 'L'):
                        H = F.reshape(8, 8)
                        if kind == '4':
                            G = np.kron(T, I2)
                        elif (kind == 'R' and name == 'R') or (kind == 'L' and name == 'L'):
                            G = np.kron(I4, T)
                        else:
                            G = np.zeros((8, 8))
                        dF = (1j * (G @ H + H @ G.T)).reshape(4, 2, 4, 2)
                    elif name == 'P':
                        dF = 1j * (T @ F) if kind == 'L' else (-1j * (F @ T) if kind == 'R' else np.zeros_like(F))
                    elif name == 'S':
                        if kind == '4':
                            dF = 1j * (np.einsum('ik,kjab->ijab', T, F) - np.einsum('ikab,kj->ijab', F, T))
                        elif kind == 'L':
                            dF = 1j * np.einsum('ac,ijcb->ijab', T, F)
                        else:
                            dF = -1j * np.einsum('ijac,cb->ijab', F, T)
                    elif name in ('X', 'Y', 'Z'):
                        dF = 1j * (T @ F + F @ T.T) if kind == '4' else np.zeros_like(F)
                    else:
                        raise ValueError(name)
                    t[A][o:o + 2 * nc, o + col] = self.coords_from_tensor(name, dF)
        self.t = t
        assert np.allclose(t, -t.transpose(0, 2, 1), atol=1e-12)

    def full(self, phi, side):
        """the full symmetric 8x8 block (side 'R' with Y, 'L' with Z)."""
        H = self.tensor(phi, side).reshape(8, 8)
        Y = self.tensor(phi, 'Y' if side == 'R' else 'Z')
        return H + np.kron(Y, EPS2)

    def assemble_full(self, side, H8):
        """coordinates (R and Y, or L and Z) of a symmetric 8x8 matrix H8 (its two irreducible parts)."""
        sx = 'Y' if side == 'R' else 'Z'
        Ht = H8.reshape(4, 2, 4, 2)
        Y = np.einsum('iajb,ab->ij', Ht, EPS2) * 1.0          # Y[i,j] = sum_ab H[i,a,j,b] eps_ab/sqrt2
        return self.assemble({side: Ht, sx: Y})

    def parity(self, phi):
        parts = {'R': self.tensor(phi, 'L'), 'L': self.tensor(phi, 'R'), 'P': self.tensor(phi, 'P').conj().T,
                 'S': np.einsum('jiba->ijab', self.tensor(phi, 'S').conj()),
                 'Y': self.tensor(phi, 'Z'), 'Z': self.tensor(phi, 'Y')}
        return self.assemble(parts)


def build(with_sigma=True, basis_file=None, names=NAMES):
    C = Content2(names)
    terms = pickle.load(open(basis_file or BASIS_X, 'rb'))
    B = Basis(C, terms, ff.EPS)
    I4 = np.eye(4)

    def M_f(phi):
        M = np.zeros((16, 16), complex); M[:8, :8] = C.full(phi, 'L').conj(); M[8:, 8:] = C.full(phi, 'R')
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
    ix = [m for m, b in enumerate(terms) if any(f in ('Y', 'Z') for f, _ in b[0])]
    ixq = [m for m in ix if pq_charge(terms[m][0]) != 0]
    return ix, ixq


def rep_weights2(content):
    """Test FG's weights (colour Dynkin-like coordinates, wL, wR, X, PQ, sextet number) with Y, Z as sextets of
    U(1)_X charge 1; PQ and sextet number set to 0 (count over every PQ charge)."""
    W = []
    e = [tuple(1 if k == i else 0 for k in range(4)) for i in range(4)]
    col = ff._colour
    for name in content:
        if name in ('R', 'L'):
            for i in range(4):
                for j in range(i, 4):
                    occ = [a + b for a, b in zip(e[i], e[j])]
                    for m in (2, 0, -2):
                        wL, wR = (0, m) if name == 'R' else (m, 0)
                        W.append((*col(occ), wL, wR, 1, 0, 0))
        if name == 'P':
            for a in (1, -1):
                for b in (1, -1):
                    W.append((0, 0, 0, a, -b, 0, 0, 0))
        if name == 'S':
            adj = [col([x - y for x, y in zip(e[i], e[j])]) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0)] * 3
            for c in adj:
                for a in (1, -1):
                    for b in (1, -1):
                        W.append((*c, a, -b, 0, 0, 0))
        if name in ('Y', 'Z'):
            for i, j in ff.PAIRS:
                occ = [a + b for a, b in zip(e[i], e[j])]
                W.append((*col(occ), 0, 0, 1, 0, 0))
    return W + [tuple(-x for x in w) for w in W]


def count2(names):
    old = ff.rep_weights
    try:
        ff.rep_weights = rep_weights2
        return ff.count(list(names))
    finally:
        ff.rep_weights = old
