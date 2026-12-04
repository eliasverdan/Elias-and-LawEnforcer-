"""ref_arena.py -- the referee's arena map (shared by rc3, rc4). Same construction as rc2 (Fock-space Cl(10), C from the
nullspace, 8_R = even occupation of modes {0,1,2} x even occupation of modes {3,4}); imports only ref_core."""
import numpy as np
import ref_core as R

C, _ = R.solve_C(1)
CG = [C @ R.gprod(I) for I in R.MEM]
CG1 = [C @ R.GAM[a] for a in range(10)]


def Bc(psi, chi):
    return np.array([psi @ M @ chi for M in CG])


def to_pair(z):
    re, im = np.rint(z.real), np.rint(z.imag)
    assert np.allclose(re, z.real) and np.allclose(im, z.imag)
    return re.astype(np.int64), im.astype(np.int64)


SIXTEEN = [n for n in range(32) if bin(n).count('1') % 2 == 0]
COLS = [0, 3, 5, 6]
RCOL = [0, 24]
EIGHT = [(c, r) for c in COLS for r in RCOL]
IDX8 = {cr: k for k, cr in enumerate(EIGHT)}


def spinor(n):
    v = np.zeros(32, complex)
    v[n] = 1
    return v


W8 = [spinor(c + r) for (c, r) in EIGHT]
w1 = IDX8[(0, 0)]
w2 = IDX8[(6, 24)]
Bij = {}
for _i in range(8):
    for _j in range(_i, 8):
        Bij[(_i, _j)] = to_pair(Bc(W8[_i], W8[_j]))


def Bpair(i, j):
    return Bij[(min(i, j), max(i, j))]


D5V = Bpair(w1, w1)
assert np.array_equal(D5V[0], R.D5[0]) and np.array_equal(D5V[1], R.D5[1])
B11, B22, B12 = Bpair(w1, w1), Bpair(w2, w2), Bpair(w1, w2)
PD12, PS12 = R.PD2(B12), R.PS2(B12)


def orbit_pieces(x, y):
    """2A and 2S' for h = x w1 + y w2."""
    A2 = (2 * x * x * B11[0] + 2 * x * y * PD12[0] + 2 * y * y * B22[0],
          2 * x * x * B11[1] + 2 * x * y * PD12[1] + 2 * y * y * B22[1])
    S2 = (2 * x * y * PS12[0], 2 * x * y * PS12[1])
    return A2, S2


def orbit_point(x, y, zeta_int):
    A2, S2 = orbit_pieces(x, y)
    return A2[0] + zeta_int * S2[0], A2[1] + zeta_int * S2[1]


ENT = [IDX8[(c, 24)] for c in (3, 5, 6)]                             # entangling partners of w1
TANG = list(range(8))                                                # sym(w1 (x) w_j), j = 0..7
