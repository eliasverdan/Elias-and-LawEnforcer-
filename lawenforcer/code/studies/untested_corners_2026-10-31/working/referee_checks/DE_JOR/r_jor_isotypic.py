"""r_jor_isotypic.py -- referee check of JOR-0(a) C5 in the 8 x 8 picture (31 Oct 2026): the complex commutant of the
Jordan operators L(a) = (A Psi + Psi A)/2 on block-off-diagonal Psi, and whether it is spanned by the four sector
projectors (particle L rows, particle R rows, antiparticle L columns, antiparticle R columns).
Writes r_jor_isotypic_output.txt. Self-contained (re-builds the operators as in r_jor_matrix_model.py).
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
I4 = np.eye(4)


def left(Wk, C4):
    X = np.zeros((32, 32), complex); X[:16, :16] = np.kron(Wk, I4); X[16:, 16:] = np.kron(C4, I4); return X


def right(Wk, C4):
    X = np.zeros((32, 32), complex); X[:16, :16] = np.kron(I4, C4.T); X[16:, 16:] = np.kron(I4, Wk.T); return X


def herm_basis(n):
    B = []
    for i in range(n):
        E = np.zeros((n, n), complex); E[i, i] = 1; B.append(E)
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1; B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -1j; E[j, i] = 1j; B.append(E)
    return B


def blk(cL, cR):
    W = np.zeros((4, 4), complex); W[:2, :2] = cL; W[2:, 2:] = cR; return W


Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
JB = ([(blk(b, Z2), Z4) for b in herm_basis(2)] + [(blk(Z2, b), Z4) for b in herm_basis(2)]
      + [(blk(Z2, Z2), b) for b in herm_basis(4)])
L = [0.5 * (left(*A) + right(*A)) for A in JB]
G = sum((np.kron(np.eye(32), X) - np.kron(X.T, np.eye(32))).conj().T @ (np.kron(np.eye(32), X) - np.kron(X.T, np.eye(32)))
        for X in L)
ev, V = np.linalg.eigh(G)
k = int(np.sum(ev < 1e-9 * ev[-1]))
comm = [V[:, i].reshape(32, 32, order='F') for i in range(k)]
# sector projectors: P rows L (w = 0, 1), P rows R (w = 2, 3), Q columns L, Q columns R
d = np.zeros((4, 32))
for w in range(4):
    for c in range(4):
        d[0 if w < 2 else 1, 4 * w + c] = 1
        d[2 if w < 2 else 3, 16 + 4 * c + w] = 1
Ps = [np.diag(x).astype(complex) for x in d]
A = np.array([m.ravel() for m in comm]).T
Q, _ = np.linalg.qr(A)
res = max(np.linalg.norm(p.ravel() - Q @ (Q.conj().T @ p.ravel())) / np.linalg.norm(p.ravel()) for p in Ps)
out = (f'complex commutant of the 24 Jordan operators: dim {k}; residual of the four sector projectors outside it: '
       f'{res:.1e} (report C5: dim 4 = span{{P_L, P_R, P_Lb, P_Rb}})\n')
open(os.path.join(HERE, 'r_jor_isotypic_output.txt'), 'w', encoding='utf-8').write(out)
print(out)
