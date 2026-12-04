# ref_wmc2.py -- supplement to ref_wmc.py. The one FAIL of ref_wmc.py (section 7, first check) was the referee's own
# over-strong assertion "each t_a lies in NO OTHER menu": i Gamma_a (a<=5) also lies in M(J_-,chi_+) (the note's table D5 says so).
# Here the conjunction is split, and the question "which of the eight menus contain ALL TEN t_a" is answered.
# Run: py -3.11 ref_wmc2.py > ref_wmc2_output.txt
import numpy as np
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
def eq(A, B): return np.allclose(A, B, atol=1e-9)
def prod(l):
    M = np.eye(len(l[0]), dtype=complex)
    for x in l: M = M @ x
    return M
g6 = [kron(sx, s0, s0), kron(sy, s0, s0), kron(sz, sx, s0), kron(sz, sy, s0), kron(sz, sz, sx), kron(sz, sz, sy)]
g4 = [1j * kron(sx, sx), 1j * kron(sx, sy), 1j * kron(sx, sz), 1j * kron(sy, s0)]
chi6 = 1j * prod(g6); chi4 = prod(g4)
Gam = [kron(x, np.eye(4)) for x in g6] + [kron(chi6, x) for x in g4]; I32 = np.eye(32, dtype=complex)
chip = kron(chi6, np.eye(4)); chim = kron(np.eye(8), chi4); gF = chip @ chim
# J_+ : null space of C conj(G) - G C
rows = [np.kron(I32, G.conj().T) - np.kron(G, I32) for G in Gam]
u, sv, vh = np.linalg.svd(np.vstack(rows), full_matrices=False)
assert np.sum(sv < 1e-8) == 1
Cp = vh[-1].conj().reshape(32, 32) * np.sqrt(32); Cp = Cp / np.sqrt((Cp @ Cp.conj())[0, 0]); Cm = gF @ Cp
assert eq(Cp @ Cp.conj(), I32) and all(eq(Cp @ G.conj(), G @ Cp) for G in Gam)
JF = {'J+': Cp, 'J-': Cm}; betas = {'1': I32, 'gF': gF, 'chi+': chip, 'chi-': chim}
def in_menu(D, jn, bn): return eq(D @ gF, -gF @ D) and eq(JF[jn] @ D.conj() @ JF[jn].conj().T, D) and eq(betas[bn] @ D.conj().T @ betas[bn], D)
t = [1j * Gam[a] for a in range(6)] + [-1j * chim @ Gam[b] for b in range(6, 10)]
print('t_a anticommute and square to -1:', all(eq(t[a] @ t[b] + t[b] @ t[a], -2 * (a == b) * I32) for a in range(10) for b in range(10)))
print('t_a anti-Hermitian:', all(eq(x, -x.conj().T) for x in t))
print('menus of each t_a:')
for a in range(10): print(f'   t_{a}: {[(jn, bn) for jn in JF for bn in betas if in_menu(t[a], jn, bn)]}')
print('menus containing ALL TEN t_a:', [(jn, bn) for jn in JF for bn in betas if all(in_menu(x, jn, bn) for x in t)])
print('menus containing all ten Gamma_a:', [(jn, bn) for jn in JF for bn in betas if all(in_menu(x, jn, bn) for x in Gam)])
h = [1j * Gam[a] for a in range(6)] + [Gam[b] for b in range(6, 10)]
print('menus containing all ten h_a = (i Gamma_a, Gamma_b) (the worldline mass operators):', [(jn, bn) for jn in JF for bn in betas if all(in_menu(x, jn, bn) for x in h)])
Wp = 0.5 * (I32 + chim) - 0.5j * (I32 - chim)
print("t_a = W'^-1 h_a W':", all(eq(Wp.conj().T @ h[a] @ Wp, t[a]) for a in range(10)))
