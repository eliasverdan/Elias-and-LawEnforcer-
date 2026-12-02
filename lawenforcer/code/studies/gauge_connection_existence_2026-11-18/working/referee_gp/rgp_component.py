# Referee check for Scoping GP: the unitary normaliser of spin(6,4) on S+ as a GROUP has a second component.
# Run: py -3.11 rgp_component.py > rgp_component_output.txt
# Uses the same gamma matrices as gp_check.py (positive form = identity, the symmetric member).
import itertools, numpy as np
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
G = []
for k in range(5):
    G.append(kron(*([sz] * k + [sx] + [s0] * (4 - k))))
    G.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
chi = kron(sz, sz, sz, sz, sz)
g = [G[a] if a < 6 else 1j * G[a] for a in range(10)]
w, v = np.linalg.eigh(chi); B = v[:, w > 0]
res = lambda M: B.conj().T @ M @ B
pairs = list(itertools.combinations(range(10), 2))
gens = {p: res(g[p[0]] @ g[p[1]] / 2) for p in pairs}
S = lambda a, b: gens[(a, b)]
L = [(S(6, 7) + S(8, 9)) / 2, (S(6, 8) - S(7, 9)) / 2, (S(6, 9) + S(7, 8)) / 2]
R = [(S(6, 7) - S(8, 9)) / 2, (S(6, 8) + S(7, 9)) / 2, (S(6, 9) - S(7, 8)) / 2]
PL = -sum(M @ M for M in L) / 0.75; PR = -sum(M @ M for M in R) / 0.75
# u = g_0 g_6: product of one positive and one negative unit vector. It lies in Spin(6,4) (not in the identity
# component) and covers diag(-1 on e_0, -1 on e_6), an element of S(O(6) x O(4)) with both determinants -1.
U = res(g[0] @ g[6])
print('u = g_0 g_6 on S+')
print('  unitary for the positive form:', np.allclose(U.conj().T @ U, np.eye(16)))
ok = True
span = np.array([np.concatenate([M.real.ravel(), M.imag.ravel()]) for M in gens.values()]).T
Q, _ = np.linalg.qr(span)
for M in gens.values():
    c = U @ M @ np.linalg.inv(U); cv = np.concatenate([c.real.ravel(), c.imag.ravel()])
    ok &= np.linalg.norm(cv - Q @ (Q.T @ cv)) < 1e-9
print('  normalises the real algebra spin(6,4):', ok)
print('  exchanges the two K-irreducibles (U P_L U^-1 = P_R):', np.allclose(U @ PL @ np.linalg.inv(U), PR))
print('  u^2 on S+:', np.round((U @ U)[0, 0], 6), '(scalar:', np.allclose(U @ U, (U @ U)[0, 0] * np.eye(16)), ')')
# invariance of a non-symmetric positive K-invariant form a P_L + b P_R
h = 1.0 * PL + 2.0 * PR
print('  preserves the positive form P_L + 2 P_R:', np.allclose(U.conj().T @ h @ U, h))
print('So the unitary normaliser group is (K x U(1)) extended by this element (an internal exchange of (4,2,1) and')
print('(4bar,1,2)); the Lie algebra statement (dimension 22) is unaffected.')
