"""Which subgroups of the compact group of Spin(6,4) protect the sixteen from mass terms? (17 Nov 2026)
Exploratory. For a subalgebra h of so(6)+so(4), a gauge-invariant Majorana mass term for left-handed Weyl fermions in
the half-spin module S+ is an h-invariant symmetric bilinear form on S+. Count them.
Run: py -3.11 gs_protect.py > gs_protect_output.txt
"""
import itertools
import numpy as np

def gammas(p, q):
    n = p + q; m = n // 2
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
    I2 = np.eye(2, dtype=complex); G = []
    for k in range(m):
        for a in (0, 1):
            mats = [s[2]] * k + [s[a]] + [I2] * (m - k - 1)
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            G.append(M)
    chi = np.eye(2 ** m, dtype=complex)
    for g in G:
        chi = chi @ g
    for i in range(p, n):
        G[i] = 1j * G[i]
    return G, chi

G, chi = gammas(6, 4)
chi = chi / np.sqrt((chi @ chi)[0, 0])
w, U = np.linalg.eig(chi)
P = np.linalg.qr(U[:, np.isclose(w.real, 1)])[0]
S = lambda i, j: P.conj().T @ (0.5 * G[i] @ G[j]) @ P          # generator Sigma_ij on S+ (0-based indices)

# so(6) on indices 0..5, complex structure pairing (0,1), (2,3), (4,5)
so6 = [S(i, j) for i, j in itertools.combinations(range(6), 2)]
BL = S(0, 1) + S(2, 3) + S(4, 5)                                # generates U(1)_{B-L} (up to normalisation)
def comm(A, B): return A @ B - B @ A
u3 = []
# u(3) = centraliser of BL in so(6): solve numerically
A = np.array([comm(X, BL).ravel() for X in so6]).T
u_, s_, vt = np.linalg.svd(A)
null = vt[int((s_ > 1e-9).sum()):]
u3 = [sum(c * X for c, X in zip(row, so6)) for row in null]     # dim 9
# su(3) = derived algebra of u(3): commutators
su3 = [comm(X, Y) for X, Y in itertools.combinations(u3, 2)]
# so(4) on indices 6..9: su(2)_L and su(2)_R as self-dual / anti-self-dual combinations
a, b, c, d = 6, 7, 8, 9
su2A = [S(a, b) + S(c, d), S(a, c) - S(b, d), S(a, d) + S(b, c)]
su2B = [S(a, b) - S(c, d), S(a, c) + S(b, d), S(a, d) - S(b, c)]
T3A, T3B = su2A[0], su2B[0]

def invariants(gens):
    d = 16
    basis = []
    for i in range(d):
        for j in range(i, d):
            E = np.zeros((d, d), complex); E[i, j] = E[j, i] = 1; basis.append(E)
    Bst = np.array(basis)
    rows = []
    for X in gens:
        R = np.einsum('ba,nbc->nac', X, Bst) + np.einsum('nab,bc->nac', Bst, X)
        rows.append(R.reshape(len(basis), -1).T)
    A = np.vstack(rows)
    ev = np.linalg.eigvalsh(A.conj().T @ A)
    return int((ev < 1e-9 * max(1.0, ev.max())).sum())

# hypercharge: Y = T3R + (B-L)/2 with the right factor and sign: the Standard Model has exactly one invariant (nu^c nu^c)
cands = {}
for name, T3 in (('A', T3A), ('B', T3B)):
    for sgn in (1, -1):
        for k in (1.0, 1 / 3, 2 / 3, 0.5, 2.0, 3.0):
            cands[(name, sgn, k)] = T3 + sgn * k * BL
rows = [
 ("Pati-Salam  su(4)+su(2)+su(2)", so6 + su2A + su2B),
 ("su(4) + su(2)_A", so6 + su2A),
 ("su(4) + su(2)_B", so6 + su2B),
 ("su(4) alone", so6),
 ("su(2)+su(2) alone", su2A + su2B),
 ("left-right  su(3)+su(2)+su(2)+u(1)_{B-L}", su3 + su2A + su2B + [BL]),
 ("su(3)+su(2)_A+u(1)_{B-L}+u(1)_{T3B}", su3 + su2A + [BL, T3B]),
 ("su(3)+su(2)_B+u(1)_{B-L}+u(1)_{T3A}", su3 + su2B + [BL, T3A]),
 ("su(3)+su(2)+su(2) (no B-L)", su3 + su2A + su2B),
 ("nothing gauged", [np.zeros((16, 16), complex)]),
]
print("dim u(3) found:", len(u3), "  rank of su(3) commutators:", np.linalg.matrix_rank(np.array([x.ravel() for x in su3]), tol=1e-9))
print("\nsubalgebra                                         invariant Majorana mass terms on the 16")
for name, gens in rows:
    print(f"  {name:48s} {invariants(gens)}")
print("\nStandard-Model-like subalgebras su(3)+su(2)+u(1)_Y, Y = T3 + s*k*(B-L):")
for (nm, sgn, k), Y in cands.items():
    for su2, lab in ((su2A, 'A'), (su2B, 'B')):
        if lab == nm:
            continue                                   # Y uses T3 of the other factor
        n = invariants(su3 + su2 + [Y])
        if n <= 2:
            print(f"  su(3)+su(2)_{lab}+u(1), Y = T3_{nm} {'+' if sgn > 0 else '-'} {k:.3f} (B-L):  {n}")
