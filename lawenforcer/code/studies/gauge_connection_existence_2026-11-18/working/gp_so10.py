# Scoping GP, follow-up (18 Nov 2026): does a coupling of the matter action break Spin(10) to K?
# Exploratory, not registered. Run: py -3.11 gp_so10.py > gp_so10_output.txt
# (A) Number of independent Yukawa channels: invariants of K and of Spin(10) in Sym^2(16) and Lambda^2(16)
#     (dimension of the commutant = sum of squared multiplicities).
# (B) Continuous symmetry algebra of the Yukawa coupling  psi^T C gamma(phi) psi + h.c.  to a scalar phi valued in the
#     ten-dimensional space, with positive kinetic terms for psi and phi:
#       B1  phi real, gamma matrices of Cl(10,0)  (compact real form)
#       B2  phi real, gamma matrices of Cl(6,4)   (S8's real form)
#       B3  phi complex (either Clifford algebra: the factors of i are absorbed)
import itertools, numpy as np
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
G = []
for k in range(5):
    G.append(kron(*([sz] * k + [sx] + [s0] * (4 - k))))
    G.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
chi = kron(sz, sz, sz, sz, sz)
w, v = np.linalg.eigh(chi); B = v[:, w > 0]
def nullity(M, tol=1e-9):
    sv = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(sv < tol)) + max(0, M.shape[1] - len(sv))

# charge conjugation: C G_a C^-1 = s G_a^T; the s for which psi^T C G_a psi is nonzero on S+
Cs = {}
for s in (+1, -1):
    rows = [np.kron(np.eye(32), Ga) - s * np.kron(Ga.T, np.eye(32)) for Ga in G]   # vec(C G - s G^T C) = 0, row-major vec
    # row-major vec(A X B) = (A kron B^T) vec(X):  C G_a -> (I kron G_a^T) ; G_a^T C -> (G_a^T kron I)
    rows = [np.kron(np.eye(32), Ga.T) - s * np.kron(Ga.T, np.eye(32)) for Ga in G]
    M = np.vstack(rows)
    w2, v2 = np.linalg.eigh(M.conj().T @ M)
    assert w2[0] < 1e-9 and w2[1] > 1e-6          # C is unique up to scale
    vh = v2[:, :1].conj().T
    C = vh[-1].conj().reshape(32, 32)
    assert all(np.allclose(C @ Ga, s * Ga.T @ C, atol=1e-9) for Ga in G)
    Cs[s] = C
Y = None
for s, C in Cs.items():
    ys = [B.T @ C @ Ga @ B for Ga in G]
    nz = max(np.abs(y).max() for y in ys)
    print(f'C with sign {s:+d}: largest entry of the 16x16x10 coupling on S+ = {nz:.3f}')
    if nz > 1e-6: Y = ys
assert Y is not None
Y = [y / np.sqrt(np.trace(y.conj().T @ y).real / 16) for y in Y]
print('coupling matrices symmetric:', all(np.allclose(y, y.T) for y in Y))

gens10 = {(a, b): B.conj().T @ (G[a] @ G[b] / 2) @ B for a, b in itertools.combinations(range(10), 2)}
Kgen = [M for (a, b), M in gens10.items() if (a < 6) == (b < 6)]
Sgen = list(gens10.values())
def commutant_dim(gen, sym):
    # representation on 16 (x) 16: X -> X (x) 1 + 1 (x) X, restricted to symmetric / antisymmetric tensors
    n = 16
    idx = [(i, j) for i in range(n) for j in range(i if sym else i + 1, n)]
    Pm = np.zeros((n * n, len(idx)))
    for c, (i, j) in enumerate(idx):
        if i == j: Pm[i * n + j, c] = 1
        else:
            Pm[i * n + j, c] = 1 / np.sqrt(2); Pm[j * n + i, c] = (1 if sym else -1) / np.sqrt(2)
    d = len(idx)
    rows = []
    for X in gen:
        R = Pm.T @ (np.kron(X, np.eye(n)) + np.kron(np.eye(n), X)) @ Pm
        rows.append(np.kron(R, np.eye(d)) - np.kron(np.eye(d), R.T))
    # too large to stack densely for d=136 with many generators: use a random-combination trick on a generating set
    return d, rows
print('(A) independent Yukawa channels (commutant dimensions)')
rng = np.random.default_rng(1)
for name, gen in (('K = so(6)+so(4)', Kgen), ('so(10)', Sgen)):
    for sym, lab in ((True, 'Sym^2(16)'), (False, 'Lambda^2(16)')):
        n = 16
        idx = [(i, j) for i in range(n) for j in range(i if sym else i + 1, n)]
        Pm = np.zeros((n * n, len(idx)))
        for c, (i, j) in enumerate(idx):
            if i == j: Pm[i * n + j, c] = 1
            else:
                Pm[i * n + j, c] = 1 / np.sqrt(2); Pm[j * n + i, c] = (1 if sym else -1) / np.sqrt(2)
        Rs = [Pm.T @ (np.kron(X, np.eye(n)) + np.kron(np.eye(n), X)) @ Pm for X in gen]
        # decompose the representation by its quadratic Casimir (the irreducibles are then read off by dimension)
        d = len(idx)
        CasR = -sum(R @ R for R in Rs)
        ev = np.round(np.linalg.eigvalsh((CasR + CasR.conj().T) / 2), 6)
        print(f'    {name:16s} on {lab:13s}: dimension {d}; Casimir eigenvalues with multiplicities:',
              sorted({float(e): int(np.sum(ev == e)) for e in set(ev)}.items()))

print('(B) symmetry algebra of the Yukawa coupling to a ten-component scalar')
def symmetry_dim(gam_factor, phi_complex):
    # unknowns: X in u(16) (256 real), and the scalar transformation:
    #   real phi: O in so(10) real antisymmetric (45 real)  [positive kinetic term delta_ab]
    #   complex phi: O in u(10) anti-Hermitian (100 real)
    # condition for invariance of W = Y_a^{ij} psi_i psi_j phi_a (the + h.c. term then follows):
    #   X^T Y_a + Y_a X + sum_b O_ba Y_b = 0   for all a,  with Y_a including the factor (1 or i)
    Ya = [gam_factor[a] * Y[a] for a in range(10)]
    basisX = []
    for i in range(16):
        for j in range(16):
            E = np.zeros((16, 16), complex)
            if i == j: E[i, i] = 1j; basisX.append(E)
            elif i < j:
                E[i, j] = 1; E[j, i] = -1; basisX.append(E)
                E2 = np.zeros((16, 16), complex); E2[i, j] = 1j; E2[j, i] = 1j; basisX.append(E2)
    basisO = []
    for a in range(10):
        for b in range(a + 1, 10):
            O = np.zeros((10, 10), complex); O[a, b] = 1; O[b, a] = -1; basisO.append(O)
            if phi_complex:
                O2 = np.zeros((10, 10), complex); O2[a, b] = 1j; O2[b, a] = 1j; basisO.append(O2)
        if phi_complex:
            O = np.zeros((10, 10), complex); O[a, a] = 1j; basisO.append(O)
    cols = []
    for X in basisX:
        r = np.concatenate([(X.T @ Ya[a] + Ya[a] @ X).ravel() for a in range(10)])
        cols.append(np.concatenate([r.real, r.imag]))
    for O in basisO:
        r = np.concatenate([sum(O[b, a] * Ya[b] for b in range(10)).ravel() for a in range(10)])
        cols.append(np.concatenate([r.real, r.imag]))
    M = np.array(cols).T
    return nullity(M, 1e-8), len(basisX), len(basisO)
one = [1] * 10
mixed = [1] * 6 + [1j] * 4
for lab, fac, cplx in (('B1 real phi, Cl(10,0)', one, False), ('B2 real phi, Cl(6,4)', mixed, False),
                       ('B3 complex phi, Cl(10,0)', one, True), ('B3 complex phi, Cl(6,4)', mixed, True)):
    d, nx, no = symmetry_dim(fac, cplx)
    print(f'    {lab:26s}: symmetry algebra of real dimension {d}  (unknowns {nx} + {no})')
print('    expected if the argument is right: 45, 21, 46, 46 (so(10); K; so(10)+u(1) twice).')
