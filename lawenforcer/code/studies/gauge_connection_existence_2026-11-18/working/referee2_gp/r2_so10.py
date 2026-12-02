# Referee 2, Scoping GP section 7 (18 Nov 2026). Independent recomputation; shares no code with gp_so10.py.
# Run: py -3.11 r2_so10.py > r2_so10_output.txt
# Construction: fermionic Fock space on five oscillators (basis = subsets of {0..4}); Gamma_{2k} = a_k + a_k^dag,
# Gamma_{2k+1} = -i (a_k - a_k^dag).  S+ = even occupation.  C = explicit product of the five imaginary gammas.
# (A) decomposition of Sym^2(16), Lambda^2(16) under K and so(10) by highest-weight vectors (not by Casimir).
# (B) symmetry algebra of  W + W-bar,  W = sum_a f_a phi_a psi^T Y_a psi, two ways:
#     (B-alg)  the matrix condition, solved as a real linear system, for several choices of the allowed X and O;
#     (B-cub)  the real cubic form 2 Re W evaluated at random points (h.c. term explicit, no index convention used).
import itertools, numpy as np
rng = np.random.default_rng(20261118)
n = 5; N = 2 ** n
def bits(s): return [(s >> k) & 1 for k in range(n)]
a = []
for k in range(n):
    A = np.zeros((N, N), complex)
    for s in range(N):
        if (s >> k) & 1:
            sign = (-1) ** sum(bits(s)[:k])
            A[s ^ (1 << k), s] = sign
    a.append(A)
ad = [A.conj().T for A in a]
for i in range(n):
    for j in range(n):
        assert np.allclose(a[i] @ ad[j] + ad[j] @ a[i], np.eye(N) * (i == j))
        assert np.allclose(a[i] @ a[j] + a[j] @ a[i], 0)
G = []
for k in range(n):
    G.append(a[k] + ad[k]); G.append(-1j * (a[k] - ad[k]))
for i in range(10):
    for j in range(10):
        assert np.allclose(G[i] @ G[j] + G[j] @ G[i], 2 * np.eye(N) * (i == j))
even = [s for s in range(N) if sum(bits(s)) % 2 == 0]
B = np.zeros((N, 16));
for c, s in enumerate(even): B[s, c] = 1
C = np.eye(N, dtype=complex)
for k in range(n): C = C @ G[2 * k + 1]            # product of the imaginary (antisymmetric) gammas
sC = [np.allclose(C @ g, +g.T @ C) for g in G], [np.allclose(C @ g, -g.T @ C) for g in G]
print('C G = +G^T C for all a:', all(sC[0]), '   C G = -G^T C for all a:', all(sC[1]))
Y = [B.T @ C @ g @ B for g in G]
print('Y_a on S+ nonzero:', all(np.abs(y).max() > 0.5 for y in Y), '  symmetric:', all(np.allclose(y, y.T) for y in Y),
      '  antisymmetric:', all(np.allclose(y, -y.T) for y in Y))
print('Y_a linearly independent over C: rank', np.linalg.matrix_rank(np.array([y.ravel() for y in Y])))
# second C (C times chirality) gives the same Y up to sign on S+
chi = np.diag([(-1.0) ** sum(bits(s)) for s in range(N)])
Y2 = [B.T @ (C @ chi) @ g @ B for g in G]
print('other C gives same coupling up to overall sign:', all(np.allclose(y2, Y2[0][np.nonzero(Y[0])][0] / Y[0][np.nonzero(Y[0])][0] * y) for y, y2 in zip(Y, Y2)))

# ---------- (A) highest-weight decomposition
def on16(M): return B.T @ M @ B
H = [on16(ad[k] @ a[k] - 0.5 * np.eye(N)) for k in range(n)]
def raising(blocks):
    E = []
    for blk in blocks:
        for i, j in itertools.combinations(blk, 2):
            E.append(on16(ad[i] @ a[j])); E.append(on16(ad[i] @ ad[j]))
    return E
def hw(blocks, sym):
    idx = [(i, j) for i in range(16) for j in range(i if sym else i + 1, 16)]
    P = np.zeros((256, len(idx)))
    for c, (i, j) in enumerate(idx):
        if i == j: P[i * 16 + j, c] = 1
        else: P[i * 16 + j, c] = 1 / np.sqrt(2); P[j * 16 + i, c] = (1 if sym else -1) / np.sqrt(2)
    I = np.eye(16)
    rep = lambda X: P.T @ (np.kron(X, I) + np.kron(I, X)) @ P
    M = np.vstack([rep(E) for E in raising(blocks)])
    u, s, vh = np.linalg.svd(M)
    null = vh[np.sum(s > 1e-9):].conj().T                 # highest-weight vectors
    # joint Cartan weights on the null space
    Hs = [null.conj().T @ rep(h) @ null for h in H]
    comb = sum(float(c) * h for c, h in zip(rng.normal(size=n), Hs))
    w, v = np.linalg.eigh((comb + comb.conj().T) / 2)
    wts = [tuple(np.round([np.real(v[:, m].conj() @ h @ v[:, m]) for h in Hs], 3)) for m in range(len(w))]
    out = {}
    for t in wts: out[t] = out.get(t, 0) + 1
    return len(idx), out
def weyl_dim_so(lam):                                     # so(2r), weight in orthogonal basis
    r = len(lam); rho = [r - 1 - i for i in range(r)]
    num = den = 1.0
    for i in range(r):
        for j in range(i + 1, r):
            li, lj = lam[i] + rho[i], lam[j] + rho[j]
            num *= (li - lj) * (li + lj); den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    return int(round(num / den))
print('(A) highest-weight vectors (weight in the orthogonal basis: multiplicity, dimension)')
for name, blocks in (('K = so(6)+so(4)', [(0, 1, 2), (3, 4)]), ('so(10)', [(0, 1, 2, 3, 4)])):
    for sym, lab in ((True, 'Sym^2(16)'), (False, 'Lambda^2(16)')):
        d, out = hw(blocks, sym)
        items = []; tot = 0
        for t, m in sorted(out.items()):
            if len(blocks) == 1: dim = weyl_dim_so(t)
            else: dim = weyl_dim_so(t[:3]) * weyl_dim_so(t[3:])
            tot += m * dim; items.append((t, m, dim))
        print(f'  {name:16s} {lab:13s} dim {d}: {len(items)} distinct, {sum(m for _, m, _ in items)} irreducibles with multiplicity,'
              f' commutant dim {sum(m * m for _, m, _ in items)}, dims add to {tot}')
        for t, m, dim in items: print(f'        weight {t}  mult {m}  dim {dim}')

# ---------- (B-alg)
def basis_u(nn):
    out = []
    for i in range(nn):
        E = np.zeros((nn, nn), complex); E[i, i] = 1j; out.append(E)
        for j in range(i + 1, nn):
            E = np.zeros((nn, nn), complex); E[i, j] = 1; E[j, i] = -1; out.append(E)
            E = np.zeros((nn, nn), complex); E[i, j] = 1j; E[j, i] = 1j; out.append(E)
    return out
def basis_gl(nn, cplx):
    out = []
    for i in range(nn):
        for j in range(nn):
            E = np.zeros((nn, nn), complex); E[i, j] = 1; out.append(E)
            if cplx: out.append(1j * E)
    return out
def basis_so(p, q):
    nn = p + q; out = []
    for i in range(nn):
        for j in range(i + 1, nn):
            E = np.zeros((nn, nn), complex); E[i, j] = 1
            E[j, i] = -1 if (i < p) == (j < p) else 1
            out.append(E)
    return out
XB = {'u(16)': basis_u(16), 'gl(16,C)': basis_gl(16, True)}
OB = {'so(10)': basis_so(10, 0), 'so(6,4)': basis_so(6, 4), 'gl(10,R)': basis_gl(10, False),
      'u(10)': basis_u(10), 'gl(10,C)': basis_gl(10, True)}
def nullity(M, tol=1e-8):
    s = np.linalg.svd(M, compute_uv=False)
    return M.shape[1] - int(np.sum(s > tol))
def alg_dim(f, xb, ob):
    # delta psi = X psi, delta phi = O phi.  W = sum_a phi_a psi^T Z_a psi, Z_a = f_a Y_a.
    # delta W = sum_a phi_a psi^T (X^T Z_a + Z_a X) psi + sum_{a,b} O_ab phi_b psi^T Z_a psi
    #         = sum_c phi_c psi^T [ X^T Z_c + Z_c X + sum_a O_ac Z_a ] psi          (index placement derived here)
    Z = [f[k] * Y[k] for k in range(10)]
    cols = []
    for X in XB[xb]:
        r = np.concatenate([(X.T @ Z[c] + Z[c] @ X).ravel() for c in range(10)]); cols.append(np.concatenate([r.real, r.imag]))
    for O in OB[ob]:
        r = np.concatenate([sum(O[k, c] * Z[k] for k in range(10)).ravel() for c in range(10)]); cols.append(np.concatenate([r.real, r.imag]))
    return nullity(np.array(cols).T)
# ---------- (B-cub): real cubic form, random points, h.c. explicit
def cub_dim(f, xb, ob, phi_complex, npts=700):
    Z = [f[k] * Y[k] for k in range(10)]
    gens = [(X, None) for X in XB[xb]] + [(None, O) for O in OB[ob]]
    rows = []
    for _ in range(npts):
        psi = rng.normal(size=16) + 1j * rng.normal(size=16)
        phi = rng.normal(size=10) + (1j * rng.normal(size=10) if phi_complex else 0)
        q = np.array([psi @ z @ psi for z in Z])           # psi^T Z_a psi
        row = []
        for X, O in gens:
            if X is not None:
                dq = np.array([2 * (psi @ z @ (X @ psi)) for z in Z]); val = phi @ dq
            else:
                val = (O @ phi) @ q
            row.append(2 * val.real)                        # delta (W + W-bar)
        rows.append(row)
    return nullity(np.array(rows))
one = [1] * 10; mix = [1] * 6 + [1j] * 4
th = 0.3; gen_phase = [1] * 6 + [np.exp(1j * th)] * 4
print('(B) symmetry dimensions.  alg = matrix condition; cub = real cubic form 2 Re W at random points')
cases = [
 ('real phi, Cl(10,0), X u(16), O so(10)', one, 'u(16)', 'so(10)', False),
 ('real phi, Cl(6,4),  X u(16), O so(10)', mix, 'u(16)', 'so(10)', False),
 ('real phi, Cl(6,4),  X u(16), O so(6,4)', mix, 'u(16)', 'so(6,4)', False),
 ('real phi, Cl(6,4),  X u(16), O gl(10,R)', mix, 'u(16)', 'gl(10,R)', False),
 ('real phi, Cl(10,0), X u(16), O gl(10,R)', one, 'u(16)', 'gl(10,R)', False),
 ('real phi, Cl(6,4),  X gl(16,C), O so(6,4)', mix, 'gl(16,C)', 'so(6,4)', False),
 ('real phi, Cl(6,4),  X gl(16,C), O so(10)', mix, 'gl(16,C)', 'so(10)', False),
 ('real phi, Cl(6,4),  X gl(16,C), O gl(10,R)', mix, 'gl(16,C)', 'gl(10,R)', False),
 ('real phi, phase 0.3 on the four, X u(16), O so(10)', gen_phase, 'u(16)', 'so(10)', False),
 ('real phi, phase 0.3 on the four, X u(16), O gl(10,R)', gen_phase, 'u(16)', 'gl(10,R)', False),
 ('complex phi, Cl(10,0), X u(16), O u(10)', one, 'u(16)', 'u(10)', True),
 ('complex phi, Cl(6,4),  X u(16), O u(10)', mix, 'u(16)', 'u(10)', True),
 ('complex phi, Cl(6,4),  X u(16), O gl(10,C)', mix, 'u(16)', 'gl(10,C)', True),
]
for lab, f, xb, ob, cplx in cases:
    da = alg_dim(f, xb, ob)
    dc = cub_dim(f, xb, ob, cplx, npts=len(XB[xb]) + len(OB[ob]) + 150)
    print(f'    {lab:52s}: alg {da:3d}   cub {dc:3d}')

# ---------- field redefinitions: K-invariant couplings to a real six and a real four
# 16 = L + R (the two K-irreducibles).  The six couples LL and RR, the four couples LR.
Kgen = [on16(G[i] @ G[j] / 2) for i, j in itertools.combinations(range(10), 2) if (i < 6) == (j < 6)]
Cas4 = -sum(g @ g for g in [on16(G[i] @ G[j] / 2) for i, j in itertools.combinations(range(6, 10), 2)])
# so(4) = su(2)+su(2); split L/R by the chirality of the first six gammas
om6 = on16(np.linalg.multi_dot(G[:6])); w6 = np.round(np.diag(om6 @ om6).real, 6)
ev = np.linalg.eigvals(om6); print('volume element of the six on S+: eigenvalues', sorted(set(np.round(ev, 6))))
PL = (np.eye(16) + 1j * om6) / 2; PR = (np.eye(16) - 1j * om6) / 2
print('P_L, P_R projectors of rank', int(round(np.trace(PL).real)), int(round(np.trace(PR).real)))
print('six couples LL+RR only:', all(np.allclose(PL.T @ Y[k] @ PR, 0) for k in range(6)),
      '  four couples LR only:', all(np.allclose(PL.T @ Y[k] @ PL, 0) and np.allclose(PR.T @ Y[k] @ PR, 0) for k in range(6, 10)))
def gen_dim(y6L, y6R, y4, ob='so(10)'):
    Z = [y6L * PL.T @ Y[k] @ PL + y6R * PR.T @ Y[k] @ PR for k in range(6)] + [y4 * Y[k] for k in range(6, 10)]
    cols = []
    for X in XB['u(16)']:
        r = np.concatenate([(X.T @ Z[c] + Z[c] @ X).ravel() for c in range(10)]); cols.append(np.concatenate([r.real, r.imag]))
    for O in OB[ob]:
        r = np.concatenate([sum(O[k, c] * Z[k] for k in range(10)).ravel() for c in range(10)]); cols.append(np.concatenate([r.real, r.imag]))
    return nullity(np.array(cols).T)
print('(C) K-invariant couplings (y6L, y6R, y4) to a real six and a real four, X in u(16), O in so(10):')
for lab, y in (('(1, 1, 1)        Cl(10,0)', (1, 1, 1)), ('(1, 1, i)        Cl(6,4)', (1, 1, 1j)),
               ('(1, 1, -1)', (1, 1, -1)), ('(1, -1, 1)', (1, -1, 1)), ('(1, -1, i)', (1, -1, 1j)),
               ('(i, i, 1)', (1j, 1j, 1)), ('(i, 1, e^{i pi/4})', (1j, 1, np.exp(1j * np.pi / 4))),
               ('(1, 1, e^{0.3 i})', (1, 1, np.exp(0.3j))), ('(1, 1, 1.3)', (1, 1, 1.3)), ('(1, 1.2, 1)', (1, 1.2, 1)),
               ('(1, 1, 0)   six only', (1, 1, 0)), ('(0, 0, 1)   four only', (0, 0, 1))):
    print(f'    {lab:28s}: {gen_dim(*y):3d}    rephasing invariant y4^2/(y6L y6R) = '
          + (f'{(y[2] ** 2 / (y[0] * y[1])):.3f}' if y[0] * y[1] != 0 else 'n/a'))
