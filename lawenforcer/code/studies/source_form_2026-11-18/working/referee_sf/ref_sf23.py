# Referee check of Statement SF2 (section 3) and of section 4 of source_form_2026-11-18/NOTE.md.
# Run: py -3.11 ref_sf23.py > ref_sf23_output.txt
import numpy as np, itertools
rng = np.random.default_rng(1811)
np.set_printoptions(linewidth=160, suppress=True, precision=5)
def rank(M, tol=1e-9):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))
def nullspace(A, tol=1e-10):
    if A.shape[0] == 0: return np.eye(A.shape[1])
    u, s, vh = np.linalg.svd(A)
    r = int(np.sum(s > tol * max(1.0, s[0])))
    return vh[r:].T
def same_span(A, B):
    return rank(A) == rank(B) == rank(np.hstack([A, B]))
def inertia(M, tol=1e-9):
    if M.size == 0: return (0, 0)
    e = np.linalg.eigvalsh((M + M.T) / 2); return (int(np.sum(e > tol)), int(np.sum(e < -tol)))

print('### S1. SF2 on random forms and subspaces, with degenerate configurations')
# T = R^N with coordinates x; T* = R^N with coordinates s and pairing x.s. B = Gram matrix, Bflat(x) = B x, Q = B^-1.
def test_sf2(Bm, P):
    N = Bm.shape[0]; Q = np.linalg.inv(Bm)
    C = nullspace(P.T)                                   # Ann(P) in T*
    perp = nullspace(P.T @ Bm)                           # P^perp in T
    out = {}
    out['C = Bflat(P^perp)'] = same_span(C, Bm @ perp)
    Cperp = nullspace(C.T @ Q)                           # Q-orthogonal complement of C in T*
    out['C^perpQ = Bflat(P)'] = same_span(Cperp, Bm @ P)
    radQ = C @ nullspace(C.T @ Q @ C)                    # radical of Q|C
    # C cap Bflat(P)
    M = np.hstack([C, -(Bm @ P)]); nsM = nullspace(M); inter = C @ nsM[:C.shape[1]]
    out['rad(Q|C) = C cap Bflat(P)'] = (radQ.shape[1] == rank(inter)) and (radQ.shape[1] == 0 or same_span(radQ, inter))
    radB = P @ nullspace(P.T @ Bm @ P)                   # P cap P^perp
    out['rank formula'] = rank(C.T @ Q @ C) == N - P.shape[1] - radB.shape[1]
    out['null iff count'] = (np.allclose(P.T @ Bm @ P, 0, atol=1e-9)) == (rank(C.T @ Q @ C) == N - 2 * P.shape[1])
    out['inertia Q|C = inertia B|P^perp'] = inertia(C.T @ Q @ C) == inertia(perp.T @ Bm @ perp)
    return out
tally = {}
count = 0
for N in (6, 10, 15):
    for trial in range(60):
        p = rng.integers(0, N + 1); sig = np.array([1.0] * p + [-1.0] * (N - p))
        A = rng.normal(size=(N, N)); Bm = A.T @ np.diag(sig) @ A          # nondegenerate, signature (p, N-p)
        mode = trial % 4; d = int(rng.integers(0, N + 1))
        if mode == 0:   P = rng.normal(size=(N, d))                        # generic subspace (incl. d = 0 and d = N)
        elif mode == 1:                                                     # totally null subspace of maximal available dimension <= d
            Ainv = np.linalg.inv(A); m = min(p, N - p, max(d, 1))
            P = np.array([Ainv[:, i] + Ainv[:, p + i] for i in range(m)]).T if m > 0 else np.zeros((N, 0))
        elif mode == 2:                                                     # partly null: null vectors plus generic ones
            Ainv = np.linalg.inv(A); m = min(p, N - p, 2)
            cols = [Ainv[:, i] + Ainv[:, p + i] for i in range(m)] + [rng.normal(size=N) for _ in range(min(2, N - m))]
            P = np.array(cols).T if cols else np.zeros((N, 0))
        else:                                                               # P containing its own complement (P^perp subset P)
            Ainv = np.linalg.inv(A); m = min(p, N - p)
            Nl = np.array([Ainv[:, i] + Ainv[:, p + i] for i in range(m)]).T if m > 0 else np.zeros((N, 0))
            P = nullspace(Nl.T @ Bm) if m > 0 else np.eye(N)
        if P.shape[1] == 0: P = np.zeros((N, 0))
        res = test_sf2(Bm, P) if P.shape[1] > 0 else None
        if res is None: continue
        count += 1
        for key, v in res.items(): tally[key] = tally.get(key, 0) + int(bool(v))
print(f'{count} cases (signatures from definite to split; generic, totally null, partly null and co-isotropic P):')
for key, v in tally.items(): print(f'   {key}: {v}/{count}')

print()
print('### S2. With P null: Q on C/rad is the inverse of B on P^perp/P (dual bases), so (N3b+) <=> Q|C positive semidefinite')
ok = True; okpos = True; n_cases = 0
for trial in range(60):
    N = int(rng.integers(5, 13)); p = int(rng.integers(1, N)); q = N - p; m = int(rng.integers(1, min(p, q) + 1))
    A = rng.normal(size=(N, N)); Bm = A.T @ np.diag([1.0] * p + [-1.0] * q) @ A; Ainv = np.linalg.inv(A); Q = np.linalg.inv(Bm)
    P = np.array([Ainv[:, i] + Ainv[:, p + i] for i in range(m)]).T
    assert np.allclose(P.T @ Bm @ P, 0, atol=1e-9)
    perp = nullspace(P.T @ Bm)                           # contains P
    # complement of P in P^perp: W
    Wc = perp @ nullspace(np.linalg.lstsq(perp, P, rcond=None)[0].T)
    g = Wc.T @ Bm @ Wc                                   # induced form on P^perp/P (dim N - 2m)
    if g.shape[0] == 0: continue
    C = nullspace(P.T)
    # dual basis of C/Bflat(P) to the basis Wc of P^perp/P: functionals c_i with c_i(W_j) = delta_ij, c_i in Ann(P)
    D = C @ np.linalg.pinv(Wc.T @ C)                     # columns: elements of C with Wc^T D = 1
    assert np.allclose(Wc.T @ D, np.eye(g.shape[0]), atol=1e-8)
    ok &= np.allclose(D.T @ Q @ D, np.linalg.inv(g), atol=1e-6 * max(1, np.abs(np.linalg.inv(g)).max()))
    okpos &= (inertia(g)[1] == 0) == (inertia(C.T @ Q @ C)[1] == 0); n_cases += 1
print(f'{n_cases} random cases: Gram(Q on C/rad, dual basis) = Gram(B on P^perp/P)^-1: {ok}; positivity equivalent: {okpos}')

print()
print('### S3. n = 4, S8 conventions (eta = diag(1,-1,-1,-1)): Maxwell, two-form, and their sum on Lambda^2 + V_1')
eta = np.diag([1.0, -1, -1, -1]); n = 4
def null_k():
    v = rng.normal(size=3); return np.concatenate([[np.linalg.norm(v)], v])     # covector, <k,k> = 0
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def two(M): return np.array([M[i, j] for (i, j) in pairs])                       # antisymmetric matrix -> 6 components
def wedge(a, b): return two(np.outer(a, b) - np.outer(b, a))
# forms on fields (lower indices), S8 signs: Maxwell B = -eta^-1 (positive on transverse), two-form: metric form
B1 = -eta.copy()
B2 = np.array([[eta[i, a] * eta[j, b] - eta[i, b] * eta[j, a] for (a, b) in pairs] for (i, j) in pairs])
print('signature of -eta^-1 on V_1:', inertia(B1), '; of the metric form on Lambda^2:', inertia(B2), '; sum:', inertia(np.block([[B2, np.zeros((6, 4))], [np.zeros((4, 6)), B1]])))
for trial in range(3):
    k = null_k(); kup = eta @ k
    # Maxwell: gauge line k; sources J^mu with k_mu J^mu = 0 (pairing A_mu J^mu)
    P1 = k.reshape(4, 1); C1 = nullspace(P1.T); Q1 = np.linalg.inv(B1)
    M1 = C1.T @ Q1 @ C1
    # two-form: gauge plane k ^ V; sources J^{mu nu} with pairing sum_{i<j} b_ij J^ij; conserved: annihilate k ^ zeta
    P2 = np.array([wedge(k, x) for x in np.eye(4)]).T; r2 = rank(P2); P2b = P2[:, :0]
    u, s, vh = np.linalg.svd(P2); P2b = u[:, :r2]
    C2 = nullspace(P2b.T); Q2 = np.linalg.inv(B2); M2 = C2.T @ Q2 @ C2
    # independent check that C2 is {J : J^{mu nu} k_nu = 0}
    def full(j):
        M = np.zeros((4, 4))
        for c, (a, b) in enumerate(pairs): M[a, b] = j[c]; M[b, a] = -j[c]
        return M
    cons = all(np.allclose(full(C2[:, c]) @ k, 0, atol=1e-9) for c in range(C2.shape[1]))
    radP2 = nullspace(P2b.T @ B2 @ P2b).shape[1]
    # Feynman structure Pi(k) b = k ^ i_k b: rank generic and at null k
    def Pi2(kk):
        cols = []
        for c in range(6):
            b = full(np.eye(6)[c]); ib = (eta @ kk) @ b            # (i_k b)_nu = g^{mu rho} k_rho b_{mu nu}
            cols.append(wedge(kk, ib))
        return np.array(cols).T
    kg = rng.normal(size=4)
    Pg = Pi2(kg); Pn = Pi2(k)
    feyn = np.allclose(Pg @ Pg, (kg @ eta @ kg) * Pg, atol=1e-8) and np.allclose(B2 @ Pg, (B2 @ Pg).T, atol=1e-8)
    print(f'k #{trial}: Maxwell: dim P=1, null: {abs(k@B1@k)<1e-9}; dim C_k={C1.shape[1]}; Q|C_k rank {rank(M1)}, inertia {inertia(M1)}; dim T - 2 dim P = {4-2}')
    print(f'       two-form: dim P={r2}, null: {np.allclose(P2b.T@B2@P2b,0,atol=1e-9)}, dim(P cap P^perp)={radP2}, rank B|P={r2-radP2}; dim C_k={C2.shape[1]} (= conserved sources: {cons});'
          f' Q|C_k rank {rank(M2)}, inertia {inertia(M2)}; dim T - 2 dim P = {6-2*r2}')
    print(f'       two-form Feynman structure k^i_k: Pi^2=<k,k>Pi and B Pi symmetric: {feyn}; generic rank {rank(Pg)}, rank at null k {rank(Pn)};'
          f' rank drop {rank(Pg)-rank(Pn)} = rank(B|P) = excess of the exchange rank over dim T - 2 dim P = {rank(M2)-(6-2*r2)}')
    # the sum
    Bs = np.block([[B2, np.zeros((6, 4))], [np.zeros((4, 6)), B1]])
    Ps = np.block([[P2b, np.zeros((6, 1))], [np.zeros((4, r2)), P1]]); Cs = nullspace(Ps.T); Ms = Cs.T @ np.linalg.inv(Bs) @ Cs
    print(f'       sum on Lambda^2+V_1: signature {inertia(Bs)}, dim P={Ps.shape[1]}, null: {np.allclose(Ps.T@Bs@Ps,0,atol=1e-9)}, Q|C_k rank {rank(Ms)} inertia {inertia(Ms)}, dim T - 2 dim P = {10-2*Ps.shape[1]}')
l = null_k(); k = null_k()
print('norm of k^l in the metric form, against -<k,l>^2:', wedge(k, l) @ B2 @ wedge(k, l), -(k @ eta @ l) ** 2)

print()
print('### S4. Space of metrics, diffeomorphism planes, source-side positivity without the count (n = 4)')
idx = [(i, j) for i in range(4) for j in range(i, 4)]
E = []
for (i, j) in idx:
    M = np.zeros((4, 4)); M[i, j] = M[j, i] = 1.0 if i == j else 1 / np.sqrt(2); E.append(M)
def G(lam): return np.array([[np.trace(eta @ a @ eta @ b) + lam * np.trace(eta @ a) * np.trace(eta @ b) for b in E] for a in E])
k = null_k()
P = np.array([[np.sum((np.outer(k, x) + np.outer(x, k)) * e) for e in E] for x in np.eye(4)]).T
C = nullspace(P.T)
for lam in (-3.0, -1.0, -0.6, -0.5, -0.4, -0.3, -0.2, 0.0):
    Bm = G(lam); M = C.T @ np.linalg.inv(Bm) @ C; radP = nullspace(P.T @ Bm @ P).shape[1]
    print(f'lambda={lam:+.2f}: signature {inertia(Bm)}; P_k=k(.)V null: {np.allclose(P.T@Bm@P,0,atol=1e-9)}, dim(P cap P^perp)={radP};'
          f' Q|C_k rank {rank(M)}, inertia {inertia(M)}')
print('-> with the planes of the diffeomorphisms and signature (6,4), Q|C_k is positive semidefinite for every lambda <= -1/2;')
print('   only the count rank = dim T - 2 dim P = 2 (equivalently nullness) gives lambda = -1/2.')

print()
print('### S5. The ten-dimensional sums available from current value spaces (section 5 count)')
pieces = {'1 (trace of T)': 1, '9 (traceless symmetric T)': 9, '6 (antisymmetric T)': 6, '4 (Lorentz, trace)': 4, '4 (Lorentz, axial)': 4, '16 (Lorentz, mixed)': 16}
names = list(pieces); sols = set()
for r in range(1, len(names) + 1):
    for sub in itertools.combinations(names, r):
        rest = 10 - sum(pieces[s] for s in sub)
        if rest >= 0 and rest % 4 == 0: sols.add((sub, rest // 4))

for sub, m in sorted(sols, key=str): print('   ', ' + '.join(sub), f'+ {m} internal vector current(s)' if m else '')
print('   and, from internal currents alone: none (10 is not a multiple of 4).')
print('   If a conserved two-form current (value space Lambda^2, dimension 6) is admitted as a current in its own right,')
print('   6 + 4 arises with no reference to the antisymmetric part of the translation current.')
