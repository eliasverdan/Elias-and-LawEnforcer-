# Referee check: real cohomology of Gr_2(R^6) = SO(6)/S(O(2)xO(4)) and of its oriented double cover, DERIVED
# (not quoted) from Cartan's theorem: for a compact symmetric space G/H, H^k(G/H; R) = (Lambda^k m*)^H, m = g/h.
# Here m = R^2 (x) R^4 (dimension 8), H_0 = SO(2) x SO(4), and S(O(2)xO(4)) adds one component, represented by
# g = (diag(1,-1), diag(1,1,1,-1)).  Also: ring structure (is p^2 != 0 ?), signature, twisted classes.
import itertools, numpy as np
n = 8                                   # basis of m: e_{a,i}, a in 0..1, i in 0..3, index 4*a+i
def gen_so2():
    M = np.zeros((n, n))
    for i in range(4):
        M[4 * 1 + i, 4 * 0 + i] = 1; M[4 * 0 + i, 4 * 1 + i] = -1
    return M
def gen_so4(i, j):
    M = np.zeros((n, n))
    for a in range(2):
        M[4 * a + j, 4 * a + i] = 1; M[4 * a + i, 4 * a + j] = -1
    return M
gens = [gen_so2()] + [gen_so4(i, j) for i in range(4) for j in range(i + 1, 4)]
gdiag = np.array([sa * si for sa in (1, -1) for si in (1, 1, 1, -1)])       # the disconnected element on m
def basis(k): return list(itertools.combinations(range(n), k))
def deriv(M, k):                         # derivation induced by M on Lambda^k
    B = basis(k); pos = {S: t for t, S in enumerate(B)}; D = np.zeros((len(B), len(B)))
    for t, S in enumerate(B):
        for p, i in enumerate(S):
            for j in range(n):
                if M[j, i] == 0: continue
                T = list(S); T[p] = j
                if len(set(T)) < k: continue
                # sort with sign
                perm = sorted(range(k), key=lambda r: T[r]); sgn = 1
                for x in range(k):
                    for y in range(x + 1, k):
                        if perm[x] > perm[y]: sgn = -sgn
                D[pos[tuple(sorted(T))], t] += sgn * M[j, i]
    return D
def null(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M); r = int((s > tol).sum()); return vh[r:].T
def wedge(u, ku, v, kv):
    Bu, Bv, Bw = basis(ku), basis(kv), basis(ku + kv); pos = {S: t for t, S in enumerate(Bw)}; w = np.zeros(len(Bw))
    for a, S in enumerate(Bu):
        if abs(u[a]) < 1e-14: continue
        for b, T in enumerate(Bv):
            if abs(v[b]) < 1e-14 or set(S) & set(T): continue
            L = list(S) + list(T); sgn = 1
            for x in range(len(L)):
                for y in range(x + 1, len(L)):
                    if L[x] > L[y]: sgn = -sgn
            w[pos[tuple(sorted(L))]] += sgn * u[a] * v[b]
    return w
print('Invariant forms on m = R^2 (x) R^4 (Cartan: these ARE the real cohomology of the symmetric space)')
inv_plus = {}; inv_minus = {}
for k in range(n + 1):
    B = basis(k); M = np.vstack([deriv(g, k) for g in gens]) if k > 0 else np.zeros((1, 1))
    N0 = null(M) if k > 0 else np.eye(1)                    # H_0-invariants: oriented Grassmannian
    sg = np.array([np.prod(gdiag[list(S)]) for S in B]) if k > 0 else np.array([1.0])
    A = N0.T @ (sg[:, None] * N0)                           # the component element acting on the invariants
    ev = np.linalg.eigvalsh((A + A.T) / 2) if N0.shape[1] else np.array([])
    w, U = (np.linalg.eigh((A + A.T) / 2) if N0.shape[1] else (np.array([]), np.zeros((0, 0))))
    inv_plus[k] = N0 @ U[:, w > 0.5] if N0.shape[1] else np.zeros((len(B), 0))
    inv_minus[k] = N0 @ U[:, w < -0.5] if N0.shape[1] else np.zeros((len(B), 0))
    print(f'  degree {k}: oriented Grassmannian b_k = {N0.shape[1]};  Gr_2(R^6) b_k = {inv_plus[k].shape[1]};  twisted (anti-invariant) = {inv_minus[k].shape[1]}')
bo = [inv_plus[k].shape[1] + inv_minus[k].shape[1] for k in range(n + 1)]
bu = [inv_plus[k].shape[1] for k in range(n + 1)]; bt = [inv_minus[k].shape[1] for k in range(n + 1)]
print('  oriented: Betti', bo, 'Euler', sum((-1) ** k * b for k, b in enumerate(bo)))
print('  Gr_2(R^6): Betti', bu, 'Euler', sum((-1) ** k * b for k, b in enumerate(bu)), ' total', sum(bu))
print('  twisted by the orientation character of the tautological plane: Betti', bt, 'Euler', sum((-1) ** k * b for k, b in enumerate(bt)))
p = inv_plus[4][:, 0]; pp = wedge(p, 4, p, 4); top = inv_plus[8][:, 0]
print('  ring: p in degree 4; p^2 = c * top class with c =', float(pp @ top), ' (nonzero => H^* = R[p]/(p^3))')
print('  orientable (top form invariant under the extra component):', inv_plus[8].shape[1] == 1)
print('  signature of the 8-manifold = sign of the form on H^4 (one-dimensional, p.p != 0): +-1, magnitude 1')
# the group acts on the tangent space m; the three torus-fixed points are the coordinate planes {12},{34},{56}
print('  torus-fixed points of Gr_2(R^6): coordinate planes e1^e2, e3^e4, e5^e6: 3 = rank of so(6) = 6/2')
print('Euler numbers chi(Gr_2(R^(d(d+1)/2))) = floor(d(d+1)/4) versus d (spatial dimension d):')
for d in range(2, 8):
    N = d * (d + 1) // 2
    print(f'   d = {d}: positive part of the DeWitt form has dimension {N}; chi(Gr_2(R^{N})) = {N // 2}; equals d: {N // 2 == d}')
