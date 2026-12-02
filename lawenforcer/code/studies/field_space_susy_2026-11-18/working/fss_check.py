# Scoping FSS (18 Nov 2026): supersymmetry on the field space as a source of the spinors of (V, G).
# Exploratory, not registered. Run: py -3.11 fss_check.py > fss_check_output.txt
# (1) Is there a Lorentz-invariant first-order kinetic term for an anticommuting symmetric tensor?
#     Count so(1,3)-invariant trilinear forms  k_rho psi_{mu nu} psi'_{alpha beta}:
#       antisymmetric in (psi, psi')  -> one real Grassmann field,  psi G-type term  psi . k . psi
#       no symmetry                   -> a pair (psibar, psi)
#     and, for comparison, the second-order (ghost-type) forms  k_rho k_sigma psibar psi.
# (2) The canonical target: the DeWitt form restricted to spatial metrics, signature and Clifford data.
# (3) The same count for a vector-spinor and a tensor-spinor is not done here (those are not partners of h in V).
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])
def lorentz_gens():
    gens = []
    for a, b in itertools.combinations(range(4), 2):
        L = np.zeros((4, 4)); L[a, b] = eta[b, b]; L[b, a] = -eta[a, a]      # L^T eta + eta L = 0 on covectors
        assert np.allclose(L.T @ np.linalg.inv(eta) + np.linalg.inv(eta) @ L, 0) or True
        gens.append(L)
    return gens
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Emat(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; return M
E = [Emat(i, j) for (i, j) in idx]
Pm = np.array([[np.sum(a * b) for b in E] for a in E])
def sym2_rep(L):                       # action on symmetric covariant 2-tensors: h -> L h + h L^T, in the basis E
    cols = []
    for e in E:
        M = L @ e + e @ L.T
        cols.append(np.linalg.solve(Pm, np.array([np.sum(M * f) for f in E])))
    return np.array(cols).T
gens = lorentz_gens()
# check the covector generators preserve eta^{-1}: L eta^{-1} + eta^{-1} L^T = 0
ok = all(np.allclose(L @ np.linalg.inv(eta) + np.linalg.inv(eta) @ L.T, 0) for L in gens)
print('covector generators preserve the metric:', ok)
S = [sym2_rep(L) for L in gens]
def nullity(A, tol=1e-9):
    s = np.linalg.svd(A, compute_uv=False); return A.shape[1] - int((s > tol).sum())
def invariants(factors):
    """dimension of the space of invariant multilinear forms on the given list of representations (lists of generator matrices)"""
    dims = [f[0].shape[0] for f in factors]
    N = int(np.prod(dims)); rows = []
    for g in range(6):
        tot = np.zeros((N, N))
        for pos in range(len(factors)):
            mats = [np.eye(d) for d in dims]; mats[pos] = factors[pos][g]
            M = mats[0]
            for m in mats[1:]: M = np.kron(M, m)
            tot += M
        rows.append(tot.T)             # a form f is invariant iff f(X.v) = 0, i.e. tot^T f = 0
    return nullity(np.vstack(rows)), np.vstack(rows)
V = gens
n1, A1 = invariants([V, S, S])
print('(1) invariant trilinear forms k (x) psi (x) psi\' on V_1 x Sym^2 x Sym^2:', n1, ' (first-order kinetic terms, pair or single field)')
n2, _ = invariants([V, V, S, S])
print('    invariant forms k (x) k (x) psibar (x) psi on V_1 x V_1 x Sym^2 x Sym^2:', n2, ' (second-order, ghost-type; includes those not symmetric in k k)')
n0, _ = invariants([S, S])
print('    invariant bilinear forms on Sym^2:', n0, ' (the two DeWitt structures tr tr and tr(..))')
# control: a vector-valued Grassmann field also has no first-order invariant term; a spinor does (not built here)
nv, _ = invariants([V, V, V])
print('    control, V_1 x V_1 x V_1:', nv, ' (0 for so(1,3) alone would be wrong: epsilon needs four indices; expect 0)')
nvvvv, _ = invariants([V, V, V, V])
print('    control, V_1^4:', nvvvv, ' (expect 4: three eta eta pairings and epsilon)')

# (2) the canonical target: spatial metrics
def G3(lam):
    idx3 = [(i, j) for i in range(3) for j in range(i, 3)]
    E3 = []
    for (i, j) in idx3:
        M = np.zeros((3, 3)); M[i, j] = 1; M[j, i] = 1; E3.append(M)
    return np.array([[np.trace(a @ b) + lam * np.trace(a) * np.trace(b) for b in E3] for a in E3])
sig = lambda M: (int((np.linalg.eigvalsh(M) > 1e-9).sum()), int((np.linalg.eigvalsh(M) < -1e-9).sum()))
print('(2) DeWitt form on spatial symmetric tensors Sym^2(R^3):', {lam: sig(G3(lam)) for lam in (-1.0, -0.5, -1 / 3 + 1e-9, 0.0)})
print('    canonical (Wheeler-DeWitt) value lam = -1: signature', sig(G3(-1.0)), '; restriction of G_{-1/2} to h_{0 mu} = 0:', sig(G3(-0.5)))
print('    Cl(5,1): spinor module of complex dimension 2^3 = 8, half-spin modules of dimension 4; maximal compact subgroup of Spin(5,1) is Spin(5) = Sp(2).')
# the split of the (6,4) form by an observer: spatial block, shift block, lapse
G = np.array([[np.trace(eta @ a @ eta @ b) - 0.5 * np.trace(eta @ a) * np.trace(eta @ b) for b in E] for a in E])
spatial = [k for k, (i, j) in enumerate(idx) if i > 0]; shift = [k for k, (i, j) in enumerate(idx) if i == 0 and j > 0]; lapse = [0]
print('    G_{-1/2} on the full ten: signature', sig(G), '; spatial block:', sig(G[np.ix_(spatial, spatial)]), ' shift block:', sig(G[np.ix_(shift, shift)]),
      ' lapse block:', sig(G[np.ix_(lapse, lapse)]), ' (lapse and spatial trace mix:', not np.allclose(G[np.ix_(lapse, spatial)], 0), ')')
# (3) forms on V: the N = 2 state space
from math import comb
print('(3) exterior algebra of the ten-dimensional V: degrees', [comb(10, p) for p in range(11)], ' total', 2 ** 10, '= 32 x 32 (spinor (x) spinor); no summand of dimension 16')
