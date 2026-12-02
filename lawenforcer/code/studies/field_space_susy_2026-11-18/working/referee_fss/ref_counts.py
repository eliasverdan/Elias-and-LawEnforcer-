# Referee script 1 for Scoping FSS (18 Nov 2026). Independent recomputation of the invariant counts.
# Run: py -3.11 ref_counts.py > ref_counts_output.txt
# Method (different from fss_check.py):
#   (a) numerical: representations built on FULL tensor powers with projectors, generators on vectors
#       (M_ab)^mu_nu = delta^mu_a eta_{b nu} - delta^mu_b eta_{a nu}; invariant forms = joint kernel;
#       exchange symmetry of the two partner slots resolved on the invariant space.
#   (b) exact: multiplicity of the trivial representation from sl2 x sl2 weight multisets
#       (mult of (0,0) = m(0,0) - m(1,0) - m(0,1) + m(1,1), weights counted in units of j).
import itertools, numpy as np
from collections import Counter
from fractions import Fraction as Fr
np.set_printoptions(linewidth=160, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])

# ---------- generators -------------------------------------------------------------------------------------------
pairs = list(itertools.combinations(range(4), 2))
def vec_gen(a, b):
    M = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            M[mu, nu] = (mu == a) * eta[b, nu] - (mu == b) * eta[a, nu]
    return M
Vg = [vec_gen(a, b) for a, b in pairs]                      # on vectors
assert all(np.allclose(M.T @ eta + eta @ M, 0) for M in Vg)
# closure check: the six matrices span a Lie algebra of dimension 6
def comm(A, B): return A @ B - B @ A
span = np.array([M.flatten() for M in Vg])
for A in Vg:
    for B in Vg:
        c = comm(A, B).flatten()
        assert np.linalg.matrix_rank(np.vstack([span, c])) == 6
# Sym^2 as a subrepresentation of V (x) V via an orthonormal basis of the symmetric subspace
def tens2(M): return np.kron(M, np.eye(4)) + np.kron(np.eye(4), M)
symbasis = []
for i in range(4):
    for j in range(i, 4):
        v = np.zeros((4, 4)); v[i, j] += 1; v[j, i] += 1; symbasis.append(v.flatten() / np.linalg.norm(v))
P = np.array(symbasis)                                       # 10 x 16, rows orthonormal
Sg = [P @ tens2(M) @ P.T for M in Vg]
assert all(np.allclose(tens2(M) @ P.T, P.T @ (P @ tens2(M) @ P.T)) for M in Vg)   # Sym^2 is invariant
# Dirac spinors: gamma matrices for eta = diag(-,+,+,+), {g_a, g_b} = 2 eta_ab
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], dtype=complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
g = [1j * np.kron(sx, s0), np.kron(sy, sx), np.kron(sy, sy), np.kron(sy, sz)]
for a in range(4):
    for b in range(4):
        assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * eta[a, b] * np.eye(4))
# spin generators matching vec_gen: [Sigma_ab, g_c] = g_mu (M_ab)^mu_c
def spin_gen(a, b): return 0.25 * (g[a] @ g[b] - g[b] @ g[a])
Dg = [spin_gen(a, b) for a, b in pairs]
for (a, b), Sg_, M in zip(pairs, Dg, Vg):
    for c in range(4):
        lhs = comm(Sg_, g[c]); rhs = sum(g[mu] * M[mu, c] for mu in range(4))
        assert np.allclose(lhs, rhs) or np.allclose(lhs, -rhs)
sgn = []
for Sg_, M in zip(Dg, Vg):
    c = 1; lhs = comm(Sg_, g[c]); rhs = sum(g[mu] * M[mu, c] for mu in range(4))
    if np.allclose(lhs, 0) and np.allclose(rhs, 0):
        c = 2; lhs = comm(Sg_, g[c]); rhs = sum(g[mu] * M[mu, c] for mu in range(4))
        if np.allclose(lhs, 0): c = 0; lhs = comm(Sg_, g[c]); rhs = sum(g[mu] * M[mu, c] for mu in range(4))
    sgn.append(1 if np.allclose(lhs, rhs) else -1)
Dg = [s * S for s, S in zip(sgn, Dg)]
# homomorphism check: structure constants of Dg equal those of Vg
for i in range(6):
    for j in range(6):
        cv = comm(Vg[i], Vg[j]).flatten(); coef = np.linalg.lstsq(span.T, cv, rcond=None)[0]
        assert np.allclose(comm(Dg[i], Dg[j]), sum(coef[k] * Dg[k] for k in range(6)))
def tp(A, B): return [np.kron(a, np.eye(B[0].shape[0])) + np.kron(np.eye(A[0].shape[0]), b) for a, b in zip(A, B)]
DS = tp(Dg, Sg); DV = tp(Dg, Vg)
def dsum(A, B):
    out = []
    for a, b in zip(A, B):
        n, m = a.shape[0], b.shape[0]; Z = np.zeros((n + m, n + m), dtype=complex); Z[:n, :n] = a; Z[n:, n:] = b; out.append(Z)
    return out

def kernel(H, tol=1e-8):
    # H = sum_g A_g^H A_g (Hermitian, n x n); the joint kernel of the A_g is the kernel of H
    ev, U = np.linalg.eigh(H)
    return U[:, ev < tol * max(1.0, ev[-1])]
def inv_forms(factors):
    """multilinear forms f on R_1 x ... x R_n with sum_pos f(.., X v_pos, ..) = 0 for every generator X"""
    dims = [f[0].shape[0] for f in factors]; N = int(np.prod(dims)); H = np.zeros((N, N), dtype=complex)
    for gi in range(6):
        tot = np.zeros((N, N), dtype=complex)
        for pos in range(len(factors)):
            M = np.eye(1)
            for q, d in enumerate(dims):
                M = np.kron(M, factors[q][gi] if q == pos else np.eye(d))
            tot += M
        H += tot.conj() @ tot.T
    return kernel(H), dims
def split_last_two(K, dims):
    """restrict the exchange of the last two (equal) slots to the invariant space; return (#symmetric, #antisymmetric)"""
    if K.shape[1] == 0: return 0, 0
    d = dims[-1]; pre = int(np.prod(dims[:-2])); N = pre * d * d
    T = K.T.reshape(K.shape[1], pre, d, d).transpose(0, 1, 3, 2).reshape(K.shape[1], N).T
    S = np.linalg.lstsq(K, T, rcond=None)[0]                 # matrix of the swap on the invariant space
    assert np.allclose(K @ S, T, atol=1e-7)
    ev = np.linalg.eigvals(S).real
    return int((ev > 0.5).sum()), int((ev < -0.5).sum())

# ---------- exact weight count ------------------------------------------------------------------------------------
h = Fr(1, 2)
wV = Counter({(a, b): 1 for a in (h, -h) for b in (h, -h)})
wD = Counter({(h, 0): 1, (-h, 0): 1, (0, h): 1, (0, -h): 1})
def wprod(A, B):
    C = Counter()
    for (a, m) in A.items():
        for (b, n) in B.items(): C[(a[0] + b[0], a[1] + b[1])] += m * n
    return C
def wsym2(A):
    C = Counter(); items = list(A.elements())
    for i in range(len(items)):
        for j in range(i, len(items)): C[(items[i][0] + items[j][0], items[i][1] + items[j][1])] += 1
    return C
wS = wsym2(wV)
def wsum(A, B): C = Counter(A); C.update(B); return C
def ntriv(*ws):
    W = ws[0]
    for w in ws[1:]: W = wprod(W, w)
    return W[(0, 0)] - W[(1, 0)] - W[(0, 1)] + W[(1, 1)]
def content(W):
    W = Counter(W); out = []
    while sum(W.values()) > 0:
        top = max((k for k, v in W.items() if v > 0), key=lambda k: (k[0] + k[1], k[0]))
        m = W[top]; out.append((m, top))
        a = -top[0]
        while a <= top[0]:
            b = -top[1]
            while b <= top[1]:
                W[(a, b)] -= m; b += 1
            a += 1
    return ', '.join(f"{m} x ({j1},{j2})" for m, (j1, j2) in out)
print('Lorentz content (j1,j2):  V_1 =', content(wV), ';  Sym^2 V_1 =', content(wS), ';  Dirac D = M (x) C =', content(wD))

print()
print('A. The four counts of the note (numerical kernel | exact weight count)')
K, d = inv_forms([Vg, Sg, Sg]);          print('  V_1 x Sym^2 x Sym^2            :', K.shape[1], '|', ntriv(wV, wS, wS))
K, d = inv_forms([Vg, Vg, Sg, Sg]);      s, a = split_last_two(K, d)
print('  V_1 x V_1 x Sym^2 x Sym^2      :', K.shape[1], '|', ntriv(wV, wV, wS, wS), '  of which symmetric / antisymmetric under exchange of the two Sym^2 slots:', s, '/', a)
# symmetric in the two k slots (a genuine second-order operator k_rho k_sigma): use Sym^2 for k k
K2, d2 = inv_forms([Sg, Sg, Sg]);        print('  Sym^2(k k) x Sym^2 x Sym^2     :', K2.shape[1], '|', ntriv(wS, wS, wS), '  (second-order operators proper; the other', K.shape[1] - K2.shape[1], 'are antisymmetric in k k and vanish on d_rho d_sigma)')
K, d = inv_forms([Sg, Sg]);              s, a = split_last_two(K, d); print('  Sym^2 x Sym^2                  :', K.shape[1], '|', ntriv(wS, wS), '  sym/antisym', s, '/', a)
K, d = inv_forms([Vg, Vg, Vg]);          print('  control V_1^3                  :', K.shape[1], '|', ntriv(wV, wV, wV))
K, d = inv_forms([Vg, Vg, Vg, Vg]);      print('  control V_1^4                  :', K.shape[1], '|', ntriv(wV, wV, wV, wV))
print('  odd total rank, exact: V_1^n (n = 1,3,5,7) ->', [ntriv(*([wV] * n)) for n in (1, 3, 5, 7)], ' ; V_1 x T x T for T = V_1^{(x)2}, V_1^{(x)3}:',
      ntriv(wV, wprod(wV, wV), wprod(wV, wV)), ntriv(wV, wprod(wV, wprod(wV, wV)), wprod(wV, wprod(wV, wV))),
      ' (both zero: total ranks 5 and 7 are odd; a first-order form needs partners of OPPOSITE rank parity, see B)')

print()
print('B. First-order forms k (x) psi (x) psi on V_1 x R x R  (numerical | exact; symmetric / antisymmetric under psi <-> psi)')
print('   For ONE real Grassmann field the term psi^A K^mu_AB d_mu psi^B survives integration by parts only for K SYMMETRIC in AB;')
print('   for one real commuting field only for K antisymmetric; a pair (psibar, psi) may use any K.')
cases = [('Sym^2 (the note)', Sg, wS), ('V_1', Vg, wV), ('D (spinor)', Dg, wD), ('D (x) V_1 (vector-spinor)', DV, wprod(wD, wV)),
         ('D (x) Sym^2 (tensor-spinor)', DS, wprod(wD, wS)), ('Sym^2 (+) V_1 (tensor with a vector partner)', dsum(Sg, Vg), wsum(wS, wV))]
for name, R, w in cases:
    K, d = inv_forms([Vg, R, R]); s, a = split_last_two(K, d)
    print(f'   R = {name:45s}: {K.shape[1]:3d} | {ntriv(wV, w, w):3d}   sym {s}, antisym {a}')
K, d = inv_forms([Vg, Sg, Vg]); print('   mixed slot V_1 x Sym^2 x V_1 (chi^nu d^mu psi_{mu nu}, chi^mu d_mu psi^nu_nu):', K.shape[1], '|', ntriv(wV, wS, wV))

print()
print('C. The time component K^0 of a Lorentz-invariant first-order form, restricted to Sym^2 x Sym^2, vanishes identically')
print('   (A gives 0 forms on V_1 x Sym^2 x Sym^2). With an observer u: rotation-invariant bilinear forms on Sym^2(R^{1,3}):')
rot = [i for i, (a, b) in enumerate(pairs) if a > 0]
def inv_forms_sub(factors, sub):
    dims = [f[0].shape[0] for f in factors]; N = int(np.prod(dims)); H = np.zeros((N, N), dtype=complex)
    for gi in sub:
        tot = np.zeros((N, N), dtype=complex)
        for pos in range(len(factors)):
            M = np.eye(1)
            for q, dd in enumerate(dims): M = np.kron(M, factors[q][gi] if q == pos else np.eye(dd))
            tot += M
        H += tot.conj() @ tot.T
    return kernel(H), dims
K, d = inv_forms_sub([Sg, Sg], rot); s, a = split_last_two(K, d)
print('   so(3)-invariant forms on Sym^2 x Sym^2:', K.shape[1], ' symmetric', s, ' antisymmetric', a, ' (G_{-1/2} is one point of a', s, '-parameter family of observer kinetic forms)')

print()
print('D. Signatures')
def sig(M):
    ev = np.linalg.eigvalsh(M); return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), int((abs(ev) <= 1e-9).sum()))
def dewitt(metric, lam, n):
    idx = [(i, j) for i in range(n) for j in range(i, n)]; B = []
    for (i, j) in idx:
        M = np.zeros((n, n)); M[i, j] = 1; M[j, i] = 1; B.append(M)
    gi = np.linalg.inv(metric)
    return np.array([[np.trace(gi @ a @ gi @ b) + lam * np.trace(gi @ a) * np.trace(gi @ b) for b in B] for a in B]), idx
for lam in (-1.0, -0.5, -1 / 3 - 1e-6, -1 / 3, -1 / 3 + 1e-6, 0.0):
    G3, _ = dewitt(np.eye(3), lam, 3); print(f'   Sym^2(R^3), lambda = {lam:+.6f}: (pos, neg, zero) =', sig(G3))
G, idx = dewitt(eta, -0.5, 4)
print('   Sym^2(R^{1,3}), lambda = -1/2:', sig(G), ';  lambda = -1:', sig(dewitt(eta, -1.0, 4)[0]), ';  lambda = -1/4:', sig(dewitt(eta, -0.25, 4)[0]), ';  lambda = 0:', sig(dewitt(eta, 0.0, 4)[0]))
sp = [k for k, (i, j) in enumerate(idx) if i > 0]; sh = [k for k, (i, j) in enumerate(idx) if i == 0 and j > 0]; la = [0]
print('   observer blocks of G_{-1/2}: spatial', sig(G[np.ix_(sp, sp)]), ' shift', sig(G[np.ix_(sh, sh)]), ' lapse', sig(G[np.ix_(la, la)]),
      ' lapse-spatial coupling nonzero:', not np.allclose(G[np.ix_(la, sp)], 0), ' shift decoupled:', np.allclose(G[np.ix_(sh, sp + la)], 0))
# invariant description of the split: positive part = 5 traceless spatial + one lapse-like combination; negative = 3 shifts + one
lt = la + sp; ev, U = np.linalg.eigh(G[np.ix_(lt, lt)])
print('   on (lapse + spatial) the form has signature', sig(G[np.ix_(lt, lt)]), '; the single negative direction there (components h00,h11,h12,h13,h22,h23,h33):', np.round(U[:, 0] / np.abs(U[:, 0]).max(), 3))
# ADM kinetic form: the quadratic form of the Einstein-Hilbert Lagrangian in the velocities of all ten components (flat background, linearised):
# K_ij K^ij - K^2 with K_ij = (1/2)(dot h_ij - d_i N_j - d_j N_i): velocities of h_00, h_0i do not appear.
Kform = np.zeros((10, 10)); G3m, idx3 = dewitt(np.eye(3), -1.0, 3)
for a_, (i, j) in enumerate(idx3):
    for b_, (k, l) in enumerate(idx3):
        Kform[idx.index((i + 1, j + 1)), idx.index((k + 1, l + 1))] = G3m[a_, b_]
print('   velocity form of the ADM/Einstein-Hilbert Lagrangian on the ten:', sig(Kform), ' (rank 6: four primary constraints)')
print('   velocity form of the de Donder (Feynman) gauge-fixed Lagrangian on the ten: (1/4) x G_{-1/2}, signature', sig(0.25 * G), ' (all ten have momenta)')
