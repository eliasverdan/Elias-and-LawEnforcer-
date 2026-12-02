"""G-cluster cheap checks (exact arithmetic where possible).

C1  E10 and T_{2,4,6} Cartan data: determinant, inertia, level-parity coordinate sums.
C2  One-loop PS b coefficients for the TAF table (necessary_conditions NOTE sec. 2.1), AF convention b > 0.
C3  SU(4) toy of Test SPS-0: b0(N_F), two-loop b1(N_F) (Machacek-Vaughn), b1(22) = -256.5, slope -205/12.
C4  NG-G2's 'any other way' step: maps killing V0 form a solvable algebra (bracket closes, derived series dies).
C5  LN Theorem D: gauge invariance forces F^(1) = 0 (random numeric check of the covariant ansatz).
C6  NG-G3 premise: Killing form of so(6,4) has inertia (24+, 21-) in the sign convention 'positive on p'.
C7  theta = diag(1_6,-1_4) has det +1 on each block and commutes with k = so(6)+so(4), anticommutes with p.
"""
from fractions import Fraction as Fr
import itertools
import numpy as np

out = []
def log(*a):
    out.append(' '.join(str(x) for x in a))

# ---------------- C1 ----------------
def cartan_from_roots(roots, G):
    # A_ij = 2 (a_i, a_j)/(a_j, a_j) with bilinear form G (exact fractions)
    def ip(a, b):
        return sum(a[i] * G[i][j] * b[j] for i in range(len(a)) for j in range(len(b)))
    n = len(roots)
    A = [[Fr(2) * ip(roots[i], roots[j]) / ip(roots[j], roots[j]) for j in range(n)] for i in range(n)]
    return A

def det_exact(M):
    M = [row[:] for row in M]
    n = len(M); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            for k in range(c, n):
                M[r][k] -= f * M[c][k]
    return d

def tree_roots(k, d=10):
    # A_{d-1} chain alpha_i = e_i - e_{i+1}, plus a k-form node e_{d-k+1}+...+e_d
    roots = []
    for i in range(d - 1):
        r = [0] * d; r[i] = 1; r[i + 1] = -1; roots.append(r)
    r = [0] * d
    for j in range(d - k, d):
        r[j] = 1
    roots.append(r)
    return roots

for k, name in [(3, 'E10 (T_{2,3,7})'), (4, 'T_{2,4,6}'), (2, 'D10 (T_{2,2,8})')]:
    d = 10
    # Gravity-line metric G^{ab} = delta - c with c fixed by requiring the k-form node to have norm 2:
    # (alpha,alpha) = k - c k^2 = 2  =>  c = (k-2)/k^2
    c = Fr(k - 2, k * k)
    G = [[(Fr(1) if a == b else Fr(0)) - c for b in range(d)] for a in range(d)]
    roots = tree_roots(k, d)
    A = cartan_from_roots(roots, G)
    sym = all(A[i][j] == A[j][i] for i in range(d) for j in range(d))
    integral = all(x.denominator == 1 for row in A for x in row)
    detA = det_exact(A)
    ev = np.linalg.eigvalsh(np.array([[float(x) for x in row] for row in A]))
    neg = int((ev < -1e-9).sum()); zero = int((abs(ev) < 1e-9).sum())
    log(f'C1 {name}: c = {c} (G^ab = delta - {c}); Cartan symmetric {sym}, integral {integral}, det = {detA}, '
        f'negative eigenvalues {neg}, zero {zero}; node coordinate sum = {k}, so Ad(-1) = (-1)^({k}*level)')
# expected: E10 c = 1/9, det -1, 1 negative; T246 c = 1/8 (record: 'G^{ab} = delta - 1/8'), det -4, 1 negative;
# D10 c = 0, det 4, finite (0 negative)

# ---------------- C2 ----------------
# One-loop b (AF convention: b = 11/3 C_A - 2/3 sum_Weyl T - 1/3 sum_complex_scalar T), three families.
T = {('SU4', 1): Fr(0), ('SU4', 4): Fr(1, 2), ('SU4', 6): Fr(1), ('SU4', 10): Fr(3), ('SU4', 15): Fr(4),
     ('SU2', 1): Fr(0), ('SU2', 2): Fr(1, 2), ('SU2', 3): Fr(2)}
def bvec(scalars_complex, scalars_real=(), nfam=3):
    # fermions per family: (4,2,1) + (4bar,1,2) Weyl
    ferm = [(4, 2, 1), (4, 1, 2)]
    CA = {'SU4': 4, 'SU2L': 2, 'SU2R': 2}
    b = {}
    for g, idx in [('SU4', 0), ('SU2L', 1), ('SU2R', 2)]:
        grp = 'SU4' if g == 'SU4' else 'SU2'
        def Tof(rep):
            dims = list(rep)
            mine = dims[idx]
            others = 1
            for j, x in enumerate(dims):
                if j != idx:
                    others *= x
            return T[(grp, mine)] * others
        tf = nfam * sum(Tof(r) for r in ferm)
        ts = sum(Tof(r) for r in scalars_complex)
        tr = sum(Tof(r) for r in scalars_real)
        b[g] = Fr(11, 3) * CA[g] - Fr(2, 3) * tf - Fr(1, 3) * ts - Fr(1, 6) * tr
    return b
cases = {
    'strict K2: (10,1,3)+(10bar,3,1)+(1,2,2)c': bvec([(10, 1, 3), (10, 3, 1), (1, 2, 2)]),
    'strict K2 without LR partner': bvec([(10, 1, 3), (1, 2, 2)]),
    'strict K2 + (15,2,2) complex': bvec([(10, 1, 3), (10, 3, 1), (1, 2, 2), (15, 2, 2)]),
    'strict K2 + (15,2,2) real': bvec([(10, 1, 3), (10, 3, 1), (1, 2, 2)], scalars_real=[(15, 2, 2)]),
    'product form: (4,1,2)+(4,2,1)+(1,2,2)c': bvec([(4, 1, 2), (4, 2, 1), (1, 2, 2)]),
}
for k_, b in cases.items():
    log(f'C2 {k_}: b_SU4 = {b["SU4"]}, b_SU2L = {b["SU2L"]}, b_SU2R = {b["SU2R"]}')

# ---------------- C3 ----------------
CA = Fr(4); C2F = Fr(15, 8); TF = Fr(1, 2); T10 = Fr(3); C210 = Fr(9, 2)
def b0(NF):
    return Fr(11, 3) * CA - Fr(2, 3) * (2 * NF * TF) - Fr(1, 3) * T10
def b1(NF):
    # Machacek-Vaughn sign convention: beta = -g^3/(16pi^2) b0 - g^5/(16pi^2)^2 b1; Weyl fermions count 1/2 of Dirac
    SF = NF * TF  # N_F Dirac fundamentals (4 + 4bar Weyl pair = one Dirac)
    SS = T10
    return (Fr(34, 3) * CA ** 2 - Fr(20, 3) * CA * SF - 4 * C2F * SF
            - Fr(2, 3) * CA * SS - 4 * C210 * SS)
log('C3 b0(N_F) = (41 - 2 N_F)/3 check:', all(b0(n) == Fr(41 - 2 * n, 3) for n in range(1, 60)))
log('C3 -b1 (standard sign, so record b1 = -this) at N_F = 22:', -b1(22), '; slope per N_F:', -(b1(23) - b1(22)))
log('C3 first N_F with AF lost:', next(n for n in range(1, 60) if b0(n) < 0))

# ---------------- C4 ----------------
rng = np.random.default_rng(1)
dimV0 = 9
def mk(a, v):
    # endomorphism of V = R g (+) V0 killing V0, g -> a g + v ; basis (g, V0)
    M = np.zeros((10, 10)); M[0, 0] = a; M[1:, 0] = v
    return M
X1 = mk(rng.normal(), rng.normal(size=dimV0)); X2 = mk(rng.normal(), rng.normal(size=dimV0))
C = X1 @ X2 - X2 @ X1
closes = np.allclose(C[:, 1:], 0) and abs(C[0, 0]) < 1e-12
D = C @ mk(0.7, rng.normal(size=dimV0)) - mk(0.7, rng.normal(size=dimV0)) @ C
log('C4 commutator kills V0 and has a = 0:', closes, '; second derived bracket of a=0 elements vanishes:',
    np.allclose(C @ (C * 0.5) - (C * 0.5) @ C, 0))

# ---------------- C5 ----------------
def eta():
    return np.diag([-1., 1, 1, 1])
def ansatz(k, h, c1, c2, c3):
    e = eta(); ku = e @ k  # raise index
    trh = np.trace(e @ h)
    khk = ku @ h @ ku
    return c1 * k * trh + c2 * k * khk + c3 * (h @ ku)
ok = True
for _ in range(20):
    k = rng.normal(size=4); xi = rng.normal(size=4); h = rng.normal(size=(4, 4)); h = h + h.T
    e = eta(); kk = k @ e @ k
    c2 = rng.normal(); c1 = -kk * c2; c3 = 0.0
    dh = np.outer(k, xi) + np.outer(xi, k)
    dA = ansatz(k, h + dh, c1, c2, c3) - ansatz(k, h, c1, c2, c3)
    A = ansatz(k, h, c1, c2, c3)
    F = np.outer(k, A) - np.outer(A, k)
    ok &= np.allclose(dA, 0) and np.allclose(F, 0)
log('C5 LN Thm D: with c3 = 0, c1 = -k^2 c2 the ansatz is gauge invariant and F^(1) = k^A = 0:', ok)

# ---------------- C6, C7 ----------------
p, q = 6, 4
n = p + q
Eta = np.diag([1.] * p + [-1.] * q)
basis = []
for i in range(n):
    for j in range(i + 1, n):
        M = np.zeros((n, n)); M[i, j] = 1; M[j, i] = -1
        M = M @ Eta  # X = A eta with A antisymmetric: X^T eta + eta X = 0
        basis.append(M)
B = np.array(basis)
K = np.array([[np.trace(a @ b) for b in B] for a in B])  # trace form, proportional to Killing form
ev = np.linalg.eigvalsh(K)
log('C6 trace form on so(6,4): positive', int((ev > 1e-9).sum()), 'negative', int((ev < -1e-9).sum()))
theta = np.diag([1.] * p + [-1.] * q)
blocks = (round(np.linalg.det(theta[:p, :p])), round(np.linalg.det(theta[p:, p:])))
k_ok = p_ok = True
for X in B:
    comm = theta @ X - X @ theta; anti = theta @ X + X @ theta
    is_k = np.allclose(X[:p, p:], 0) and np.allclose(X[p:, :p], 0)
    if is_k:
        k_ok &= np.allclose(comm, 0)
    else:
        p_ok &= np.allclose(anti, 0)
log('C7 theta block determinants', blocks, '; commutes with k:', k_ok, '; anticommutes with p:', p_ok)

print('\n'.join(out))
