# Referee check (independent): stabiliser in k = su(4)+su(2)_L+su(2)_R ~ so(6)+so(4) of a maximal
# isotropic 4-plane L = span(e_i + f_i) in R^{6,4}; fixed lines of its image on C^8 = C^4 (x) C^2_R;
# Schmidt weights of the fixed line. Also rows {1},{2},{3} dims and fixed-line counts.
import numpy as np, itertools
from scipy.linalg import null_space

def herm_basis(n):
    B = []
    for i in range(n):
        for j in range(i+1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 1; B.append(M/2)
            M = np.zeros((n, n), complex); M[i, j] = -1j; M[j, i] = 1j; B.append(M/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        B.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return B
su4 = [1j*t for t in herm_basis(4)]      # anti-Hermitian
su2 = [1j*t for t in herm_basis(2)]

# so(6) from Lambda^2 C^4 with real structure omega -> *conj(omega)
pairs = list(itertools.combinations(range(4), 2))
def eps4(i, j, k, l):
    p = [i, j, k, l]
    if len(set(p)) < 4: return 0
    s = 1
    for a in range(4):
        for b in range(a+1, 4):
            if p[a] > p[b]: s = -s
    return s
def wedge_rep(X):
    M = np.zeros((6, 6), complex)
    for col, (i, j) in enumerate(pairs):
        w = np.zeros((4, 4), complex); w[i, j], w[j, i] = 1, -1
        Y = X @ w + w @ X.T
        for row, (k, l) in enumerate(pairs): M[row, col] = Y[k, l]
    return M
def star_conj(vec):
    w = np.zeros((4, 4), complex)
    for n, (i, j) in enumerate(pairs): w[i, j], w[j, i] = vec[n], -vec[n]
    out = np.zeros(6, complex)
    for n, (i, j) in enumerate(pairs):
        out[n] = 0.5*sum(eps4(i, j, k, l)*np.conj(w[k, l]) for k in range(4) for l in range(4))
    return out
# real subspace: vectors with star_conj(v) = v
cands = []
for n in range(6):
    for ph in (1, 1j):
        e = np.zeros(6, complex); e[n] = ph; cands.append(e + star_conj(e))
Rb = []
for v in cands:
    for u in Rb: v = v - np.vdot(u, v)*u
    if np.linalg.norm(v) > 1e-9: Rb.append(v/np.linalg.norm(v))
Rb = np.array(Rb).T  # 6x6 complex, columns real basis
so6 = [np.linalg.solve(Rb, wedge_rep(X) @ Rb) for X in su4]
assert all(np.allclose(A.imag, 0) and np.allclose(A.real, -A.real.T) for A in so6)
so6 = [A.real for A in so6]
# so(4) on R^4 = quaternions: left by su2_L, right by su2_R; use C^2 x C^2 with real structure eps(x)eps conj
eps = np.array([[0, 1], [-1, 0]])
def sc2(v):
    m = v.reshape(2, 2); return (eps @ np.conj(m) @ eps.T).reshape(4)
cands = []
for n in range(4):
    for ph in (1, 1j):
        e = np.zeros(4, complex); e[n] = ph; cands.append(e + sc2(e))
Qb = []
for v in cands:
    for u in Qb: v = v - np.vdot(u, v)*u
    if np.linalg.norm(v) > 1e-9: Qb.append(v/np.linalg.norm(v))
Qb = np.array(Qb).T
so4L = [np.linalg.solve(Qb, np.kron(X, np.eye(2)) @ Qb) for X in su2]
so4R = [np.linalg.solve(Qb, np.kron(np.eye(2), X) @ Qb) for X in su2]
assert all(np.allclose(A.imag, 0) for A in so4L + so4R)
so4L = [A.real for A in so4L]; so4R = [A.real for A in so4R]

# generators of k: 21; real 10x10 image and C^8 image (su(2)_L acts trivially on C^8)
gens10, gens8 = [], []
for A, X in zip(so6, su4):
    G = np.zeros((10, 10)); G[:6, :6] = A; gens10.append(G); gens8.append(np.kron(X, np.eye(2)))
for B in so4L:
    G = np.zeros((10, 10)); G[6:, 6:] = B; gens10.append(G); gens8.append(np.zeros((8, 8)))
for B, X in zip(so4R, su2):
    G = np.zeros((10, 10)); G[6:, 6:] = B; gens10.append(G); gens8.append(np.kron(np.eye(4), X))

out = []
def P(*s):
    line = " ".join(str(x) for x in s); print(line); out.append(line)

def stab(Lbasis):
    # coefficients c with (sum c_a G_a) L subset L
    Q = null_space(Lbasis.T)            # complement (Euclidean) -- L subset iff Q^T G L = 0
    rows = np.array([ (Q.T @ G @ Lbasis).ravel() for G in gens10 ]).T
    return null_space(rows)

def fixed_lines(C):
    # joint eigenlines: annihilated by the derived algebra, eigenvectors of the abelian rest
    Xs = [sum(c[a]*gens8[a] for a in range(21)) for c in C.T]
    D = [X@Y - Y@X for X in Xs for Y in Xs]
    if D:
        W = null_space(np.vstack(D), rcond=1e-9)
    else:
        W = np.eye(8)
    if W.shape[1] == 0: return []
    rng = np.random.default_rng(1)
    Yr = W.conj().T @ sum(rng.normal()*X for X in Xs) @ W
    w, V = np.linalg.eig(Yr)
    res = []
    for k in range(len(w)):
        v = W @ V[:, k]; v = v/np.linalg.norm(v)
        if all(np.linalg.norm(X@v - np.vdot(v, X@v)*v) < 1e-8 for X in Xs): res.append(v)
    P(f"   (common null space of derived algebra: dim {W.shape[1]})")
    return res

def schmidt(v):
    return np.round(np.linalg.svd(v.reshape(4, 2), compute_uv=False)**2, 6)

e = np.eye(10)
for k in (1, 2, 3, 4):
    # two orientation/chirality variants: f_i order and sign of last f
    for var in range(2):
        f = [e[6+i] for i in range(4)]
        if var == 1: f[0] = -f[0]
        L = np.array([e[i] + f[i] for i in range(k)]).T
        C = stab(L)
        fl = fixed_lines(C)
        # dedupe
        uniq = []
        for v in fl:
            if all(abs(abs(np.vdot(u, v)) - 1) > 1e-6 for u in uniq): uniq.append(v)
        P(f"isotropic {k}-plane variant {var}: dim(k cap p) = {C.shape[1]}; joint eigenlines in C^8: {len(uniq)}; Schmidt weights: {[list(schmidt(v)) for v in uniq]}")

open(__file__.replace('ref_fibre.py', 'ref_fibre_output.txt'), 'w').write("\n".join(out) + "\n")
