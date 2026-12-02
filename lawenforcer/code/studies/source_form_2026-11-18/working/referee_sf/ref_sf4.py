# Referee check: is the SF1-type uniqueness ("one k-independent numerator reproduces the on-shell exchange")
# special to symmetric tensors?  Span of C_k (x) C_k over null k for vector and two-form sources, n = 4, 5.
# Run: py -3.11 ref_sf4.py > ref_sf4_output.txt
import numpy as np
rng = np.random.default_rng(4)
def rank(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int(np.sum(s > tol * max(1.0, s[0])))
def nullspace(A, tol=1e-10):
    u, s, vh = np.linalg.svd(A); r = int(np.sum(s > tol * max(1.0, s[0]))); return vh[r:].T
for n in (4, 5):
    eta = np.diag([1.0] + [-1.0] * (n - 1))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rows_v, rows_2 = [], []
    for t in range(60):
        v = rng.normal(size=n - 1); k = np.concatenate([[np.linalg.norm(v)], v])
        K = nullspace(k.reshape(1, n))                               # ker k (vectors), dim n-1
        for a in range(n - 1):
            for b in range(n - 1):
                rows_v.append(np.outer(K[:, a], K[:, b]).ravel())
        W = []                                                       # Lambda^2(ker k) = conserved two-form sources
        for a in range(n - 1):
            for b in range(a + 1, n - 1):
                M = np.outer(K[:, a], K[:, b]) - np.outer(K[:, b], K[:, a]); W.append([M[i, j] for (i, j) in pairs])
        W = np.array(W)
        for x in W:
            for y in W:
                rows_2.append(np.outer(x, y).ravel())
    A2 = np.array(rows_2); d2 = len(pairs)
    print(f'n={n}: vector sources: span of C_k (x) C_k = {rank(np.array(rows_v))} of {n*n};'
          f' two-form sources: {rank(A2)} of {d2*d2}')
    ns = nullspace(A2)
    if ns.shape[1]:
        Q = ns[:, 0].reshape(d2, d2)
        print(f'   two-form: forms vanishing on every C_k x C_k: dimension {ns.shape[1]}; symmetric: {np.allclose(Q, Q.T, atol=1e-9)}')
        if n == 4:
            # compare with the epsilon pairing J ^ J'
            import itertools
            def sign(p):
                s = 1
                for i in range(len(p)):
                    for j in range(i + 1, len(p)):
                        if p[i] > p[j]: s = -s
                return s
            Eps = np.zeros((6, 6))
            for a, (i, j) in enumerate(pairs):
                for b, (l, m) in enumerate(pairs):
                    if len({i, j, l, m}) == 4: Eps[a, b] = sign((i, j, l, m))
            c = np.sum(Q * Eps) / np.sum(Eps * Eps)
            print(f'   it is the epsilon pairing (the parity-odd term): {np.allclose(Q, c * Eps, atol=1e-9)}')
