"""Referee B: centraliser of the spacetime so(1,3) / so(3,1) in so(7,7), in the 14-dimensional VECTOR representation
(independent of the spinor computation in m14_qb.py). Generators M_AB = E_AB eta_B - E_BA eta_A. Killing-type form tr(XY)."""
import itertools, numpy as np
eta = np.array([1.0] * 7 + [-1.0] * 7)
def gen(a, b):
    M = np.zeros((14, 14)); M[a, b] = eta[b]; M[b, a] = -eta[a]; return M
G = {(a, b): gen(a, b) for a, b in itertools.combinations(range(14), 2)}
for a, b in G:
    X = G[(a, b)]; assert np.allclose(X.T @ np.diag(eta) + np.diag(eta) @ X, 0)
keys = list(G); B = np.array([G[k].ravel() for k in keys])
for name, st in (('(1,3): dirs 0 | 7,8,9', [0, 7, 8, 9]), ('(3,1): dirs 0,1,2 | 7', [0, 1, 2, 7])):
    sub = [G[k] for k in keys if k[0] in st and k[1] in st]
    # X = sum c_k G_k commuting with all six spacetime generators
    rows = []
    for S in sub:
        rows.append(np.array([(S @ G[k] - G[k] @ S).ravel() for k in keys]).T)
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    null = vt[(s > 1e-10).sum():]
    Xs = [sum(c * G[k] for c, k in zip(v, keys)) for v in null]
    K = np.array([[np.trace(x @ y) for y in Xs] for x in Xs])
    w = np.linalg.eigvalsh(K)
    internal = [k for k in keys if k[0] not in st and k[1] not in st]
    inside = all(np.linalg.matrix_rank(np.vstack([null, np.eye(len(keys))[keys.index(k)]])) == len(null) for k in internal)
    print(f'{name}: centraliser dimension {len(null)}; contains all {len(internal)} internal rotations: {inside}; '
          f'trace form: {int((w < -1e-9).sum())} negative (compact), {int((w > 1e-9).sum())} positive (non-compact)')
