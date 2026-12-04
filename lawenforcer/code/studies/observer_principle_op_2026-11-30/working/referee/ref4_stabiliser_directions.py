"""Referee check 4 (for item S11 (b) of REFEREE_OP.txt).  py -3.11 ref4_stabiliser_directions.py > ref4_stabiliser_directions_output.txt
For the two special observers of I_{3,1} (norm -1 and norm -2): the stabiliser of u in O(3,1;Z) and the dimension of
its fixed space in R^4. If only the line of u is fixed, the stabiliser fixes no tangent direction of the hyperboloid at
u, so every smooth O(3,1;Z)-invariant function of a timelike direction is critical there (Michel's argument)."""
import itertools
import numpy as np

eta = np.diag([-1, 1, 1, 1])


def auts(P, box=3):
    n = 4
    allv = [np.array(v) for v in itertools.product(range(-box, box + 1), repeat=n)]
    cand = [[v for v in allv if int(v @ P @ v) == int(P[i, i])] for i in range(n)]
    res = []

    def rec(cols):
        i = len(cols)
        if i == n:
            res.append(np.array(cols).T); return
        for v in cand[i]:
            if all(int(v @ P @ cols[j]) == int(P[i, j]) for j in range(i)):
                rec(cols + [v])
    rec([])
    return res


for u in (np.array([1, 0, 0, 0]), np.array([2, 1, 1, 0])):
    N = -int(u @ eta @ u); gu = eta @ u
    P = eta + (2 * np.outer(gu, gu)) // N
    A = [a for a in auts(P) if (a.T @ eta @ a == eta).all()]
    fix = [a for a in A if (a @ u == u).all()]
    M = np.vstack([a - np.eye(4) for a in fix])
    dfix = 4 - np.linalg.matrix_rank(M)
    # symmetric 2-tensors on the tangent space fixed by the stabiliser (1 = isotropic)
    idx = [(i, j) for i in range(4) for j in range(i, 4)]
    rows = []
    for a in fix:
        R = np.zeros((10, 10))
        for c, (i, j) in enumerate(idx):
            E = np.zeros((4, 4)); E[i, j] = E[j, i] = 1
            T = a @ E @ a.T
            for r, (k, l) in enumerate(idx):
                R[r, c] = T[k, l]
        rows.append(R - np.eye(10))
    dsym = 10 - np.linalg.matrix_rank(np.vstack(rows))
    print(f'u = {u.tolist()} (norm {-N}): |stabiliser of the line| {len(A)}, |stabiliser of u| {len(fix)}, fixed vectors in R^4: {dfix} '
          f'(1 = the line of u only: no fixed tangent direction), fixed symmetric 2-tensors: {dsym} (2 = metric and u u: isotropic)')
