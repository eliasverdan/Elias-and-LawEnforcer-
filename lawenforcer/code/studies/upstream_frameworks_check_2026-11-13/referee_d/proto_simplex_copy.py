"""Prototype (27 Oct 2026, last-round scoping; NOT a frozen test): the fibre as the edge space of a Lorentzian 4-simplex.

The ten squared edge lengths of a flat 4-simplex are linear in its constant metric g_ab, so the edge space IS the fibre
Sym^2(R^4). A causal-dynamical-triangulation (CDT) (4,1) simplex has 6 spacelike and 4 timelike edges; a (3,2) simplex
has 4 spacelike and 6 timelike. Question: does the DeWitt form at lambda = -1/2 (signature (6,4)) split along edge
type, i.e. are spacelike-edge variations V+ and timelike-edge variations V-?

DeWitt form: G(h,k) = tr(g^-1 h g^-1 k) - 1/2 tr(g^-1 h) tr(g^-1 k).
"""
import itertools

import numpy as np

eta = np.diag([-1.0, 1, 1, 1])


def dewitt(g, lam=-0.5):
    gi = np.linalg.inv(g)
    basis = []
    for a, b in itertools.combinations_with_replacement(range(4), 2):
        h = np.zeros((4, 4)); h[a, b] = h[b, a] = 1.0
        basis.append(h)
    n = len(basis)
    G = np.array([[np.trace(gi @ basis[i] @ gi @ basis[j]) + lam * np.trace(gi @ basis[i]) * np.trace(gi @ basis[j])
                   for j in range(n)] for i in range(n)])
    return basis, G


def edge_map(P, basis):
    """L[e, i] = h_i(p_a - p_b, p_a - p_b) for edge e = (a,b): the linear map fibre -> squared edge lengths."""
    edges = list(itertools.combinations(range(len(P)), 2))
    L = np.array([[(P[a] - P[b]) @ h @ (P[a] - P[b]) for h in basis] for a, b in edges])
    return edges, L


def sig(M, tol=1e-9):
    e = np.linalg.eigvalsh((M + M.T) / 2)
    return int(np.sum(e > tol)), int(np.sum(e < -tol))


def simplex(n_low, n_high, height, rng=None):
    """n_low vertices on t = 0, n_high on t = height (coordinates (t, x, y, z)), spatially generic."""
    rng = rng or np.random.default_rng(1)
    P = []
    for t, k in ((0.0, n_low), (height, n_high)):
        for _ in range(k):
            P.append(np.concatenate([[t], rng.normal(size=3)]))
    return np.array(P)


basis, G = dewitt(eta)
print("DeWitt form at lambda = -1/2 on Sym^2(R^{1,3}): signature", sig(G))
for n_low, n_high in ((4, 1), (3, 2)):
    for height in (4.0, 8.0, 20.0):
        for trial in range(3):
            P = simplex(n_low, n_high, height, np.random.default_rng(10 * trial + 1))
            edges, L = edge_map(P, basis)
            types = ["S" if (P[a] - P[b]) @ eta @ (P[a] - P[b]) > 0 else "T" for a, b in edges]
            Li = np.linalg.inv(L)
            Ge = Li.T @ G @ Li  # DeWitt form in squared-edge coordinates
            S = [i for i, t in enumerate(types) if t == "S"]
            T = [i for i, t in enumerate(types) if t == "T"]
            # the G-orthogonal complement of the timelike-edge span, and the form on each span
            print(f"({n_low},{n_high}) h={height} trial {trial}: edges S{len(S)} T{len(T)}; "
                  f"form on spacelike-edge axes {sig(Ge[np.ix_(S, S)])}, on timelike-edge axes {sig(Ge[np.ix_(T, T)])}, "
                  f"max |cross block| {np.max(np.abs(Ge[np.ix_(S, T)])) if S and T else 0:.2f}")
