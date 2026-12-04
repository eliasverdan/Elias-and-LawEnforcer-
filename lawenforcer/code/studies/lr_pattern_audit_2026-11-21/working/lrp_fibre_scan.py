# LRP Part B: fibre Sym^2 R^{1,D-1}, DeWitt G_lambda(h,k) = tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k), g = eta.
# EXPECTED (before first run, from big.tex Prop gaugestructure / Cor conformalsign): at lam = -1/2 inertia
# (D(D-3)/2 + D, D) for every D >= 3; negative block V_- = D-1 shifts h_0i + one trace-type direction; the
# eta-Euclidean-orthogonal projection of a null gauge plane N_k = {k.xi} onto V_- has rank D (onto) for every D;
# so(V_-) = so(D) simple except D = 4 (su2+su2); dim V_+ / 2 = D(D-1)/4, integer iff D = 0,1 mod 4.
# Gauge-principle value is lam = -1/2 for all n (Thm gauge (a)), so no separate lam scan beyond a sanity point.
import numpy as np
from itertools import combinations_with_replacement as cwr

def run(D, lam):
    eta = np.diag([-1.0] + [1.0]*(D-1))
    basis = []
    for a, b in cwr(range(D), 2):
        E = np.zeros((D, D)); E[a, b] = E[b, a] = 1.0
        basis.append(E / np.linalg.norm(E))
    ginv = np.linalg.inv(eta)
    G = np.array([[np.trace(ginv@A@ginv@B) + lam*np.trace(ginv@A)*np.trace(ginv@B) for B in basis] for A in basis])
    w, U = np.linalg.eigh(G)
    neg = U[:, w < -1e-9]; pos = U[:, w > 1e-9]
    k = np.zeros(D); k[0] = 1; k[1] = 1  # null covector (lower index); k_mu with eta -> null
    def vec(H): return np.array([np.sum(H*E) for E in basis])
    N = np.array([vec(np.outer(k, x)+np.outer(x, k)) for x in np.eye(D)]).T
    # totally null check
    nullres = np.abs(N.T@G@N).max()
    rankP = np.linalg.matrix_rank(neg.T@N, tol=1e-9)
    # content of V_-: overlap with shift subspace and trace direction
    shifts = np.array([vec(np.outer(np.eye(D)[0], np.eye(D)[i])+np.outer(np.eye(D)[i], np.eye(D)[0])) for i in range(1, D)]).T
    trace = vec(eta)[:, None]
    span = np.hstack([shifts, trace]); span_rank_with_neg = np.linalg.matrix_rank(np.hstack([span, neg]), tol=1e-9)
    p, q = pos.shape[1], neg.shape[1]
    return p, q, nullres, rankP, span_rank_with_neg

print("D lam  inertia(p,q) totally-null-res rank(P_- N_k) rank[shifts+trace | V_-] so(q) dimV+/2")
for D in range(3, 9):
    for lam in (-0.5, -1.0/D + 0.05, -1.0):
        p, q, nr, rp, sr = run(D, lam)
        alg = "su2+su2 (splits)" if q == 4 else ("so(%d) simple" % q if q != 2 else "abelian")
        print(D, round(lam, 3), (p, q), "%.1e" % nr, rp, sr, alg, p/2)
