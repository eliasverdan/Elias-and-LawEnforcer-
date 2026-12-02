# Referee check of TD (b): linearised one-loop quartic flow at the O(n)-symmetric ray, general lambda_ijkl.
# beta_ijkl = lambda_ijmn lambda_mnkl + 2 perms (units 1/16pi^2). At lambda = g S, S_ijkl = d_ij d_kl + d_ik d_jl + d_il d_jk.
# Claim (by hand): linearised eigenvalues singlet 2(n+8) g, rank-2 traceless (n+16) g, rank-4 traceless 12 g;
# beta_g = (n+8) g^2; relative deviation eps/g ~ g^(e/(n+8) - 1).
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from itertools import combinations_with_replacement as cwr

def check(n):
    d = np.eye(n)
    S = np.einsum('ij,kl->ijkl', d, d) + np.einsum('ik,jl->ijkl', d, d) + np.einsum('il,jk->ijkl', d, d)
    def beta(L):
        A = np.einsum('ijmn,mnkl->ijkl', L, L)
        return A + A.transpose(0, 2, 1, 3) + A.transpose(0, 3, 2, 1)
    # basis of totally symmetric tensors
    idx = list(cwr(range(n), 4)); B = []
    for t in idx:
        T = np.zeros((n,) * 4)
        import itertools
        for p in set(itertools.permutations(t)): T[p] = 1.0
        B.append(T / np.linalg.norm(T))
    B = np.array(B); m = len(B)
    g = 1.0; L0 = g * S
    eps = 1e-6
    J = np.zeros((m, m))
    for a in range(m):
        dL = (beta(L0 + eps * B[a]) - beta(L0 - eps * B[a])) / (2 * eps)
        J[:, a] = np.einsum('aijkl,ijkl->a', B, dL)
    ev = np.sort(np.linalg.eigvals(J).real)
    vals, cnt = np.unique(np.round(ev, 6), return_counts=True)
    bg = np.einsum('ijkl,ijkl', beta(L0), S) / np.einsum('ijkl,ijkl', S, S)
    print("n=%d: beta_g/g^2 = %.4f (n+8 = %d); eigenvalues/mult:" % (n, bg, n + 8), list(zip(vals, cnt)),
          " expected 12, n+16 = %d, 2(n+8) = %d" % (n + 16, 2 * (n + 8)))
for n in (2, 3, 4, 5):
    check(n)
for n in (128, 248, 260):
    b = n + 8
    print("n=%d: relative exponents (e/(n+8) - 1): rank-4 %.4f, rank-2 %+.4f ; absolute rank-4 %.4f ; in TD's units e = %d, %d, %d"
          % (n, 12 / b - 1, (n + 16) / b - 1, 12 / b, 2 * 2 * b, 2 * (n + 16), 24))
# numerical transport check against TD's stated ratios lambda 0.2 -> 30
r = 30 / 0.2
print("lambda 0.2 -> 30: rank-4 relative factor %.4f (TD 0.0104 predicted, 0.0101 run); rank-2 %.4f (TD 1.343 / 1.34)" % (r ** (12 / 136 - 1), r ** (144 / 136 - 1)))
# pole positions: V = lam_N (sum |z|^2)^2 = (lam_N/4)(phi.phi)^2 = (g/8)(phi.phi)^2 with g = 2 lam_N
for n in (248, 260):
    t = 8 * np.pi ** 2 / ((n + 8) * 1.0)
    print("pole e-folds above Lambda_b at lam_N = 1, n = %d: %.3f -> %.3e GeV" % (n, t, 1.375e15 * np.exp(t)))
# induced gravity
for N0 in (128, 248, 260):
    for xi in (0.0, 1 / 6):
        Ne = N0 * (1 - 6 * xi) + 48 - 4 * 21
        print("N0=%d xi=%.3f: N_eff=%.1f" % (N0, xi, Ne), (" M*=%.3e" % (2.435e18 / np.sqrt(Ne / (96 * np.pi ** 2)))) if Ne > 0 else "")
# proton-decay factor
for Mx in (1.003e15, 1.157e15, 1.435e15):
    print("M_X %.3e: (M*/M_X)^4 for M* 5.1e15 / 6.5e15: %.0f / %.0f" % (Mx, (5.1e15 / Mx) ** 4, (6.5e15 / Mx) ** 4))
