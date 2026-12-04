"""Side observation of the door-0 CFS note (16 Oct 2026): the causal Lagrangian as a DeWitt-type form.

Checks (exact rational arithmetic where it matters, numpy eigenvalues only for inertia counts):
 1. CL (1.1.1)/(1.1.9): sum_i a_i^2 - (1/2n)(sum_i a_i)^2 = (1/4n) sum_{i,j} (a_i - a_j)^2 = 2n * Var(a), for 2n
    eigenvalue moduli a_i, n = 1..16. All three are quadratic forms a^T M a; their matrices are compared exactly.
 2. That form is G_lam(a) = |a|^2 + lam (1.a)^2 on R^N, N = 2n, at lam = -1/N, where the trace direction (all a_i
    equal) changes sign. Inertia of G_lam on R^N just above, at and just below -1/N (N = 4 and 32).
 3. For comparison, the programme's fibre form G_lam(h,h) = tr(eta h eta h) + lam (tr eta h)^2 on Sym^2(R^{1,3})
    (dimension 10): inertia at lam = 0, -1/4, -1/2 (record: (7,3), (6,3,1 null), (6,4); GBM A_gg_signatures).
Nothing here is used for a number; the lambda line is closed (16 Oct).
Run (16 Oct, ALL PASS, output in side_lagrangian_dewitt_output.txt) with the Codex CPython 3.12.14 interpreter, which has
numpy in isolated mode: <home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe -I
side_lagrangian_dewitt.py
"""
from fractions import Fraction as Fr
import itertools
import numpy as np


def inertia(M, tol=1e-9):
    ev = np.linalg.eigvalsh(np.array(M, dtype=float))
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum()))


ok = True
print('1. Identity CL (1.1.9) and the variance form (exact matrices)')
for n in range(1, 17):
    N = 2 * n
    M_cl = [[Fr(int(i == j)) - Fr(1, 2 * n) for j in range(N)] for i in range(N)]
    # (1/4n) sum_{i,j} (a_i - a_j)^2 = (1/4n) (2N sum a^2 - 2 (sum a)^2)
    M_pair = [[Fr(1, 4 * n) * (2 * N * int(i == j) - 2) for j in range(N)] for i in range(N)]
    # N * Var(a) = sum a^2 - (1/N)(sum a)^2
    M_var = [[Fr(int(i == j)) - Fr(1, N) for j in range(N)] for i in range(N)]
    good = M_cl == M_pair == M_var
    ok &= good
    if n in (1, 2, 16) or not good:
        print('   n=%2d (2n=%2d moduli): L = (1/4n) sum (a_i-a_j)^2 = 2n Var(a): %s' % (n, N, good))
print('   (n = 1..16 all checked)')

print('2. Inertia of G_lam(a) = |a|^2 + lam (1.a)^2 on R^N, N = 2n (eigenvalues 1 [N-1 times] and 1 + N lam)')
for n in (2, 16):
    N = 2 * n
    for lam in (Fr(-1, N) + Fr(1, 100), Fr(-1, N), Fr(-1, N) - Fr(1, 100)):
        G = [[Fr(int(i == j)) + lam for j in range(N)] for i in range(N)]
        print('   N=%2d lam=%-9s inertia (+,-,0) = %s' % (N, lam, inertia(G)))
    G = [[Fr(int(i == j)) - Fr(1, N) for j in range(N)] for i in range(N)]
    kernel_is_trace = all(sum(row) == 0 for row in G)
    good = inertia(G) == (N - 1, 0, 1) and kernel_is_trace
    ok &= good
    print('   N=%2d causal Lagrangian = G_{-1/N}: semi-definite, kernel = all moduli equal: %s' % (N, good))

print('3. Programme fibre form on Sym^2(R^{1,3}), eta = diag(1,-1,-1,-1)')
eta = np.diag([1, -1, -1, -1])
basis = []
for i, j in itertools.combinations_with_replacement(range(4), 2):
    E = np.zeros((4, 4), dtype=int)
    E[i, j] = 1
    E[j, i] = 1
    basis.append(E)
expected = {Fr(0): (7, 3, 0), Fr(-1, 4): (6, 3, 1), Fr(-1, 2): (6, 4, 0)}
for lam, exp in expected.items():
    G = [[Fr(int(np.trace(eta @ A @ eta @ B))) + lam * int(np.trace(eta @ A)) * int(np.trace(eta @ B))
          for B in basis] for A in basis]
    got = inertia(G)
    good = got == exp
    ok &= good
    print('   lam=%-5s inertia (+,-,0) = %s  (record %s): %s' % (lam, got, exp, good))

print('ALL PASS' if ok else 'FAILURES')
