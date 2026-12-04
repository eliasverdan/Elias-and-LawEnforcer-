"""Referee B, Test M14 Q-a, independent of m14_common.py.
Clifford algebra built on the exterior algebra (creation/annihilation operators on bitmask basis states), NOT by
Jordan-Wigner Kronecker products. Charge conjugations found by solving C G_A = s G_A^T C by a projector iteration
(no product formula). Then:
  1. symmetry of C G_A on a Weyl half, both C, both halves; (9,1) control; a few other signatures;
  2. psi-bar built from the product of the time-like gammas: is it one of the C's (so no further bilinear)?
  3. other invariant bilinears for ONE Weyl spinor: C alone (mass), C G_ABC, on the half;
  4. adjoint/Grassmann logic done directly: Q = sum_A eta_AA K(X_A) (x) m_A with K from the COMMUTATOR and from the
     ANTICOMMUTATOR, random non-commuting Hermitian X; antisymmetric part of Q = what survives for anticommuting psi.
Run: python refB_qa.py > refB_qa_output.txt
"""
import itertools, sys
import numpy as np
rng = np.random.default_rng(777)


def cliff(p, q):
    """n = p+q = 2m. Basis states = subsets of {0..m-1} (bitmask). a_j^dag = wedge e_j, a_j = contraction.
    E_{2j} = a_j + a_j^dag, E_{2j+1} = i(a_j - a_j^dag): Hermitian, square +1.  Positive directions first.
    Negative directions get a factor i."""
    n = p + q; m = n // 2; d = 1 << m
    ad = []
    for j in range(m):
        M = np.zeros((d, d), complex)
        for s in range(d):
            if not (s >> j) & 1:
                sign = (-1) ** bin(s & ((1 << j) - 1)).count('1')
                M[s | (1 << j), s] = sign
        ad.append(M)
    E = []
    for j in range(m):
        E.append(ad[j].T + ad[j]); E.append(1j * (ad[j].T - ad[j]))
    # to make (m,m) real: put the antisymmetric-imaginary generators on the negative directions when possible
    order = list(range(0, n, 2)) + list(range(1, n, 2))          # symmetric real ones first, then the imaginary ones
    E = [E[k] for k in order]
    G = [E[k] if k < p else 1j * E[k] for k in range(n)]
    eta = [1] * p + [-1] * q
    for a in range(n):
        for b in range(n):
            assert np.abs(G[a] @ G[b] + G[b] @ G[a] - 2 * (eta[a] if a == b else 0) * np.eye(d)).max() < 1e-12
    return G, eta


def chirality(G):
    P = np.eye(G[0].shape[0], dtype=complex)
    for g in G:
        P = P @ g
    for c in (1, 1j):
        if np.abs((c * P) @ (c * P) - np.eye(len(P))).max() < 1e-12:
            return c * P
    raise RuntimeError


def find_C(G, s, iters=600):
    """C with C G_A C^-1 = s G_A^T, i.e. fixed point of C -> (1/n) sum_A s G_A^T C G_A^-1. Damped power iteration.
    Returns C and the dimension estimate of the solution space (from two random starts)."""
    n = len(G); Gi = [np.linalg.inv(g) for g in G]
    sols = []
    for trial in range(2):
        C = rng.normal(size=G[0].shape) + 1j * rng.normal(size=G[0].shape)
        for _ in range(iters):
            C = 0.5 * (C + sum(s * g.T @ C @ gi for g, gi in zip(G, Gi)) / n)
            C /= np.abs(C).max()
        res = max(np.abs(C @ g - s * g.T @ C).max() for g in G)
        sols.append((C, res))
    C0, C1 = sols[0][0], sols[1][0]
    k = np.vdot(C0, C1) / np.vdot(C0, C0)
    prop = np.abs(C1 - k * C0).max()
    return C0, max(sols[0][1], sols[1][1]), prop


def halves(Gs):
    w, V = np.linalg.eigh((Gs + Gs.conj().T) / 2)
    return V[:, w > 0], V[:, w < 0]


def symtype(M, tol=1e-8):
    if np.abs(M).max() < tol: return 'ZERO'
    if np.abs(M - M.T).max() < tol: return 'SYM'
    if np.abs(M + M.T).max() < tol: return 'ANTISYM'
    return 'MIXED'


def uN_basis(N):
    T = []
    for i in range(N):
        M = np.zeros((N, N), complex); M[i, i] = 1; T.append(M)
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N), complex); M[i, j] = M[j, i] = 1 / np.sqrt(2); T.append(M)
            M = np.zeros((N, N), complex); M[i, j] = -1j / np.sqrt(2); M[j, i] = 1j / np.sqrt(2); T.append(M)
    return T


def run(p, q, full=True):
    G, eta = cliff(p, q); n = p + q
    Gs = chirality(G)
    Vp, Vm = halves(Gs)
    print(f'\n=== ({p},{q})  n = {n}, n mod 8 = {n % 8}, spinor dim {len(Gs)}, Weyl half {Vp.shape[1]} ; all Gamma real: '
          f'{all(np.abs(g.imag).max() < 1e-12 for g in G)}')
    out = {}
    for s in (+1, -1):
        C, res, prop = find_C(G, s)
        eps = symtype(C)
        print(f'  C with C G C^-1 = {s:+d} G^T: residual {res:.1e}; second random start proportional to first: {prop:.1e} '
              f'(unique up to scale); C itself: {eps}')
        for nm, V in (('S+', Vp), ('S-', Vm)):
            # bilinear on the half: (psi, chi) -> psi^T C G_A chi with psi, chi in the half: V^T C G_A V
            types = {symtype(V.T @ C @ g @ V) for g in G}
            mass = symtype(V.T @ C @ V)
            tri = symtype(V.T @ C @ G[0] @ G[1] @ G[2] @ V) if n > 2 else "n/a"
            cross = max(np.abs((Vm if nm == 'S+' else Vp).T @ C @ g @ V).max() for g in G)
            print(f'    half {nm}: C G_A on the half: {sorted(types)} ; cross block max {cross:.1e} ; C alone (mass): {mass} ; '
                  f'C G_ABC: {tri}')
            out[(s, nm)] = (C, V, types)
    if not full:
        return out
    # psi-bar via the product of time-like (negative) gammas, A = prod of q negative gammas (or of p positive ones)
    for nm, idx in (('product of the negative-signature gammas', range(p, n)), ('product of the positive-signature gammas', range(p))):
        A = np.eye(len(Gs), dtype=complex)
        for k in idx:
            A = A @ G[k]
        # Dirac form psi^dag A G_A chi is invariant if A G_A A^-1 = +-G_A^dag
        sg = {int(np.round((np.trace(A @ g @ np.linalg.inv(A) @ np.linalg.inv(g.conj().T)) / len(Gs)).real)) for g in G}
        line = f'  Dirac conjugate with A = {nm}: A G A^-1 = {sorted(sg)} x G^dagger'
        if all(np.abs(g.imag).max() < 1e-12 for g in G):
            # real representation: Majorana condition psi real, so psi^dag A = psi^T A: A must be one of the C's
            for s in (+1, -1):
                r = max(np.abs(A @ g - s * g.T @ A).max() for g in G)
                if r < 1e-9:
                    line += f' ; in the real rep A satisfies A G = {s:+d} G^T A exactly, i.e. A is the C with sign {s:+d}'
        print(line)
    # direct Grassmann/adjoint check, N = 2, 3
    for N in (2, 3):
        T = uN_basis(N)
        X = []
        for _ in range(n):
            M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); X.append(M + M.conj().T)
        for s in (+1, -1):
            C, V, _ = out[(s, 'S+')]
            for kind in ('commutator', 'anticommutator'):
                Q = 0
                for a in range(n):
                    if kind == 'commutator':
                        K = np.array([[np.trace(Ta @ (X[a] @ Tb - Tb @ X[a])) for Tb in T] for Ta in T])
                    else:
                        K = np.array([[np.trace(Ta @ (X[a] @ Tb + Tb @ X[a])) for Tb in T] for Ta in T])
                    Q = Q + eta[a] * np.kron(K, V.T @ C @ G[a] @ V)      # Gamma^A = eta^AA Gamma_A
                anti = np.abs(Q - Q.T).max(); sym = np.abs(Q + Q.T).max()
                print(f'    N = {N}, C sign {s:+d}, {kind:>14}: max|Q - Q^T| = {anti:9.3f} (survives for Grassmann psi), '
                      f'max|Q + Q^T| = {sym:9.3f}  ->  term {"NON-ZERO" if anti > 1e-8 else "ZERO identically"}')
    return out


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    print('Referee B, Q-a. The antisymmetric part of Q is what multiplies psi psi for anticommuting psi.')
    run(9, 1)
    run(7, 7)
    for pq in ((1, 1), (3, 3), (5, 1), (5, 5), (11, 3), (13, 1)):
        run(*pq, full=False)
    # dimension count for so(14): Sym^2 and Lambda^2 of the 64
    from math import comb
    print('\ncount: Sym^2(64) =', 64 * 65 // 2, '= Lambda^3 + Lambda^7/2 =', comb(14, 3), '+', comb(14, 7) // 2, '=',
          comb(14, 3) + comb(14, 7) // 2, '; Lambda^2(64) =', 64 * 63 // 2, '= Lambda^1 + Lambda^5 =', 14, '+', comb(14, 5),
          '=', 14 + comb(14, 5))
    print('count: so(10): Sym^2(16) =', 136, '= Lambda^1 + Lambda^5/2 =', 10, '+', comb(10, 5) // 2, '; Lambda^2(16) =', 120,
          '= Lambda^3 =', comb(10, 3))
