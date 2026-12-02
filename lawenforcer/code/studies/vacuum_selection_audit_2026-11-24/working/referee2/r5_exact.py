"""Referee 2: the closed form F = 13 n^2 + 32 tr rho^2 + |T|^2 (n = tr S S^dag) checked in EXACT integer arithmetic
at Gaussian-integer points of the 126, together with an exact proof that the evaluation points separate the
four-dimensional space of (2,2) invariants (so that, given Schur's lemma, the identity is a theorem)."""
from fractions import Fraction
import numpy as np
import rc

rng = np.random.default_rng(1)


def to_int(A):
    Ar = np.rint(A.real).astype(np.int64).astype(object); Ai = np.rint(A.imag).astype(np.int64).astype(object)
    assert np.abs(A.real - Ar.astype(float)).max() < 1e-12 and np.abs(A.imag - Ai.astype(float)).max() < 1e-12
    assert all(isinstance(x, int) for x in Ar.ravel()) and all(isinstance(x, int) for x in Ai.ravel())
    return (Ar, Ai)


def mul(A, B):
    return (A[0].dot(B[0]) - A[1].dot(B[1]), A[0].dot(B[1]) + A[1].dot(B[0]))


def add(A, B):
    return (A[0] + B[0], A[1] + B[1])


def tr(A):
    return (sum(A[0][i, i] for i in range(A[0].shape[0])), sum(A[1][i, i] for i in range(A[0].shape[0])))


def dag(A):
    return (A[0].T, -A[1].T)


def tp(A):
    return (A[0].T, A[1].T)


T2 = [to_int(2 * T) for T in rc.T16]              # 2 T_a : Gaussian integers
G = [to_int(g) for g in rc.Gam]
Gdag = [dag(g) for g in G]
print('generators 2T_a and Gamma_a are Gaussian-integer matrices in the Fock basis: OK')


def project_int(X):
    """16 P_126(X) for an integer symmetric X: 16 X - sum_a tr(X Gamma_a^dag) Gamma_a."""
    S = (16 * X[0], 16 * X[1])
    for a in range(10):
        c = tr(mul(X, Gdag[a]))
        S = (S[0] - (c[0] * G[a][0] - c[1] * G[a][1]), S[1] - (c[0] * G[a][1] + c[1] * G[a][0]))
    return S


def invariants(S):
    for a in range(10):
        c = tr(mul(S, Gdag[a]))
        assert c == (0, 0), 'not in the 126'
    Sd = dag(S)
    rho = mul(S, Sd)
    n = tr(rho); assert n[1] == 0
    t2 = tr(mul(rho, rho)); assert t2[1] == 0
    A = [mul(S, Gdag[a]) for a in range(10)]
    TT = 0
    for a in range(10):
        for b in range(10):
            t = tr(mul(A[a], A[b]))
            TT += t[0] * t[0] + t[1] * t[1]
    V = [add(mul(T2[a], S), mul(S, tp(T2[a]))) for a in range(45)]
    Vd = [dag(v) for v in V]
    F16 = 0
    for a in range(45):
        for b in range(a, 45):
            m = tr(mul(Vd[a], V[b]))[0]
            F16 += (1 if a == b else 2) * m * m
    D = 0
    for a in range(45):
        m = tr(mul(Sd, V[a])); assert m[1] == 0
        D += m[0] * m[0]
    return n[0], t2[0], TT, F16, D


pts = []
X = np.zeros((16, 16)); X[0, 0] = 1
pts.append(('hw: f0 f0^T', to_int(X.astype(complex))))
for s in range(7):
    Xr = rng.integers(-1, 2, size=(16, 16)) * (rng.random((16, 16)) < 0.25)
    Xi = rng.integers(-1, 2, size=(16, 16)) * (rng.random((16, 16)) < 0.25)
    Xc = (Xr + Xr.T) + 1j * (Xi + Xi.T)
    pts.append((f'16 P_126(random sparse Gaussian-integer symmetric matrix #{s})', project_int(to_int(Xc))))
rows = []
ok = True
for name, S in pts:
    n, t2, TT, F16, D = invariants(S)
    lhs = F16; rhs = 16 * (13 * n * n + 32 * t2 + TT)
    ok = ok and (lhs == rhs)
    rows.append([n * n, t2, TT, D])
    print(f'{name}: n = {n}, tr rho^2 = {t2}, |T|^2 = {TT}, 16F = {F16}, 16(13 n^2 + 32 tr rho^2 + |T|^2) = {rhs}, equal: {lhs == rhs}')
    print(f'      R = |T|^2/(32(n^2 - tr rho^2)) = {Fraction(TT, 32 * (n * n - t2)) if n * n != t2 else "0/0"}')
print('identity holds exactly at all', len(pts), 'points:', ok)


def det(M):
    M = [[Fraction(x) for x in r] for r in M]
    n = len(M); d = Fraction(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            return Fraction(0)
        if p != i:
            M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            M[r] = [a - f * b for a, b in zip(M[r], M[i])]
    return d


dd = det(rows[:4])
print('exact determinant of [n^2, tr rho^2, |T|^2, sum_a <H,T_a H>^2] at the first four points:', dd, ' non-zero:', dd != 0)
print('=> these four (2,2) invariants are linearly independent, hence a basis of the 4-dimensional space of (2,2) invariants,')
print('   and the four points separate that space; F - 13 n^2 - 32 tr rho^2 - |T|^2 vanishes at them, so it vanishes identically.')
