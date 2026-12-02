"""Exploratory algebra checks for the E10/E11 question (28 Sep 2026). Not a frozen protocol.

(a) The invariant form of E_n (n = 8..11), built as gl(n) plus the 3-form root, restricted to the level-zero
    gl(n): which DeWitt parameter lambda does it induce?  (DeWitt family: tr(XY) + lambda tr X tr Y.)
(b) Trace reversal tau_lam(k) = k + lam*eta*tr(k) is an involution iff lam*(2 + n*lam) = 0, i.e. lam = -2/n.
(c) In four Lorentzian dimensions at lam = -1/2: R = tau o T (T = time reflection) is a majorant of the DeWitt
    form, and its stabiliser in so(V, G) has dimension 21 (so(6) + so(4)).
(d) Sign-type involutions theta_eps = Ad(diag(eps)) o omega of E10 and E11: Weyl orbits of their Z2 characters,
    by breadth-first search under the simple reflections (c_j -> c_j + A_ij c_i mod 2).
"""
import itertools
from collections import deque
from fractions import Fraction

import numpy as np


def e_series(n):
    """Simple roots of E_n as covectors on the n-dim Cartan (gl(n) diagonal): A_{n-1} chain plus e_{n-2}+e_{n-1}+e_n."""
    roots = []
    for a in range(n - 1):
        r = [0] * n
        r[a], r[a + 1] = 1, -1
        roots.append(r)
    r = [0] * n
    r[n - 3] = r[n - 2] = r[n - 1] = 1
    roots.append(r)
    # the 3-form root has length^2 = 3 - 9c = 2 with G^{ab} = delta - c J  =>  c = 1/9, for every n
    c = Fraction(1, 9)
    Ginv = [[Fraction(int(a == b)) - c for b in range(n)] for a in range(n)]
    A = [[sum(ri[a] * Ginv[a][b] * rj[b] for a in range(n) for b in range(n)) for rj in roots] for ri in roots]
    return roots, Ginv, A


def check_a():
    print("(a) Invariant form of E_n on its level-zero gl(n):")
    for n in (8, 9, 10, 11):
        roots, Ginv, A = e_series(n)
        assert all(A[i][i] == 2 for i in range(n))
        assert all(A[i][j] in (0, -1) for i in range(n) for j in range(n) if i != j)
        edges = sorted((i + 1, j + 1) for i in range(n) for j in range(i + 1, n) if A[i][j] == -1)
        branch = [e for e in edges if e[1] == n]
        detA = round(np.linalg.det(np.array(A, dtype=float)))
        if n == 9:
            print(f"  E{n}: Cartan det {detA} (affine); G^ab = delta - J/9 is degenerate, no lambda")
            continue
        # G_ab = inverse of G^ab = delta + J/(9-n)  ->  lambda = 1/(9-n)
        lam = Fraction(1, 9 - n)
        Gl = np.eye(n) + float(lam) * np.ones((n, n))
        Gi = np.array([[float(x) for x in row] for row in Ginv])
        assert np.allclose(Gl @ Gi, np.eye(n))
        eig = np.linalg.eigvalsh(Gl)
        print(f"  E{n}: Cartan det {detA}, 3-form node attached to {branch[0][0]}; "
              f"invariant form on gl({n}) = tr(XY) + ({lam}) trX trY  ->  lambda = {lam}; "
              f"on the diagonal: {sum(eig > 0)} positive, {sum(eig < 0)} negative")


def sym_basis(n):
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    basis = []
    for (i, j) in idx:
        m = np.zeros((n, n))
        m[i, j] = m[j, i] = 1.0
        basis.append(m)
    return idx, basis


def check_bc():
    print("(b) Trace reversal tau(k) = k + lam*eta*tr_eta(k) squares to the identity iff lam = -2/n:")
    for n in (3, 4, 5, 10, 11):
        eta = np.diag([-1.0] + [1.0] * (n - 1))
        einv = np.linalg.inv(eta)
        for lam in (Fraction(-1, 2), Fraction(-2, n), Fraction(-1)):
            k = np.random.default_rng(1).normal(size=(n, n))
            k = k + k.T
            tau = lambda m: m + float(lam) * eta * np.trace(einv @ m)
            print(f"  n = {n:2d}, lambda = {str(lam):5s}: tau^2 = 1 ? {np.allclose(tau(tau(k)), k)}")
    print("  -> E11's lambda = -1/2 is the involutive trace reversal only for n = 4.")

    print("(c) Four Lorentzian dimensions, lambda = -1/2: the observer majorant R = tau o T")
    n = 4
    eta = np.diag([-1.0, 1, 1, 1])
    einv = eta.copy()
    idx, basis = sym_basis(n)
    d = len(basis)

    def G(h, k, lam=-0.5):
        return np.trace(einv @ h @ einv @ k) + lam * np.trace(einv @ h) * np.trace(einv @ k)

    Gm = np.array([[G(bi, bj) for bj in basis] for bi in basis])
    ev = np.linalg.eigvalsh(Gm)
    print(f"  DeWitt form on Sym^2(R^(1,3)): {sum(ev > 1e-12)} positive, {sum(ev < -1e-12)} negative")
    T = np.diag([-1.0, 1, 1, 1])

    def coords(m):
        return np.array([m[i, j] for (i, j) in idx])

    def op_matrix(f):
        return np.column_stack([np.linalg.solve(np.eye(d), coords(f(b))) for b in basis])

    tau = lambda m: m - 0.5 * eta * np.trace(einv @ m)
    R = op_matrix(lambda m: tau(T @ m @ T))
    # express the action in the basis (off-diagonal basis elements carry both (i,j) and (j,i))
    print(f"  R^2 = 1 ? {np.allclose(R @ R, np.eye(d))};  R in O(G) ? {np.allclose(R.T @ Gm @ R, Gm)}")
    P = Gm @ R
    print(f"  G(., R .) symmetric ? {np.allclose(P, P.T)};  positive definite ? {np.all(np.linalg.eigvalsh((P + P.T) / 2) > 0)}")
    # stabiliser of R in so(V, G): X with X^T Gm + Gm X = 0 and XR = RX
    rows = []
    for a in range(d):
        for b in range(d):
            E = np.zeros((d, d))
            E[a, b] = 1.0
            rows.append(np.concatenate([(E.T @ Gm + Gm @ E).ravel(), (E @ R - R @ E).ravel()]))
    M = np.array(rows).T
    rank = np.linalg.matrix_rank(M, tol=1e-9)
    dim_so = d * (d - 1) // 2
    print(f"  dim so(V,G) = {dim_so};  dim of its R-stabiliser = {d * d - rank}  (so(6)+so(4) = 21)")
    evR = np.linalg.eigvals(R)
    plus = sum(np.isclose(evR, 1))
    print(f"  R eigenspaces: +1 on {plus} dims, -1 on {d - plus} dims")


def z2_orbits(A):
    n = len(A)
    Ai = [[int(x) % 2 for x in row] for row in A]

    def step(c, i):
        c = list(c)
        if c[i]:
            for j in range(n):
                c[j] ^= Ai[i][j]
        return tuple(c)

    seen, orbits = {}, []
    for start in itertools.product((0, 1), repeat=n):
        if start in seen:
            continue
        orb, q = [start], deque([start])
        seen[start] = len(orbits)
        while q:
            c = q.popleft()
            for i in range(n):
                c2 = step(c, i)
                if c2 not in seen:
                    seen[c2] = len(orbits)
                    orb.append(c2)
                    q.append(c2)
        orbits.append(orb)
    return seen, orbits


def sign_character(n, negatives):
    """Z2 character (1 = sign -1) of Ad(diag(eps)) on the simple root vectors, eps_a = -1 for a in negatives."""
    nv = [1 if a in negatives else 0 for a in range(n)]
    c = [(nv[a] + nv[a + 1]) % 2 for a in range(n - 1)]
    c.append((nv[n - 3] + nv[n - 2] + nv[n - 1]) % 2)
    return tuple(c)


def check_d():
    print("(d) Weyl orbits of sign-type involutions theta_eps = Ad(diag(eps)) o omega (t = # negative directions):")
    for n in (10, 11):
        _, _, A = e_series(n)
        seen, orbits = z2_orbits(A)
        sizes = [len(o) for o in orbits]
        print(f"  E{n}: {len(orbits)} Weyl orbits on the {2 ** n} Z2 characters, sizes {sizes}")
        by_orbit = {}
        for t in range(n + 1):
            ch = sign_character(n, set(range(t)))
            # every subset with the same t lies in the same orbit (the A_{n-1} Weyl group permutes directions)
            for S in itertools.islice(itertools.combinations(range(n), t), 25):
                assert seen[sign_character(n, set(S))] == seen[ch]
            by_orbit.setdefault(seen[ch], []).append(t)
        for o, ts in sorted(by_orbit.items()):
            sig = ", ".join(f"({n - t},{t})" for t in ts)
            print(f"    orbit {o} (size {len(orbits[o])}): t = {ts}   i.e. signatures {sig}")


if __name__ == "__main__":
    check_a()
    check_bc()
    check_d()
