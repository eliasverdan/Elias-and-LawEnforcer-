"""Brief A scratch checks (9 Nov 2026): small identities on the three cones.

Not part of the record. Checks only algebra used in A_REPORT.txt:
  C2 = {x x^T}, C1 = composite(X) = P10(x x^T) - P6(x x^T), C3 = {(c(x)r)(c(x)r)^T}.
  x = vec X in C^8, X in M_{4x2}(C), index 2a+s (as in the OA gap sweep PROTOCOL 2.3).
Run: py -3.11 -B cone_checks.py   (numpy only; no repo imports)
"""
import numpy as np

rng = np.random.default_rng(20261109)
N4, N2 = 4, 2
D = N4 * N2


def idx(a, s):
    return N2 * a + s


def swap_op():
    """Linear map on 8x8 matrices: (Y)_{(a s),(b t)} -> Y_{(a t),(b s)} (weak-index swap)."""
    P = np.zeros((D * D, D * D))
    for a in range(N4):
        for s in range(N2):
            for b in range(N4):
                for t in range(N2):
                    i, j = idx(a, s), idx(b, t)
                    k, l = idx(a, t), idx(b, s)
                    P[i * D + j, k * D + l] = 1.0
    return P


SW = swap_op()


def proj10_6(Y):
    """Split a symmetric 8x8 Y into its (10,3) and (6,1) parts: P10 = (1+swap)/2, P6 = (1-swap)/2."""
    y = Y.reshape(-1)
    ys = SW @ y
    return ((y + ys) / 2).reshape(D, D), ((y - ys) / 2).reshape(D, D)


def invariants(X):
    t = np.real(np.trace(X.conj().T @ X))
    d = np.real(np.linalg.det(X.conj().T @ X))
    return t, d / t**2


def cone_points(X):
    x = X.reshape(-1)  # index 2a+s
    S2 = np.outer(x, x)
    S10, S6 = proj10_6(S2)
    S1 = S10 - S6
    return S2, S1, S10, S6


def B0_C0(S):
    """Weak and colour bilinears of S S^dag (traceless parts), as in TJ D2 / GO13 pitfall 3."""
    G = S @ S.conj().T
    G4 = G.reshape(N4, N2, N4, N2)
    C = np.einsum('asbs->ab', G4)   # colour bilinear (trace over weak)
    B = np.einsum('asat->st', G4)   # weak bilinear (trace over colour)
    C0 = C - np.trace(C) / N4 * np.eye(N4)
    B0 = B - np.trace(B) / N2 * np.eye(N2)
    return np.linalg.norm(C0) ** 2, np.linalg.norm(B0) ** 2


def check_identities(ntrial=200):
    worst = {}
    for _ in range(ntrial):
        X = rng.normal(size=(N4, N2)) + 1j * rng.normal(size=(N4, N2))
        X /= np.sqrt(np.real(np.trace(X.conj().T @ X)))  # unit t = z = 1
        z, delta = invariants(X)
        S2, S1, S10, S6 = cone_points(X)
        r = {}
        # norms
        r['|S2|^2 - z^2'] = np.linalg.norm(S2) ** 2 - z**2
        r['|S6|^2 - delta z^2 (C2)'] = np.linalg.norm(S6) ** 2 - delta * z**2
        r['|S6(C1)|^2 - |S6(C2)|^2'] = np.linalg.norm(proj10_6(S1)[1]) ** 2 - np.linalg.norm(S6) ** 2
        # single traces
        q2 = np.real(np.trace(np.linalg.matrix_power(S2 @ S2.conj().T, 2)))
        q1 = np.real(np.trace(np.linalg.matrix_power(S1 @ S1.conj().T, 2)))
        r['tr(SS+)^2 - z^4 on C2'] = q2 - z**4
        r['tr(HH+)^2 - z^4(1-2delta)^2 on C1'] = q1 - z**4 * (1 - 2 * delta) ** 2
        # Kostant / boundary-Li quartic: (tr SS+)^2 - tr(SS+)^2 vanishes on C2, equals 4z^2 d(1-delta)... on C1
        r['boundary-Li quartic on C2'] = z**4 - q2
        r['boundary-Li quartic on C1 - 4 z^4 delta(1-delta)'] = (z**4 - q1) - 4 * z**4 * delta * (1 - delta)
        # exchange channels identical on C1 and C2 (GO13 pitfall 3), with TJ D2's delta-dependence
        c1C, c1B = B0_C0(S1)
        c2C, c2B = B0_C0(S2)
        r['|C0|^2 C1-C2'] = c1C - c2C
        r['|B0|^2 C1-C2'] = c1B - c2B
        r['|B0|^2 - (1/2 - 2 delta) z^4'] = c2B - (0.5 - 2 * delta) * z**4
        r['|C0|^2 - (3/4 - 2 delta) z^4'] = c2C - (0.75 - 2 * delta) * z**4
        # Casimir average on C2: (13/2)|S10|^2 + (5/2)|S6|^2 = (13/2 - 4 delta) z^2
        cas = 6.5 * np.linalg.norm(S10) ** 2 + 2.5 * np.linalg.norm(S6) ** 2
        r['Casimir average - (13/2 - 4 delta) z^2'] = cas - (6.5 - 4 * delta) * z**2
        # Takagi rank on C2 is one; on C1 four unless delta = 0
        sv2 = np.linalg.svd(S2, compute_uv=False)
        r['C2 second singular value'] = sv2[1]
        for k, v in r.items():
            worst[k] = max(worst.get(k, 0.0), abs(v))
    return worst


def tangent_dims():
    """Real dimensions at D5 (x = e_{2*3+0}): tangent of C2, C3 and the PS gauge orbit (9 expected)."""
    e = np.zeros(D, complex)
    e[idx(3, 0)] = 1.0
    # C2 tangent: dS = e dx^T + dx e^T, dx in C^8 (16 real)
    cols = []
    for k in range(D):
        for ph in (1.0, 1j):
            dx = np.zeros(D, complex)
            dx[k] = ph
            dS = np.outer(e, dx) + np.outer(dx, e)
            cols.append(np.concatenate([dS.real.ravel(), dS.imag.ravel()]))
    dimC2 = np.linalg.matrix_rank(np.array(cols).T, tol=1e-9)
    # C3 tangent: dx = dc (x) r + c (x) dr, c = e_3 in C^4, r = e_0 in C^2
    cols = []
    for a in range(N4):
        for ph in (1.0, 1j):
            dX = np.zeros((N4, N2), complex)
            dX[a, 0] = ph
            dx = dX.reshape(-1)
            dS = np.outer(e, dx) + np.outer(dx, e)
            cols.append(np.concatenate([dS.real.ravel(), dS.imag.ravel()]))
    for s in range(N2):
        for ph in (1.0, 1j):
            dX = np.zeros((N4, N2), complex)
            dX[3, s] = ph
            dx = dX.reshape(-1)
            dS = np.outer(e, dx) + np.outer(dx, e)
            cols.append(np.concatenate([dS.real.ravel(), dS.imag.ravel()]))
    dimC3 = np.linalg.matrix_rank(np.array(cols).T, tol=1e-9)
    # PS orbit: generators of u(4) x su(2)_R acting on x (traceless su(4) + u(1)_{B-L}-type phase + su(2)_R)
    gens = []
    for a in range(N4):
        for b in range(N4):
            for ph in (1.0, 1j):
                A = np.zeros((N4, N4), complex)
                A[a, b] += ph
                A = A - A.conj().T  # anti-Hermitian
                gens.append(np.kron(A, np.eye(N2)))
    for s in range(N2):
        for t in range(N2):
            for ph in (1.0, 1j):
                W = np.zeros((N2, N2), complex)
                W[s, t] += ph
                W = W - W.conj().T
                W = W - np.trace(W) / N2 * np.eye(N2)  # su(2)_R
                gens.append(np.kron(np.eye(N4), W))
    cols = []
    for g in gens:
        dx = g @ e
        dS = np.outer(e, dx) + np.outer(dx, e)
        cols.append(np.concatenate([dS.real.ravel(), dS.imag.ravel()]))
    dimorb = np.linalg.matrix_rank(np.array(cols).T, tol=1e-9)
    return dimC2, dimC3, dimorb


def u8_blindness(ntrial=50):
    """On C2 any U(8)-invariant function depends on |S| only: Takagi spectrum (z,0,...,0) for every delta."""
    worst = 0.0
    for _ in range(ntrial):
        X = rng.normal(size=(N4, N2)) + 1j * rng.normal(size=(N4, N2))
        X /= np.sqrt(np.real(np.trace(X.conj().T @ X)))
        S2 = cone_points(X)[0]
        sv = np.linalg.svd(S2, compute_uv=False)
        worst = max(worst, abs(sv[0] - 1.0), np.max(np.abs(sv[1:])))
    return worst


if __name__ == '__main__':
    w = check_identities()
    print('Identity residuals (max over 200 random unit X):')
    for k, v in w.items():
        print(f'  {k:52s} {v:.2e}')
    d2, d3, dorb = tangent_dims()
    print(f'Real tangent dims at D5: C2 {d2}, C3 {d3}; PS gauge orbit {dorb}')
    print(f'C2 Takagi spectrum = (1,0,...,0) at unit norm, max residual {u8_blindness():.2e}')
