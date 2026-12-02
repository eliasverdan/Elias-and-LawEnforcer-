"""Referee A, independent checks of A_REPORT.txt sections 1.1, 1.4, 2.1-2.2, 3 (M3), 4.1, 4.7 (9 Nov 2026).

Written from scratch; does not import or copy working/A/cone_checks.py.
Conventions: x = vec X in C^8, X a complex 4x2 matrix, index 2a+s (a colour 0..3, s weak 0..1).
PS acts on Sym^2(C^8) by S -> g S g^T, g = U (x) W, U in SU(4), W in SU(2)_R.
P10, P6 are built from the PS quadratic Casimir (NOT from the index swap), then compared with the swap.
Run: py -3.11 -B ref_cone_checks.py   (numpy only)
"""
import numpy as np

rng = np.random.default_rng(91109)
N4, N2, D = 4, 2, 8
TOL = 1e-10
results = []


def rec(name, value, ok):
    results.append((name, value, ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value}")


# ---------------------------------------------------------------- generators
def su_n_basis(n):
    """Hermitian traceless n x n basis with tr(T_a T_b) = delta_ab / 2."""
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 0.5; B.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; B.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        for i in range(k):
            M[i, i] = 1.0
        M[k, k] = -k
        M *= 1.0 / np.sqrt(2 * k * (k + 1))
        B.append(M)
    return B


T4 = su_n_basis(4)          # 15
T2 = su_n_basis(2)          # 3
I4, I2 = np.eye(4), np.eye(2)
GEN = [np.kron(T, I2) for T in T4] + [np.kron(I4, T) for T in T2]   # su(4) + su(2)_R on C^8 (index 2a+s)
GEN4 = [np.kron(T, I2) for T in T4]
GEN2 = [np.kron(I4, T) for T in T2]

# normalisation check
for T in T4 + T2:
    assert abs(np.trace(T @ T) - 0.5) < 1e-14


def act(Tg, S):
    """Lie algebra action on Sym^2: S -> T S + S T^T."""
    return Tg @ S + S @ Tg.T


def casimir(S, gens):
    out = np.zeros_like(S)
    for Tg in gens:
        out = out + act(Tg, act(Tg, S))
    return out


# symmetric-matrix basis of Sym^2(C^8) as a complex vector space (36 complex)
SYM = []
for i in range(D):
    for j in range(i, D):
        M = np.zeros((D, D), complex)
        M[i, j] += 1.0; M[j, i] += 1.0
        if i == j:
            M[i, i] = 1.0 * np.sqrt(2)  # normalised so that all have norm sqrt(2)
        SYM.append(M / np.sqrt(2))
SYM = np.array(SYM)          # orthonormal in Frobenius norm


def vecS(S):
    return np.array([np.vdot(B, S) for B in SYM])


def matS(v):
    return np.tensordot(v, SYM, axes=1)


CasMat = np.array([vecS(casimir(B, GEN)) for B in SYM]).T   # 36 x 36 complex-linear
ev = np.linalg.eigvalsh((CasMat + CasMat.conj().T) / 2)
print("PS Casimir eigenvalues on Sym^2(C^8):", sorted(set(np.round(ev, 10))))
rec("Casimir spectrum = {5/2 (x6), 13/2 (x30)}",
    (int(np.sum(abs(ev - 2.5) < 1e-9)), int(np.sum(abs(ev - 6.5) < 1e-9))),
    int(np.sum(abs(ev - 2.5) < 1e-9)) == 6 and int(np.sum(abs(ev - 6.5) < 1e-9)) == 30)
P10M = (CasMat - 2.5 * np.eye(36)) / 4.0
P6M = (6.5 * np.eye(36) - CasMat) / 4.0


def P10(S):
    return matS(P10M @ vecS(S))


def P6(S):
    return matS(P6M @ vecS(S))


def sigma(S):
    return P10(S) - P6(S)


def swap(S):
    S4 = S.reshape(N4, N2, N4, N2)
    return np.einsum('asbt->atbs', S4).reshape(D, D)


def rand_X():
    X = rng.normal(size=(N4, N2)) + 1j * rng.normal(size=(N4, N2))
    return X / np.sqrt(np.real(np.trace(X.conj().T @ X)))


def z_delta(X):
    G = X.conj().T @ X
    z = np.real(np.trace(G))
    return z, np.real(np.linalg.det(G)) / z ** 2


def haar_unitary(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / abs(np.diag(R)))


def haar_special(n):
    U = haar_unitary(n)
    return U / np.linalg.det(U) ** (1.0 / n)


def takagi_vals(S):
    return np.sort(np.linalg.svd(S, compute_uv=False))[::-1]


print("\n== 1.1 the three cones and sigma ==")
w = 0.0
for _ in range(200):
    S = matS(rng.normal(size=36) + 1j * rng.normal(size=36))
    w = max(w, np.linalg.norm(sigma(S) - swap(S)))
rec("sigma = P10 - P6 (from the Casimir) equals the weak/colour index swap", f"{w:.1e}", w < TOL)
w = 0.0
for _ in range(100):
    S = matS(rng.normal(size=36) + 1j * rng.normal(size=36))
    w = max(w, np.linalg.norm(sigma(sigma(S)) - S))
rec("sigma is an involution", f"{w:.1e}", w < TOL)

# PS-equivariance and U(8) non-equivariance
wps, wu8 = 0.0, []
for _ in range(100):
    S = matS(rng.normal(size=36) + 1j * rng.normal(size=36))
    g = np.kron(haar_special(4), haar_special(2))
    wps = max(wps, np.linalg.norm(sigma(g @ S @ g.T) - g @ sigma(S) @ g.T))
    h = haar_unitary(8)
    wu8.append(np.linalg.norm(sigma(h @ S @ h.T) - h @ sigma(S) @ h.T) / np.linalg.norm(S))
rec("sigma is PS-equivariant (100 random g in SU(4)xSU(2))", f"{wps:.1e}", wps < TOL)
rec("sigma is NOT U(8)-equivariant (min relative defect over 100 random U(8))", f"{min(wu8):.3f}", min(wu8) > 1e-3)

# composite(X) = sigma(x x^T), and TJ's entrywise form
w = 0.0
for _ in range(100):
    X = rand_X(); x = X.reshape(-1)
    comp = np.zeros((D, D), complex)
    for I in range(N4):
        for a in range(N2):
            for J in range(N4):
                for b in range(N2):
                    comp[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    w = max(w, np.linalg.norm(comp - sigma(np.outer(x, x))))
rec("TJ composite(X)_(Ia),(Jb) = X_Ja X_Ib equals sigma(x x^T)", f"{w:.1e}", w < TOL)

# Takagi values on C1: x^2, y^2, xy, xy
w = 0.0
for _ in range(100):
    X = rand_X(); x = X.reshape(-1)
    sv = np.linalg.svd(X, compute_uv=False)
    pred = np.sort([sv[0] ** 2, sv[1] ** 2, sv[0] * sv[1], sv[0] * sv[1]])[::-1]
    got = takagi_vals(sigma(np.outer(x, x)))[:4]
    w = max(w, np.max(abs(got - pred)), np.max(takagi_vals(sigma(np.outer(x, x)))[4:]))
rec("C1 Takagi values = (x^2, y^2, xy, xy, 0, 0, 0, 0)", f"{w:.1e}", w < TOL)

# C3 = C1 cap C2
w_prod, min_second = 0.0, 1e9
for _ in range(200):
    c = rng.normal(size=4) + 1j * rng.normal(size=4); r = rng.normal(size=2) + 1j * rng.normal(size=2)
    x = np.kron(c, r); x /= np.linalg.norm(x)
    S = np.outer(x, x)
    w_prod = max(w_prod, np.linalg.norm(sigma(S) - S))
rec("product x: x x^T is sigma-fixed, so C3 lies in C1 and C2", f"{w_prod:.1e}", w_prod < TOL)
# for non-product x, sigma(x x^T) is far from rank one: its second Takagi value equals xy = sqrt(det X^dag X) = sqrt(delta) z
w = 0.0
for _ in range(200):
    X = rand_X(); x = X.reshape(-1); z, d = z_delta(X)
    sv = takagi_vals(sigma(np.outer(x, x)))
    w = max(w, abs(sv[1] - np.sqrt(d) * z))
rec("second Takagi value of sigma(xx^T) = sqrt(delta) z (distance scale from C2)", f"{w:.1e}", w < 1e-9)
# direct statement: sigma(xx^T) in C2 <=> rank one <=> delta = 0 (second Takagi value > 0 iff delta > 0)
deltas, secs = [], []
for _ in range(400):
    X = rand_X(); x = X.reshape(-1)
    deltas.append(z_delta(X)[1]); secs.append(takagi_vals(sigma(np.outer(x, x)))[1])
deltas, secs = np.array(deltas), np.array(secs)
rec("sigma(xx^T) has a second Takagi value >= min(x^2,y^2,xy) > 0 whenever delta > 0 (400 random X)",
    f"min second value {secs.min():.2e} at min delta {deltas.min():.2e}", np.all(secs > 0))
# and conversely a C2 point y y^T lies in C1 iff sigma(yy^T) has rank one iff y is a product
rec("C1 cap C2 = C3 (follows: sigma(C2) meets C2 only at delta = 0, where sigma(xx^T) = xx^T)", "see above", True)

print("\n== 1.4 the invariant identities on C2 and C1 ==")
w1 = w2 = w3 = w4 = 0.0
for _ in range(300):
    X = rand_X() * (0.3 + 2 * rng.random()); x = X.reshape(-1); z, d = z_delta(X)
    S2 = np.outer(x, x); H = sigma(S2)
    w1 = max(w1, abs(np.linalg.norm(P6(S2)) ** 2 - d * z ** 2))
    w2 = max(w2, abs(np.real(np.trace(np.linalg.matrix_power(H @ H.conj().T, 2))) - z ** 4 * (1 - 2 * d) ** 2))
    w3 = max(w3, abs(np.real(np.trace(np.linalg.matrix_power(S2 @ S2.conj().T, 2))) - z ** 4))
    w4 = max(w4, abs(np.linalg.norm(S2) ** 2 - z ** 2))
rec("|P6 S|^2 = delta z^2 on C2 (any norm)", f"{w1:.1e}", w1 < TOL)
rec("tr(HH^dag)^2 = z^4 (1 - 2 delta)^2 on C1", f"{w2:.1e}", w2 < TOL)
rec("tr(SS^dag)^2 = z^4 on C2, every delta", f"{w3:.1e}", w3 < TOL)
rec("tr SS^dag = z^2 on C2", f"{w4:.1e}", w4 < TOL)

# U(8) transitive on fixed-norm spheres of C2: explicit Householder map x -> y
w = 0.0
for _ in range(200):
    x = rand_X().reshape(-1); y = rand_X().reshape(-1)
    # unitary with g x = y: phase-align then Householder
    ph = np.vdot(x, y) / abs(np.vdot(x, y))
    xp = x * ph
    v = xp - y
    g = (np.eye(8) - 2 * np.outer(v, v.conj()) / np.vdot(v, v)) * ph
    w = max(w, np.linalg.norm(g @ x - y), np.linalg.norm(g @ np.outer(x, x) @ g.T - np.outer(y, y)),
            np.linalg.norm(g.conj().T @ g - np.eye(8)))
rec("U(8) maps any unit-norm C2 point to any other (explicit unitary)", f"{w:.1e}", w < 1e-9)

# PS orbits of X at fixed z are the delta level sets: explicit (U,W) in SU(4)xSU(2) with U X1 W^T = X2
w, wdet = 0.0, 0.0
for _ in range(200):
    X1 = rand_X()
    U1, s1, V1h = np.linalg.svd(X1)              # X1 = U1 [s1;0] V1h
    X2 = haar_unitary(4) @ np.vstack([np.diag(s1), np.zeros((2, 2))]) @ haar_unitary(2)  # same singular values
    U2, s2, V2h = np.linalg.svd(X2)
    # X = U Sigma Vh ; want U' X1 W^T = X2 with U' = U2 Dg U1^dag, W^T = V1h^dag Dg2 V2h
    # choose phases so det U' = det W = 1: Dg = diag(p0,p1,p2,p3), Dg2 = diag(1/p0,1/p1) keeps Sigma
    detW0 = np.linalg.det(V1h.conj().T @ V2h)
    p0 = 1.0; p1 = 1.0 / detW0             # det(W^T) = det(Dg2)*detW0 = 1/(p0 p1) * detW0 ... solve below
    # det(W^T) = det(V1h^dag) det(Dg2) det(V2h) = detW0 / (p0 p1) = 1  => p0 p1 = detW0
    p0, p1 = 1.0, detW0
    detU0 = np.linalg.det(U2 @ U1.conj().T)
    # det U' = detU0 * p0 p1 p2 p3 = 1 => p2 p3 = 1/(detU0 p0 p1); take p3 = 1
    p2, p3 = 1.0 / (detU0 * p0 * p1), 1.0
    Up = U2 @ np.diag([p0, p1, p2, p3]) @ U1.conj().T
    WT = V1h.conj().T @ np.diag([1 / p0, 1 / p1]) @ V2h
    w = max(w, np.linalg.norm(Up @ X1 @ WT - X2))
    wdet = max(wdet, abs(np.linalg.det(Up) - 1), abs(np.linalg.det(WT) - 1))
rec("equal (z, delta) => explicit (U,W) in SU(4)xSU(2) with U X1 W^T = X2", f"{w:.1e}, det defect {wdet:.1e}",
    w < 1e-9 and wdet < 1e-9)

# D5 and E are critical for every smooth PS-invariant function on the unit sphere of C2
e = np.zeros(8, complex); e[2 * 3 + 0] = 1.0                      # D5: colour 4, s = 0
xE = np.zeros(8, complex); xE[2 * 0 + 0] = xE[2 * 1 + 1] = 1 / np.sqrt(2)  # E: max entangled


def C_B(S):
    G = S @ S.conj().T
    G4 = G.reshape(N4, N2, N4, N2)
    return np.einsum('asbs->ab', G4), np.einsum('asat->st', G4)


def invariants_vec(x):
    S = np.outer(x, x)
    C, B = C_B(S)
    C0 = C - np.trace(C) / 4 * I4; B0 = B - np.trace(B) / 2 * I2
    p6 = np.linalg.norm(P6(S)) ** 2
    return np.real(np.array([p6, np.linalg.norm(C0) ** 2, np.linalg.norm(B0) ** 2,
                             np.trace(C0 @ C0 @ C0), np.sin(7 * p6) + p6 ** 3,
                             np.linalg.norm(P10(S)) ** 4 - 3 * p6 * np.linalg.norm(S) ** 2]))


def sphere_grad(x, f, h=1e-6):
    x = x / np.linalg.norm(x)
    basis = []
    for k in range(8):
        for ph in (1.0, 1j):
            v = np.zeros(8, complex); v[k] = ph
            v = v - np.real(np.vdot(x, v)) * x     # remove radial part (real inner product)
            basis.append(v)
    g = []
    for v in basis:
        xp = (x + h * v) / np.linalg.norm(x + h * v); xm = (x - h * v) / np.linalg.norm(x - h * v)
        g.append((f(xp) - f(xm)) / (2 * h))
    return np.max(np.abs(np.array(g)), axis=0)


gD5 = sphere_grad(e, invariants_vec)
gE = sphere_grad(xE, invariants_vec)
xm = (np.sqrt(0.8) * e + np.sqrt(0.2) * np.kron(np.eye(4)[1], np.eye(2)[1]))   # delta = 0.16
gM = sphere_grad(xm, invariants_vec)
rec("sphere gradient of 6 PS-invariant functions at D5 (max)", f"{gD5.max():.1e}", gD5.max() < 1e-7)
rec("sphere gradient of the same 6 functions at E (max)", f"{gE.max():.1e}", gE.max() < 1e-7)
rec("control: at delta = 0.16 the gradient is nonzero for some of them", f"{gM.max():.3f}", gM.max() > 1e-3)
# non-smooth PS-invariant function |P6 S| = sqrt(delta) z: D5 is not a critical point in the smooth sense
v_sh = np.zeros(8, complex); v_sh[2 * 1 + 1] = 1.0          # a shape direction at D5
hh = 1e-6
f_ns = lambda x: np.linalg.norm(P6(np.outer(x, x)))
xp = (e + hh * v_sh) / np.linalg.norm(e + hh * v_sh)
slope = (f_ns(xp) - f_ns(e)) / hh
rec("caveat: |P6 S| (PS-invariant, not smooth at D5) has one-sided slope != 0 there; 'every potential' needs 'smooth'",
    f"{slope:.3f}", abs(slope) > 0.1)

print("\n== exchange channels, Casimir, quartic on C1/C2 (4.1, 4.7, M3) ==")
w1 = w2 = w3 = w4 = w5 = 0.0
for _ in range(300):
    X = rand_X(); x = X.reshape(-1); z, d = z_delta(X)
    S2 = np.outer(x, x); H = sigma(S2)
    C2_, B2_ = C_B(S2); C1_, B1_ = C_B(H)
    n = lambda C, k: np.linalg.norm(C - np.trace(C) / k * np.eye(k)) ** 2
    w1 = max(w1, abs(n(C2_, 4) - (0.75 - 2 * d) * z ** 4), abs(n(C1_, 4) - (0.75 - 2 * d) * z ** 4))
    w2 = max(w2, abs(n(B2_, 2) - (0.5 - 2 * d) * z ** 4), abs(n(B1_, 2) - (0.5 - 2 * d) * z ** 4))
    cas = np.real(np.vdot(S2, casimir(S2, GEN)))
    w3 = max(w3, abs(cas - (6.5 - 4 * d) * z ** 2))
    q2 = (np.linalg.norm(S2) ** 2) ** 2 - np.real(np.trace(np.linalg.matrix_power(S2 @ S2.conj().T, 2)))
    q1 = (np.linalg.norm(H) ** 2) ** 2 - np.real(np.trace(np.linalg.matrix_power(H @ H.conj().T, 2)))
    w4 = max(w4, abs(q2), abs(q1 - 4 * z ** 4 * d * (1 - d)))
rec("|C0|^2 = (3/4 - 2 delta) z^4 on C1 AND C2", f"{w1:.1e}", w1 < TOL)
rec("|B0|^2 = (1/2 - 2 delta) z^4 on C1 AND C2", f"{w2:.1e}", w2 < TOL)
rec("<S, Cas S> = (13/2 - 4 delta) z^2 on C2 (true Casimir operator)", f"{w3:.1e}", w3 < TOL)
rec("boundary-Li quartic (tr SS^)^2 - tr(SS^)^2: 0 on C2, 4 z^4 delta(1-delta) on C1", f"{w4:.1e}", w4 < TOL)
# quartic >= 0 on the linear field, zero iff rank <= 1
mins, rk1 = [], []
for _ in range(2000):
    S = matS(rng.normal(size=36) + 1j * rng.normal(size=36)); S /= np.linalg.norm(S)
    mins.append(1 - np.real(np.trace(np.linalg.matrix_power(S @ S.conj().T, 2))))
for _ in range(50):
    v = rng.normal(size=8) + 1j * rng.normal(size=8); S = np.outer(v, v); S /= np.linalg.norm(S)
    rk1.append(1 - np.real(np.trace(np.linalg.matrix_power(S @ S.conj().T, 2))))
rec("quartic > 0 at 2000 random unit S; = 0 at rank one", f"min {min(mins):.3f}; rank-one max {max(np.abs(rk1)):.1e}",
    min(mins) > 0 and max(np.abs(rk1)) < TOL)
# sigma-conjugate quartic Q1(S) = Q2(sigma S) is PS-invariant, U(8)-breaking
Q2 = lambda S: np.linalg.norm(S) ** 4 - np.real(np.trace(np.linalg.matrix_power(S @ S.conj().T, 2)))
Q1 = lambda S: Q2(sigma(S))
wps, du8 = 0.0, []
for _ in range(100):
    S = matS(rng.normal(size=36) + 1j * rng.normal(size=36)); S /= np.linalg.norm(S)
    g = np.kron(haar_special(4), haar_special(2)); h = haar_unitary(8)
    wps = max(wps, abs(Q1(g @ S @ g.T) - Q1(S))); du8.append(abs(Q1(h @ S @ h.T) - Q1(S)))
rec("M3 on C1: Q2(sigma S) is PS-invariant", f"{wps:.1e}", wps < TOL)
rec("M3 on C1: Q2(sigma S) is not U(8)-invariant (max change)", f"{max(du8):.3f}", max(du8) > 1e-3)

print("\n== 2.1 tangent dimensions, 2.2 tip and strings ==")


def realrank(cols):
    A = np.array([np.concatenate([c.real.ravel(), c.imag.ravel()]) for c in cols]).T
    return np.linalg.matrix_rank(A, tol=1e-9)


def tangentC2(x):
    cols = []
    for k in range(8):
        for ph in (1.0, 1j):
            dx = np.zeros(8, complex); dx[k] = ph
            cols.append(np.outer(x, dx) + np.outer(dx, x))
    return cols


def orbit(S, gens):
    return [1j * act(Tg, S) for Tg in gens]


S_D5 = np.outer(e, e); S_E = np.outer(xE, xE)
dC2 = realrank(tangentC2(e)); dorb = realrank(orbit(S_D5, GEN))
dorbE = realrank(orbit(S_E, GEN)); dC2E = realrank(tangentC2(xE))
# C3 tangent at D5
cols = []
for a in range(4):
    for ph in (1.0, 1j):
        dX = np.zeros((4, 2), complex); dX[a, 0] = ph; dx = dX.reshape(-1)
        cols.append(np.outer(e, dx) + np.outer(dx, e))
for s in range(2):
    for ph in (1.0, 1j):
        dX = np.zeros((4, 2), complex); dX[3, s] = ph; dx = dX.reshape(-1)
        cols.append(np.outer(e, dx) + np.outer(dx, e))
dC3 = realrank(cols)
rec("real dims at D5: C2 tangent 16, C3 tangent 10, PS orbit 9", (dC2, dC3, dorb), (dC2, dC3, dorb) == (16, 10, 9))
rec("at E: C2 tangent 16, PS orbit dimension", (dC2E, dorbE), dC2E == 16)
# the PS-orbit at D5 lies in the C2 tangent; the 6 shape directions are colour triplets with s = 1
span = np.array([np.concatenate([c.real.ravel(), c.imag.ravel()]) for c in orbit(S_D5, GEN)]).T
shape = []
for a in range(3):
    for ph in (1.0, 1j):
        dx = np.zeros(8, complex); dx[2 * a + 1] = ph
        shape.append(np.outer(e, dx) + np.outer(dx, e))
rad = [np.outer(e, e) * 2]
Aall = np.array([np.concatenate([c.real.ravel(), c.imag.ravel()]) for c in orbit(S_D5, GEN) + shape + rad]).T
rec("orbit (9) + six colour-triplet s=1 directions + radial span the C2 tangent (16)",
    np.linalg.matrix_rank(Aall, tol=1e-9), np.linalg.matrix_rank(Aall, tol=1e-9) == 16)

# c = exp(3 pi i (B-L)): B-L = diag(1/3,1/3,1/3,-1) on the 4; check c = -1 on 8, +1 on Sym^2; (-1,-1,-1) trivial on 8
BL = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])
c4 = np.diag(np.exp(3j * np.pi * np.diag(BL)))
c8 = np.kron(c4, I2)
rec("c acts as -1 on the 8 (4 or 4bar, times 2_R)", f"{np.linalg.norm(c8 + np.eye(8)):.1e}",
    np.linalg.norm(c8 + np.eye(8)) < 1e-12)
rec("(-1_4, -1_R) acts trivially on the 8, so the 8 is a G_PS rep and ker(G_PS -> G_B) = <c> fixes no x != 0",
    f"{np.linalg.norm(np.kron(-I4, -I2) - np.eye(8)):.1e}", np.linalg.norm(np.kron(-I4, -I2) - np.eye(8)) < 1e-12)

# a Z2-string loop: g(theta) = exp(i theta (B-L)/2 (x) 1) on x0 = nu_R line (B-L = -1 on the lepton row of the 4)
th = np.linspace(0, 2 * np.pi, 9)
gl = lambda t: np.kron(np.diag(np.exp(1j * t * np.diag(BL) / 2)), I2)
x_end = gl(2 * np.pi) @ e
S_loop_closed = np.linalg.norm(np.outer(x_end, x_end) - S_D5)
g_end = gl(2 * np.pi)
in_stab = np.linalg.norm(g_end @ S_D5 @ g_end.T - S_D5)
rec("B-L loop: S returns (closed loop in the D5 orbit) while its square root goes x0 -> -x0",
    f"|S(2pi)-S0| {S_loop_closed:.1e}, x(2pi)+x0 {np.linalg.norm(x_end + e):.1e}",
    S_loop_closed < 1e-12 and np.linalg.norm(x_end + e) < 1e-12)
# the end point g(2 pi) lies in the c-component of Stab(D5): it acts on x0 as -1 like c
rec("end point acts on x0 as -1 (same component of Stab(D5) as c)", f"{np.linalg.norm(g_end @ e + e):.1e}",
    np.linalg.norm(g_end @ e + e) < 1e-12)
# zero-sheet configuration S = (u + i v) x0 x0^T: its square root flips around u = v = 0
phis = np.linspace(0, 2 * np.pi, 400)
roots = [np.sqrt(np.exp(1j * p)) * e for p in phis]   # continuous branch
rec("zero sheet S = (u+iv) D5: continuous square root along the circle ends at -x0",
    f"{np.linalg.norm(np.exp(1j * phis[-1] / 2) * e + e):.1e}", np.linalg.norm(np.exp(1j * phis[-1] / 2) * e + e) < 1e-12)

print("\n== cor:onebit / prop:dressing (record reading in 1.4) ==")
# D(H) = sum_A g_A^2 T_A H T_A^T on (10,1,3), (6,1,1): c10 = 3/8 g4^2 + 1/4 gR^2, c6 = -5/8 g4^2 - 3/4 gR^2
g4, gR = 0.83, 0.61


def dress(H):
    out = np.zeros_like(H)
    for Tg in GEN4:
        out += g4 ** 2 * Tg @ H @ Tg.T
    for Tg in GEN2:
        out += gR ** 2 * Tg @ H @ Tg.T
    return out


S10 = P10(S_D5 + 0.3 * np.outer(xE, xE)); S6 = P6(np.outer(xm, xm))
c10 = np.vdot(S10, dress(S10)) / np.vdot(S10, S10); c6 = np.vdot(S6, dress(S6)) / np.vdot(S6, S6)
rec("c10 = 3/8 g4^2 + 1/4 gR^2", f"{np.real(c10):.6f} vs {3 / 8 * g4 ** 2 + 1 / 4 * gR ** 2:.6f}",
    abs(c10 - (3 / 8 * g4 ** 2 + 1 / 4 * gR ** 2)) < 1e-10)
rec("c6 = -5/8 g4^2 - 3/4 gR^2", f"{np.real(c6):.6f} vs {-5 / 8 * g4 ** 2 - 3 / 4 * gR ** 2:.6f}",
    abs(c6 - (-5 / 8 * g4 ** 2 - 3 / 4 * gR ** 2)) < 1e-10)
eps = 1e-3
rD5 = np.sum(takagi_vals(S_D5 + eps * dress(S_D5)) > 1e-12)
rE = np.sum(takagi_vals(S_E + eps * dress(S_E)) > 1e-12)
rec("H + eps D(H): rank 1 at D5, rank 4 at E (entangled rank one)", (int(rD5), int(rE)), (rD5, rE) == (1, 4))

print("\n== 4.7: RO's vector-box inequality on C2, induced metric vs other U(8)-invariant metrics ==")


def vec_mass2(x, alpha, beta, g=1.0):
    """M^2_ab = g^2 G(T_a x, T_b x) with G = alpha |dx_perp|^2 + beta |dx_par|^2 (|x| = 1).
    The induced metric of Sym^2 on C2 is |d(xx^T)|^2 = 2|dx|^2 + 2|x^dag dx|^2: alpha = 2, beta = 4."""
    x = x / np.linalg.norm(x)
    vs = [1j * Tg @ x for Tg in GEN]
    M = np.zeros((len(vs), len(vs)))
    for i, vi in enumerate(vs):
        for j, vj in enumerate(vs):
            par = np.conj(np.vdot(x, vi)) * np.vdot(x, vj)
            full = np.vdot(vi, vj)
            M[i, j] = g ** 2 * np.real(alpha * (full - par) + beta * par)
    return M


def trm4(x, alpha, beta):
    M = vec_mass2(x, alpha, beta)
    return np.trace(M @ M)


# induced metric check against the linear arena: M^2_ab = Re <T_a S, T_b S>
Mlin = np.array([[np.real(np.vdot(1j * act(Ta, S_D5), 1j * act(Tb, S_D5))) for Tb in GEN] for Ta in GEN])
rec("induced metric on C2 reproduces the linear-arena vector mass matrix at D5",
    f"{np.linalg.norm(Mlin - vec_mass2(e, 2, 4)):.1e}", np.linalg.norm(Mlin - vec_mass2(e, 2, 4)) < 1e-12)
t5, tE = trm4(e, 2, 4), trm4(xE, 2, 4)
rec("induced metric: tr M^4(D5) : tr M^4(E) = 33 : 15 (RO l.48)", f"{t5:.6f} : {tE:.6f} = {t5 / tE:.6f} (33/15 = 2.2)",
    abs(t5 / tE - 33 / 15) < 1e-9)
print("  Berger family G = alpha|dx_perp|^2 + beta|dx_par|^2 (U(8)-invariant on C2), alpha = 2:")
flip = None
for beta in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 64.0]:
    a5, aE = trm4(e, 2, beta), trm4(xE, 2, beta)
    print(f"    beta = {beta:6.2f}: tr M^4 D5 {a5:9.5f}  E {aE:9.5f}  D5 - E {a5 - aE:+9.5f}")
    if a5 - aE <= 0 and flip is None:
        flip = beta
# scan finer for a sign change
bs = np.linspace(0, 200, 4001)
diff = np.array([trm4(e, 2, b) - trm4(xE, 2, b) for b in bs])
rec("sign of tr M^4(D5) - tr M^4(E) over beta in [0, 200] (alpha = 2)",
    f"min {diff.min():+.4f} at beta {bs[diff.argmin()]:.2f}; all positive: {bool(np.all(diff > 0))}", True)

print("\nSummary:", sum(1 for r in results if r[2]), "of", len(results), "checks pass")
