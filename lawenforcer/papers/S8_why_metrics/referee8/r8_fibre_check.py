# r8_fibre_check.py  (referee 8 of S8, 20 Nov 2026; own code, nothing reused from the record's scripts)
#
# Checks the new sentences after Proposition scope:prop:connection of S8 (the densitised fibre connection).
#
# EXPECTED (written before the first run):
#  F1  For random Lorentzian g and several (s, lambda), the Levi-Civita connection of |det g|^s G_lambda on Sym^2(R^4)
#      equals the canonical connection of GL(4)/O(1,3) plus g*alpha(A,B), alpha = t (A^1)(B) + c trA B, with
#      t = s/(2(1+4 lambda)), c = s/2 and the convention (X^Y)Z = G(Y,Z)X - G(X,Z)Y.  So these members lie on the line
#      c = t(1+4 lambda) of S8.  Residual < 1e-9 relative.  With the opposite wedge convention the line would be
#      c = -t(1+4 lambda): the residual of the formula with t -> -t is O(1).
#  F2  The curvature of that connection equals -(1/4) g[[A1,A2],A3] + kappa (G(h2^,h3) h1^ - G(h1^,h3) h2^),
#      kappa = -s^2/(1+4 lambda), h^ the traceless part (S8: "the curvature of the symmetric space ... plus kappa times
#      the constant-curvature tensor of G_lambda on the traceless directions").  Residual < 1e-6 relative.
#  F3  At g = eta, lambda = -1/2, the point values R(X,Y) span 6 dimensions for s = 0 and 36 for s = 1/2 and s = 1
#      (FH: the point curvature spans so(6,3); the rest of so(6,4) comes from derivatives).
#  F4  R(theta X, theta Y) theta Z = theta R(X,Y) Z for the involution theta of the observer u = e_0 and of a boosted
#      observer (S8: "The curvature commutes with the Cartan involution of every observer").
#  F5  The quadratic Casimir J^2 - K^2 of the Lorentz image on so(V,G) has eigenvalues 8 (x9), 4 (x6), 16 (x30):
#      the components (1,1), (1,0)+(0,1), (2,1)+(1,2), so no Lorentz-invariant subspace of dimension 21 exists
#      (no Lorentz-invariant Cartan involution).
#
# Run: py -3.11 r8_fibre_check.py > r8_fibre_check_out.txt

import itertools
import numpy as np

rng = np.random.default_rng(20261120)
np.set_printoptions(precision=5, suppress=True, linewidth=140)

IDX = [(i, j) for i in range(4) for j in range(i, 4)]


def E(i, j):
    m = np.zeros((4, 4))
    m[i, j] = 1.0
    m[j, i] = 1.0
    return m


BASIS = [E(i, j) for (i, j) in IDX]


def coords(h):
    return np.array([h[i, j] for (i, j) in IDX])


def Gl(A, B, lam):
    return np.trace(A @ B) + lam * np.trace(A) * np.trace(B)


def metric(g, s, lam):
    gi = np.linalg.inv(g)
    d = abs(np.linalg.det(g)) ** s
    return np.array([[d * Gl(gi @ a, gi @ b, lam) for b in BASIS] for a in BASIS])


def dmetric(g, s, lam):
    # analytic derivative dM[c][a,b] = d/d x_c M_ab
    gi = np.linalg.inv(g)
    d = abs(np.linalg.det(g)) ** s
    out = np.zeros((10, 10, 10))
    for c, Ec in enumerate(BASIS):
        Xc = gi @ Ec
        for a, Ea in enumerate(BASIS):
            Aa = gi @ Ea
            for b, Eb in enumerate(BASIS):
                Ab = gi @ Eb
                base = Gl(Aa, Ab, lam)
                dbase = (-np.trace(Xc @ Aa @ Ab) - np.trace(Aa @ Xc @ Ab)
                         - lam * (np.trace(Xc @ Aa) * np.trace(Ab) + np.trace(Aa) * np.trace(Xc @ Ab)))
                out[c, a, b] = d * (s * np.trace(Xc) * base + dbase)
    return out


def christoffel(g, s, lam):
    M = metric(g, s, lam)
    Mi = np.linalg.inv(M)
    dM = dmetric(g, s, lam)
    # Gamma^m_ab = 1/2 M^{ml} (d_a M_lb + d_b M_la - d_l M_ab)
    T = np.zeros((10, 10, 10))  # T[l,a,b]
    for l in range(10):
        for a in range(10):
            for b in range(10):
                T[l, a, b] = 0.5 * (dM[a, l, b] + dM[b, l, a] - dM[l, a, b])
    return np.einsum('ml,lab->mab', Mi, T)


def conn_LC(g, s, lam, h, k):
    Gam = christoffel(g, s, lam)
    v = np.einsum('mab,a,b->m', Gam, coords(h), coords(k))
    return sum(v[m] * BASIS[m] for m in range(10))


def conn_formula(g, s, lam, h, k, sign=+1):
    gi = np.linalg.inv(g)
    A, B = gi @ h, gi @ k
    I = np.eye(4)
    t = sign * s / (2 * (1 + 4 * lam))
    c = s / 2
    wedge = Gl(I, B, lam) * A - Gl(A, B, lam) * I        # (A ^ 1)(B), convention (X^Y)Z = G(Y,Z)X - G(X,Z)Y
    alpha = t * wedge + c * np.trace(A) * B
    canon = -0.5 * (h @ gi @ k + k @ gi @ h)
    return canon + g @ alpha


def random_lorentzian():
    while True:
        P = rng.normal(size=(4, 4))
        if abs(np.linalg.det(P)) > 0.3:
            break
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    return P.T @ eta @ P


def rand_sym():
    S = rng.normal(size=(4, 4))
    return S + S.T


print("F1  Levi-Civita connection of |det g|^s G_lambda against canonical + t(A^1) + c trA B")
F1 = True
for (s, lam) in [(0.5, -0.5), (1.0, -0.5), (0.3, -1.3), (0.7, 0.3), (-0.4, -0.5)]:
    g = random_lorentzian()
    worst, worst_flip = 0.0, 0.0
    for _ in range(5):
        h, k = rand_sym(), rand_sym()
        lc = conn_LC(g, s, lam, h, k)
        fo = conn_formula(g, s, lam, h, k)
        ff = conn_formula(g, s, lam, h, k, sign=-1)
        nrm = np.linalg.norm(lc)
        worst = max(worst, np.linalg.norm(lc - fo) / nrm)
        worst_flip = max(worst_flip, np.linalg.norm(lc - ff) / nrm)
    print(f"    s={s:+.2f} lambda={lam:+.2f}: rel. residual {worst:.1e}; with t -> -t: {worst_flip:.2e}")
    F1 = F1 and worst < 1e-9 and worst_flip > 1e-3
print("    F1 holds:", F1)


def curvature(g, s, lam, X, Y, Z, eps=1e-5):
    def Gam(gg, a, b):
        return conn_formula(gg, s, lam, a, b)

    dXGYZ = (Gam(g + eps * X, Y, Z) - Gam(g - eps * X, Y, Z)) / (2 * eps)
    dYGXZ = (Gam(g + eps * Y, X, Z) - Gam(g - eps * Y, X, Z)) / (2 * eps)
    return dXGYZ - dYGXZ + Gam(g, X, Gam(g, Y, Z)) - Gam(g, Y, Gam(g, X, Z))


def curvature_claim(g, s, lam, X, Y, Z):
    gi = np.linalg.inv(g)
    A1, A2, A3 = gi @ X, gi @ Y, gi @ Z

    def hat(h):
        return h - 0.25 * np.trace(gi @ h) * g

    def Gh(h, k):
        return Gl(gi @ h, gi @ k, lam)

    kappa = -s ** 2 / (1 + 4 * lam)
    sym = -0.25 * g @ ((A1 @ A2 - A2 @ A1) @ A3 - A3 @ (A1 @ A2 - A2 @ A1))
    cc = kappa * (Gh(hat(Y), Z) * hat(X) - Gh(hat(X), Z) * hat(Y))
    return sym + cc, sym


print("\nF2  curvature against -(1/4) g[[A1,A2],A3] + kappa (G(h2^,h3) h1^ - G(h1^,h3) h2^), kappa = -s^2/(1+4 lambda)")
F2 = True
for (s, lam) in [(0.5, -0.5), (1.0, -0.5), (0.3, -1.3), (0.7, 0.3)]:
    g = random_lorentzian()
    worst, worst_nok = 0.0, 0.0
    for _ in range(4):
        X, Y, Z = rand_sym(), rand_sym(), rand_sym()
        R = curvature(g, s, lam, X, Y, Z)
        Rc, Rsym = curvature_claim(g, s, lam, X, Y, Z)
        worst = max(worst, np.linalg.norm(R - Rc) / np.linalg.norm(R))
        worst_nok = max(worst_nok, np.linalg.norm(R - Rsym) / np.linalg.norm(R))
    print(f"    s={s:+.2f} lambda={lam:+.2f}: rel. residual {worst:.1e}; without the kappa term {worst_nok:.2e}")
    F2 = F2 and worst < 1e-6
print("    F2 holds:", F2)

eta = np.diag([-1.0, 1.0, 1.0, 1.0])


def curv_matrix(g, s, lam, X, Y):
    # 10x10 matrix of Z -> R(X,Y)Z in the coordinate basis
    return np.array([coords(curvature_claim(g, s, lam, X, Y, Z)[0]) for Z in BASIS]).T


print("\nF3  span of the point values R(X,Y) at g = eta, lambda = -1/2")
F3 = True
for s, expect in [(0.0, 6), (0.5, 36), (1.0, 36)]:
    mats = [curv_matrix(eta, s, -0.5, BASIS[a], BASIS[b]).reshape(-1) for a, b in itertools.combinations(range(10), 2)]
    r = np.linalg.matrix_rank(np.array(mats), tol=1e-9)
    print(f"    s={s}: rank {r} (expected {expect})")
    F3 = F3 and r == expect
print("    F3 holds:", F3)

# observer involution at eta: V_- = shifts h_0i and the conformal mode eta; V_+ its G-orthogonal complement
Meta = metric(eta, 0.0, -0.5)
Bm = np.array([coords(E(0, 1)), coords(E(0, 2)), coords(E(0, 3)), coords(eta)]).T
Pm = Bm @ np.linalg.inv(Bm.T @ Meta @ Bm) @ Bm.T @ Meta
theta = np.eye(10) - 2 * Pm
sigG = np.linalg.eigvalsh(Meta)
print("\n    signature of G_{-1/2} at eta:", int((sigG > 0).sum()), "positive,", int((sigG < 0).sum()), "negative")
print("    theta^2 = 1:", np.allclose(theta @ theta, np.eye(10)), "; theta is a G-isometry:",
      np.allclose(theta.T @ Meta @ theta, Meta))
Gplus = (np.eye(10) + theta) / 2
print("    G on V_+ positive definite:", np.all(np.linalg.eigvalsh(Gplus.T @ Meta @ Gplus + 1e3 * (np.eye(10) - Gplus).T @ (np.eye(10) - Gplus)) > 0))


def lorentz_action(L):
    # h -> L^T h L on covariant 2-tensors (L in O(eta) preserves eta)
    return np.array([coords(L.T @ b @ L) for b in BASIS]).T


bz = 0.7
boost = np.eye(4)
boost[0, 0] = boost[1, 1] = np.cosh(bz)
boost[0, 1] = boost[1, 0] = np.sinh(bz)
rot = np.eye(4)
rot[2, 2] = rot[3, 3] = np.cos(0.4)
rot[2, 3], rot[3, 2] = -np.sin(0.4), np.sin(0.4)
Lam = boost @ rot @ np.array([[np.cosh(0.3), 0, np.sinh(0.3), 0], [0, 1, 0, 0], [np.sinh(0.3), 0, np.cosh(0.3), 0],
                              [0, 0, 0, 1]])
print("    test Lorentz transformation preserves eta:", np.allclose(Lam.T @ eta @ Lam, eta))
Lv = lorentz_action(Lam)
theta_b = Lv @ theta @ np.linalg.inv(Lv)

print("\nF4  R(theta X, theta Y) theta = theta R(X,Y) at g = eta, lambda = -1/2")
F4 = True
for s in [0.5, 1.0]:
    for name, th in [("u = e_0", theta), ("boosted observer", theta_b)]:
        worst = 0.0
        for a, b in itertools.combinations(range(10), 2):
            X = sum(th[m, a] * BASIS[m] for m in range(10))
            Y = sum(th[m, b] * BASIS[m] for m in range(10))
            lhs = curv_matrix(eta, s, -0.5, X, Y) @ th
            rhs = th @ curv_matrix(eta, s, -0.5, BASIS[a], BASIS[b])
            worst = max(worst, np.abs(lhs - rhs).max())
        print(f"    s={s}, {name}: max deviation {worst:.1e}")
        F4 = F4 and worst < 1e-9
print("    F4 holds:", F4)

# F5: Lorentz generators on V, then adjoint action on so(V,G)
gens = []
for (i, j) in [(1, 2), (1, 3), (2, 3)]:            # rotations
    w = np.zeros((4, 4))
    w[i, j], w[j, i] = -1.0, 1.0
    gens.append(("J", w))
for i in [1, 2, 3]:                                 # boosts
    w = np.zeros((4, 4))
    w[0, i] = w[i, 0] = 1.0
    gens.append(("K", w))


def lie_action(w):
    # derivative of h -> exp(tw)^T h exp(tw)
    return np.array([coords(w.T @ b + b @ w) for b in BASIS]).T


Lgen = [(n, lie_action(w)) for n, w in gens]
print("\n    Lorentz generators preserve G:", all(np.allclose(L.T @ Meta + Meta @ L, 0) for _, L in Lgen))
# basis of so(V,G): X with X^T M + M X = 0, i.e. X = M^{-1} S with S antisymmetric
Mi = np.linalg.inv(Meta)
soB = []
for a, b in itertools.combinations(range(10), 2):
    S = np.zeros((10, 10))
    S[a, b], S[b, a] = 1.0, -1.0
    soB.append(Mi @ S)
soB = np.array(soB)                                  # 45 x 10 x 10
flat = soB.reshape(45, -1)
pinv = np.linalg.pinv(flat.T)


def ad_matrix(L):
    cols = [pinv @ (L @ X - X @ L).reshape(-1) for X in soB]
    return np.array(cols).T


AD = {n + str(k): ad_matrix(L) for k, (n, L) in enumerate(Lgen)}
Jm = [ad_matrix(L) for n, L in Lgen if n == "J"]
Km = [ad_matrix(L) for n, L in Lgen if n == "K"]
C1 = -(sum(J @ J for J in Jm)) + sum(K @ K for K in Km)   # J^2 - K^2 with anti-Hermitian conventions
ev = np.round(np.sort(np.linalg.eigvals(C1).real), 6)
vals, cnts = np.unique(ev, return_counts=True)
print("F5  eigenvalues of the Casimir J^2 - K^2 on so(6,4) under the Lorentz image:", dict(zip(vals.tolist(), cnts.tolist())))
F5 = sorted(cnts.tolist()) == [6, 9, 30]
sums = sorted({sum(c) for r in range(4) for c in itertools.combinations([9, 6, 30], r)})
print("    dimensions of Lorentz-invariant subspaces (sums of components):", sums, "; 21 among them:", 21 in sums)
F5 = F5 and (21 not in sums)
print("    F5 holds:", F5)

print("\nSUMMARY: F1", F1, "| F2", F2, "| F3", F3, "| F4", F4, "| F5", F5)
