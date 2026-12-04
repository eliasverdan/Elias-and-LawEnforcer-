"""Referee check of REPORT_A3, written from scratch (does not import a3_checks.py). py -3.11, numpy only."""
import itertools, math
import numpy as np
np.set_printoptions(linewidth=150, precision=4, suppress=True)
eta = np.diag([-1.0, 1, 1, 1]); m = np.linalg.inv(eta)
# basis of V = Sym^2 T*: E_{mu nu}, mu <= nu
pairs = [(a, b) for a in range(4) for b in range(a, 4)]
def Emat(a, b):
    M = np.zeros((4, 4)); M[a, b] = 1; M[b, a] = 1; return M
basis = [Emat(a, b) for a, b in pairs]
def vec(h):      # coordinates of symmetric h in the basis
    return np.array([h[a, b] for a, b in pairs])
def mat(c):
    return sum(ci * B for ci, B in zip(c, basis))
def Gf(h, k):
    return np.trace(m @ h @ m @ k) - 0.5 * np.trace(m @ h) * np.trace(m @ k)
G = np.array([[Gf(x, y) for y in basis] for x in basis])
def sig(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2); return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())
print("signature of G on V:", sig(G))

u = np.array([1.0, 0, 0, 0])
def odot(a, b): return np.outer(a, b) + np.outer(b, a)
Wu = np.array([vec(odot(u, e)) for e in np.eye(4)]).T          # 10 x 4
gram = Wu.T @ G @ Wu
print("Gram of G on u(.)e_mu:\n", gram, " signature:", sig(gram))
print("  m(u,u) =", u @ m @ u, "; check G(u.xi,u.zeta) = 2 m(u,u) m(xi,zeta):", np.allclose(gram, 2 * (u @ m @ u) * m))
# G-orthogonal complement
_, s, Vt = np.linalg.svd(Wu.T @ G); Wp = Vt[4:].T              # 10 x 6
print("complement dim", Wp.shape[1], " signature:", sig(Wp.T @ G @ Wp))
# is the complement = trace-reversed purely spatial tensors?
ok = True
for c in Wp.T:
    h = mat(c); hb = h - 0.5 * eta * np.trace(m @ h); ok &= np.allclose(hb @ (m @ u), 0)
print("complement = {h : trace-reverse has no u-leg}:", ok)
# variants: null k and spacelike n
for nm, k in [("null k", np.array([1.0, 1, 0, 0])), ("spacelike n", np.array([0.0, 1, 0, 0]))]:
    W = np.array([vec(odot(k, e)) for e in np.eye(4)]).T
    g = W.T @ G @ W
    _, _, vt = np.linalg.svd(W.T @ G); rank = np.linalg.matrix_rank(W.T @ G)
    comp = vt[rank:].T
    print(f"  {nm}: block signature {sig(g)}, G-orthogonal space dim {comp.shape[1]} signature {sig(comp.T @ G @ comp)}")

# Lorentz algebra on covectors: X with X^T m + m X = 0
def lor():
    gens = []
    for a, b in itertools.combinations(range(4), 2):
        L = np.zeros((4, 4)); L[a, b] = 1; L[b, a] = -1          # antisymmetric lower-index omega
        gens.append(((a, b), m @ L))                              # X = m omega : X^T m + m X = omega^T + ... check below
    return gens
LG = lor()
for (a, b), X in LG:
    assert np.allclose(X.T @ eta + eta @ X, 0) or np.allclose(X.T @ m + m @ X, 0)
def on_cov_form(X):       # which form is preserved by xi -> X xi ? want m(X xi, zeta) + m(xi, X zeta) = 0
    return np.allclose(X.T @ m + m @ X, 0)
print("generators preserve m on covectors:", all(on_cov_form(X) for _, X in LG))
Ginv = np.linalg.inv(G)
PW = Wu @ np.linalg.inv(gram) @ Wu.T @ G                           # G-orthogonal projector on W_u
def iota(X):
    # u.xi -> u.(X xi) on W_u, zero on the complement
    A = np.zeros((10, 10))
    img = np.array([vec(odot(u, X @ e)) for e in np.eye(4)]).T    # 10 x 4
    coords = np.linalg.inv(gram) @ Wu.T @ G                        # 4 x 10: coordinates of the W_u part
    return img @ coords
def geo(X):
    return np.array([vec(X @ B + B @ X.T) for B in basis]).T
IOT = {ab: iota(X) for ab, X in LG}; GEO = {ab: geo(X) for ab, X in LG}
print("iota in so(V,G):", all(np.allclose(A.T @ G + G @ A, 0) for A in IOT.values()),
      "; geo in so(V,G):", all(np.allclose(A.T @ G + G @ A, 0) for A in GEO.values()))
def is_hom(D):
    okk = True
    for (ab, X), (cd, Y) in itertools.product(LG, LG):
        C = X @ Y - Y @ X
        # expand C in the Lorentz basis
        co = np.linalg.lstsq(np.array([Z.ravel() for _, Z in LG]).T, C.ravel(), rcond=None)[0]
        img = sum(c * D[k] for c, (k, _) in zip(co, LG))
        okk &= np.allclose(D[ab] @ D[cd] - D[cd] @ D[ab], img)
    return okk
print("iota is a Lie homomorphism:", is_hom(IOT), "; geo:", is_hom(GEO))
# basis of so(V,G): G^-1 * antisymmetric
SO = []
for a, b in itertools.combinations(range(10), 2):
    L = np.zeros((10, 10)); L[a, b] = 1; L[b, a] = -1; SO.append(Ginv @ L)
SOm = np.array([A.ravel() for A in SO]).T                           # 100 x 45
def centraliser(gens):
    rows = []
    for Dg in gens:
        rows.append(np.array([(A @ Dg - Dg @ A).ravel() for A in SO]).T)
    Mx = np.vstack(rows)
    _, s, vt = np.linalg.svd(Mx); null = vt[(s > 1e-9).sum():]
    return [sum(c * A for c, A in zip(row, SO)) for row in null]
Cv = centraliser(list(IOT.values()))
kil = np.array([[np.trace(a @ b) for b in Cv] for a in Cv])
p, n, z = sig(kil)
print(f"centraliser of iota in so(6,4): dim {len(Cv)}; trace form: {n} compact, {p} non-compact, {z} null")
print("  kills W_u:", all(np.allclose(A @ Wu, 0) for A in Cv),
      "; preserves W_perp:", all(np.allclose(PW @ A @ Wp, 0) for A in Cv))
Cg = centraliser(list(GEO.values()))
print("centraliser of the geometric so(1,3) in so(6,4): dim", len(Cg))
rot = [GEO[ab] for ab in GEO if 0 not in ab]
Cr = centraliser(rot)
print("centraliser of the geometric rotations: dim", len(Cr))
span = np.array([A.ravel() for A in list(IOT.values()) + list(GEO.values())])
print("dim span(iota, geo) =", np.linalg.matrix_rank(span))
print("iota(rot) - geo(rot) on W_u is zero:", all(np.allclose((IOT[ab] - GEO[ab]) @ Wu, 0) for ab in IOT if 0 not in ab),
      "; iota(boost) - geo(boost) on W_u is zero:", all(np.allclose((IOT[ab] - GEO[ab]) @ Wu, 0) for ab in IOT if 0 in ab))

# ---- Clifford algebra Cl(6,4) with an orthonormal basis adapted to W_u + W_perp
def onb(W):
    g = W.T @ G @ W; w, v = np.linalg.eigh(g); return W @ v / np.sqrt(abs(w)), np.sign(w)
E1, s1 = onb(Wu); E2, s2 = onb(Wp)
E = np.hstack([E1, E2]); sgn = np.concatenate([s1, s2])
assert np.allclose(E.T @ G @ E, np.diag(sgn))
print("adapted orthonormal basis signs: W_u", s1, " W_perp", s2)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)
def kron(*ms):
    out = np.array([[1]], complex)
    for M in ms: out = np.kron(out, M)
    return out
gam = []
for i in range(5):
    gam.append(kron(*([sz] * i + [sx] + [I2] * (4 - i)))); gam.append(kron(*([sz] * i + [sy] + [I2] * (4 - i))))
gl = [g if s > 0 else 1j * g for g, s in zip(gam, sgn)]            # lower-index gammas: {g_a,g_b} = 2 s_ab
for a in range(10):
    for b in range(10):
        assert np.allclose(gl[a] @ gl[b] + gl[b] @ gl[a], 2 * (sgn[a] if a == b else 0) * np.eye(32))
gu = [s * g for g, s in zip(gl, sgn)]                               # upper index
Einv = np.linalg.inv(E)
def spin(A):
    Ap = Einv @ A @ E; Mlow = np.diag(sgn) @ Ap                      # antisymmetric
    assert np.allclose(Mlow, -Mlow.T, atol=1e-9)
    S = np.zeros((32, 32), complex)
    for a in range(10):
        for b in range(10):
            if abs(Mlow[a, b]) > 1e-12: S += 0.25 * Mlow[a, b] * gu[a] @ gu[b]
    return S
# homomorphism check (fix sign convention)
A_, B_ = SO[3], SO[17]
h = np.allclose(spin(A_) @ spin(B_) - spin(B_) @ spin(A_), spin(A_ @ B_ - B_ @ A_))
ah = np.allclose(spin(A_) @ spin(B_) - spin(B_) @ spin(A_), -spin(A_ @ B_ - B_ @ A_))
print("spin map is homomorphism:", h, " anti:", ah)
sg = 1.0 if h else -1.0
Sp = lambda A: sg * spin(A)
assert all(np.allclose(Sp(a) @ Sp(b) - Sp(b) @ Sp(a), Sp(a @ b - b @ a)) for a in SO[:12] for b in SO[20:32])
chi = np.eye(32, dtype=complex)
for g in gl: chi = chi @ g
chi = chi / np.sqrt((chi @ chi)[0, 0]); assert np.allclose(chi @ chi, np.eye(32))
chi4 = np.eye(32, dtype=complex)
for g in gl[:4]: chi4 = chi4 @ g
chi4 = chi4 / np.sqrt((chi4 @ chi4)[0, 0])
chi6 = np.eye(32, dtype=complex)
for g in gl[4:]: chi6 = chi6 @ g
chi6 = chi6 / np.sqrt((chi6 @ chi6)[0, 0])
print("chi10 proportional to chi4 chi6:", np.allclose(chi, chi4 @ chi6) or np.allclose(chi, -chi4 @ chi6))

def casimirs(D):
    """returns operators Q+ = -(N+)^2, Q- = -(N-)^2 on the 32, from so(1,3) images D[(a,b)]."""
    J = [Sp(D[(2, 3)]), Sp(D[(1, 3)]) * -1, Sp(D[(1, 2)])]
    K = [Sp(D[(0, 1)]), Sp(D[(0, 2)]), Sp(D[(0, 3)])]
    best = None
    for signs in itertools.product([1, -1], repeat=3):
        Ks = [s * k for s, k in zip(signs, K)]
        for cf in (1j, -1j):
            Np = [(j + cf * k) / 2 for j, k in zip(J, Ks)]; Nm = [(j - cf * k) / 2 for j, k in zip(J, Ks)]
            comm0 = all(np.allclose(a @ b - b @ a, 0) for a in Np for b in Nm)
            su2 = np.allclose(Np[0] @ Np[1] - Np[1] @ Np[0], Np[2]) or np.allclose(Np[0] @ Np[1] - Np[1] @ Np[0], -Np[2])
            if comm0 and su2:
                best = (Np, Nm); break
        if best: break
    assert best, "no su(2)+su(2) split found"
    Np, Nm = best
    return -sum(a @ a for a in Np), -sum(a @ a for a in Nm), J
def jof(c):
    return (-1 + math.sqrt(1 + 4 * max(c, 0))) / 2
def table(D, label, with_chi6=True):
    Qp, Qm, J = casimirs(D)
    for ch, name in [(1, "16 (chi=+1)"), (-1, "16' (chi=-1)")]:
        P = (np.eye(32) + ch * chi) / 2
        ops = [Qp, Qm] + ([chi6] if with_chi6 else [])
        # joint diagonalisation by a random combination (all commute and are diagonalisable)
        rng = np.random.default_rng(0); co = rng.normal(size=len(ops))
        H = sum(c * o for c, o in zip(co, ops))
        w, v = np.linalg.eig(P @ H @ P + (1 - 1) * P)
        # restrict to image of P
        wP, vP = np.linalg.eigh(P)
        Bs = vP[:, wP > 0.5]
        res = {}
        Hs = [np.linalg.pinv(Bs) @ o @ Bs for o in ops]
        Hc = sum(c * o for c, o in zip(co, Hs))
        ww, vv = np.linalg.eig(Hc)
        vinv = np.linalg.inv(vv)
        for i in range(len(ww)):
            vals = tuple(round((vinv @ o @ vv)[i, i].real, 6) for o in Hs)
            key = (round(jof(vals[0]), 3), round(jof(vals[1]), 3)) + ((int(round(vals[2])),) if with_chi6 else ())
            res[key] = res.get(key, 0) + 1
        print(f"  {label}: {name}: (j+, j-" + (", Gamma_6" if with_chi6 else "") + ") : multiplicity ->",
              {k: v for k, v in sorted(res.items())})
print("VECTOR EMBEDDING iota_u: content of the half-spin modules (multiplicity = dimension of the joint eigenspace;")
print("  divide by (2j+ +1)(2j- +1) for the number of copies)")
table(IOT, "iota")
print("GEOMETRIC ACTION:")
table(GEO, "geo", with_chi6=False)
# rotations only, geometric: spin content of the 16
Qp, Qm, J = casimirs(GEO)
J2 = -sum(j @ j for j in J)
P = (np.eye(32) + chi) / 2
w = np.linalg.eigvals(P @ J2 @ P); w = np.round(w.real, 4)
vals, cnt = np.unique(w, return_counts=True)
print("  geometric rotations on the 32 projected to the 16: J^2 eigenvalue: multiplicity (16 zeros are the 16'):",
      dict(zip(vals, cnt)))
# so(5) Casimir of the compact part of the centraliser on the 16
comp = []
kw, kv = np.linalg.eigh(kil)
for i in range(len(Cv)):
    if kw[i] < -1e-9: comp.append(sum(c * A for c, A in zip(kv[:, i], Cv)))
print("compact generators in centraliser:", len(comp), "(so(5) has 10)")
# normalise so that the Casimir on the 5-vector is 4 (so(5) vector: C = n-1 = 4 with -sum T^2, tr norm -2)
Cas10 = -sum(A @ A / (-np.trace(A @ A) / 2) for A in comp)
print("  so(5) Casimir on V eigenvalues:", dict(zip(*np.unique(np.round(np.linalg.eigvals(Cas10).real, 4), return_counts=True))))
CasS = -sum(Sp(A) @ Sp(A) / (-np.trace(A @ A) / 2) for A in comp)
print("  so(5) Casimir on the 32-dim spinor:", dict(zip(*np.unique(np.round(np.linalg.eigvals(CasS).real, 4), return_counts=True))),
      "(spinor 4 of so(5): 5/2)")
# number of non-compact generators of so(6,4) by type relative to so(W_u)+so(W_perp)
print("non-compact count: so(1,3):3, so(5,1):5, mixed 4x6=24 of which non-compact = (1*1 + 3*5) =", 1 * 1 + 3 * 5,
      " total", 3 + 5 + 16)
