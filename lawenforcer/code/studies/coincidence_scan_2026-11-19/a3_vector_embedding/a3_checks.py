# A3 check: the "vector embedding" of so(1,3) on the block W_u = u (.) T* of V = Sym^2(R^{1,3}), DeWitt form at
# lambda = -1/2.  Run: py -3.11 a3_checks.py > a3_checks_output.txt
# Conventions: eta = diag(-1,1,1,1); covariant tensors h_{mu nu}; G(h,h') = tr(m h m h') - 1/2 tr(m h) tr(m h'),
# m = eta^{-1}.  A Lorentz generator X acts on vectors (X^T eta + eta X = 0), on covectors by xi -> -X^T xi and on
# symmetric covariant two-tensors by h -> -(X^T h + h X)  (the geometric action).
import itertools
import numpy as np
from collections import Counter

np.set_printoptions(precision=4, suppress=True, linewidth=140)
rng = np.random.default_rng(20261119)
eta = np.diag([-1.0, 1, 1, 1])
m = np.linalg.inv(eta)
NPASS = 0
NFAIL = 0


def check(name, ok):
    global NPASS, NFAIL
    if ok:
        NPASS += 1
    else:
        NFAIL += 1
    print(("PASS  " if ok else "FAIL  ") + name)


# ---------- V and G ----------
pairs = [(i, j) for i in range(4) for j in range(i, 4)]


def vec(h):  # symmetric 4x4 -> R^10 (independent components)
    return np.array([h[i, j] for (i, j) in pairs])


def mat(v):
    h = np.zeros((4, 4))
    for c, (i, j) in zip(v, pairs):
        h[i, j] = c
        h[j, i] = c
    return h


def Gform(h1, h2):
    return np.trace(m @ h1 @ m @ h2) - 0.5 * np.trace(m @ h1) * np.trace(m @ h2)


E = [mat(np.eye(10)[a]) for a in range(10)]
G = np.array([[Gform(E[a], E[b]) for b in range(10)] for a in range(10)])


def sig(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return (int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum()))


print("=== 1. V, G, the block W_u and its complement ===")
print("signature of G on V (pos, neg, null):", sig(G))
check("G has signature (6,4)", sig(G) == (6, 4, 0))


def odot(a, b):
    return np.outer(a, b) + np.outer(b, a)


def block(k):
    """columns: k (.) e_mu in R^10 ; e_mu the coordinate covectors"""
    return np.array([vec(odot(k, np.eye(4)[mu])) for mu in range(4)]).T


def restrict(B):
    return B.T @ G @ B


def perp(B):
    # G-orthogonal complement of the column span of B
    A = B.T @ G
    u_, s_, vt = np.linalg.svd(A)
    r = int((s_ > 1e-10).sum())
    return vt[r:].T


u = np.array([1.0, 0, 0, 0])  # covector u_mu, m(u,u) = -1
Wu = block(u)
gW = restrict(Wu)
print("Gram of G on W_u in the basis u(.)e_mu:\n", gW)
print("2 m(u,u) m =\n", 2 * (u @ m @ u) * m)
check("xi -> u(.)xi is conformal: G(u.xi,u.zeta) = 2 m(u,u) m(xi,zeta)", np.allclose(gW, 2 * (u @ m @ u) * m))
print("signature of W_u:", sig(gW), "  (m itself has", sig(m), ")")
check("W_u has signature (1,3)", sig(gW) == (1, 3, 0))
Wp = perp(Wu)
print("dim W_u^perp =", Wp.shape[1], " signature:", sig(restrict(Wp)))
check("W_u^perp has dimension 6 and signature (5,1)", Wp.shape[1] == 6 and sig(restrict(Wp)) == (5, 1, 0))
check("V = W_u (+) W_u^perp (W_u nondegenerate)", np.linalg.matrix_rank(np.hstack([Wu, Wp])) == 10)


# identify W_u^perp: h with trace-reversed part purely spatial
def trrev(h):
    return h - 0.5 * eta * np.trace(m @ h)


ok = True
for c in Wp.T:
    hb = trrev(mat(c))
    ok &= np.allclose(hb[0, :], 0)
check("W_u^perp = { h : trace-reverse(h) is purely spatial }  (hbar(u,.) = 0)", ok)
# explicit basis: hbar = s (spatial symmetric), h = s - 1/2 eta tr(s)
spat = []
for (i, j) in [(1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)]:
    s = np.zeros((4, 4))
    s[i, j] = s[j, i] = 1
    spat.append(vec(s - 0.5 * eta * np.trace(m @ s)))
Sp = np.array(spat).T
check("the six h = s - (1/2) eta tr s span W_u^perp", np.allclose(Wu.T @ G @ Sp, 0) and np.linalg.matrix_rank(Sp) == 6)
gS = restrict(Sp)
print("G on W_u^perp in the basis s = e11,e22,e33,e12,e13,e23 (trace-reversed):\n", gS)
check("there G = tr(s^2) - (1/2)(tr s)^2 : positive on the 5 traceless, negative on the trace",
      np.allclose(gS[:3, :3], np.eye(3) - 0.5 * np.ones((3, 3))) and np.allclose(gS[3:, 3:], 2 * np.eye(3)))
# relation to the observer's polarisation of S8 (V_- = shifts + conformal mode eta, V_+ = traceless spatial + lapse-like)
lapse = vec(np.diag([1.0, 1 / 3, 1 / 3, 1 / 3]))
conf = vec(eta)
uu = vec(odot(u, u))
strace = vec(np.diag([0.0, 1, 1, 1]) - 0.5 * eta * 3)
print("G(u.u,u.u) =", uu @ G @ uu, "  G(lapse,lapse) =", lapse @ G @ lapse, "  G(eta,eta) =", conf @ G @ conf,
      "  G(strace,strace) =", strace @ G @ strace)
print("G(u.u, eta) =", uu @ G @ conf, "  G(u.u, lapse) =", uu @ G @ lapse, " G(strace, lapse) =", strace @ G @ lapse,
      " G(strace, eta) =", strace @ G @ conf)
c2 = np.linalg.lstsq(np.array([lapse, conf]).T, uu, rcond=None)
print("u.u in the basis (lapse-like, conformal):", c2[0], " residual", np.linalg.norm(np.array([lapse, conf]).T @ c2[0] - uu))
check("u(.)u is NOT the lapse-like mode: it has a component along the conformal mode (G(u.u,eta) != 0)",
      abs(uu @ G @ conf) > 1e-9)

# ---------- 2. the vector embedding ----------
print()
print("=== 2. The vector embedding, its centraliser ===")


def lor_gen():
    """rotations J1..J3 and boosts K1..K3 as matrices on vectors"""
    gens = []
    for (i, j) in [(2, 3), (3, 1), (1, 2)]:
        X = np.zeros((4, 4))
        X[i, j] = -1
        X[j, i] = 1
        gens.append(X)
    for i in [1, 2, 3]:
        X = np.zeros((4, 4))
        X[0, i] = 1
        X[i, 0] = 1
        gens.append(X)
    return gens


LG = lor_gen()
for X in LG:
    assert np.allclose(X.T @ eta + eta @ X, 0)


def geo(X):
    """geometric action on V = R^10"""
    return np.array([vec(-(X.T @ E[a] + E[a] @ X)) for a in range(10)]).T


def vecemb(X, k, Wk=None, Wkp=None):
    """act on k(.)xi by k(.)(X.xi), X.xi = -X^T xi ; zero on the G-complement"""
    Wk = block(k) if Wk is None else Wk
    Wkp = perp(Wk) if Wkp is None else Wkp
    B = np.hstack([Wk, Wkp])
    Binv = np.linalg.inv(B)
    A4 = -X.T  # matrix on covector components: columns = images of e_mu
    M = np.zeros((10, 10))
    M[:4, :4] = A4
    return B @ M @ Binv


def in_so(A):
    return np.allclose(A.T @ G + G @ A, 0)


def comm(A, B):
    return A @ B - B @ A


GEO = [geo(X) for X in LG]
VEC = [vecemb(X, u) for X in LG]
check("geometric generators lie in so(V,G)", all(in_so(A) for A in GEO))
check("vector-embedding generators lie in so(V,G)", all(in_so(A) for A in VEC))


def same_brackets(REP):
    ok = True
    for a in range(6):
        for b in range(6):
            c = comm(LG[a], LG[b])
            # expand c in LG
            coef = np.linalg.lstsq(np.array([x.flatten() for x in LG]).T, c.flatten(), rcond=None)[0]
            ok &= np.allclose(comm(REP[a], REP[b]), sum(coef[i] * REP[i] for i in range(6)))
    return ok


check("geometric action is a representation of so(1,3)", same_brackets(GEO))
check("vector embedding is a representation of so(1,3) (a subalgebra of so(6,4))", same_brackets(VEC))

# basis of so(V,G): A = S G with S antisymmetric  (A^T G + G A = 0  <=>  G A antisymmetric)
Ginv = np.linalg.inv(G)
SO = []
for a in range(10):
    for b in range(a + 1, 10):
        S = np.zeros((10, 10))
        S[a, b] = 1
        S[b, a] = -1
        SO.append(Ginv @ S)
assert all(in_so(A) for A in SO) and len(SO) == 45


def centraliser(gens):
    rows = []
    for g_ in gens:
        rows.append(np.array([comm(A, g_).flatten() for A in SO]).T)
    Mx = np.vstack(rows)
    u_, s_, vt = np.linalg.svd(Mx)
    r = int((s_ > 1e-9).sum())
    return [sum(c[i] * SO[i] for i in range(45)) for c in vt[r:]]


def killing_like_sig(alg):
    # trace form tr(XY) on the defining rep: negative on compact, positive on non-compact generators
    Kf = np.array([[np.trace(a @ b) for b in alg] for a in alg])
    p, n, z = sig(Kf)
    return {"noncompact": p, "compact": n, "null": z}


Cv = centraliser(VEC)
print("centraliser of the vector embedding in so(6,4): dim", len(Cv), " trace-form:", killing_like_sig(Cv))
Pw = Wu @ np.linalg.inv(Wu.T @ G @ Wu) @ Wu.T @ G  # G-orthogonal projector onto W_u
check("centraliser has dimension 15", len(Cv) == 15)
check("every centraliser element kills W_u and preserves W_u^perp (it is so(W_u^perp))",
      all(np.allclose(A @ Wu, 0) and np.allclose(Pw @ A, 0) for A in Cv))
check("centraliser = so(5,1): 10 compact + 5 non-compact generators",
      killing_like_sig(Cv) == {"noncompact": 5, "compact": 10, "null": 0})
Cg = centraliser(GEO)
print("centraliser of the GEOMETRIC Lorentz action in so(6,4): dim", len(Cg))
check("geometric action has zero centraliser in so(6,4)", len(Cg) == 0)
Cgr = centraliser(GEO[:3])
print("centraliser of the geometric ROTATIONS (observer u) in so(6,4): dim", len(Cgr), killing_like_sig(Cgr) if Cgr else "")
Cvr = centraliser(VEC[:3])
print("centraliser of the vector-embedding rotations in so(6,4): dim", len(Cvr), killing_like_sig(Cvr))

# ---------- spinors ----------
print()
print("=== 2b. The 16 and 16' under so(1,3)_vec + so(5,1): explicit matrices ===")
# orthonormal basis adapted to W_u (+) W_perp
def orthonormalise(B):
    g = B.T @ G @ B
    w, P = np.linalg.eigh(g)
    Q = B @ P / np.sqrt(abs(w))
    return Q, np.sign(w)


Q1, s1 = orthonormalise(Wu)
Q2, s2 = orthonormalise(Wp)
Q = np.hstack([Q1, Q2])
sgn = np.concatenate([s1, s2])
assert np.allclose(Q.T @ G @ Q, np.diag(sgn))
print("signs of the adapted orthonormal basis (first four span W_u):", sgn)
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0 + 0j, -1])
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for x in ms:
        out = np.kron(out, x)
    return out


gam = []
for p in range(5):
    gam.append(kron(*([sz] * p + [sx] + [I2] * (4 - p))))
    gam.append(kron(*([sz] * p + [sy] + [I2] * (4 - p))))
cl = [g_ if s > 0 else 1j * g_ for g_, s in zip(gam, sgn)]  # c(q_a)^2 = sgn_a
ok = True
for a in range(10):
    for b in range(10):
        ok &= np.allclose(cl[a] @ cl[b] + cl[b] @ cl[a], 2 * (sgn[a] if a == b else 0) * np.eye(32))
check("Clifford relations c(v)c(w)+c(w)c(v) = 2G(v,w) in the adapted basis", ok)
Qinv = np.linalg.inv(Q)


def cliff(v):
    comp = Qinv @ v
    return sum(comp[a] * cl[a] for a in range(10))


def spin(A):
    """spin lift: [spin(A), c(v)] = c(A v)"""
    Ab = Qinv @ A @ Q  # components in orthonormal basis, A q_b = sum_a Ab[a,b] q_a
    out = np.zeros((32, 32), complex)
    for a in range(10):
        for b in range(10):
            # (A G^-1)^{ab} = Ab[a,b]*sgn[b]
            out += 0.25 * Ab[a, b] * sgn[b] * cl[a] @ cl[b]
    return out


ok = True
for A in VEC + GEO:
    S_ = spin(A)
    for _ in range(3):
        v = rng.normal(size=10)
        ok &= np.allclose(comm(S_, cliff(v)), cliff(A @ v))
check("spin lift satisfies [S(A), c(v)] = c(Av)", ok)
Gam10 = np.eye(32, dtype=complex)
for g_ in gam:
    Gam10 = Gam10 @ g_
Gam10 = Gam10 / np.sqrt((Gam10 @ Gam10)[0, 0])
Gam4 = cl[0] @ cl[1] @ cl[2] @ cl[3]
Gam4 = Gam4 / np.sqrt((Gam4 @ Gam4)[0, 0])
Gam6 = cl[4] @ cl[5] @ cl[6] @ cl[7] @ cl[8] @ cl[9]
Gam6 = Gam6 / np.sqrt((Gam6 @ Gam6)[0, 0])
check("Gamma_10 = +-Gamma_4(W_u) Gamma_6(W_perp)", np.allclose(Gam10, Gam4 @ Gam6) or np.allclose(Gam10, -Gam4 @ Gam6))


def half(sign):
    w, P = np.linalg.eigh(Gam10)
    return P[:, np.isclose(w, sign)]


def lorentz_content(REP, P):
    """(a,b) content with multiplicities of a so(1,3) rep REP (list J1..3,K1..3 as 10x10) on the half-spin space P"""
    Sg = [P.conj().T @ spin(A) @ P for A in REP]
    return ab_content(Sg)


def ab_content(Sg):
    J = [1j * x for x in Sg[:3]]
    K = [1j * x for x in Sg[3:]]
    A = [(J[i] + 1j * K[i]) / 2 for i in range(3)]
    B = [(J[i] - 1j * K[i]) / 2 for i in range(3)]
    A2 = sum(x @ x for x in A)
    B2 = sum(x @ x for x in B)
    assert np.allclose(comm(A2, B2), 0, atol=1e-8)
    # joint eigenvalues
    Mx = A2 + np.pi * B2
    w, R = np.linalg.eig(Mx)
    Ri = np.linalg.inv(R)
    a2 = np.real(np.diag(Ri @ A2 @ R))
    b2 = np.real(np.diag(Ri @ B2 @ R))
    cnt = Counter()
    for x, y in zip(a2, b2):
        a = (-1 + np.sqrt(1 + 4 * x)) / 2
        b = (-1 + np.sqrt(1 + 4 * y)) / 2
        cnt[(round(float(a), 3), round(float(b), 3))] += 1
    out = {}
    for (a, b), n in sorted(cnt.items()):
        d = int(round((2 * a + 1) * (2 * b + 1)))
        out[(a, b)] = n / d
    return out


P16 = half(+1)
P16b = half(-1)
for nm, P in [("16  (Gamma_10 = +1)", P16), ("16' (Gamma_10 = -1)", P16b)]:
    print(nm)
    cv = lorentz_content(VEC, P)
    cg = lorentz_content(GEO, P)
    print("   vector embedding : (a,b) -> multiplicity", cv)
    print("   geometric action : (a,b) -> multiplicity", cg)
    # correlation with so(5,1) chirality
    g4 = P.conj().T @ Gam4 @ P
    g6 = P.conj().T @ Gam6 @ P
    Sg = [P.conj().T @ spin(A) @ P for A in VEC]
    for s6 in (+1, -1):
        w, R = np.linalg.eigh((g6 + g6.conj().T) / 2)
        Rs = R[:, np.isclose(w, s6)]
        sub = [Rs.conj().T @ x @ Rs for x in Sg]
        print("   so(5,1) chirality Gamma_6 = %+d : dimension %d, Lorentz content (vector embedding)" % (s6, Rs.shape[1]),
              ab_content(sub))
check("16 under the vector embedding is spin 1/2 only: 4 x (1/2,0) + 4 x (0,1/2)",
      lorentz_content(VEC, P16) == {(0.0, 0.5): 4.0, (0.5, 0.0): 4.0})
check("16' under the vector embedding: 4 x (1/2,0) + 4 x (0,1/2)",
      lorentz_content(VEC, P16b) == {(0.0, 0.5): 4.0, (0.5, 0.0): 4.0})
check("16 under the geometric action: (3/2,1/2) + (1/2,3/2), once each",
      lorentz_content(GEO, P16) == {(0.5, 1.5): 1.0, (1.5, 0.5): 1.0})

# centraliser on the 16: so(5,1) acts on each multiplicity space C^4 irreducibly; compact part so(5) = sp(2)
print()
print("--- centraliser so(5,1) on the 16 ---")
Wpo = Q2  # orthonormal basis of W_perp, signs s2
print("signs on W_perp:", s2)
pos = [4 + i for i in range(6) if s2[i] > 0]
neg = [4 + i for i in range(6) if s2[i] < 0]


def so_basis_idx(a, b):
    # generator rotating q_a, q_b in orthonormal basis: A q_b = q_a * sgn..., use spin directly: (1/2) c_a c_b
    return 0.5 * cl[a] @ cl[b]


so5 = [so_basis_idx(a, b) for a, b in itertools.combinations(pos, 2)]
boost5 = [so_basis_idx(a, neg[0]) for a in pos]
Svec = [spin(A) for A in VEC]
check("spin(so(5,1)) commutes with spin(vector so(1,3))",
      all(np.allclose(comm(x, y), 0) for x in so5 + boost5 for y in Svec))
for nm, P in [("16", P16), ("16'", P16b)]:
    g6 = P.conj().T @ Gam6 @ P
    w, R = np.linalg.eigh((g6 + g6.conj().T) / 2)
    for s6 in (+1, -1):
        Rs = P @ R[:, np.isclose(w, s6)]
        # quadratic Casimir of so(5) (anti-Hermitian generators): -sum X^2
        C5 = -sum(Rs.conj().T @ x @ x @ Rs for x in so5)
        ev = np.round(np.real(np.linalg.eigvals(C5)), 6)
        # commutant of so(5) x so(1,3)_vec on this 8-dim space
        ops = [Rs.conj().T @ x @ Rs for x in so5 + Svec]
        rows = []
        for o in ops:
            rows.append(np.kron(np.eye(8), o) - np.kron(o.T, np.eye(8)))
        ns = 64 - np.linalg.matrix_rank(np.vstack(rows), tol=1e-9)
        ops2 = [Rs.conj().T @ x @ Rs for x in so5]
        rows = [np.kron(np.eye(8), o) - np.kron(o.T, np.eye(8)) for o in ops2]
        ns2 = 64 - np.linalg.matrix_rank(np.vstack(rows), tol=1e-9)
        print("  %s, Gamma_6=%+d: dim 8; so(5) Casimir eigenvalues %s (the 4 of Sp(2) has 5/2);"
              " commutant dim of so(5)+so(1,3): %d ; of so(5) alone: %d (=4 means 2 copies of one irreducible 4)"
              % (nm, s6, sorted(set(ev)), ns, ns2))
# are the two 4's of so(5) inside the 16 equivalent as so(5)-modules?  intertwiner dimension between Gamma6=+ and -
P = P16
g6 = P.conj().T @ Gam6 @ P
w, R = np.linalg.eigh((g6 + g6.conj().T) / 2)
Rp = P @ R[:, np.isclose(w, 1)]
Rm = P @ R[:, np.isclose(w, -1)]
rows = []
for x in so5:
    a = Rp.conj().T @ x @ Rp
    b = Rm.conj().T @ x @ Rm
    rows.append(np.kron(np.eye(8), a) - np.kron(b.T, np.eye(8)))
nint = 64 - np.linalg.matrix_rank(np.vstack(rows), tol=1e-9)
rows5 = list(rows)
for x in boost5:
    a = Rp.conj().T @ x @ Rp
    b = Rm.conj().T @ x @ Rm
    rows5.append(np.kron(np.eye(8), a) - np.kron(b.T, np.eye(8)))
nint51 = 64 - np.linalg.matrix_rank(np.vstack(rows5), tol=1e-9)
print("  intertwiners between the Gamma_6=+1 and Gamma_6=-1 halves of the 16: under so(5): %d ; under so(5,1): %d" % (nint, nint51))
check("under the compact so(5)=sp(2) the two halves of the 16 are equivalent (vector-like); under so(5,1) they are not",
      nint == 4 and nint51 == 0)
# rank of the centraliser and of its compact part (Cartan: commuting semisimple elements)
print("  rank so(5,1) = 3, rank of its maximal compact so(5) = 2 [L]; su(3)+su(2)+u(1) has rank 4.")

# ---------- 3. comparison with the geometric action ----------
print()
print("=== 3. Vector embedding versus the geometric action ===")
names = ["J1", "J2", "J3", "K1", "K2", "K3"]
Pp = np.eye(10) - Pw
for nme, Ag, Av in zip(names, GEO, VEC):
    D = Ag - Av
    onW = np.linalg.norm((Ag - Av) @ Wu)
    presW = np.linalg.norm(Pp @ Ag @ Wu)
    DinC = np.allclose(D @ Wu, 0) and np.allclose(Pw @ D @ Wp, 0)
    print("  %s: |(geo-vec) on W_u| = %.3f ; |geo maps W_u out of W_u| = %.3f ; geo-vec lies in so(W_perp): %s ; |geo on W_perp| = %.3f"
          % (nme, onW, presW, DinC, np.linalg.norm(Ag @ Wp)))
check("rotations fixing u: geo = vec on W_u, and geo - vec lies in the centraliser so(W_perp)",
      all(np.allclose((GEO[i] - VEC[i]) @ Wu, 0) and np.allclose(Pw @ (GEO[i] - VEC[i]), 0) for i in range(3)))
check("boosts: the geometric action does not preserve W_u, so geo - vec is not in the centraliser",
      all(np.linalg.norm(Pp @ GEO[i] @ Wu) > 0.1 for i in range(3, 6)))
Drot = [GEO[i] - VEC[i] for i in range(3)]
ok = np.allclose(comm(Drot[0], Drot[1]), Drot[2]) or np.allclose(comm(Drot[0], Drot[1]), -Drot[2])
check("the rotation twist phi(J) = geo(J) - vec(J) is a homomorphism so(3) -> so(W_perp)", ok)
C3 = -sum(d @ d for d in Drot)
ev = np.round(np.linalg.eigvalsh((G @ C3 + (G @ C3).T) / 2 * 0 + 0) if False else np.real(np.linalg.eigvals(C3)), 6)
print("  Casimir j(j+1) of the twist so(3) on V:", Counter(ev.tolist()), " (0: the four of W_u and one spatial scalar; 6: spin two)")
# no part of the geometric algebra coincides with a part of the vector algebra beyond rotations?
Mx = np.array([a.flatten() for a in GEO + VEC]).T
print("  dim span(geo) + span(vec) =", np.linalg.matrix_rank(Mx), " => intersection dimension", 12 - np.linalg.matrix_rank(Mx))
check("the two so(1,3) subalgebras of so(6,4) intersect only in 0", np.linalg.matrix_rank(Mx) == 12)
# is the vector so(1,3) inside the algebra generated by geo and its centraliser? centraliser of geo is 0, so no twist.
# Lorentz content of V itself
def content_V(REP):
    J = [1j * x for x in REP[:3]]
    K = [1j * x for x in REP[3:]]
    A = [(J[i] + 1j * K[i]) / 2 for i in range(3)]
    B = [(J[i] - 1j * K[i]) / 2 for i in range(3)]
    A2 = sum(x @ x for x in A)
    B2 = sum(x @ x for x in B)
    w, R = np.linalg.eig(A2 + np.pi * B2)
    Ri = np.linalg.inv(R)
    cnt = Counter()
    for x, y in zip(np.real(np.diag(Ri @ A2 @ R)), np.real(np.diag(Ri @ B2 @ R))):
        cnt[(round(float((-1 + np.sqrt(1 + 4 * x)) / 2), 3), round(float((-1 + np.sqrt(1 + 4 * y)) / 2), 3))] += 1
    return {k: v / int(round((2 * k[0] + 1) * (2 * k[1] + 1))) for k, v in sorted(cnt.items())}


print("  V under the geometric action:", content_V(GEO))
print("  V under the vector embedding:", content_V(VEC))
check("V: geometric (1,1)+(0,0); vector (1/2,1/2)+6(0,0): the two actions are not conjugate in O(6,4)",
      content_V(GEO) == {(0.0, 0.0): 1.0, (1.0, 1.0): 1.0} and content_V(VEC) == {(0.0, 0.0): 6.0, (0.5, 0.5): 1.0})

# ---------- 4. dependence on u ----------
print()
print("=== 4. Dependence on u; the adjoint; charged spin two ===")


def expm(X, n=40):
    out = np.eye(X.shape[0])
    term = np.eye(X.shape[0])
    for k in range(1, n):
        term = term @ X / k
        out = out + term
    return out


Xb = 0.7 * LG[3] + 0.3 * LG[5] + 0.4 * LG[1]
Lam = expm(Xb)  # Lorentz transformation on vectors
assert np.allclose(Lam.T @ eta @ Lam, eta)
rho = expm(geo(Xb))  # its geometric action on V
u2 = np.linalg.inv(Lam).T @ u  # transformed covector
check("geometric action maps W_u to W_{Lambda u}", np.linalg.matrix_rank(np.hstack([rho @ Wu, block(u2)]), tol=1e-9) == 4)
ok = True
for X in LG:
    lhs = vecemb(Lam @ X @ np.linalg.inv(Lam), u2)
    rhs = rho @ vecemb(X, u) @ np.linalg.inv(rho)
    ok &= np.allclose(lhs, rhs)
check("covariance: iota_{Lambda u}(Lambda X Lambda^-1) = rho(Lambda) iota_u(X) rho(Lambda)^-1", ok)
VEC2 = [vecemb(X, u2) for X in LG]
r = np.linalg.matrix_rank(np.array([a.flatten() for a in VEC + VEC2]).T)
print("  dim(span iota_u + span iota_u') for a boosted u' =", r)
check("the subalgebra iota_u(so(1,3)) depends on u (a boosted observer gives a different subalgebra)", r > 6)
# invariance under the geometric rotations fixing u
ok = all(np.allclose(comm(GEO[i], VEC[j]) , sum(c * VEC[k] for k, c in enumerate(
    np.linalg.lstsq(np.array([x.flatten() for x in LG]).T, comm(LG[i], LG[j]).flatten(), rcond=None)[0])))
    for i in range(3) for j in range(6))
check("iota_u is equivariant under the geometric rotations fixing u (stabiliser of u)", ok)
ok = all(np.allclose(comm(GEO[i], VEC[j]), sum(c * VEC[k] for k, c in enumerate(
    np.linalg.lstsq(np.array([x.flatten() for x in LG]).T, comm(LG[i], LG[j]).flatten(), rcond=None)[0])))
    for i in range(3, 6) for j in range(6))
check("iota_u is NOT equivariant under the geometric boosts", not ok)

# relation with the observer's K-reduction: which vector generators are compact for S8's observer polarisation
Bneg = np.array([vec(odot(u, np.eye(4)[i])) for i in (1, 2, 3)] + [conf]).T  # shifts + conformal mode
Bpos = perp(Bneg)
check("S8 observer polarisation: V_- = shifts + eta is negative definite, complement positive",
      sig(restrict(Bneg)) == (0, 4, 0) and sig(restrict(Bpos)) == (6, 0, 0))
Pneg = Bneg @ np.linalg.inv(Bneg.T @ G @ Bneg) @ Bneg.T @ G
Rinv = np.eye(10) - 2 * Pneg
for nme, A in zip(names, VEC):
    print("  %s: commutes with S8's observer involution R: %s" % (nme, np.allclose(comm(A, Rinv), 0)))
# the polarisation adapted to W_u: V_- = shifts + spatial-trace direction, V_+ = u.u + traceless spatial
Bneg2 = np.array([vec(odot(u, np.eye(4)[i])) for i in (1, 2, 3)] + [strace]).T
Pneg2 = Bneg2 @ np.linalg.inv(Bneg2.T @ G @ Bneg2) @ Bneg2.T @ G
R2 = np.eye(10) - 2 * Pneg2
check("W_u-adapted polarisation (V_- = shifts + trace-reversed spatial trace) is a polarisation",
      sig(restrict(Bneg2)) == (0, 4, 0) and sig(restrict(perp(Bneg2))) == (6, 0, 0))
print("  with the W_u-adapted involution: rotations compact", all(np.allclose(comm(A, R2), 0) for A in VEC[:3]),
      "; boosts anticommute (non-compact, in the (6,2,2) coset):", all(np.allclose(A @ R2 + R2 @ A, 0) for A in VEC[3:]))
check("vector rotations lie in so(V_-) = so(4) of the W_u-adapted polarisation",
      all(np.allclose(A @ perp(Bneg2), 0) for A in VEC[:3]))
check("vector rotations lie in k for S8's observer polarisation too (they kill both rotation scalars)",
      all(np.allclose(comm(A, Rinv), 0) for A in VEC[:3]))
check("vector boosts anticommute with the W_u-adapted involution but NOT with S8's observer involution",
      all(np.allclose(A @ R2 + R2 @ A, 0) for A in VEC[3:]) and not any(np.allclose(A @ Rinv + Rinv @ A, 0) for A in VEC[3:]))
# the rotation twist on the spinors: phi(so(3)) acts on the 4 of Sp(2) as spin 3/2 (principal so(3) in so(5))
Sphi = [spin(d) for d in Drot]
Cphi = -sum(P16.conj().T @ x @ x @ P16 for x in Sphi)
evphi = sorted(set(np.round(np.real(np.linalg.eigvals(Cphi)), 6).tolist()))
print("  Casimir of the twist so(3) on the 16:", evphi, " (15/4 = spin 3/2 on each 4; 1/2 x 3/2 = 2 + 1)")
check("the twist so(3) acts on the multiplicity 4 as spin 3/2 (so geometric rotations give 2 x (spin 2 + spin 1))", evphi == [3.75])
# one-parameter family: the so(3)_u-invariant polarisations
print("  the two rotation scalars: span{u.u, strace}; G on it:\n", restrict(np.array([uu, strace]).T),
      "\n  S8's choice in this basis: conformal mode eta =",
      np.linalg.lstsq(np.array([uu, strace]).T, conf, rcond=None)[0])
# intersection of the vector so(1,3) with S8's k and with so(4)
# the adjoint
print()
print("--- adjoint 45 under so(1,3)_vec + so(5,1) ---")
adV = lambda A: np.array([np.linalg.lstsq(np.array([s.flatten() for s in SO]).T, comm(A, s).flatten(), rcond=None)[0] for s in SO]).T
ADJ = [adV(A) for A in VEC]
print("  Lorentz content of the 45:", content_V(ADJ))
# the mixed part hom(W_perp, W_u): 24 = (1/2,1/2) x 6
mixed = [s for s in SO]
Mproj = []
for s in SO:
    off = Pw @ s @ Pp + Pp @ s @ Pw
    Mproj.append(off.flatten())
print("  dimension of the off-diagonal part (W_u <-> W_perp):", np.linalg.matrix_rank(np.array(Mproj)))
check("45 = (1,0)+(0,1) [so(1,3)] + 15 singlets [so(5,1)] + 6 x (1/2,1/2)",
      content_V(ADJ) == {(0.0, 0.0): 15.0, (0.0, 1.0): 1.0, (0.5, 0.5): 6.0, (1.0, 0.0): 1.0})
# gauge potentials for the 24 mixed generators: a spacetime covector index times an internal vector index.
# if spacetime Lorentz is identified with the vector so(1,3): content of (1/2,1/2) x (1/2,1/2)
V4 = [-X.T for X in LG]
T2 = [np.kron(a, np.eye(4)) + np.kron(np.eye(4), a) for a in V4]
print("  (1/2,1/2) x (1/2,1/2):", content_V(T2), " -> each in the 6 of so(5,1): a (1,1) [spin two] in the 6")
check("mixed gauge potentials contain a (1,1) field in the 6 of so(5,1) (charged spin two)", content_V(T2).get((1.0, 1.0)) == 1.0)
tf = np.array([[np.trace(a @ b) for b in SO] for a in SO])
print("  trace form of so(6,4): non-compact (wrong-sign Yang-Mills) generators:", sig(tf)[0], " compact:", sig(tf)[1])
tfv = np.array([[np.trace(a @ b) for b in VEC] for a in VEC])
print("  trace form on the vector so(1,3): non-compact", sig(tfv)[0], "compact", sig(tfv)[1])

# ---------- 5. variants ----------
print()
print("=== 5. Variants ===")
for nme, k in [("null k=(1,0,0,1)", np.array([1.0, 0, 0, 1])), ("spacelike n=(0,0,0,1)", np.array([0.0, 0, 0, 1])),
               ("timelike u boosted", u2)]:
    B = block(k)
    g_ = restrict(B)
    line = "  %-24s m(k,k) = %+.2f ; signature of k(.)T* (pos,neg,null) = %s" % (nme, k @ m @ k, sig(g_))
    if sig(g_)[2] == 0:
        Bp = perp(B)
        line += " ; complement %s" % (sig(restrict(Bp)),)
    print(line)
kn = np.array([1.0, 0, 0, 1])
check("null k: k(.)T* is totally null (the gauge plane): no induced form, no vector embedding", np.allclose(restrict(block(kn)), 0))
n_ = np.array([0.0, 0, 0, 1])
Bn = block(n_)
VECn = [vecemb(X, n_) for X in LG]
Cn = centraliser(VECn)
print("  spacelike n: centraliser dim", len(Cn), killing_like_sig(Cn), " (so(3,3): 6 compact + 9 non-compact; compact part so(3)+so(3))")
check("spacelike n: block (3,1), complement (3,3), centraliser so(3,3)",
      sig(restrict(Bn)) == (3, 1, 0) and sig(restrict(perp(Bn))) == (3, 3, 0) and killing_like_sig(Cn) == {"noncompact": 9, "compact": 6, "null": 0})

# enumeration: which real 10-dimensional orthogonal representations of so(1,3) have a spin-1/2-only half-spin module?
print()
print("--- enumeration: orthogonal 10-dim real reps of so(1,3) and the weights of their spinors ---")
# complex irreps (a,b), dim (2a+1)(2b+1); real orthogonal reps: (a,a) [real, orthogonal], (a,b)+(b,a) a!=b with a+b integer
# [orthogonal], or for a+b half-integer the realification of (a,b)+(b,a) has complexification 2[(a,b)+(b,a)].
from fractions import Fraction as Fr
blocks = []
half_ = [Fr(i, 2) for i in range(0, 7)]
for a in half_:
    for b in half_:
        d = (2 * a + 1) * (2 * b + 1)
        if a == b and d <= 10:
            blocks.append(("(%s,%s)" % (a, b), int(d), [(a, b)]))
        elif a < b:
            if (a + b).denominator == 1 and 2 * d <= 10:
                blocks.append(("(%s,%s)+(%s,%s)" % (a, b, b, a), int(2 * d), [(a, b), (b, a)]))
            elif (a + b).denominator == 2 and 4 * d <= 10:
                blocks.append(("2[(%s,%s)+(%s,%s)]" % (a, b, b, a), int(4 * d), [(a, b), (b, a)] * 2))


def weights(ab):
    a, b = ab
    return [(a - i, b - j) for i in range(int(2 * a) + 1) for j in range(int(2 * b) + 1)]


def spinor_ok(irreps):
    ws = []
    for ab in irreps:
        ws += weights(ab)
    assert len(ws) == 10
    # choose one of each +- pair: nonzero weights come in pairs w,-w; zero weights pair among themselves
    ws_sorted = sorted(ws, reverse=True)
    pos_ = []
    used = Counter()
    cnt = Counter(ws)
    for w in ws_sorted:
        if w > (0, 0):
            pos_.append(w)
    nz = cnt[(Fr(0), Fr(0))]
    pos_ += [(Fr(0), Fr(0))] * (nz // 2)
    assert len(pos_) == 5, (irreps, pos_)
    sw = Counter()
    for eps in itertools.product([1, -1], repeat=5):
        sw[(sum(e * w[0] for e, w in zip(eps, pos_)) / 2, sum(e * w[1] for e, w in zip(eps, pos_)) / 2)] += 1
    allowed = {(Fr(1, 2), Fr(0)), (Fr(-1, 2), Fr(0)), (Fr(0), Fr(1, 2)), (Fr(0), Fr(-1, 2))}
    return set(sw) <= allowed, max(sw)


def compose(total, start=0):
    if total == 0:
        yield []
        return
    for i in range(start, len(blocks)):
        if blocks[i][1] <= total:
            for rest in compose(total - blocks[i][1], i):
                yield [blocks[i]] + rest


nreps = 0
good = []
for combo in compose(10):
    irreps = []
    for bl in combo:
        irreps += bl[2]
    nreps += 1
    ok_, top = spinor_ok(irreps)
    label = " + ".join(bl[0] for bl in combo)
    print("   %-52s spinor spin-1/2 only: %-5s (top weight %s,%s)" % (label, ok_, top[0], top[1]))
    if ok_:
        good.append(label)
print("  representations enumerated:", nreps, " ; with a spin-1/2-only spinor:", good)
check("the only 10-dim real rep of so(1,3) whose spinor is spin 1/2 only is (1/2,1/2) + 6 singlets", good == ["(0,0) + (0,0) + (0,0) + (0,0) + (0,0) + (0,0) + (1/2,1/2)"])

print()
print("TOTAL: %d PASS, %d FAIL" % (NPASS, NFAIL))
