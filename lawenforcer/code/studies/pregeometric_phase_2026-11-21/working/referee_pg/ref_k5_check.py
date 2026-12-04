"""Referee check of K5 (independent code).
EXPECTATION (written before running):
 R1 commutant of rho(so(3)) in gl(V), V=Sym^2 R^{1,3}: dim 6 (gl(2)+R+R); its maximal compact part is so(2) (rank 1),
    i.e. Schur over so(3) ALONE allows a u(1) (rotating h00 into tr h_ij); boosts (any c, or Carroll limit) kill it.
 R2 Inonu-Wigner contraction of so(V,G) (dim 45) w.r.t. an involution s with rotations even, boosts odd:
    (i) s = Cartan involution of the observer polarisation (k = so(6)+so(4)); (ii) s = Ad(time reversal T).
    Contracted algebra k + p (p abelian ideal). Centraliser of the contracted Lorentz image: expected dim 1-3, inside p
    (abelian, ad-nilpotent), compact part 0.
 R3 Carroll limit with boosts of the full so(1,3) contracted inside gl(V): centraliser compact part 0.
"""
import numpy as np
import itertools

pairs = [(m, n) for m in range(4) for n in range(m, 4)]
def sym(m, n):
    E = np.zeros((4, 4)); E[m, n] += 1; E[n, m] += 1
    if m == n: E /= 2
    return E
def vec(H): return np.array([H[m, n] for (m, n) in pairs])
B = [sym(m, n) for (m, n) in pairs]
def rep(L):  # covariant action h -> -(L^T h + h L)
    return np.array([vec(-(L.T @ b + b @ L)) for b in B]).T
eta = np.diag([-1., 1, 1, 1])
def Gform(lam=-0.5):
    G = np.zeros((10, 10)); gi = np.linalg.inv(eta)
    for a, b in itertools.product(range(10), range(10)):
        G[a, b] = np.trace(gi @ B[a] @ gi @ B[b]) + lam * np.trace(gi @ B[a]) * np.trace(gi @ B[b])
    return G
def Eij(i, j): E = np.zeros((4, 4)); E[i, j] = 1; return E
rots = [Eij(i, j) - Eij(j, i) for i, j in [(1, 2), (1, 3), (2, 3)]]
def boost(i, c=1.0): return Eij(0, i) + c**2 * Eij(i, 0)
R = [rep(r) for r in rots]

def null(A, tol=1e-9):
    u, s, vt = np.linalg.svd(A); r = (s > tol).sum(); return vt[r:].T
def commutant(gens, basis):  # basis: list of matrices; returns combos commuting with gens
    cols = []
    for X in basis:
        cols.append(np.concatenate([(X @ g - g @ X).ravel() for g in gens]))
    N = null(np.array(cols).T)
    return [sum(N[k, j] * basis[k] for k in range(len(basis))) for j in range(N.shape[1])]
def compact_rank(elems):
    # crude: count independent elements with purely imaginary nonzero spectrum after symmetrising search
    if not elems: return 0
    best = 0
    rng = np.random.default_rng(0)
    for _ in range(200):
        X = sum(rng.normal() * e for e in elems)
        ev = np.linalg.eigvals(X)
        if np.abs(ev).max() > 1e-6 and np.abs(ev.real).max() < 1e-6: best = 1
    return best
glbasis = [np.eye(10)[:, [i]] @ np.eye(10)[[j], :] for i in range(10) for j in range(10)]

# R1
C3 = commutant(R, glbasis)
print("R1 dim commutant so(3) in gl(V):", len(C3))
# check: elements of commutant that are G-skew (in so(V,G)) and elliptic
G = Gform()
skew = [X for X in C3]
M = np.array([(X.T @ G + G @ X).ravel() for X in C3]).T
N = null(M); Cso = [sum(N[k, j] * C3[k] for k in range(len(C3))) for j in range(N.shape[1])]
print("   of which in so(V,G):", len(Cso), " eigenvalues:", [np.round(np.linalg.eigvals(X), 3) for X in Cso])
print("   note: G restricted to the singlet pair (h00, tr h) has signature",
      np.sign(np.linalg.eigvalsh(np.array([[G[0, 0], G[0, 4] + G[0, 7] + G[0, 9]],
                                           [G[0, 4] + G[0, 7] + G[0, 9], 0]]) + 0)))
for c in [1.0, 0.3, 0.0]:
    K = [rep(boost(i, c)) for i in (1, 2, 3)]
    print(f"   commutant of rotations+boosts(c={c}) in gl(V): dim", len(commutant(R + K, glbasis)))

# R2: so(V,G) basis
M = np.array([(X.T @ G + G @ X).ravel() for X in glbasis]).T
N = null(M); so = [sum(N[k, j] * glbasis[k] for k in range(100)) for j in range(N.shape[1])]
print("R2 dim so(V,G):", len(so))
Kb = [rep(boost(i)) for i in (1, 2, 3)]
# involutions
Vm = [vec(eta)] + [vec(sym(0, i)) for i in (1, 2, 3)]
Vp = [vec(sym(1, 2)), vec(sym(1, 3)), vec(sym(2, 3)), vec(np.diag([0, 1, -1, 0.])), vec(np.diag([0, 1, 1, -2.])),
      vec(np.diag([1, 1/3, 1/3, 1/3]))]
P = np.array(Vp + Vm).T
theta = P @ np.diag([1]*6 + [-1]*4) @ np.linalg.inv(P)
Tm = rep(np.zeros((4, 4)))  # placeholder
Tt = np.diag([-1., 1, 1, 1]); Trep = np.array([vec(Tt @ b @ Tt) for b in B]).T
for name, s in [("polarisation theta", theta), ("time reversal T", Trep)]:
    print(f" involution {name}: preserves G:", np.allclose(s.T @ G @ s, G))
    ad = lambda X: s @ X @ np.linalg.inv(s)
    print("   rotations even:", all(np.allclose(ad(r), r) for r in R), " boosts odd:",
          all(np.allclose(ad(k), -k) for k in Kb))
    # project so basis into k and p
    ks = [(X + ad(X)) / 2 for X in so]; ps = [(X - ad(X)) / 2 for X in so]
    def span(L):
        A = np.array([x.ravel() for x in L]).T; u, sv, vt = np.linalg.svd(A, full_matrices=False)
        r = (sv > 1e-9).sum(); return [u[:, j].reshape(10, 10) for j in range(r)]
    kb, pb = span(ks), span(ps)
    print("   dim k, p:", len(kb), len(pb))
    # contracted bracket: [k,k] usual, [k,p] usual, [p,p]=0. Represent element as pair (a in k, x in p).
    # centraliser of image {rotations (in k), boosts (in p)} : (a,x) with [a,r]+[x,r] = 0, [a,b] = 0 ([x,b]=0 by contraction)
    basis = [(a, np.zeros((10, 10))) for a in kb] + [(np.zeros((10, 10)), x) for x in pb]
    cols = []
    for a, x in basis:
        eqs = [(a @ r - r @ a) + (x @ r - r @ x) for r in R] + [(a @ b - b @ a) for b in Kb]
        cols.append(np.concatenate([e.ravel() for e in eqs]))
    Nn = null(np.array(cols).T)
    cent = [(sum(Nn[k, j] * basis[k][0] for k in range(len(basis))), sum(Nn[k, j] * basis[k][1] for k in range(len(basis))))
            for j in range(Nn.shape[1])]
    print("   centraliser of contracted Lorentz image: dim", len(cent),
          "; k-components norms:", [round(np.linalg.norm(a), 6) for a, x in cent])
    # compact part requires nonzero k-component (p is an abelian ideal: its elements are ad-nilpotent)
    print("   compact part: ", "possible" if any(np.linalg.norm(a) > 1e-8 for a, x in cent) else "0 (all in p)")
    # also: centraliser of rotations only within k (the would-be internal group)
    print("   centraliser of rotations inside k: dim", len(commutant(R, kb)) if kb else 0)
