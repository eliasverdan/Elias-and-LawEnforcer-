"""Referee check of NOTE section 4.4. Own gamma construction (recursive doubling), general Lorentzian metric m.
Run: py -3.11 r3_clifford.py > r3_clifford_output.txt
"""
import itertools
import numpy as np
rng = np.random.default_rng(7)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex); s3 = np.diag([1.0 + 0j, -1])

def euclid_gammas(n):                 # n even
    G = [s1, s2]
    while len(G) < n:
        d = G[0].shape[0]
        G = [np.kron(g, s1) for g in G] + [np.kron(np.eye(d), s2), np.kron(np.eye(d), s3)]
        # after the step: len+2 anticommuting?  g x s1 anticommute among themselves; with 1 x s2, 1 x s3: yes
    return G

prs = [(i, j) for i in range(4) for j in range(i, 4)]
def vec(h): return np.array([h[i, j] for i, j in prs])
def mat(v):
    h = np.zeros((4, 4))
    for c, (i, j) in zip(v, prs):
        h[i, j] = h[j, i] = c
    return h

def setup(m, lam):
    mi = np.linalg.inv(m)
    Eb = [mat(np.eye(10)[a]) for a in range(10)]
    B = np.array([[np.trace(mi @ x @ mi @ y) + lam * np.trace(mi @ x) * np.trace(mi @ y) for y in Eb] for x in Eb])
    w, U = np.linalg.eigh(B)
    if np.abs(w).min() < 1e-9:
        return None
    Fr = U / np.sqrt(np.abs(w)); sg = np.sign(w)
    g0 = euclid_gammas(10)
    g = [gi if s > 0 else 1j * gi for gi, s in zip(g0, sg)]      # g_a^2 = sg_a
    def gam(v):
        comp = sg * (Fr.T @ B @ v)
        return sum(c * gi for c, gi in zip(comp, g))
    om = np.eye(32, dtype=complex)
    for gi in g0:
        om = om @ gi
    om = om / np.sqrt((om @ om)[0, 0])
    return B, (int((w > 0).sum()), int((w < 0).sum())), gam, om, g, Fr, sg

def sym(k, xi, half=False):
    h = np.outer(k, xi) + np.outer(xi, k)
    return vec(h / 2 if half else h)

def rank(M, tol=1e-8): return int((np.linalg.svd(M, compute_uv=False) > tol).sum())
def null(M, tol=1e-8):
    u, s, vh = np.linalg.svd(M); return vh[int((s > tol).sum()):].conj().T

eta = np.diag([-1.0, 1, 1, 1])
print("C1: worst |{g(k.xi),g(k.zeta)} - 4 m(k,k) m(xi,zeta)| over 30 random draws; k, xi, zeta are covectors,")
print("    contracted with m^-1; metrics: eta mostly plus, eta mostly minus, a random Lorentzian m")
A = rng.normal(size=(4, 4)); mr = A.T @ eta @ A
for name, m in (("eta(-+++)", eta), ("eta(+---)", -eta), ("random Lorentzian", mr)):
    mi = np.linalg.inv(m)
    for lam in (-0.5, -0.5001, -0.49, -1.0, -0.3, 0.0, 1.0):
        c = setup(m, lam)
        if c is None:
            print(f"  {name:18s} lam={lam}: degenerate"); continue
        B, sgn, gam, om, g, Fr, sg = c
        worst = 0; worstB = 0
        for _ in range(30):
            k, xi, ze = rng.normal(size=(3, 4))
            a, b = gam(sym(k, xi)), gam(sym(k, ze))
            worst = max(worst, np.abs(a @ b + b @ a - 4 * (k @ mi @ k) * (xi @ mi @ ze) * np.eye(32)).max())
            worstB = max(worstB, abs(sym(k, xi) @ B @ sym(k, ze) - 2 * (k @ mi @ k) * (xi @ mi @ ze)
                                     - (2 + 4 * lam) * (k @ mi @ xi) * (k @ mi @ ze)))
        print(f"  {name:18s} lam={lam:8.4f} sig={sgn} worst={worst:.2e}   [G(k.xi,k.zeta) = 2k^2 xi.zeta + (2+4lam)(k.xi)(k.zeta): dev {worstB:.1e}]")
print("  with the convention k.xi = (k xi^T + xi k^T)/2 the constant is 1, not 4:")
B, sgn, gam, om, g, Fr, sg = setup(eta, -0.5)
k, xi, ze = rng.normal(size=(3, 4))
a, b = gam(sym(k, xi, True)), gam(sym(k, ze, True))
print("    dev from 1*k^2*xi.zeta:", f"{np.abs(a @ b + b @ a - (k @ eta @ k) * (xi @ eta @ ze) * np.eye(32)).max():.2e}")

Pp = (np.eye(32) + om) / 2; Pm = (np.eye(32) - om) / 2
e = np.eye(4)
def sig_of(Sub):
    w = np.linalg.eigvalsh(Sub.T @ B @ Sub); return (int((w > 1e-9).sum()), int((w < -1e-9).sum()), int((np.abs(w) <= 1e-9).sum()))
print("\nSignatures (positive, negative, null) of N_k = {k.xi} and of its G-orthogonal complement")
for name, k in (("timelike (1,0,0,0)", [1.0, 0, 0, 0]), ("timelike random", [2.0, 0.3, -0.5, 0.7]), ("spacelike (0,0,0,1)", [0, 0, 0, 1.0]),
                ("null (1,0,0,1)", [1.0, 0, 0, 1])):
    k = np.array(k)
    N = np.array([sym(k, e[mu]) for mu in range(4)]).T
    perp = null(N.T @ B).real
    print(f"  {name:22s} k^2={k @ eta @ k:6.2f}  N_k: {sig_of(N)}   N_k^perp (dim {perp.shape[1]}): {sig_of(perp)}")

print("\nNull k, several choices: anticommutators, images of p-fold products, joint kernel, helicity")
def helicity_op(axis):
    # rotation generator about the unit spatial axis, on covectors; induced on h: h -> -(L^T h + h L)
    n = np.array(axis) / np.linalg.norm(axis)
    L = np.zeros((4, 4))
    L[1:, 1:] = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    Av = np.array([vec(-(L.T @ mat(np.eye(10)[a]) + mat(np.eye(10)[a]) @ L)) for a in range(10)]).T
    assert np.abs(Av.T @ B + B @ Av).max() < 1e-12
    # dual frame gammas: Sig = 1/4 sum (B Av)_{ab} gup^a gup^b, gup^a = gam(B^-1 e_a)
    Bi = np.linalg.inv(B)
    gup = [gam(Bi[:, a]) for a in range(10)]
    M = B @ Av
    S = sum(0.25 * M[a, b] * gup[a] @ gup[b] for a in range(10) for b in range(10))
    v = rng.normal(size=10)
    d1 = np.abs(S @ gam(v) - gam(v) @ S - gam(Av @ v)).max(); d2 = np.abs(S @ gam(v) - gam(v) @ S + gam(Av @ v)).max()
    if d2 < d1:
        S = -S
    return S, min(d1, d2), Av
for axis in ([0, 0, 1.0], [1.0, 2.0, -0.5]):
    n = np.array(axis) / np.linalg.norm(axis)
    k = np.concatenate([[1.0], n])
    Q = [gam(sym(k, e[mu])) for mu in range(4)]
    ac = max(np.abs(Q[a] @ Q[b] + Q[b] @ Q[a]).max() for a in range(4) for b in range(4))
    K = null(np.vstack(Q))
    dims = []
    for p in range(5):
        ims = []
        for I in itertools.combinations(range(4), p):
            M = np.eye(32, dtype=complex)
            for i in I:
                M = M @ Q[i]
            ims.append(M)
        dims.append(rank(np.hstack(ims)))
    S, dev, Av = helicity_op(axis)
    def wts(P):
        W = null(np.eye(32) - P)
        h = np.linalg.eigvals(W.conj().T @ (1j * S) @ W).real
        vals, cnt = np.unique(np.round(h, 6) + 0.0, return_counts=True)
        return dict(zip(vals.tolist(), cnt.tolist()))
    hv = np.linalg.eigvals(1j * Av).real
    vals, cnt = np.unique(np.round(hv, 6) + 0.0, return_counts=True)
    print(f"  axis {axis}: max anticommutator {ac:.1e}; image dims {dims}; joint kernel dim {K.shape[1]} (S+ {rank(Pp @ K)}, S- {rank(Pm @ K)})")
    print(f"     helicities on V: {dict(zip(vals.tolist(), cnt.tolist()))};  lift dev {dev:.1e}")
    print(f"     S+ (om=+1): {wts(Pp)}\n     S- (om=-1): {wts(Pm)}")
    for nm, P in (("om=+1", Pp), ("om=-1", Pm)):
        u, s, vh = np.linalg.svd(P @ K); Kc = u[:, :int((s > 1e-8).sum())]
        print(f"     joint kernel in {nm}: helicity {np.round(np.linalg.eigvals(Kc.conj().T @ (1j * S) @ Kc).real, 6).tolist()}")
    # does the kernel carry helicity of N_perp/N only?  TT plane helicity:
    N = np.array([sym(k, e[mu]) for mu in range(4)]).T
    perp = null(N.T @ B).real
    print(f"     dim N_k^perp = {perp.shape[1]}, rank of G on it = {rank(perp.T @ B @ perp)} (the quotient plane), signature {sig_of(perp)}")
