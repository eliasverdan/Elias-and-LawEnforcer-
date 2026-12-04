"""K5 (Carroll) and K6 (Newton-Cartan) contractions of so(1,3) acting on V = Sym^2 R^{1,3}.

EXPECTED OUTCOME (written before first run):
 - Family of contractions: metric eta_c = diag(-c^2,1,1,1), boost K_i(c) = E_{0i} + c^2 E_{i0} (preserves eta_c),
   V basis rescaled by c^{s*n0} (n0 = number of time indices), generator rescaled by c^a. Carroll limit (c->0) needs
   a = -s, s < 1; Galilei limit (c->oo) needs a = s-2, s > 1 for... (s=0, a=-2 in fixed coordinates).
 - Leading limit of c^p G_lambda is DEGENERATE: Carroll -> rank 1 (h00 only); Galilei -> rank 6 (spatial block) with
   signature (5,1) at lambda=-1/2 (trace mode negative), NOT definite.
 - Associated-graded form (block sum by n0) is nondegenerate (6,4) but the contracted boosts are NOT skew for it.
 - Centraliser of the full Carroll/Galilei image (rotations + boosts) in gl(V) has dimension <= 6 (so(3) commutant
   gl(2)+R+R) and after boosts is tiny; its compact part has rank <= 1. So: K5-KILL, and the NC 6+4 split is
   (5,1)+(1,3), not the polarisation (6,0)+(0,4); polarisation obtained from same u by rotating trace<->lapse.
 - At c != 0 (Lorentzian) the centraliser in so(V,G) is zero (BIG prop:centraliser).
"""
import itertools
import numpy as np
import sympy as sp

c = sp.symbols('c', positive=True)
lam = sp.Rational(-1, 2)

# basis of Sym^2 (covariant): pairs (mu<=nu)
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
def E(m, n):
    M = sp.zeros(4); M[m, n] = 1
    if m != n: M[n, m] = 1
    return M
basis = [E(m, n) for (m, n) in pairs]
n0 = [(m == 0) + (n == 0) for (m, n) in pairs]

def coords(H):
    return sp.Matrix([H[m, n] for (m, n) in pairs])

def rep(K, contravariant=False):
    """matrix of h -> K^T h + h K (covariant) or h -> K h + h K^T (contravariant) on the basis."""
    cols = []
    for B in basis:
        H = (K * B + B * K.T) if contravariant else (K.T * B + B * K)
        cols.append(coords(H))
    return sp.Matrix.hstack(*cols)

def dewitt(eta, contravariant=False, lam=lam):
    gi = eta.inv() if not contravariant else eta  # contravariant tensors are contracted with eta
    G = sp.zeros(10)
    for i, A in enumerate(basis):
        for j, B in enumerate(basis):
            G[i, j] = sp.simplify((gi * A * gi * B).trace() + lam * (gi * A).trace() * (gi * B).trace())
    return G

def Emat(m, n):
    M = sp.zeros(4); M[m, n] = 1; return M

eta = sp.diag(-c**2, 1, 1, 1)
rots = [Emat(i, j) - Emat(j, i) for (i, j) in [(1, 2), (2, 3), (1, 3)]]
boosts = [Emat(0, i) + c**2 * Emat(i, 0) for i in (1, 2, 3)]
for K in boosts + rots:
    assert sp.simplify(K.T * eta + eta * K) == sp.zeros(4)

def limit_matrix(M, point):
    return M.applyfunc(lambda e: sp.limit(sp.simplify(e), c, point))

def leading_power(M, point):
    """smallest p such that c^p M has a finite nonzero limit (entries are Laurent monomials/polys in c)."""
    for p in [sp.Rational(k, 2) for k in range(-16, 17)]:
        L = limit_matrix(sp.simplify(c**p * M), point)
        if any(x in (sp.oo, -sp.oo, sp.zoo) or (x.has(sp.oo)) for x in L):
            continue
        if L != sp.zeros(*M.shape):
            return p, L
    return None, None

def sig(G):
    ev = np.linalg.eigvalsh(np.array(G, dtype=float))
    return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), int((abs(ev) <= 1e-9).sum()))

def nullspace_np(A, tol=1e-9):
    u, s, vt = np.linalg.svd(A)
    r = int((s > tol).sum())
    return vt[r:].T

def iso_algebra(G):
    """basis of {X in gl(10): X^T G + G X = 0}."""
    G = np.array(G, dtype=float); n = G.shape[0]
    rows = []
    for a in range(n):
        for b in range(a, n):
            row = np.zeros(n * n)
            for k in range(n):
                row[k * n + a] += G[k, b]  # (X^T G)_{ab} = X_{ka} G_{kb}
                row[k * n + b] += G[k, a] if a != b else G[k, a]
            # careful: (G X)_{ab} = G_{ak} X_{kb}; symmetric equation, rebuild directly below
            rows.append(row)
    # rebuild exactly
    rows = []
    for a in range(n):
        for b in range(a, n):
            row = np.zeros(n * n)
            for k in range(n):
                row[k * n + a] += G[k, b]
                row[k * n + b] += G[a, k]
            rows.append(row)
    N = nullspace_np(np.array(rows))
    return [N[:, i].reshape(n, n) for i in range(N.shape[1])]

def centraliser(alg_basis, gens):
    """elements of span(alg_basis) commuting with all gens."""
    if not alg_basis: return []
    A = np.array([X.flatten() for X in alg_basis]).T
    blocks = []
    for g in gens:
        blocks.append(np.array([(X @ g - g @ X).flatten() for X in alg_basis]).T)
    N = nullspace_np(np.vstack(blocks))
    return [(A @ N[:, i]).reshape(10, 10) for i in range(N.shape[1])]

def lie_structure(B):
    """dimension, derived-series dims, Killing-form signature (compact directions = negative definite part)."""
    if not B: return dict(dim=0)
    n = len(B)
    M = np.array([X.flatten() for X in B]).T
    def coordsX(X):
        return np.linalg.lstsq(M, X.flatten(), rcond=None)[0]
    ad = [np.array([coordsX(X @ Y - Y @ X) for Y in B]).T for X in B]
    K = np.array([[np.trace(ad[i] @ ad[j]) for j in range(n)] for i in range(n)])
    ev = np.linalg.eigvalsh((K + K.T) / 2)
    # derived algebra dim
    br = np.array([(X @ Y - Y @ X).flatten() for X in B for Y in B]).T
    dder = np.linalg.matrix_rank(br, tol=1e-8) if br.size else 0
    # trace form on V (faithful rep) signature: negative-definite part ~ compact (skew-like) elements
    T = np.array([[np.trace(X @ Y) for Y in B] for X in B])
    evT = np.linalg.eigvalsh((T + T.T) / 2)
    return dict(dim=n, derived=int(dder), killing_sig=(int((ev > 1e-8).sum()), int((ev < -1e-8).sum()),
                int((abs(ev) <= 1e-8).sum())), traceform_sig=(int((evT > 1e-8).sum()), int((evT < -1e-8).sum()),
                int((abs(evT) <= 1e-8).sum())), eig_types=eig_types(B))

def eig_types(B):
    """for a generic element: count of purely imaginary nonzero eigenvalue pairs (elliptic part) of a random combo."""
    rng = np.random.default_rng(1)
    X = sum(rng.normal() * Y for Y in B)
    ev = np.linalg.eigvals(X)
    return dict(imag=int(((abs(ev.real) < 1e-7) & (abs(ev.imag) > 1e-7)).sum()),
                real=int(((abs(ev.real) > 1e-7)).sum()), zero=int((abs(ev) < 1e-7).sum()))

def run_case(name, point, s, a, contravariant):
    D = sp.diag(*[c**(s * k) for k in n0])
    Di = D.inv()
    gens_c = [c**a * Di * rep(K, contravariant) * D for K in boosts]
    rot_c = [Di * rep(R, contravariant) * D for R in rots]
    Gc = D.T * dewitt(eta, contravariant) * D
    try:
        bl = [limit_matrix(g, point) for g in gens_c]
    except Exception as e:
        print(name, 'limit failed', e); return
    if any(x.has(sp.oo) or x.has(sp.zoo) for g in bl for x in g):
        print(f"{name}: s={s} a={a}: boost limit diverges"); return
    if all(g == sp.zeros(10) for g in bl):
        print(f"{name}: s={s} a={a}: boosts contract to zero"); return
    rl = [limit_matrix(r, point) for r in rot_c]
    p, GL = leading_power(Gc, point)
    bn = [np.array(g, dtype=float) for g in bl]; rn = [np.array(r, dtype=float) for r in rl]
    nil = all(np.allclose(np.linalg.matrix_power(g, 3), 0) for g in bn)
    comm = max(np.abs(x @ y - y @ x).max() for x in bn for y in bn)
    print(f"\n=== {name}: point={point} s={s} a={a} {'contravariant' if contravariant else 'covariant'} ===")
    print(f" limit boosts nilpotent (cube 0): {nil}; [K_i,K_j] max = {comm:.2e}; rank K_1 = {np.linalg.matrix_rank(bn[0])}")
    print(f" leading form power p={p}; limit form signature (+,-,0) = {sig(GL)}")
    skewF = max(np.abs(g.T @ np.array(GL, dtype=float) + np.array(GL, dtype=float) @ g).max() for g in bn + rn)
    print(f" contracted action preserves limit form: {skewF < 1e-9}")
    # associated graded form: blocks by n0 at their own leading power
    Ggr = sp.zeros(10)
    for k in (0, 1, 2):
        idx = [i for i in range(10) if n0[i] == k]
        sub = Gc.extract(idx, idx)
        pk, Lk = leading_power(sub, point)
        for ii, i in enumerate(idx):
            for jj, j in enumerate(idx):
                Ggr[i, j] = Lk[ii, jj]
    Gg = np.array(Ggr, dtype=float)
    skewG = max(np.abs(g.T @ Gg + Gg @ g).max() for g in bn)
    print(f" graded form signature = {sig(Ggr)}; boosts skew for graded form: {skewG < 1e-9}")
    gens = bn + rn
    for label, F in (("limit form", np.array(GL, dtype=float)), ("graded form", Gg)):
        I = iso_algebra(F)
        C = centraliser(I, gens)
        Cb = centraliser(I, bn)
        print(f" [{label}] dim iso = {len(I)}; centraliser(rot+boosts) dim = {len(C)} {lie_structure(C) if C else ''}")
        print(f" [{label}] centraliser(boosts only) dim = {len(Cb)}; structure {lie_structure(Cb) if Cb else ''}")
    # gl(V) commutant
    gl = [np.eye(10)[:, [i]] @ np.eye(10)[[j], :] for i in range(10) for j in range(10)]
    Cg = centraliser(gl, gens)
    print(f" centraliser in gl(V) of rot+boosts: dim {len(Cg)} {lie_structure(Cg)}")
    return bn, rn, GL, Ggr

if __name__ == '__main__':
    # Lorentzian check at finite c
    for cv in (sp.Rational(1, 2), 1, 3):
        G = dewitt(eta.subs(c, cv))
        gens = [np.array(rep(K.subs(c, cv)), dtype=float) for K in boosts + rots]
        I = iso_algebra(G)
        print(f"c={cv}: G signature {sig(G)}, dim so(V,G) = {len(I)}, centraliser of Lorentz image = "
              f"{len(centraliser(I, gens))}")
    print("\nCARROLL (c->0) cases")
    for contra in (False, True):
        for s, a in [(0, 0), (sp.Rational(1, 2), -sp.Rational(1, 2)), (-1, 1), (2, -2), (1, -1)]:
            run_case('Carroll', 0, s, a, contra)
    print("\nGALILEI (c->oo) cases")
    for contra in (False, True):
        for s, a in [(0, -2), (-1, -3), (2, 0), (1, -1), (3, 1)]:
            run_case('Galilei', sp.oo, s, a, contra)
