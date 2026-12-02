"""S5 (P4): do the NCG axioms OTHER than maximality distinguish the rank-one (D5) vacuum from a Schmidt-rank-two one?
For each vacuum line z we take the vacuum algebra E_Z (unique largest first-order algebra, = commutant in A_PS) and test:
  (1) order one for E_Z with the most general colour-diagonal Dirac (bidoublet) part compatible with it;
  (2) Poincare duality (CCM hep-th/0610241 sec. 2.8): intersection form <e,f> = Tr(gamma e J f J^-1) on K_0(E_Z), both for the
      single KO-class (antisymmetric in KO-dim 6: always degenerate for odd rank) and in CCM's two-class form (Cor. 2.31):
      split H_F into sub-representations of (E_Z, D, J, gamma) and ask whether the stacked pairing is non-degenerate;
  (3) orientability (finite case): gamma in span_R { pi(a) J pi(b) J^-1 : a, b in E_Z }.
Compared across: A_PS with D = 0 (reference), rank one (nu_R line; E_Z = A_SM), rank two (generic and equal Schmidt).
"""
from p_common import *
rng = np.random.default_rng(5)
tol = 1e-8

def vec(Mx): return np.concatenate([Mx.real.ravel(), Mx.imag.ravel()])
def span_basis(ops):
    A = np.array([vec(o) for o in ops]).T
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s > tol*max(1, s.max())))
    return A, U[:, :r]
def in_span(X, Ub): v = vec(X); return np.linalg.norm(v - Ub @ (Ub.T @ v))/max(1e-30, np.linalg.norm(v))

def centre(E):
    n = len(E)
    Gm = np.zeros((n, n))
    for j in range(n):
        B = np.array([vec(E[i] @ E[j] - E[j] @ E[i]) for i in range(n)]).T
        Gm += B.T @ B
    w, U = np.linalg.eigh(Gm)
    null = U[:, w < 1e-10*max(1, w.max())]
    return [sum(v[i]*E[i] for i in range(n)) for v in null.T]

def spectral_projections(X, P=None, digits=6):
    """spectral projections of Hermitian X (restricted to ran P if given), clustering eigenvalues"""
    w, V = np.linalg.eigh(X)
    if P is not None:
        keep = [k for k in range(len(w)) if np.linalg.norm(P @ V[:, k]) > 0.5]
        w, V = w[keep], V[:, keep]
    projs = []; used = np.zeros(len(w), bool)
    for k in range(len(w)):
        if used[k]: continue
        idx = [j for j in range(len(w)) if not used[j] and abs(w[j]-w[k]) < 10**(-digits)]
        for j in idx: used[j] = True
        Vk = V[:, idx]; projs.append((w[k], Vk @ dag(Vk)))
    return projs

def minimal_projections(E):
    Z = centre(E)
    c = sum(rng.normal()*z for z in Z); c = (c + dag(c))/2
    cps = [p for (lam, p) in spectral_projections(c) if abs(lam) > 1e-9 or True]
    A, Ub = span_basis(E)
    out = []
    for lam, P in spectral_projections(c):
        # keep only central projections that lie in the algebra and act nontrivially
        if np.linalg.norm(P) < 1e-9: continue
        # the eigenvalue-0 eigenspace of c may include the kernel of the representation: check membership
        if in_span(P, Ub) > 1e-6:
            continue
        a = sum(rng.normal()*x for x in E); a = (a + dag(a))/2
        sub = spectral_projections(P @ a @ P, P)
        Q = sub[0][1]
        out.append((P, Q, in_span(Q, Ub), len(sub)))
    return out

def pairing(projs, W=None):
    n = len(projs); M = np.zeros((n, n))
    G = GAMMA if W is None else GAMMA @ W
    for i, e in enumerate(projs):
        for j, f in enumerate(projs):
            M[i, j] = np.real(np.trace(G @ e @ Jc(f)))
    return M

def dirac_space(E, Hmaj):
    """colour-diagonal bidoublets phi_c (c = 0..3) with [[D, a], J b J^-1] = 0 for a, b in E, D = D_maj + D_phi"""
    unknowns = []
    for c in range(4):
        for i in range(2):
            for j in range(2):
                for ph in (1, 1j):
                    p = np.zeros((2, 2), complex); p[i, j] = ph
                    hh = np.block([[np.zeros((2, 2)), p], [dag(p), np.zeros((2, 2))]])
                    P = np.zeros((4, 4)); P[c, c] = 1
                    A = np.kron(P, hh)
                    unknowns.append(np.block([[A, np.zeros((16, 16))], [np.zeros((16, 16)), A.conj()]]))
    JB = [Jc(b) for b in E]
    Gm = np.zeros((len(unknowns), len(unknowns)))
    for a in E:
        for jb in JB:
            cols = np.array([vec((Du @ a - a @ Du) @ jb - jb @ (Du @ a - a @ Du)) for Du in unknowns]).T
            Gm += cols.T @ cols
    w, U = np.linalg.eigh(Gm)
    ker = U[:, w < 1e-9*max(1, w.max())]
    return unknowns, ker

def commutant_all(E, D):
    """real-linear X on H_F commuting with pi(E), D, gamma and J (X = J X J^-1); X parametrised gamma-even"""
    n = 32
    g = np.real(np.diag(GAMMA))
    pairs = [(i, j) for i in range(n) for j in range(n) if g[i] == g[j]]
    basis = []
    for (i, j) in pairs:
        for ph in (1, 1j):
            X = np.zeros((n, n), complex); X[i, j] = ph; basis.append(X)
    m = len(basis)
    Gm = np.zeros((m, m))
    for gg in list(E) + [D]:
        B = np.array([vec(X @ gg - gg @ X) for X in basis]).T
        Gm += B.T @ B
    B = np.array([vec(X - Jc(X)) for X in basis]).T
    Gm += B.T @ B
    w, U = np.linalg.eigh(Gm)
    null = U[:, w < 1e-10*max(1, w.max())]
    return [sum(v[k]*basis[k] for k in range(m) if abs(v[k]) > 1e-14) for v in null.T]

def orientable(E):
    prods = [a @ Jc(b) for a in E for b in E]
    _, Ub = span_basis(prods)
    return in_span(GAMMA, Ub)

def analyse(name, Hmaj):
    print("\n=== %s ===" % name)
    D0 = D_of(Hmaj)
    E = comm_basis(D0) if np.linalg.norm(Hmaj) > 0 else BPS
    print("  dim E_Z = %d" % len(E))
    unk, ker = dirac_space(E, Hmaj)
    print("  order-one-compatible colour-diagonal bidoublet space: real dim %d (of 32)" % ker.shape[1])
    coef = ker @ rng.normal(size=ker.shape[1])
    D = D0 + sum(coef[k]*unk[k] for k in range(len(unk)))
    print("  order-one defect of E_Z with this generic D: %.1e" % order_one_defect(D, E))
    mp = minimal_projections(E)
    projs = [Q for (P, Q, res, ncl) in mp]
    print("  minimal central projections: %d; minimal projections in E (membership residuals %s; clusters per summand %s)"
          % (len(mp), [float('%.0e' % r) for (_, _, r, _) in mp], [ncl for (_, _, _, ncl) in mp]))
    print("  ranks of minimal projections on H_F:", [int(round(np.real(np.trace(Q)))) for Q in projs])
    M = pairing(projs)
    print("  single-class intersection form (KO-6, antisymmetric):\n", np.round(M, 3).astype(int) if np.allclose(M, np.round(M)) else np.round(M, 3),
          "\n  rank", np.linalg.matrix_rank(M, tol=1e-8))
    C = commutant_all(E, D)
    # sub-representations: minimal central projections of the commutant algebra
    Zc = centre(C) if len(C) > 1 else C
    c = sum(rng.normal()*z for z in Zc); c = (c + dag(c))/2
    subs = [P for (lam, P) in spectral_projections(c)]
    print("  commutant of (E, D, gamma, J): real dim %d; sub-representations: %d, dims %s"
          % (len(C), len(subs), [int(round(np.real(np.trace(P)))) for P in subs]))
    stack = []
    for P in subs:
        Mp = pairing(projs, P)
        print("   pairing on sub-rep (dim %d):" % int(round(np.real(np.trace(P)))), np.round(Mp, 3).tolist())
        stack.append(Mp)
    St = np.vstack(stack)
    print("  CCM two-class Poincare duality (stacked pairing non-degenerate <=> column rank %d): column rank = %d -> %s"
          % (len(projs), np.linalg.matrix_rank(St, tol=1e-8), 'HOLDS' if np.linalg.matrix_rank(St, tol=1e-8) == len(projs) else 'FAILS'))
    print("  orientability residual (gamma in span pi(a) J pi(b) J^-1): %.2e -> %s" % (orientable(E), 'HOLDS' if orientable(E) < 1e-8 else 'FAILS'))

def line(Z): z = vecZ(Z.astype(complex)); z = z/np.linalg.norm(z); return np.outer(z, z)
analyse("A_PS, D = 0 (reference)", np.zeros((8, 8), complex))
analyse("rank one: nu_R line (E_Z = A_SM)", line(np.outer(e4[LEP], f2[UP])))
analyse("Schmidt rank two, generic (1, 0.3)", line(np.outer(e4[LEP], f2[UP]) + 0.3*np.outer(e4[0], f2[DN])))
analyse("Schmidt rank two, equal", line(np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN])))
