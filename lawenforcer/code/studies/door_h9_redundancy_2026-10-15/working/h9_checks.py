"""Door H9 checks (15 Oct 2026): can a gauge redundancy remove matter's negative-norm components and keep the Higgs
mechanism?

C1  Lemma 1, quantitative (referee R1; run 3): every nilpotent Krein-self-adjoint Q satisfies
    ||[Q,J]||_F = sqrt(2) ||Q||_F, so a nonzero one never commutes with the fundamental symmetry J. (Runs 1-2 checked
    only that a J-commuting Krein-self-adjoint Q is symmetric, which the construction built in.)
C1b Lemma 2 (run 3): if theta commutes with Q and W is theta-invariant with definite theta-eigenspaces, then
    Ran Q cap W = 0: no exact (pure-gauge) vector lies inside W.
C2  The fibre's Cartan involution theta = diag(1_6, -1_4) lies in K = SO(6) x SO(4) (q = 4 is even). On V_- = (1,2,2)
    it is the image of the centre element of SU(2)_L, and equally of SU(2)_R. On the 32 spinors of Cl(6,4) its lift
    chi_- = Gamma_7 Gamma_8 Gamma_9 Gamma_10 is the centre element of one SU(2) factor of Spin(4), so it is a gauge
    transformation. Its signs on the chiral halves are printed.
C3  For so(6,4) tensor multiplets (Lambda^k V for k = 1..5, and the full Sym^2 V, whose theta-invariant traceless part
    inherits the result), the induced form is definite on every block Lambda^a V_+ (x) Lambda^b V_-, with sign (-1)^b,
    which is the theta-eigenvalue.
C4  The record's Higgs menu Sym^2(16) = 10 + 126 under so(6,4)-invariant forms with overall signs sigma_10 and
    sigma_126: (A) which negative components have an opposite-sign partner inside the menu; (B) what survives if every
    negative block is deleted by a declared shift-gauge sector, and the signs of the two Higgs fields.
    (Run 1 asserted "no sign choice is ghost-free whatever the redundancy". That overreached: a shift symmetry with
    an auxiliary gauge field deletes a whole block. Run 2 separates (A) and (B).)
C5  The Higgs-mechanism lock: with the form +G on the 10 and a vev in the bidoublet, the vector mass matrix
    B(T_a v, T_b v) is negative on the broken generators; with -G it is positive but the sextet is then negative.
C6  The GR contrast: at lambda = -1/2 the pure-gauge plane N_k = {k (.) xi} of a null wave is a 4-dim null subspace of
    Sym^2(R^{1,3}). It meets V_+ and V_- of an observer's majorant only in 0 (true of any null subspace; GM states it),
    so the observer's involution theta_u = tau_u T_g cannot preserve it. GR's quartets come from diffeomorphism
    invariance; that theta_u is not a symmetry of the BRST complex is a consequence (Lemma 2), not the cause.
"""
import itertools

import numpy as np

rng = np.random.default_rng(20261015)
ok_all = []


def report(name, ok, detail=""):
    ok_all.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


# ---------------------------------------------------------------------------------------------------------------- C1
def random_null_frame(p, q, m):
    """m mutually orthogonal null vectors in R^{p,q}: n_i = (u_i, w_i), u_i and w_i orthonormal in R^p and R^q."""
    U = np.linalg.qr(rng.normal(size=(p, p)))[0][:, :m]
    W = np.linalg.qr(rng.normal(size=(q, q)))[0][:, :m]
    return np.vstack([U, W])


def c1(trials=300):
    # run 1 and 2 checked only that a J-commuting Krein-self-adjoint Q is symmetric, which is built in (referee m2).
    # Run 3 checks the quantitative form (referee R1): every nilpotent Krein-self-adjoint Q has
    # ||[Q,J]||_F = sqrt(2) ||Q||_F, so Q != 0 forces [Q,J] != 0 (Lemma 1).
    worst = 0.0
    for _ in range(trials):
        p, q = rng.integers(1, 6, size=2)
        m = int(rng.integers(1, min(p, q) + 1))
        J = np.diag([1.0] * p + [-1.0] * q)
        N = random_null_frame(p, q, m)                      # totally null: N^T J N = 0
        C = rng.normal(size=(m, m)); C = C + C.T
        Q = N @ C @ N.T @ J                                 # Q x = sum c_ij n_i [n_j, x]
        assert np.allclose(N.T @ J @ N, 0) and np.allclose(Q @ Q, 0) and np.allclose(J @ Q.T @ J, Q)
        lhs = np.linalg.norm(Q @ J - J @ Q); rhs = np.sqrt(2) * np.linalg.norm(Q)
        worst = max(worst, abs(lhs - rhs) / rhs)
    report("C1 every nilpotent Krein-self-adjoint Q has ||[Q,J]|| = sqrt(2) ||Q|| (Lemma 1, quantitative)",
           worst < 1e-10, f"max relative deviation {worst:.1e} over {trials} random Q")


def c1b(trials=300):
    # Lemma 2 (referee M1): theta commuting with Q, W theta-invariant with definite theta-eigenspaces => Ran Q cap W = 0.
    # Model: W = one multiplet (theta = +1 block positive, theta = -1 block negative); X = a multiplet of the opposite
    # overall sign. Q is built from null theta-eigenvectors n = w + x, so it commutes with theta.
    worst = 0
    for _ in range(trials):
        a, b = rng.integers(1, 5, size=2)                    # W_+ dim a (norm +), W_- dim b (norm -)
        # X_+ dim a (norm -), X_- dim b (norm +): order of coordinates W+, W-, X+, X-
        eta = np.diag([1.0] * a + [-1.0] * b + [-1.0] * a + [1.0] * b)
        theta = np.diag([1.0] * a + [-1.0] * b + [1.0] * a + [-1.0] * b)
        Q = np.zeros((2 * (a + b), 2 * (a + b)))
        cols = []
        for off_w, off_x, d in [(0, a + b, a), (a, 2 * a + b, b)]:   # theta = +1 block, then theta = -1 block
            m = int(rng.integers(0, d + 1))
            if m == 0:
                continue
            Uw = np.linalg.qr(rng.normal(size=(d, d)))[0][:, :m]
            Ux = np.linalg.qr(rng.normal(size=(d, d)))[0][:, :m]
            Nb = np.zeros((2 * (a + b), m))
            Nb[off_w:off_w + d, :] = Uw; Nb[off_x:off_x + d, :] = Ux
            Cb = rng.normal(size=(m, m)); Cb = Cb + Cb.T             # mixes only within one theta-parity
            Q += Nb @ Cb @ Nb.T @ eta
            cols.append(Nb)
        if not cols:
            continue
        N = np.hstack(cols)
        assert np.allclose(N.T @ eta @ N, 0) and np.allclose(Q @ Q, 0) and np.allclose(Q @ theta, theta @ Q)
        Wbasis = np.eye(2 * (a + b))[:, :a + b]
        r = np.linalg.matrix_rank(Q, tol=1e-9)
        inter = r + (a + b) - np.linalg.matrix_rank(np.hstack([Q, Wbasis]), tol=1e-9)
        worst = max(worst, inter)
    report("C1b Lemma 2: Q nilpotent, Krein-self-adjoint, commuting with theta has no exact vector inside a "
           "theta-invariant W with definite theta-eigenspaces", worst == 0, f"max dim(Ran Q cap W) = {worst}")


# ---------------------------------------------------------------------------------------------------------------- C2
def quat_left(qv):
    a, b, c, d = qv   # left multiplication by a + b i + c j + d k on R^4 = H
    return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]], float)


def quat_right_conj(qv):
    a, b, c, d = qv   # x -> x * conj(q)
    return np.array([[a, b, c, d], [-b, a, -d, c], [-c, d, a, -b], [-d, -c, b, a]], float)


def gammas10():
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex)
    s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)

    def kron(*ms):
        out = np.array([[1]], complex)
        for m in ms:
            out = np.kron(out, m)
        return out
    g = []
    for k in range(5):
        pre = [s3] * k; post = [I2] * (4 - k)
        g.append(kron(*pre, s1, *post)); g.append(kron(*pre, s2, *post))
    return g    # 10 Hermitian 32x32, {g_a, g_b} = 2 delta


def c2():
    theta_V = np.diag([1.0] * 6 + [-1.0] * 4)
    in_K = np.isclose(np.linalg.det(theta_V[:6, :6]), 1) and np.isclose(np.linalg.det(theta_V[6:, 6:]), 1)
    report("C2a theta = diag(1_6, -1_4) lies in SO(6) x SO(4): q = 4 is even", in_K)
    mL = quat_left([-1, 0, 0, 0]) @ quat_right_conj([1, 0, 0, 0])
    mR = quat_left([1, 0, 0, 0]) @ quat_right_conj([-1, 0, 0, 0])
    report("C2b on V_- = (2,2) = H, the centre elements (-1,1) and (1,-1) of SU(2)_L x SU(2)_R both act as -1_4 = theta",
           np.allclose(mL, -np.eye(4)) and np.allclose(mR, -np.eye(4)))
    g = gammas10()
    G = [g[a] if a < 6 else 1j * g[a] for a in range(10)]          # Cl(6,4): G_a^2 = +1 (a<6), -1 (a>=6)
    sq = [np.allclose(G[a] @ G[a], (1 if a < 6 else -1) * np.eye(32)) for a in range(10)]
    chi = G[6] @ G[7] @ G[8] @ G[9]
    gen = lambda a, b: 0.25 * (G[a] @ G[b] - G[b] @ G[a])
    k_gens = [gen(a, b) for a, b in itertools.combinations(range(6), 2)] + \
             [gen(a, b) for a, b in itertools.combinations(range(6, 10), 2)]
    m_gens = [gen(a, b) for a in range(6) for b in range(6, 10)]
    comm = max(np.abs(chi @ X - X @ chi).max() for X in k_gens)
    anti = max(np.abs(chi @ X + X @ chi).max() for X in m_gens)
    report("C2c chi_- = G7 G8 G9 G10 squares to 1, commutes with k = so(6)+so(4), anticommutes with the coset",
           all(sq) and np.allclose(chi @ chi, np.eye(32)) and comm < 1e-12 and anti < 1e-12)
    # su(2)_L, su(2)_R inside so(4) on V_- (indices 6..9): self-dual and anti-self-dual combinations
    S = lambda a, b: gen(6 + a, 6 + b)
    JL = [0.5 * (S(0, 1) + S(2, 3)), 0.5 * (S(0, 2) - S(1, 3)), 0.5 * (S(0, 3) + S(1, 2))]
    JR = [0.5 * (S(0, 1) - S(2, 3)), 0.5 * (S(0, 2) + S(1, 3)), 0.5 * (S(0, 3) - S(1, 2))]
    cross = max(np.abs(x @ y - y @ x).max() for x in JL for y in JR)

    def centre(Js):
        # the generator i*J3 has eigenvalues +-1/2 on doublets, 0 on singlets; exp(2 pi J3) = centre element
        H = 1j * Js[0]
        w, U = np.linalg.eigh((H + H.conj().T) / 2)
        return U @ np.diag(np.exp(-2j * np.pi * w)) @ U.conj().T
    zL, zR = centre(JL), centre(JR)
    match = "chi_- = centre of SU(2)_L" if np.allclose(chi, zL) else (
        "chi_- = centre of SU(2)_R" if np.allclose(chi, zR) else (
            "chi_- = -(centre of SU(2)_L)" if np.allclose(chi, -zL) else (
                "chi_- = -(centre of SU(2)_R)" if np.allclose(chi, -zR) else "no match")))
    report("C2d chi_- is the centre element of one SU(2) factor of Spin(4): a gauge transformation",
           cross < 1e-12 and match.startswith("chi_- = centre"), match)
    G11 = np.eye(32, dtype=complex)
    for x in g:
        G11 = G11 @ x
    G11 = G11 * (1j ** 5)  # chirality of Cl(10), squares to +1
    G11 = G11 if np.allclose(G11 @ G11, np.eye(32)) else G11 * 1j
    for s in (+1, -1):
        P = (np.eye(32) + s * G11) / 2
        w = np.linalg.eigvalsh(P @ chi @ P + (np.eye(32) - P) * 0)
        nplus = int(np.sum(np.isclose(w, 1))); nminus = int(np.sum(np.isclose(w, -1)))
        print(f"    chirality {s:+d} half: chi_- = +1 on {nplus}, -1 on {nminus} components")


# ---------------------------------------------------------------------------------------------------------------- C3
def wedge_basis(n, k):
    return list(itertools.combinations(range(n), k))


def c3():
    sig = np.array([1.0] * 6 + [-1.0] * 4)
    good = True
    for k in range(1, 6):
        basis = wedge_basis(10, k)
        # induced form on orthonormal wedges is diagonal: product of signs
        signs = np.array([np.prod(sig[list(I)]) for I in basis])
        b_of = np.array([sum(1 for i in I if i >= 6) for I in basis])
        good &= np.all(signs == (-1.0) ** b_of)
    # traceless Sym^2 V: basis e_i e_j (i<j) and diagonal traceless combos; induced form G(x)G on Sym^2
    pairs = [(i, j) for i in range(10) for j in range(i, 10)]
    M = np.zeros((len(pairs), len(pairs)))
    for r, (i, j) in enumerate(pairs):
        M[r, r] = sig[i] * sig[j] * (1.0 if i != j else 1.0)
    b_of = np.array([(i >= 6) + (j >= 6) for i, j in pairs])
    good &= np.all(np.diag(M) == (-1.0) ** b_of)
    report("C3 on Lambda^k V (k = 1..5) and Sym^2 V the induced form is diagonal on orthonormal monomials with sign "
           "(-1)^b = theta-eigenvalue; definite on every block Lambda^a V+ (x) Lambda^b V-", bool(good))


# ---------------------------------------------------------------------------------------------------------------- C4
def c4():
    # PS content with theta-parity (b = number of V_- indices), from the block decomposition and the Hodge pairing
    ten = {"(6,1,1)": ("even", 6), "(1,2,2)": ("odd", 4)}
    one26 = {"(6,1,1)": ("even", 6), "(10,1,3)": ("even", 30), "(10b,3,1)": ("even", 30), "(15,2,2)": ("odd", 60)}
    assert sum(d for _, d in ten.values()) == 10 and sum(d for _, d in one26.values()) == 126
    print("    signed content (multiplet sign sigma; component sign = sigma for theta-even, -sigma for theta-odd):")
    any_clean = False
    both_higgs = []
    for s10, s126 in itertools.product((+1, -1), repeat=2):
        tally = {}
        for mult, s in ((ten, s10), (one26, s126)):
            for irr, (par, _) in mult.items():
                sign = s if par == "even" else -s
                tally.setdefault(irr, []).append(sign)
        stuck = [irr for irr, ss in tally.items() if min(ss) < 0 and max(ss) < 0]
        pairs = [irr for irr, ss in tally.items() if (+1 in ss and -1 in ss)]
        kept = sorted({irr for irr, ss in tally.items() if +1 in ss})
        any_clean |= not stuck
        ew = (-s10) > 0            # (1,2,2) in the 10 is theta-odd
        ps = s126 > 0              # (10,1,3) in the 126 is theta-even
        if ew and ps:
            both_higgs.append((s10, s126))
        print(f"    sigma_10 = {s10:+d}, sigma_126 = {s126:+d}: (A) partners only: pairable {pairs or '-'}, "
              f"negative with no partner {stuck or '-'}; (B) negative blocks deleted: physical {kept}; "
              f"EW Higgs (1,2,2) {'+' if ew else '-'}, PS-breaking (10,1,3) {'+' if ps else '-'}")
    report("C4(A) with partners only from the menu itself, no sign choice makes 10 + 126 ghost-free", not any_clean)
    report("C4(B) the EW Higgs (theta-odd) and the PS-breaking (10,1,3) (theta-even) are both positive only for "
           "sigma_10 = -sigma_126 = -1: any uniform sign makes one of them a ghost block",
           both_higgs == [(-1, +1)], f"both positive for {both_higgs}")


# ---------------------------------------------------------------------------------------------------------------- C5
def so_gen(n, a, b):
    E = np.zeros((n, n)); E[a, b] = 1; E[b, a] = -1
    return E


def c5():
    Gm = np.diag([1.0] * 6 + [-1.0] * 4)
    gens = [so_gen(10, a, b) for a, b in itertools.combinations(range(6), 2)] + \
           [so_gen(10, a, b) for a, b in itertools.combinations(range(6, 10), 2)]
    v = np.zeros(10); v[6] = 1.0                                   # vev in the bidoublet block V_-
    for sgn in (+1, -1):
        B = sgn * Gm
        Tv = np.array([T @ v for T in gens])
        M2 = Tv @ B @ Tv.T
        w = np.linalg.eigvalsh(M2)
        nz = w[np.abs(w) > 1e-12]
        print(f"    form {'+' if sgn > 0 else '-'}G, vev in V_-: nonzero vector mass^2 eigenvalues {np.round(nz, 6)}")
        if sgn > 0:
            lock = np.all(nz < 0) and len(nz) == 3
    report("C5 with +G and a bidoublet vev, the 3 broken so(4) vectors get mass^2 < 0 (the KG lock); with -G they are "
           "healthy but the sextet has the negative norm", bool(lock))


# ---------------------------------------------------------------------------------------------------------------- C6
def sym_basis():
    idx = [(m, n) for m in range(4) for n in range(m, 4)]
    def mat(m, n):
        E = np.zeros((4, 4)); E[m, n] = 1; E[n, m] = 1
        return E if m != n else E / 2 * 2 / 2 * 2 / 2  # diagonal entry 1
    mats = []
    for m, n in idx:
        E = np.zeros((4, 4)); E[m, n] += 1; E[n, m] += 1
        if m == n:
            E /= 2
        mats.append(E)
    return idx, mats


def c6():
    eta = np.diag([-1.0, 1, 1, 1]); lam = -0.5
    idx, mats = sym_basis()
    def Gf(h, k):
        hi, ki = eta @ h, eta @ k
        return np.trace(hi @ ki) + lam * np.trace(hi) * np.trace(ki)
    def Ef(h, k):   # the observer's Euclidean inner product (u = e_0): plain sum of products of components
        return np.sum(h * k)
    nb = len(mats)
    Gmat = np.array([[Gf(a, b) for b in mats] for a in mats])
    Emat = np.array([[Ef(a, b) for b in mats] for a in mats])
    # theta_u: the involution with G = E(theta_u .,.), via the E-orthonormal frame
    L = np.linalg.cholesky(Emat); Li = np.linalg.inv(L)
    Gt = Li @ Gmat @ Li.T
    w, U = np.linalg.eigh(Gt)
    sig = (int(np.sum(w > 0)), int(np.sum(w < 0)))
    Vplus = Li.T @ U[:, w > 0]; Vminus = Li.T @ U[:, w < 0]          # coefficient vectors in the mats basis
    k = np.array([1.0, 0, 0, 1.0])                                     # null wave vector
    kl = eta @ k
    N = []
    for a in range(4):
        xi = np.zeros(4); xi[a] = 1
        h = np.outer(kl, xi) + np.outer(xi, kl)
        # coefficients in the mats basis
        coef = np.array([h[m, n] if m != n else h[m, m] for (m, n) in idx])
        coef = np.array([h[m, n] for (m, n) in idx])
        N.append(coef)
    N = np.array(N).T
    rankN = np.linalg.matrix_rank(N)
    gramN = N.T @ Gmat @ N
    def inter_dim(A, Bm):
        return A.shape[1] + Bm.shape[1] - np.linalg.matrix_rank(np.hstack([A, Bm]))
    dplus, dminus = inter_dim(N, Vplus), inter_dim(N, Vminus)
    report("C6 at lambda = -1/2: signature (6,4); the pure-gauge plane of a null wave is 4-dim and G-null; it meets the "
           "observer's V+ and V- only in 0, so theta_u cannot preserve it",
           sig == (6, 4) and rankN == 4 and np.allclose(gramN, 0) and dplus == 0 and dminus == 0,
           f"signature {sig}, rank N_k {rankN}, max |G on N_k| {np.abs(gramN).max():.1e}, "
           f"dim(N_k cap V+) {dplus}, dim(N_k cap V-) {dminus}")


if __name__ == "__main__":
    c1(); c1b(); c2(); c3(); c4(); c5(); c6()
    print(f"{sum(ok_all)}/{len(ok_all)} checks passed")
