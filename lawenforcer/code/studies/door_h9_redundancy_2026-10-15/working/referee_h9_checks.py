"""Referee checks for door H9 (15 Oct 2026). Independent of h9_checks.py (nothing imported from it).

R1  Lemma 1 from the other side: random NONZERO nilpotent Krein-self-adjoint Q never commute with J. In fact
    ||[Q,J]||_F = sqrt(2) ||Q||_F exactly (tr Q^2 = 0 splits Q into equal J-even and J-odd parts). h9_checks C1 only
    checks that a matrix built block-diagonal and symmetric is symmetric.
R2  C6's observer form: is E^-1 G an involution (eigenvalues +-1)? Which modes span V+ and V-?
R3  The real 252 = Lambda^5 V of so(6,4): Hodge star squares to -1 and commutes with so(6,4); the complex 126 is its
    +i eigenspace; B vanishes on 126 x 126 (so 126* = 126bar); the 126 is not self-conjugate (weights); dims of its
    theta-eigenspaces; PS content of each from Casimirs; which SU(4) chirality goes with which SU(2) triplet.
R4  Commutant dimensions: 10, 45, 54 (real type: 1) and the real 252 (complex type: 2 = span{1, *}); B* is
    antisymmetric, so the invariant SYMMETRIC forms on the 252 are still one line.
R5  Vector multiplets: a Gupta-Bleuler null daughter k (x) e_a lies inside one theta-eigenspace of a vector multiplet,
    whose norm eta (x) K is indefinite there. Theorem 3(2) needs the scalar (or fixed-helicity) restriction.
R6  Sylvester: scalars with norm S and gauge shifts v_i (healthy F^2): #negative S-directions = #negative vector
    mass^2 + #negative physical scalars. No redundancy with a healthy propagating gauge field lowers the count.
R7  Spinor lifts: z_L z_R = -1 on the 32, so chi_- and -chi_- are both lifts of theta, the centres of the two factors.
R8  The blueprint's door-table counts, recomputed from its status column, before and after the proposed H9 change.
"""
import itertools
import re
from pathlib import Path

import numpy as np

rng = np.random.default_rng(1510)
ok_all = []


def report(name, ok, detail=""):
    ok_all.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


# ------------------------------------------------------------------------------------------------------------ R1
def r1(trials=400):
    ratios, nil, ksa = [], 0.0, 0.0
    for _ in range(trials):
        p, q = (int(x) for x in rng.integers(1, 7, size=2))
        J = np.diag([1.0] * p + [-1.0] * q)
        r = int(rng.integers(1, min(p, q) + 1))
        A = np.linalg.qr(rng.normal(size=(p, p)))[0][:, :r]
        B = np.linalg.qr(rng.normal(size=(q, q)))[0][:, :r]
        N = np.vstack([A, B])                     # columns n_i with [n_i, n_j] = A^T A - B^T B = 0: isotropic
        M = rng.normal(size=(r, r)); M = M + M.T
        Q = N @ M @ N.T @ J                       # Q x = sum_ij M_ij n_i [n_j, x]
        nil = max(nil, np.abs(Q @ Q).max() / np.abs(Q).max())
        ksa = max(ksa, np.abs(J @ Q - (J @ Q).T).max())
        ratios.append(np.linalg.norm(Q @ J - J @ Q) / np.linalg.norm(Q))
    ratios = np.array(ratios)
    report("R1 nonzero nilpotent Krein-self-adjoint Q: ||[Q,J]||_F / ||Q||_F = sqrt 2 in every trial",
           nil < 1e-12 and ksa < 1e-12 and np.allclose(ratios, np.sqrt(2)),
           f"max |Q^2|/|Q| {nil:.1e}, max |JQ-(JQ)^T| {ksa:.1e}, ratio range [{ratios.min():.12f}, {ratios.max():.12f}]")


# ------------------------------------------------------------------------------------------------------------ R2
def r2():
    eta = np.diag([-1.0, 1, 1, 1]); lam = -0.5
    idx = [(m, n) for m in range(4) for n in range(m, 4)]
    mats = []
    for m, n in idx:
        E = np.zeros((4, 4)); E[m, n] += 1; E[n, m] += 1
        if m == n:
            E /= 2
        mats.append(E)
    G = np.array([[np.trace(eta @ a @ eta @ b) + lam * np.trace(eta @ a) * np.trace(eta @ b) for b in mats] for a in mats])
    E = np.array([[np.sum(a * b) for b in mats] for a in mats])
    w = np.linalg.eigvals(np.linalg.solve(E, G))
    inv = np.allclose(np.sort(np.abs(w)), 1.0)
    # V-: eigenvectors of E^-1 G with eigenvalue -1, as symmetric matrices
    wv, U = np.linalg.eig(np.linalg.solve(E, G))
    neg = [sum(c * m for c, m in zip(np.real(U[:, i]), mats)) for i in range(len(wv)) if np.real(wv[i]) < 0]
    conf = eta.copy()                              # the conformal mode h = g
    lapse = np.diag([1.0, 1 / 3, 1 / 3, 1 / 3])
    span = np.array([m.ravel() for m in neg]).T
    def in_span(h):
        c = np.linalg.lstsq(span, h.ravel(), rcond=None)[0]
        return np.allclose(span @ c, h.ravel())
    shifts_in = all(in_span(np.eye(4)[[0]].T @ np.eye(4)[[i]] + np.eye(4)[[i]].T @ np.eye(4)[[0]]) for i in (1, 2, 3))
    report("R2 C6's E is a majorant of G_-1/2 (E^-1 G is an involution); V- = 3 shifts + the conformal mode, and the "
           "lapse-like diag(1,1/3,1/3,1/3) is not in V-", inv and len(neg) == 4 and shifts_in and in_span(conf)
           and not in_span(lapse), f"|eig(E^-1 G)| = {np.round(np.sort(np.abs(w)), 12)}")


# ------------------------------------------------------------------------------------------------------------ wedges
def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def wedge_rep(X, k, n=10):
    basis = list(itertools.combinations(range(n), k)); pos = {I: i for i, I in enumerate(basis)}
    R = np.zeros((len(basis), len(basis)))
    for c, I in enumerate(basis):
        for slot, i in enumerate(I):
            for j in range(n):
                if X[j, i] == 0:
                    continue
                if j in I and j != i:
                    continue
                J = list(I); J[slot] = j
                s = perm_sign(J)
                R[pos[tuple(sorted(J))], c] += s * X[j, i]
    return R, basis


def so_gen(n, a, b):
    E = np.zeros((n, n)); E[a, b] = 1; E[b, a] = -1
    return E


def boost_gen(n, a, b):              # a < 6 <= b: preserves G = diag(1_6, -1_4)
    E = np.zeros((n, n)); E[a, b] = 1; E[b, a] = 1
    return E


Gsig = np.array([1.0] * 6 + [-1.0] * 4)
K6 = [so_gen(10, a, b) for a, b in itertools.combinations(range(6), 2)]
K4 = [so_gen(10, a, b) for a, b in itertools.combinations(range(6, 10), 2)]
Pgen = [boost_gen(10, a, b) for a in range(6) for b in range(6, 10)]
ALL = K6 + K4 + Pgen
assert all(np.allclose(np.diag(Gsig) @ X + X.T @ np.diag(Gsig), 0) for X in ALL)


def su2_pair():
    L = lambda a, b: so_gen(10, 6 + a, 6 + b)
    JL = [0.5 * (L(0, 1) + L(2, 3)), 0.5 * (L(0, 2) - L(1, 3)), 0.5 * (L(0, 3) + L(1, 2))]
    JR = [0.5 * (L(0, 1) - L(2, 3)), 0.5 * (L(0, 2) + L(1, 3)), 0.5 * (L(0, 3) - L(1, 2))]
    assert max(np.abs(x @ y - y @ x).max() for x in JL for y in JR) < 1e-14
    return JL, JR


# ------------------------------------------------------------------------------------------------------------ R3
def r3():
    Rk6 = [wedge_rep(X, 5)[0] for X in K6]
    Rk4 = [wedge_rep(X, 5)[0] for X in K4]
    Rp = [wedge_rep(X, 5)[0] for X in Pgen]
    basis = list(itertools.combinations(range(10), 5)); pos = {I: i for i, I in enumerate(basis)}
    bvec = np.array([sum(1 for i in I if i >= 6) for I in basis])
    Bform = np.diag((-1.0) ** bvec)                 # induced form on Lambda^5: prod of G_ii
    Theta = np.diag((-1.0) ** bvec)                 # theta on Lambda^5
    star = np.zeros((252, 252))
    for c, I in enumerate(basis):
        Ic = tuple(i for i in range(10) if i not in I)
        star[pos[Ic], c] = np.prod(Gsig[list(I)]) * perm_sign(list(I) + list(Ic))
    # check the convention alpha ^ *beta = B(alpha, beta) vol on basis elements
    sq = np.allclose(star @ star, -np.eye(252))
    comm = max(np.abs(star @ R - R @ star).max() for R in Rk6 + Rk4 + Rp)
    report("R3a Hodge star on Lambda^5 V, signature (6,4): ** = -1 and * commutes with all of so(6,4)",
           sq and comm < 1e-12, f"max |[*, X]| = {comm:.1e}")
    P = (np.eye(252) - 1j * star) / 2                 # projector onto the +i eigenspace
    U, s, _ = np.linalg.svd(P); U = U[:, s > 0.5]     # orthonormal basis of the complex 126
    Bon = np.abs(U.T @ Bform @ U).max()               # bilinear B on 126 x 126
    h = U.conj().T @ Bform @ U                        # Hermitian form on the 126
    th = U.conj().T @ Theta @ U
    wt, Vt = np.linalg.eigh((th + th.conj().T) / 2)
    Ue, Uo = U @ Vt[:, wt > 0], U @ Vt[:, wt < 0]
    he = np.linalg.eigvalsh(Ue.conj().T @ Bform @ Ue); ho = np.linalg.eigvalsh(Uo.conj().T @ Bform @ Uo)
    report("R3b the 126 (dim 126): B vanishes on 126 x 126 (126* = 126bar); its theta-even part has dim 66 with h > 0, "
           "its theta-odd part dim 60 with h < 0",
           U.shape[1] == 126 and Bon < 1e-12 and Ue.shape[1] == 66 and Uo.shape[1] == 60 and he.min() > 0.99
           and ho.max() < -0.99, f"max |B(126,126)| {Bon:.1e}; h-eigs even [{he.min():.3f},{he.max():.3f}], "
           f"odd [{ho.min():.3f},{ho.max():.3f}]")
    # not self-conjugate: Cartan weights on the 126 are not symmetric under w -> -w
    c = np.array([1.0, np.sqrt(2), np.sqrt(3), np.sqrt(5), np.sqrt(7)])
    H = sum(cj * wedge_rep(so_gen(10, 2 * j, 2 * j + 1), 5)[0] for j, cj in enumerate(c))
    Hr = U.conj().T @ (1j * H) @ U
    wts = np.sort(np.round(np.linalg.eigvalsh((Hr + Hr.conj().T) / 2), 8))
    report("R3c the 126 is not self-conjugate (Cartan spectrum not symmetric under w -> -w), so 126 != 126bar",
           not np.allclose(wts, np.sort(-wts)))
    # PS content from Casimirs on each theta-eigenspace
    JL, JR = su2_pair()
    RJL = [wedge_rep(X, 5)[0] for X in JL]; RJR = [wedge_rep(X, 5)[0] for X in JR]
    C6 = -sum(R @ R for R in Rk6) / 2               # SU(4) normalisation: C(4)=15/8, C(6)=5/2, C(10)=9/2, C(15)=4
    CL = -sum(R @ R for R in RJL); CR = -sum(R @ R for R in RJR)
    def content(W):
        ops = [W.conj().T @ M @ W for M in (C6, CL, CR)]
        gen = ops[0] + np.pi * ops[1] + np.e * ops[2]
        w, V = np.linalg.eigh((gen + gen.conj().T) / 2)
        out = {}
        for i in range(V.shape[1]):
            v = V[:, i]
            key = tuple(float(np.round(np.real(v.conj() @ o @ v), 6)) for o in ops)
            out[key] = out.get(key, 0) + 1
        return out
    ce, co = content(Ue), content(Uo)
    want_e = {(2.5, 0.0, 0.0): 6, (4.5, 0.0, 2.0): 30, (4.5, 2.0, 0.0): 30}
    want_o = {(4.0, 0.75, 0.75): 60}
    report("R3d theta-even part of the 126 = (6,1,1) + (10,1,3)-type + (10,3,1)-type; theta-odd part = (15,2,2): "
           "theta = (-1)^(2 I_R) on the menu", ce == want_e and co == want_o, f"even {ce}; odd {co}")
    # SU(4) chirality of the two 10s: 6D Hodge star on the V+ indices of the (3,2) block
    S6 = np.zeros((252, 252), complex)
    for cidx, I in enumerate(basis):
        Ip = [i for i in I if i < 6]; Im = [i for i in I if i >= 6]
        if len(Ip) != 3:
            continue
        Ipc = [i for i in range(6) if i not in Ip]
        S6[pos[tuple(Ipc + Im)], cidx] = perm_sign(Ip + Ipc)
    def chir(Lval, Rval):
        ops = [Ue.conj().T @ M @ Ue for M in (C6, CL, CR)]
        gen = ops[0] + np.pi * ops[1] + np.e * ops[2]
        w, V = np.linalg.eigh((gen + gen.conj().T) / 2)
        target = 4.5 + np.pi * Lval + np.e * Rval
        W = Ue @ V[:, np.isclose(w, target)]
        s = np.linalg.eigvals(W.conj().T @ S6 @ W)
        return np.round(np.mean(np.imag(s)), 6), np.round(np.std(np.imag(s)), 6)
    a, b = chir(0.0, 2.0), chir(2.0, 0.0)
    report("R3e inside the 126 the SU(2)_R-triplet 10 and the SU(2)_L-triplet 10 have opposite SU(4) chirality "
           "(so a single 126 holds (10,1,3) with (10bar,3,1), or the conjugate pair)", a[1] == 0 and b[1] == 0
           and np.isclose(a[0], -b[0]) and abs(a[0]) > 0.5, f"*_6 eigenvalue i*{a[0]} on (.,1,3), i*{b[0]} on (.,3,1)")
    return star


# ------------------------------------------------------------------------------------------------------------ R4
def commutant_dim_small(reps):
    n = reps[0].shape[0]
    Gm = np.zeros((n * n, n * n))
    for X in reps:
        Kx = np.kron(np.eye(n), X) - np.kron(X.T, np.eye(n))
        Gm += Kx.T @ Kx
    w = np.linalg.eigvalsh(Gm)
    return int(np.sum(w < 1e-9 * max(1.0, w.max())))


def sym2_traceless_rep(X):
    n = 10
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    def to_vec(S):
        return np.array([S[i, j] * (np.sqrt(2) if i != j else 1.0) for i, j in pairs])
    def to_mat(v):
        S = np.zeros((n, n))
        for (i, j), x in zip(pairs, v):
            S[i, j] = S[j, i] = x / (np.sqrt(2) if i != j else 1.0)
        return S
    Gm = np.diag(Gsig)
    # basis of the invariant traceless subspace {S : tr(G S) = sum_i G_ii S_ii = 0}
    cons = np.array([Gm[i, j] * (1 if i == j else 0) for i, j in pairs])
    Q, _ = np.linalg.qr(np.column_stack([cons] + [np.eye(len(pairs))[:, k] for k in range(len(pairs))]))
    Bt = Q[:, 1:len(pairs)]
    Rfull = np.array([to_vec(X @ to_mat(Bt[:, k]) + to_mat(Bt[:, k]) @ X.T) for k in range(Bt.shape[1])]).T
    return Bt.T @ Rfull


def r4(star):
    gens2 = [rng.normal(size=len(ALL)) for _ in range(2)]
    def rand_elems(rep):
        mats = [rep(X) for X in ALL]
        return [sum(c * M for c, M in zip(g, mats)) for g in gens2]
    d10 = commutant_dim_small(rand_elems(lambda X: X))
    d45 = commutant_dim_small(rand_elems(lambda X: wedge_rep(X, 2)[0]))
    d54 = commutant_dim_small(rand_elems(sym2_traceless_rep))
    report("R4a commutants of 10, 45, 54 are 1-dimensional (real type): invariant form unique up to scale",
           (d10, d45, d54) == (1, 1, 1), f"dims {(d10, d45, d54)}")
    # the real 252: work in a joint eigenbasis of the compact Cartan; the commutant preserves weight spaces
    c = np.array([1.0, np.sqrt(2), np.sqrt(3), np.sqrt(5), np.sqrt(7)])
    H = sum(cj * wedge_rep(so_gen(10, 2 * j, 2 * j + 1), 5)[0] for j, cj in enumerate(c))
    w, P = np.linalg.eigh(1j * H)
    keys = np.round(w, 7)
    blocks = {}
    for i, kk in enumerate(keys):
        blocks.setdefault(kk, []).append(i)
    Uix, Vix = [], []
    for ids in blocks.values():
        for u in ids:
            for v in ids:
                Uix.append(u); Vix.append(v)
    Uix, Vix = np.array(Uix), np.array(Vix)
    mats = [wedge_rep(X, 5)[0] for X in ALL]
    Gm = np.zeros((len(Uix), len(Uix)), complex)
    for g in gens2:
        Xp = P.conj().T @ sum(cc * M for cc, M in zip(g, mats)) @ P
        XhX = Xp.conj().T @ Xp; XXh = Xp @ Xp.conj().T
        dv = (Vix[:, None] == Vix[None, :]); du = (Uix[:, None] == Uix[None, :])
        Gm += (dv * XhX[Uix[:, None], Uix[None, :]]
               - np.conj(Xp[Uix[None, :], Uix[:, None]]) * Xp[Vix[None, :], Vix[:, None]]
               - Xp[Uix[:, None], Uix[None, :]] * np.conj(Xp[Vix[:, None], Vix[None, :]])
               + du * XXh[Vix[None, :], Vix[:, None]])
    ev = np.linalg.eigvalsh((Gm + Gm.conj().T) / 2)
    d252 = int(np.sum(ev < 1e-9 * ev.max()))
    Bform = np.diag((-1.0) ** np.array([sum(1 for i in I if i >= 6) for I in itertools.combinations(range(10), 5)]))
    BS = Bform @ star
    report("R4b the real 252 = Lambda^5 V: commutant dim 2 (span{1, *}); B* is antisymmetric, so the invariant "
           "symmetric forms are one line (Prop. 2(d)'s uniqueness holds here, but not by the absolutely-irreducible "
           "Schur argument)", d252 == 2 and np.allclose(BS, -BS.T), f"commutant dim {d252}, weight blocks "
           f"{sorted({len(v) for v in blocks.values()})}, unknowns {len(Uix)}")


# ------------------------------------------------------------------------------------------------------------ R5
def r5():
    M = np.diag([-1.0, 1, 1, 1])                     # polarisation norm (mostly plus): timelike negative
    thetaAd = np.array([1.0] * 3 + [-1.0] * 2)       # toy internal theta: 3 compact, 2 coset directions
    sigma = -1.0                                      # YM sign: K = sigma * Ad(theta) (definite on theta-blocks)
    K = sigma * np.diag(thetaAd)
    Pform = np.kron(M, K)
    Th = np.kron(np.eye(4), np.diag(thetaAd))
    k = np.array([1.0, 0, 0, 1.0]); kb = np.array([1.0, 0, 0, -1.0])
    a = 0
    e = np.eye(5)[a]
    d, pbar = np.kron(k, e), np.kron(kb, e)
    same_theta = np.allclose(Th @ d, thetaAd[a] * d) and np.allclose(Th @ pbar, thetaAd[a] * pbar)
    null = np.isclose(d @ Pform @ d, 0) and np.isclose(pbar @ Pform @ pbar, 0)
    hyper = not np.isclose(d @ Pform @ pbar, 0)
    Eplus = np.kron(np.eye(4), np.diag((thetaAd > 0).astype(float)))
    wE = np.linalg.eigvalsh(Pform[np.ix_(np.diag(Eplus) > 0, np.diag(Eplus) > 0)])
    report("R5 vector multiplet: the GB daughter k(x)e_a and its partner kbar(x)e_a lie in ONE theta-eigenspace, "
           "span a hyperbolic plane, and that eigenspace's norm is indefinite: a quartet inside the multiplet",
           same_theta and null and hyper and wE.min() < 0 < wE.max(),
           f"norm on the theta=+1 polarisation space has eigenvalues {sorted(set(float(x) for x in np.round(wE, 6)))}")


# ------------------------------------------------------------------------------------------------------------ R6
def r6(trials=300):
    good = True
    for _ in range(trials):
        n = int(rng.integers(3, 9)); m = int(rng.integers(1, n))
        npos = int(rng.integers(1, n)); S = np.diag([1.0] * npos + [-1.0] * (n - npos))
        O = np.linalg.qr(rng.normal(size=(n, n)))[0]; S = O.T @ S @ O     # generic basis
        V = rng.normal(size=(n, m))                                       # shift directions of m generators
        Mv = V.T @ S @ V                                                  # vector mass^2 (healthy F^2 assumed)
        if abs(np.linalg.det(Mv)) < 1e-6:
            continue
        # physical scalars: S-orthogonal complement of span V
        Wc = np.linalg.svd((S @ V).T)[2][m:].T
        Sw = Wc.T @ S @ Wc
        neg_vec = int(np.sum(np.linalg.eigvalsh(Mv) < 0)); neg_phys = int(np.sum(np.linalg.eigvalsh(Sw) < 0))
        good &= (neg_vec + neg_phys == n - npos)
    report("R6 Sylvester: #negative scalar directions = #tachyonic vectors + #negative physical scalars, for every "
           "shift (Higgs or Stueckelberg) pattern with a healthy propagating gauge field", bool(good))


# ------------------------------------------------------------------------------------------------------------ R7
def r7():
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex)
    s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)
    def kron(*ms):
        out = np.array([[1]], complex)
        for mm in ms:
            out = np.kron(out, mm)
        return out
    g = []
    for k in range(5):
        g.append(kron(*([s3] * k), s1, *([I2] * (4 - k)))); g.append(kron(*([s3] * k), s2, *([I2] * (4 - k))))
    G = [g[a] if a < 6 else 1j * g[a] for a in range(10)]
    chi = G[6] @ G[7] @ G[8] @ G[9]
    gen = lambda a, b: 0.25 * (G[a] @ G[b] - G[b] @ G[a])
    S = lambda a, b: gen(6 + a, 6 + b)
    JL = [0.5 * (S(0, 1) + S(2, 3)), 0.5 * (S(0, 2) - S(1, 3)), 0.5 * (S(0, 3) + S(1, 2))]
    JR = [0.5 * (S(0, 1) - S(2, 3)), 0.5 * (S(0, 2) + S(1, 3)), 0.5 * (S(0, 3) - S(1, 2))]
    def centre(Js):
        Hh = 1j * Js[0]
        w, U = np.linalg.eigh((Hh + Hh.conj().T) / 2)
        return U @ np.diag(np.exp(-2j * np.pi * w)) @ U.conj().T
    zL, zR = centre(JL), centre(JR)
    report("R7 on the 32: z_L z_R = -1, chi_- = z_L and -chi_- = z_R in this script's labels; both +-chi_- lift "
           "theta, so 'which SU(2) factor' is fixed only with the sign of the lift (and the record's L/R convention)",
           np.allclose(zL @ zR, -np.eye(32)) and np.allclose(chi, zL) and np.allclose(-chi, zR))


# ------------------------------------------------------------------------------------------------------------ R8
def r8():
    bp = Path(__file__).resolve().parents[2] / "dynamics_blueprint_2026-10" / "NOTE.md"
    text = bp.read_text(encoding="utf-8")
    sect = text.split("### 3.1 Table", 1)[1].split("Counts, by row", 1)[0]
    rows = [ln for ln in sect.splitlines() if ln.startswith("| ") and not ln.startswith("| door") and "---" not in ln]
    status = {}
    for ln in rows:
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        status[cells[0]] = cells[-1]
    def cls(s):
        for key in ("CLOSED (theorem)", "CLOSED (data)", "CLOSED (tested)", "MODEL-BUILDING", "OPEN-GENERIC",
                    "UNTESTED", "UNCLEAR"):
            if s.startswith(key):
                return key
        return "?"
    def tally(st):
        out = {}
        for v in st.values():
            out[cls(v)] = out.get(cls(v), 0) + 1
        return out
    before = tally(status)
    h9 = [k for k in status if k.startswith("H9")][0]
    after_mb = dict(status); after_mb[h9] = "MODEL-BUILDING"
    after_th = dict(status); after_th[h9] = "CLOSED (theorem)"
    a, t = tally(after_mb), tally(after_th)
    closed = lambda d: d.get("CLOSED (theorem)", 0) + d.get("CLOSED (data)", 0) + d.get("CLOSED (tested)", 0)
    print(f"    rows {len(status)}; before {before}")
    print(f"    H9 -> MODEL-BUILDING: closed {closed(a)}, MB {a.get('MODEL-BUILDING')}, OG {a.get('OPEN-GENERIC')}, "
          f"untested/unclear {a.get('UNTESTED', 0) + a.get('UNCLEAR', 0)}")
    print(f"    H9 -> CLOSED (theorem): closed {closed(t)} ({t.get('CLOSED (theorem)')}/{t.get('CLOSED (data)')}/"
          f"{t.get('CLOSED (tested)')}), MB {t.get('MODEL-BUILDING')}, OG {t.get('OPEN-GENERIC')}")
    report("R8 the note's recount (13 closed, 9 + 2 open, 6 untested or unclear) follows from BP's table",
           len(status) == 30 and closed(a) == 13 and a.get("MODEL-BUILDING") == 9 and a.get("OPEN-GENERIC") == 2
           and a.get("UNTESTED", 0) + a.get("UNCLEAR", 0) == 6)


if __name__ == "__main__":
    r1(); r2(); star = r3(); r4(star); r5(); r6(); r7(); r8()
    print(f"{sum(ok_all)}/{len(ok_all)} checks passed")
