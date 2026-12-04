"""Test M14, Q-b (M14_PROTOCOL.txt P8): the 4 + 10 split of (7,7). Centraliser of the spacetime spin algebra,
decomposition of the Majorana-Weyl 64, kinetic signs of the ten internal scalars. Output: m14_qb_output.txt."""
import itertools
import sys

import numpy as np

from m14_common import chirality, clifford_residual, halves, signature_gammas, uN_basis

sys.stdout.reconfigure(newline="\n")
SEED = 20261113
TOL = 1e-9


def eig_basis(M, val):                       # copied from the template
    w, V = np.linalg.eig(M)
    idx = np.where(np.abs(w - val) < 1e-7)[0]
    B, _ = np.linalg.qr(V[:, idx])
    return B


def centraliser(all_gens, st_gens, tol=1e-8):
    """Real null space of c -> sum_i c_i [X_i, S] over all S (template's centraliser_dim, returning the vectors)."""
    cols = np.array([np.concatenate([(X @ S - S @ X).ravel() for S in st_gens]) for X in all_gens]).T
    A = np.vstack([np.real(cols), np.imag(cols)])
    u, sv, vt = np.linalg.svd(A, full_matrices=False)      # vt is 91 x 91
    rank = int(np.sum(sv > tol * max(1.0, sv[0])))
    return vt[rank:]                         # rows: coefficient vectors


def commutant_dim(mats, n):                  # copied from the template
    I = np.eye(n)
    if n > 40:
        # same null space from the Gram matrix sum_i A_i^dagger A_i (n^2 x n^2); the SVD of the stacked rows is too
        # slow at n = 64. Gram eigenvalues are squared singular values, so the threshold is squared as well.
        G = np.zeros((n * n, n * n), complex)
        for X in mats:
            # A = X (x) 1 - 1 (x) X^T ;  A^dagger A expanded with (P (x) Q)(R (x) S) = PR (x) QS
            Xh = X.conj().T
            G += np.kron(Xh @ X, I) - np.kron(Xh, X.T) - np.kron(X, X.conj()) + np.kron(I, X.conj() @ X.T)
        ev = np.linalg.eigvalsh(G)
        return int(np.sum(ev < 1e-12 * max(1.0, ev[-1])))
    rows = []
    for X in mats:
        rows.append(np.kron(X, I) - np.kron(I, X.T))
    A = np.vstack(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    return n * n - int(np.sum(sv > 1e-8 * max(1.0, sv[0])))


Gam, eta, (pos, neg) = signature_gammas(7, 7)
assert clifford_residual(Gam, eta) == 0.0
Gs, _ = chirality(Gam)
ip, im = halves(Gs)
allp = list(range(14))
gens = {(a, b): 0.5 * Gam[a] @ Gam[b] for a, b in itertools.combinations(allp, 2)}
keys = list(gens)
print("=" * 118)
print("Q-b.1  centraliser of the spacetime spin algebra in so(7,7) (91 generators), Lorentzian four-planes")
print("=" * 118)
print(f"  directions 0-6 positive, 7-13 negative; so(7,7) generators: {len(gens)}")
splits = {}
for k in (1, 3):
    st = list(range(k)) + list(range(7, 7 + 4 - k))
    it = [a for a in allp if a not in st]
    st_gens = [gens[(a, b)] for a, b in itertools.combinations(st, 2)]
    in_keys = list(itertools.combinations(it, 2))
    Cv = centraliser([gens[kk] for kk in keys], st_gens)
    cdim = Cv.shape[0]
    # span of the internal generators inside the centraliser
    ind = np.zeros((len(in_keys), len(keys)))
    for r, kk in enumerate(in_keys):
        ind[r, keys.index(kk)] = 1
    joint = np.linalg.matrix_rank(np.vstack([Cv, ind]), tol=1e-8)
    # trace form on the centraliser
    mats = [sum(c * gens[kk] for c, kk in zip(row, keys)) for row in Cv]
    gram = np.array([[np.real(np.trace(X @ Y)) for Y in mats] for X in mats])
    ev = np.linalg.eigvalsh((gram + gram.T) / 2)
    ncomp, nnon = int(np.sum(ev < -1e-8)), int(np.sum(ev > 1e-8))
    p_in = sum(1 for a in it if eta[a] > 0)
    q_in = len(it) - p_in
    print(f"  k={k}: spacetime directions {st}, signature ({k},{4 - k}); internal directions {it}, signature ({p_in},{q_in})")
    print(f"       centraliser real dimension {cdim}; rank of (centraliser + internal rotations) {joint} "
          f"(equal => centraliser = so({p_in},{q_in}))")
    print(f"       trace form on the centraliser: {ncomp} negative (compact) + {nnon} positive (non-compact) directions;"
          f" so({p_in},{q_in}) has {p_in * (p_in - 1) // 2 + q_in * (q_in - 1) // 2} + {p_in * q_in}"
          f" -> {'NON-COMPACT' if nnon else 'compact'}")
    splits[k] = (st, it, p_in, q_in, cdim, ncomp, nnon)

print("=" * 118)
print("Q-b.2  decomposition of the Majorana-Weyl 64 = S+")
print("=" * 118)
R = lambda X: X[np.ix_(ip, ip)]  # noqa: E731
for k in (1, 3):
    st, it, p_in, q_in, *_ = splits[k]
    itp = [a for a in it if eta[a] > 0]
    itn = [a for a in it if eta[a] < 0]
    # generating sets (consecutive pairs generate so(span) by commutators; a commutant needs only generators)
    chain = lambda lst: [R(gens[(lst[i], lst[i + 1])]) for i in range(len(lst) - 1)]  # noqa: E731
    st_gens = chain(st)
    in_gens = chain(it)
    cp_gens = chain(itp) + chain(itn)
    print(f"  k={k}: internal so({p_in},{q_in}); maximal compact so({len(itp)}) + so({len(itn)}); generating sets of {len(st_gens)}, {len(in_gens)}, {len(cp_gens)} elements")
    print(f"    on the 64: commutant of spacetime + centraliser = {commutant_dim(st_gens + in_gens, 64)} ; "
          f"of spacetime + maximal compact = {commutant_dim(st_gens + cp_gens, 64)} ; "
          f"of centraliser alone = {commutant_dim(in_gens, 64)} ; of maximal compact alone = {commutant_dim(cp_gens, 64)}")
    GS = chirality([Gam[a] for a in st])[0]
    chiP = chirality([Gam[a] for a in itp])[0]
    chiN = chirality([Gam[a] for a in itn])[0]
    for v in (1.0, -1.0):
        H = eig_basis(R(GS), v)
        Rh = lambda X: H.conj().T @ X @ H  # noqa: E731
        n = H.shape[1]
        ci = commutant_dim([Rh(X) for X in in_gens], n)
        cs = commutant_dim([Rh(X) for X in st_gens], n)
        cb = commutant_dim([Rh(X) for X in in_gens + st_gens], n)
        cc = commutant_dim([Rh(X) for X in cp_gens], n)
        ccb = commutant_dim([Rh(X) for X in cp_gens + st_gens], n)
        m_i, m_s = int(round(np.sqrt(ci))), int(round(np.sqrt(cs)))
        cnt = {}
        for v1 in (1, -1):
            for v2 in (1, -1):
                Pp = (np.eye(64) + v1 * R(chiP)) / 2 @ ((np.eye(64) + v2 * R(chiN)) / 2)
                d = int(round(np.real(np.trace(H.conj().T @ Pp @ H))))
                if d:
                    cnt[(v1, v2)] = d
        print(f"    spacetime chirality {v:+.0f}: {n} states = internal irrep {n // m_i} x multiplicity {m_i}; "
              f"spacetime irrep {n // m_s} x multiplicity {m_s}; joint commutant {cb}")
        print(f"       under the maximal compact subalgebra: commutant {cc} (with spacetime: {ccb}); "
              f"states by (chirality of the {len(itp)} positive, of the {len(itn)} negative internal directions): {cnt}")

print("=" * 118)
print("Q-b.3  kinetic signs of the ten internal scalars: exact Hessian of S_B about a commuting spacetime background")
print(f"       S_B = +(1/4) sum_AB eta_AA eta_BB ||[X^A, X^B]||^2 ; N = 3 ; seed {SEED}")
print("=" * 118)
rng = np.random.default_rng(SEED)
N = 3
T, lab = uN_basis(N)
nT = len(T)


def hessian(xbg):
    """Hessian of S_B at commuting background xbg (list of 14 Hermitian matrices); coordinates (A, a) -> 14*nT."""
    D = 14
    H = np.zeros((D * nT, D * nT))
    for A in range(D):
        for B in range(D):
            L = np.zeros((2 * N * N, D * nT))
            for a in range(nT):
                f1 = xbg[A] @ T[a] - T[a] @ xbg[A]          # [x^A, a^B] with a^B = T_a
                f2 = T[a] @ xbg[B] - xbg[B] @ T[a]          # [a^A, x^B] with a^A = T_a
                L[:, B * nT + a] += np.concatenate([f1.real.ravel(), f1.imag.ravel()])
                L[:, A * nT + a] += np.concatenate([f2.real.ravel(), f2.imag.ravel()])
            H += 0.5 * eta[A] * eta[B] * (L.T @ L)        # S_2 = (1/4) sum eta eta ||F||^2 = (1/2) a.H.a
    return H


for k in (1, 3):
    st, it, p_in, q_in, *_ = splits[k]
    xbg = [np.zeros((N, N), complex) for _ in range(14)]
    for mu in st:
        xbg[mu] = np.diag(rng.integers(-5, 6, N)).astype(complex)
    H = hessian(xbg)
    # K = sum_mu eta_mu (ad x^mu)^dagger (ad x^mu) in the T basis (real quadratic form)
    K = np.zeros((nT, nT))
    for mu in st:
        L = np.zeros((2 * N * N, nT))
        for a in range(nT):
            f = xbg[mu] @ T[a] - T[a] @ xbg[mu]
            L[:, a] = np.concatenate([f.real.ravel(), f.imag.ravel()])
        K += eta[mu] * (L.T @ L)
    worst, cross = 0.0, 0.0
    for a in it:
        for b in it:
            blk = H[a * nT:(a + 1) * nT, b * nT:(b + 1) * nT]
            worst = max(worst, np.max(np.abs(blk - (eta[a] if a == b else 0) * K)))
        for mu in st:
            cross = max(cross, np.max(np.abs(H[a * nT:(a + 1) * nT, mu * nT:(mu + 1) * nT])))
    evK = np.linalg.eigvalsh(K)
    signs = [int(eta[a]) for a in it]
    print(f"  k={k}: background diag entries " + "; ".join(f"x^{mu}={np.real(np.diag(xbg[mu])).astype(int).tolist()}" for mu in st))
    print(f"       max| H[a,b] - eta_ab K | over the ten internal directions = {worst:.1f} ; "
          f"max| H[internal, spacetime] | = {cross:.1f}")
    print(f"       K (common to all ten scalars) eigenvalues: {np.round(evK, 6).tolist()}")
    print(f"       relative kinetic signs eta_aa of the ten internal scalars: {signs} -> "
          f"{signs.count(1)} of one sign, {signs.count(-1)} of the other")
    assert worst == 0.0 and cross == 0.0
print("  K is the same operator for all ten scalars; on the off-diagonal (i,j) modes it equals 2 (x_i - x_j)^2 with the")
print("  spacetime interval (see the eigenvalues: both signs occur because the interval is indefinite).")
