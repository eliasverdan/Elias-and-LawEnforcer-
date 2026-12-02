"""Spin content of a metric-only theory around Minkowski space: an exact linear-algebra check.

Claim checked (NOTE.md, Lemma S). Let B_k be a symmetric bilinear form on V = Sym^2(R^4)* (the metric
fluctuations h at momentum k, k^2 != 0) that is
  (a) invariant under the little group of k in SO_0(1,3) (so parity is NOT assumed), and
  (b) gauge invariant: B_k(k (.) xi, h) = 0 for every covector xi and every h.
Then the space of such forms is two-dimensional, spanned by the Barnes-Rivers forms P2 (transverse traceless)
and P0s (transverse trace); its radical is exactly the four-dimensional gauge plane N_k, which contains the whole
spin-one part of h; and the forms have ranks 5 (spin two) and 1 (spin zero).

Without (b) the space is five-dimensional (P2, P1, P0s, P0w and the symmetric P0s-P0w mixing).

Numerics: numpy only, null spaces by SVD with a relative tolerance; random momenta, timelike and spacelike.
Exit code 0 only if every assertion holds.
"""
import itertools
import sys

import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]  # basis of Sym^2: 10 pairs
TOL = 1e-9


def sym_basis():
    """The 10 symmetric 4x4 matrices E_(ij) (unnormalised)."""
    out = []
    for i, j in PAIRS:
        e = np.zeros((4, 4))
        e[i, j] = e[j, i] = 1.0
        out.append(e)
    return out


BASIS = sym_basis()


def coords(h):
    """Coordinates of a symmetric matrix in BASIS."""
    return np.array([h[i, j] for i, j in PAIRS])


def lorentz_generators():
    """The six generators of so(1,3) acting on covectors: matrices M with M^T ETA^-1 + ETA^-1 M = 0 ... we use
    vectors: (M ETA) antisymmetric, i.e. M = A ETA^-1 with A antisymmetric; action on k^mu."""
    gens = []
    for a, b in itertools.combinations(range(4), 2):
        A = np.zeros((4, 4))
        A[a, b], A[b, a] = 1.0, -1.0
        gens.append(A @ ETA)  # (A eta)^mu_nu acting on vectors k^mu; preserves eta
    return gens


def nullspace(M, tol=TOL):
    u, s, vt = np.linalg.svd(M)
    if s.size == 0:
        return np.eye(M.shape[1])
    rank = int((s > tol * max(1.0, s[0])).sum())
    return vt[rank:].T


def little_group(k):
    """Generators X = sum c_a M_a of so(1,3) with X k = 0 (k a vector, upper index)."""
    gens = lorentz_generators()
    cols = np.stack([g @ k for g in gens], axis=1)  # 4 x 6
    ns = nullspace(cols)
    return [sum(c * g for c, g in zip(v, gens)) for v in ns.T]


def rep_on_h(X):
    """Action of a Lorentz generator X (on vectors) on covariant symmetric tensors h_{mu nu}:
    (X.h) = -(X^T h + h X). Returned as a 10x10 matrix in BASIS coordinates."""
    R = np.zeros((10, 10))
    for c, e in enumerate(BASIS):
        R[:, c] = coords(-(X.T @ e + e @ X))
    return R


def invariant_forms(k, gauge):
    """Symmetric bilinear forms B (10x10 symmetric, 55 unknowns) with rho^T B + B rho = 0 for the little group of k,
    and, if gauge, B n = 0 for the four gauge directions n = k (.) xi (k lowered)."""
    idx = [(a, b) for a in range(10) for b in range(a, 10)]
    def to_mat(v):
        B = np.zeros((10, 10))
        for val, (a, b) in zip(v, idx):
            B[a, b] = B[b, a] = val
        return B
    rows = []
    reps = [rep_on_h(X) for X in little_group(k)]
    klow = ETA @ k
    gauge_dirs = []
    for m in range(4):
        xi = np.zeros(4)
        xi[m] = 1.0
        gauge_dirs.append(coords(np.outer(klow, xi) + np.outer(xi, klow)))
    for u in range(55):
        e = np.zeros(55)
        e[u] = 1.0
        B = to_mat(e)
        col = [(R.T @ B + B @ R).ravel() for R in reps]
        if gauge:
            col += [B @ n for n in gauge_dirs]
        rows.append(np.concatenate(col))
    M = np.stack(rows, axis=1)
    ns = nullspace(M)
    return [to_mat(v) for v in ns.T], np.stack(gauge_dirs, axis=1), reps


def spin_one_part(k):
    """For timelike k: the spin-one part of h under the little group SO(3) is {k (.) xi : xi.k = 0}."""
    klow = ETA @ k
    # covectors xi with xi(k) = 0
    ns = nullspace(k.reshape(1, 4))
    return np.stack([coords(np.outer(klow, x) + np.outer(x, klow)) for x in ns.T], axis=1)


def main():
    rng = np.random.default_rng(20261112)
    ok = True
    report = []
    for kind in ("timelike", "spacelike"):
        for trial in range(6):
            while True:
                k = rng.normal(size=4)
                k2 = k @ ETA @ k
                if (kind == "timelike" and k2 < -0.3) or (kind == "spacelike" and k2 > 0.3):
                    break
            lg = little_group(k)
            free, _, _ = invariant_forms(k, gauge=False)
            fixed, N, reps = invariant_forms(k, gauge=True)
            # joint radical of the gauge-invariant forms
            stack = np.concatenate(fixed, axis=0) if fixed else np.zeros((1, 10))
            rad = nullspace(stack)
            # gauge plane inside the radical, and equal to it
            n_rank = np.linalg.matrix_rank(N, tol=1e-8)
            both = np.linalg.matrix_rank(np.concatenate([rad, N], axis=1), tol=1e-8)
            # ranks of the forms in the span: generic element rank 6, and the rank-5 / rank-1 members
            gen = sum(rng.normal() * B for B in fixed)
            gen_rank = np.linalg.matrix_rank(gen, tol=1e-8)
            # the rank-deficient members of the pencil, found exactly: restrict both forms to a complement of the
            # radical (dimension 6) and solve the generalised eigenproblem there
            ranks = set()
            mults = []
            if len(fixed) == 2:
                comp = nullspace(rad.T)  # 10 x 6, orthogonal complement of the radical
                c, s_ = np.cos(0.7), np.sin(0.7)
                A = comp.T @ (c * fixed[0] + s_ * fixed[1]) @ comp   # generic member, invertible on the complement
                Bm = comp.T @ (-s_ * fixed[0] + c * fixed[1]) @ comp
                mu = np.sort(np.linalg.eigvals(np.linalg.solve(A, Bm)).real)
                levels = []
                for x in mu:
                    if not levels or abs(x - levels[-1][0]) > 1e-6 * max(1.0, abs(x)):
                        levels.append([x, 1])
                    else:
                        levels[-1][1] += 1
                mults = sorted(m for _, m in levels)
                for x, _ in levels:
                    member = (-s_ * fixed[0] + c * fixed[1]) - x * (c * fixed[0] + s_ * fixed[1])
                    ranks.add(int(np.linalg.matrix_rank(member, tol=1e-7)))
            line = dict(kind=kind, k2=float(k2), little=len(lg), no_gauge=len(free), gauge=len(fixed),
                        radical=rad.shape[1], gauge_plane=int(n_rank), joint=int(both), generic_rank=int(gen_rank),
                        ranks=sorted(ranks), multiplicities=mults)
            if kind == "timelike":
                S1 = spin_one_part(k)
                # spin one lies in the gauge plane
                line["spin1_dim"] = int(np.linalg.matrix_rank(S1, tol=1e-8))
                line["spin1_in_gauge"] = int(np.linalg.matrix_rank(np.concatenate([N, S1], axis=1), tol=1e-8))
            report.append(line)
            good = (len(lg) == 3 and len(free) == 5 and len(fixed) == 2 and rad.shape[1] == 4 and n_rank == 4
                    and both == 4 and gen_rank == 6 and ranks == {1, 5} and mults == [1, 5])
            if kind == "timelike":
                good = good and line["spin1_dim"] == 3 and line["spin1_in_gauge"] == 4
            ok = ok and good
            print(("PASS " if good else "FAIL ") + str(line))
    print()
    print("Expected: little group 3-dim; 5 invariant symmetric forms without gauge invariance, 2 with;")
    print("radical = gauge plane (dim 4); generic rank 6 = 10 - 4; members of rank 5 (spin two) and 1 (spin zero);")
    print("for timelike k the spin-one part (dim 3) lies inside the gauge plane.")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
