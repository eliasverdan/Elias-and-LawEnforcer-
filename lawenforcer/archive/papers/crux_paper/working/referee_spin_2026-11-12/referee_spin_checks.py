"""Referee checks for Lemma S (dof_lemma_2026-11-12). Independent of spin_content_check.py: nothing imported from it.
numpy only.
 Part 1: group-level count (finite little-group elements, Kronecker action on ALL bilinear forms, not only symmetric).
 Part 2: explicit Barnes-Rivers forms; spans, ranks, inertia, gauge property.
 Part 3: Einstein kernel = a P2 + c P0s with a and c both proportional to k^2 (c = -2a): c vanishes at k^2 = 0 with a.
 Part 4: null momentum. Plane-wave solutions modulo gauge and their helicities, for the Einstein kernel and for the
         Weyl (conformal gravity) kernel k^4 P2, which is a polynomial in k.
"""
import sys
import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]


def vec(h):
    return np.array([h[i, j] for i, j in PAIRS])


def mat(v):
    h = np.zeros((4, 4))
    for x, (i, j) in zip(v, PAIRS):
        h[i, j] = h[j, i] = x
    return h


E = [mat(e) for e in np.eye(10)]


def null(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M)
    r = int((s > tol * max(1.0, s[0] if s.size else 1.0)).sum())
    return vt[r:].T


def rk(M, tol=1e-8):
    return int(np.linalg.matrix_rank(M, tol=tol)) if M.size else 0


def expm(A, n=40):
    out = np.eye(A.shape[0])
    term = np.eye(A.shape[0])
    for i in range(1, n):
        term = term @ A / i
        out = out + term
    return out


def lin_op_matrix(f):
    """10x10 matrix of a linear map on symmetric tensors."""
    return np.stack([vec(f(e)) for e in E], axis=1)


def stabiliser_elements(k, rng, n=3):
    """Finite Lorentz transformations (on vectors) fixing k, built without solving for the stabiliser algebra:
    X = u ^ v with u, v eta-orthogonal to k; X^mu_nu = u^mu v_nu - v^mu u_nu; L = exp X."""
    kl = ETA @ k
    out = []
    for _ in range(n):
        u = rng.normal(size=4)
        v = rng.normal(size=4)
        u = u - (u @ kl) / (k @ kl) * k
        v = v - (v @ kl) / (k @ kl) * k
        X = np.outer(u, ETA @ v) - np.outer(v, ETA @ u)
        assert np.allclose(X @ k, 0, atol=1e-10)
        X *= 0.9 / np.abs(X).max()
        L = expm(X)
        assert np.allclose(L.T @ ETA @ L, ETA, atol=1e-9) and np.allclose(L @ k, k, atol=1e-9)
        out.append(L)
    return out


def rho(L):
    """Action on covariant symmetric tensors: h -> Linv^T h Linv."""
    Li = np.linalg.inv(L)
    return lin_op_matrix(lambda h: Li.T @ h @ Li)


def gauge_dirs(k):
    kl = ETA @ k
    return np.stack([vec(np.outer(kl, x) + np.outer(x, kl)) for x in np.eye(4)], axis=1)


def part1(k, rng):
    Ls = stabiliser_elements(k, rng)
    rows = []
    for L in Ls:
        R = rho(L)
        rows.append(np.kron(R.T, R.T) - np.eye(100))  # vec(R^T B R) = (R^T kron R^T) vec(B), row-major
    inv = null(np.concatenate(rows, axis=0))  # all invariant bilinear forms, symmetric or not
    Bs = [v.reshape(10, 10) for v in inv.T]
    sym = rk(np.stack([(B + B.T).ravel() for B in Bs], axis=1))
    asym = rk(np.stack([(B - B.T).ravel() for B in Bs], axis=1))
    N = gauge_dirs(k)
    cond = np.stack([np.concatenate([(B @ N).ravel(), (N.T @ B).ravel()]) for B in Bs], axis=1)
    c2 = null(cond)
    two = [sum(c * B for c, B in zip(col, Bs)) for col in c2.T]
    two_asym = max([float(np.abs(B - B.T).max()) for B in two], default=0.0)
    cond1 = np.stack([(N.T @ B).ravel() for B in Bs], axis=1)
    one = null(cond1).shape[1]
    cond0 = np.stack([(N.T @ B @ N).ravel() for B in Bs], axis=1)
    tot = null(cond0).shape[1]
    return dict(all_inv=len(Bs), sym=sym, antisym=asym, gauge_two_sided=len(two), two_sided_antisym=two_asym,
                gauge_one_sided=one, Nk_totally_null_only=tot), two


def barnes_rivers(k):
    """Bilinear forms on covariant h: B(h,h') = h_{mu nu} P^{mu nu, rho sigma} h'_{rho sigma}."""
    k2 = k @ ETA @ k
    th = ETA - np.outer(k, k) / k2  # theta^{mu nu}, upper indices
    om = np.outer(k, k) / k2

    def form(f):
        return np.array([[f(a, b) for b in E] for a in E])

    def tr(A, h):
        return np.trace(A @ h)

    P2 = form(lambda h, g: np.trace(th @ h @ th @ g) - tr(th, h) * tr(th, g) / 3)
    P1 = form(lambda h, g: np.trace(th @ h @ om @ g) + np.trace(om @ h @ th @ g))
    P0s = form(lambda h, g: tr(th, h) * tr(th, g) / 3)
    P0w = form(lambda h, g: tr(om, h) * tr(om, g))
    P0m = form(lambda h, g: (tr(th, h) * tr(om, g) + tr(om, h) * tr(th, g)) / np.sqrt(3))
    P0a = form(lambda h, g: (tr(th, h) * tr(om, g) - tr(om, h) * tr(th, g)) / np.sqrt(3))
    return P2, P1, P0s, P0w, P0m, P0a


def inertia(B):
    w = np.linalg.eigvalsh((B + B.T) / 2)
    return int((w > 1e-9).sum()), int((w < -1e-9).sum())


def einstein_map(k):
    """h -> k^2 h - k (k.h) - (k.h) k + k k tr h + eta (k.h.k - k^2 tr h); covariant indices."""
    kl = ETA @ k
    k2 = k @ kl

    def f(h):
        kh = k @ h
        t = np.trace(ETA @ h)
        return k2 * h - np.outer(kl, kh) - np.outer(kh, kl) + np.outer(kl, kl) * t + ETA * (k @ h @ k - k2 * t)
    return f


def weyl_map(k):
    """h -> k^4 P2 h, a polynomial in k: with T^{mu nu} = k^2 eta^{mu nu} - k^mu k^nu,
    (T h T)^{mu nu} - T^{mu nu} tr(T h)/3, indices then lowered."""
    kl = ETA @ k
    k2 = k @ kl
    T = k2 * ETA - np.outer(k, k)

    def f(h):
        up = T @ h @ T - T * np.trace(T @ h) / 3
        return ETA @ up @ ETA
    return f


def helicities(Sol, Gauge, k):
    """|eigenvalue| of the rotation about the spatial direction of k on Sol/Gauge."""
    n = k[1:] / np.linalg.norm(k[1:])
    X = np.zeros((4, 4))
    X[1:, 1:] = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    R = lin_op_matrix(lambda h: -(X.T @ h + h @ X))

    def spec(S):
        if S.shape[1] == 0:
            return []
        M = np.linalg.lstsq(S, R @ S, rcond=None)[0]
        assert np.allclose(S @ M, R @ S, atol=1e-7), "subspace not rotation invariant"
        return sorted(np.round(np.abs(np.linalg.eigvals(M).imag), 4).tolist())
    a, b = spec(Sol), spec(Gauge)
    for x in b:
        a.remove(min(a, key=lambda y: abs(y - x)))
    return a


def main():
    rng = np.random.default_rng(7)
    ok = True
    print("PARTS 1-3: k^2 != 0")
    for kind in ("timelike", "spacelike"):
        for _ in range(4):
            while True:
                k = rng.normal(size=4)
                k2 = k @ ETA @ k
                if (k2 < -0.3) if kind == "timelike" else (k2 > 0.3):
                    break
            d, two = part1(k, rng)
            forms = barnes_rivers(k)
            P2, P1, P0s, P0w, P0m, P0a = forms
            N = gauge_dirs(k)
            Ls = stabiliser_elements(k, rng, 2)
            br_inv = all(np.allclose(rho(L).T @ P @ rho(L), P, atol=1e-8) for L in Ls for P in forms)
            br_rank = rk(np.stack([P.ravel() for P in forms], axis=1))
            span2 = rk(np.stack([P2.ravel(), P0s.ravel()] + [B.ravel() for B in two], axis=1))
            gP2 = float(np.abs(P2 @ N).max())
            gP0s = float(np.abs(P0s @ N).max())
            gP1 = float(np.abs(N.T @ P1 @ N).max())
            Em = lin_op_matrix(einstein_map(k))
            W = np.array([[np.sum((ETA @ a @ ETA) * b) for b in E] for a in E])  # pairing h^{mu nu} h'_{mu nu}
            BE = W @ Em
            A2 = np.stack([P2.ravel(), P0s.ravel()], axis=1)
            coef = np.linalg.lstsq(A2, BE.ravel(), rcond=None)[0]
            resid = float(np.abs(A2 @ coef - BE.ravel()).max())
            line = dict(kind=kind, k2=round(float(k2), 3), **d, BR_invariant=br_inv, BR_rank=br_rank,
                        span_P2_P0s_with_gauge_forms=span2, ranks=(rk(P2), rk(P1), rk(P0s), rk(P0w)),
                        inertia_P2=inertia(P2), inertia_P1=inertia(P1),
                        einstein_a_over_k2=round(float(coef[0] / k2), 6),
                        einstein_c_over_k2=round(float(coef[1] / k2), 6), einstein_resid=resid)
            good = (d["all_inv"] == 6 and d["sym"] == 5 and d["antisym"] == 1 and d["gauge_two_sided"] == 2
                    and d["two_sided_antisym"] < 1e-8 and br_inv and br_rank == 6 and span2 == 2
                    and max(gP2, gP0s) < 1e-9 and gP1 > 1e-6
                    and line["ranks"] == (5, 3, 1, 1) and resid < 1e-8)
            ok = ok and good
            print(("PASS " if good else "FAIL ") + str(line))
    print()
    print("PART 4: null k. Plane-wave solutions of K(k) h = 0 modulo gauge, and their helicities")
    for _ in range(3):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        w = abs(rng.normal()) + 0.5
        k = np.concatenate([[w], w * n])
        N = gauge_dirs(k)
        SolE = null(lin_op_matrix(einstein_map(k)))
        SolW = null(lin_op_matrix(weyl_map(k)))
        eta = vec(ETA)[:, None]
        NW = np.concatenate([N, eta], axis=1)
        inE = rk(np.concatenate([SolE, N], axis=1)) == SolE.shape[1]
        inW = rk(np.concatenate([SolW, NW], axis=1)) == SolW.shape[1]
        hE = helicities(SolE, N, k)
        hW = helicities(SolW, NW, k)
        line = dict(einstein_solutions=SolE.shape[1], gauge=rk(N), einstein_physical=SolE.shape[1] - rk(N),
                    einstein_helicities=hE, weyl_solutions=SolW.shape[1], weyl_gauge=rk(NW),
                    weyl_physical=SolW.shape[1] - rk(NW), weyl_helicities=hW)
        good = inE and inW and hE == [2.0, 2.0] and hW == [1.0, 1.0, 2.0, 2.0]
        ok = ok and good
        print(("PASS " if good else "FAIL ") + str(line))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
