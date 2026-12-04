"""Derivation-stage prototype for Test BAU (29 Sep 2026): Takagi factorisation and the P-type mixed-seesaw
reconstruction.  Computes NO baryon asymmetry and uses no T0 input except to time the solver; the completeness
check uses random inputs.

P-type left-right seesaw in the barred four-component convention with Di Bari's dropped overall sign:
    mhat = vt G^* + m_D (w G)^{-1} m_D^T,   m_D = V^dag D V (Hermitian),   M_R = w G,
vt a free complex type-II coefficient.  With Z = D^{-1/2} (V mhat V^T) D^{-1/2} = U_Z Sigma U_Z^T (Takagi), every
solution is Y = U_Z^* diag(y) U_Z^dag with vt y_k^* + 1/(w y_k) = sigma_k, and G = V^T D^{1/2} Y D^{1/2} V.
"""
import sys
import math
import pathlib
import time

HERE = pathlib.Path(__file__).resolve()
DEPS = HERE.parents[3] / 'scripts' / '_deps'
sys.path.insert(0, str(DEPS))
import numpy as np  # noqa: E402

RNG = np.random.default_rng(20260929)


def takagi(M):
    """M complex symmetric (..., 3, 3) -> (sigma (..., 3) ascending, U (..., 3, 3)) with M = U diag(sigma) U^T,
    U unitary.  Real 6x6 embedding H = [[X, Y], [Y, -X]]: +sigma eigenvectors [u; w] give v = u + i w, M v* = sigma v."""
    X, Y = M.real, M.imag
    H = np.concatenate([np.concatenate([X, Y], axis=-1), np.concatenate([Y, -X], axis=-1)], axis=-2)
    lam, W = np.linalg.eigh(H)                    # ascending
    Wp = W[..., :, 3:]                            # the three largest (non-negative) eigenvalues
    sig = lam[..., 3:]
    U = Wp[..., :3, :] + 1j * Wp[..., 3:, :]
    return sig, U


def random_csym(shape=(), scale=1.0):
    A = RNG.standard_normal(shape + (3, 3)) + 1j * RNG.standard_normal(shape + (3, 3))
    return scale * (A + np.swapaxes(A, -1, -2)) / 2


def roots(sig, vt, w):
    """Per-direction roots r^2 of |vt|^2 r^4 + (2|vt|cos(th)/w - sig^2) r^2 + 1/w^2 = 0 and the complex y.
    Returns list over k of lists of y (0, 1 or 2 roots; for vt == 0 only the type-I root)."""
    out = []
    for s in sig:
        if abs(vt) == 0.0:
            out.append([1.0 / (w * s) + 0j])
            continue
        a = abs(vt) ** 2
        b = 2 * abs(vt) * math.cos(np.angle(vt)) / w - s * s
        c = 1.0 / w ** 2
        disc = b * b - 4 * a * c
        ys = []
        if disc >= 0 and -b > 0:
            big = (-b + math.sqrt(disc)) / (2 * a)          # stable pair: small root = c / (a * big)
            small = c / (a * big)
            for r2 in (small, big):
                r = math.sqrt(r2)
                ph = (vt * r + 1.0 / (w * r)) / s
                ys.append(r * ph / abs(ph))
        out.append(ys)
    return out


def reconstruct(mhat, D, V, vt, w):
    """All solutions G (list of (branch bits, G)) of mhat = vt G^* + m_D (w G)^{-1} m_D^T."""
    Dh = np.sqrt(D)
    Z = (V @ mhat @ V.T) / np.outer(Dh, Dh)
    sig, UZ = takagi(Z)
    rts = roots(sig, vt, w)
    sols = []
    import itertools
    for choice in itertools.product(*[range(len(r)) for r in rts]):
        y = np.array([rts[k][choice[k]] for k in range(3)])
        Y = UZ.conj() @ np.diag(y) @ UZ.conj().T
        G = V.T @ (np.outer(Dh, Dh) * Y) @ V
        sols.append((choice, G))
    return sols, sig


def residual(G, mhat, D, V, vt, w):
    """Relative residual of the physical equation, with the ill-conditioned inverse replaced by an exact one:
    mD G^-1 mD^T = V^dag D^{1/2} Y^-1 D^{1/2} V^*, Y^-1 from a well-conditioned solve in the D^{1/2}-scaled basis."""
    Dh = np.sqrt(D)
    Y = (V.conj() @ G @ V.conj().T) / np.outer(Dh, Dh)
    Yinv = np.linalg.inv(Y)
    typeI = V.conj().T @ (np.outer(Dh, Dh) * Yinv) @ V.conj() / w
    lhs = vt * G.conj() + typeI
    return np.linalg.norm(lhs - mhat) / np.linalg.norm(mhat)


def residual_naive(G, mhat, D, V, vt, w):
    mD = V.conj().T @ np.diag(D) @ V
    lhs = vt * G.conj() + mD @ np.linalg.inv(w * G) @ mD.T
    return np.linalg.norm(lhs - mhat) / np.linalg.norm(mhat)


def newton_solve(Y0, Z, vt, w, iters=80):
    """Newton on the real 12-dim system F(Y) = vt Y^* + Y^{-1}/w - Z = 0, Y complex symmetric."""
    iu = np.triu_indices(3)

    def pack(Y):
        return np.concatenate([Y[iu].real, Y[iu].imag])

    def unpack(x):
        Y = np.zeros((3, 3), complex)
        Y[iu] = x[:6] + 1j * x[6:]
        return Y + Y.T - np.diag(np.diag(Y))

    def F(x):
        Y = unpack(x)
        R = vt * Y.conj() + np.linalg.inv(Y) / w - Z
        return pack(R)

    zn = np.linalg.norm(pack(Z))
    x = pack(Y0)
    for _ in range(iters):
        f = F(x)
        if np.linalg.norm(f) < 1e-13 * zn:
            break
        J = np.zeros((12, 12))
        h = 1e-7 * max(1.0, np.linalg.norm(x))
        for j in range(12):
            e = np.zeros(12)
            e[j] = h
            J[:, j] = (F(x + e) - F(x - e)) / (2 * h)
        try:
            dx = np.linalg.solve(J, -f)
        except np.linalg.LinAlgError:
            return None
        x = x + dx
        if not np.all(np.isfinite(x)):
            return None
    Y = unpack(x)
    ok = np.linalg.norm(F(x)) < 1e-10 * zn          # RELATIVE to |Z| (an absolute 1e-9 accepted garbage)
    return Y if ok else None


def main():
    print('(1) Takagi on 2000 random complex-symmetric matrices, incl. near-degenerate cases')
    M = random_csym((2000,))
    M[:200] = M[:200] * 0 + np.eye(3) * (1 + 1e-12j)            # exactly degenerate
    sig, U = takagi(M)
    rec = U @ (sig[..., None] * np.swapaxes(U, -1, -2))
    res = np.linalg.norm(rec - M, axis=(-2, -1)) / np.linalg.norm(M, axis=(-2, -1))
    uni = np.linalg.norm(np.swapaxes(U.conj(), -1, -2) @ U - np.eye(3), axis=(-2, -1))
    print('    max reconstruction residual %.2e ; max unitarity defect %.2e ; min sigma %.3e' % (res.max(), uni.max(), sig.min()))

    print('(2) mixed-seesaw reconstruction on random inputs (D, V, mhat, vt): residuals and branch counts')
    worst, worst_naive, counts = 0.0, 0.0, {}
    for t in range(300):
        D = np.sort(10 ** RNG.uniform(-3, 2, 3))
        A = RNG.standard_normal((3, 3)) + 1j * RNG.standard_normal((3, 3))
        V, _ = np.linalg.qr(A)
        mhat = random_csym(scale=10 ** RNG.uniform(-11.5, -10))
        vt = 10 ** RNG.uniform(-13, -9) * np.exp(2j * np.pi * RNG.uniform())
        w = 1.18e14
        sols, s = reconstruct(mhat, D, V, vt, w)
        counts[len(sols)] = counts.get(len(sols), 0) + 1
        for ch, G in sols:
            worst = max(worst, residual(G, mhat, D, V, vt, w))
            worst_naive = max(worst_naive, residual_naive(G, mhat, D, V, vt, w))
    print('    worst relative residual %.2e (naive inverse of wG: %.2e) ; solutions per point: %s'
          % (worst, worst_naive, dict(sorted(counts.items()))))

    print('(3) type-I limit: vt -> 0 reproduces G = m_D^T mhat^{-1} m_D / w')
    D = np.array([1e-3, 0.3, 80.0])
    A = RNG.standard_normal((3, 3)) + 1j * RNG.standard_normal((3, 3))
    V, _ = np.linalg.qr(A)
    mhat = random_csym(scale=3e-11)
    mD = V.conj().T @ np.diag(D) @ V
    GI = mD.T @ np.linalg.inv(mhat) @ mD / 1.18e14
    for vt in (0.0, 1e-20, 1e-16):
        sols, _ = reconstruct(mhat, D, V, vt, 1.18e14)
        G0 = [G for ch, G in sols if ch == (0, 0, 0)][0]
        print('    vt = %.0e : |G_000 - G_I|/|G_I| = %.2e ; branches %d' % (vt, np.linalg.norm(G0 - GI) / np.linalg.norm(GI), len(sols)))

    print('(4) completeness: multi-start Newton on 6 random points, 150 starts each')
    for t in range(6):
        D = np.sort(10 ** RNG.uniform(-3, 2, 3))
        Vr, _ = np.linalg.qr(RNG.standard_normal((3, 3)) + 1j * RNG.standard_normal((3, 3)))
        mhat = random_csym(scale=3e-11)
        w = 1.18e14
        vt = 10 ** RNG.uniform(-12, -10) * np.exp(2j * np.pi * RNG.uniform())
        sols, sig = reconstruct(mhat, D, Vr, vt, w)
        Dh = np.sqrt(D)
        Z = (Vr @ mhat @ Vr.T) / np.outer(Dh, Dh)
        known = [(Vr.conj() @ G @ Vr.conj().T) / np.outer(Dh, Dh) for ch, G in sols]   # back to Y
        # scale for random starts: typical |Y| between the type-I and type-II roots
        found, new = 0, 0
        for s in range(150):
            scale = 10 ** RNG.uniform(np.log10(1 / (w * sig.max())) - 1, np.log10(sig.max() / abs(vt)) + 1)
            Y0 = random_csym(scale=scale)
            Y = newton_solve(Y0, Z, vt, w)
            if Y is None:
                continue
            found += 1
            d = min(np.linalg.norm(Y - K) / np.linalg.norm(K) for K in known) if known else np.inf
            if d > 1e-6:
                new += 1
        print('    point %d: Takagi-family solutions %d ; Newton converged %d/150 ; converged to a NON-family solution %d'
              % (t, len(sols), found, new))

    print('(5) timing: reconstruction of 8 branches')
    t0 = time.time()
    for _ in range(2000):
        reconstruct(mhat, D, Vr, vt, 1.18e14)
    print('    %.2f ms per point (unvectorised)' % ((time.time() - t0) / 2000 * 1e3))


if __name__ == '__main__':
    main()
