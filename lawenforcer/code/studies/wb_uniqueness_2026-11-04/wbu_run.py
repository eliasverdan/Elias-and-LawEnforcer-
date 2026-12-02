"""Test WBU (PROTOCOL.txt): pointwise bound W(H) = V(H) + lam |P_t H|^2 for Test S's in-sector functional."""
import sys, pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_extract as T  # noqa: E402  (verbatim extract of tss_common; FREEZE amendment 2)
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

C2, C4 = 1.0, 0.5
HOL = T.WB_DIAG
CH = np.array([[HOL[i // 2] * HOL[j // 2] for j in range(8)] for i in range(8)])
TW = np.abs(CH - 1) > 1e-9


def X_of(x):
    return (x[0::2] + 1j * x[1::2]).reshape(4, 2)


def V(H):
    HH = H @ H.conj().T
    return 2 * C4 * np.trace(HH @ HH).real - 2 * C2 * np.sum(np.abs(H) ** 2)


def W(x, lam):
    H = T.composite(X_of(x))
    return V(H) + lam * np.sum(np.abs(H[TW]) ** 2)


def tw_norm(x):
    H = T.composite(X_of(x))
    return np.sqrt(np.sum(np.abs(H[TW]) ** 2))


def main():
    ok = True
    r = (C2 / (2 * C4)) ** 0.25
    xd = np.zeros(16); xd[2 * (2 * 3 + 0)] = r                    # D5: X = r e3 (x) e0 (lepton row)
    VD5 = W(xd, 0.0)
    k1 = abs(VD5 - (-C2 ** 2 / (2 * C4))) < 1e-12
    g = np.array([(W(xd + 1e-6 * e, 3.0) - W(xd - 1e-6 * e, 3.0)) / 2e-6 for e in np.eye(16)])
    k1 &= np.max(np.abs(g)) < 1e-6
    print('K1 V(D5) = %.12f (expected %.12f), max|grad W| = %.1e : %s' % (VD5, -C2 ** 2 / (2 * C4), np.max(np.abs(g)), k1))
    ok &= k1
    rng = np.random.default_rng(20261104)
    grid = [0.5, 0.9, 1.0, 1.2, 1.5, 2.0, T.SIGMA_HI, 3.0, 5.0, 10.0]
    cert = {}
    for s in grid:
        lam = 2 * C2 * s
        best, mins = np.inf, []
        for _ in range(400):
            x0 = rng.normal(size=16) * rng.uniform(0.2, 1.5)
            res = minimize(W, x0, args=(lam,), method='L-BFGS-B')
            mins.append((res.fun, tw_norm(res.x)))
            best = min(best, res.fun)
        near = [t for f, t in mins if f < VD5 + 1e-6 * abs(VD5)]
        c = best >= VD5 - 1e-9 * abs(VD5) and all(t < 1e-5 for t in near)
        cert[s] = c
        print('sigma %.4f: min W %.12f (V(D5) %.12f), diff %.2e; near-min starts %d, max twisted norm there %.2e : %s'
              % (s, best, VD5, best - VD5, len(near), max(near) if near else 0.0, 'CERTIFIED' if c else 'not certified'))
    k2 = not cert[0.5]
    print('K2 search sensitivity at sigma 0.5 (finds W < V(D5)): %s' % k2)
    ok &= k2
    gk = T.Galerkin()
    k3 = True
    for _ in range(20):
        p = rng.normal(size=28) * 0.7
        lam = 2 * C2 * T.SIGMA_HI
        Eg = gk.energy(p, lam, False)
        Xs = gk.fields(p) if False else None
        Hs = gk_H(gk, p)
        Wav = np.sum(gk.w * np.array([V(H) + lam * np.sum(np.abs(H[TW]) ** 2) for H in Hs])) / np.sum(gk.w)
        k3 &= Eg >= Wav - 1e-9 * abs(Wav)
    print('K3 Galerkin energy >= <W> on 20 random points: %s' % k3)
    ok &= k3
    sstar = None
    for s in reversed(grid):
        if cert[s]:
            sstar = s
        else:
            break
    print('sigma* = %s ; sigma_hi = %.4f' % (sstar, T.SIGMA_HI))
    if not ok:
        print('VERDICT: INCONCLUSIVE (controls)')
    elif sstar is not None and sstar <= T.SIGMA_HI:
        print('VERDICT: UNIQUE-CERTIFIED for sigma >= %s' % sstar)
    elif sstar is not None:
        print('VERDICT: UNIQUE-ABOVE sigma* = %s' % sstar)
    else:
        print('VERDICT: NOT-UNIQUE')


def gk_H(gk, p):
    """H(y) at the Galerkin quadrature points, from TS's own field map."""
    X = gk.fields(p)
    if isinstance(X, tuple):
        X = X[0]
    return T.gk_comp(X)


if __name__ == '__main__':
    main()
