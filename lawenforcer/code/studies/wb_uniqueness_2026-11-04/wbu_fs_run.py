"""Test WBU-FS (PROTOCOL_FS.txt)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_extract2 as T  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

C2, C4 = 1.0, 0.5
M = T.Model(T.CCVS_Y, C2, C4)
hol = T.WB_DIAG
I8 = np.arange(8) // 2
TWB = np.abs(hol[I8][:, None] * np.conj(hol[I8])[None, :] - 1) > 1e-9
TWH = np.abs(hol[I8][:, None] * hol[I8][None, :] - 1) > 1e-9


def BH(q):
    F, S, X = T.unpack(q)
    return T.Bof(F, S, M.Y), T.composite(X)


def W(q, lam):
    B, H = BH(q)
    return M.V(q) + lam * (2 * np.sum(np.abs(B[TWB]) ** 2) + np.sum(np.abs(H[TWH]) ** 2))


def twisted_idx():
    tw = []
    for kk, (i, j) in enumerate(T.SPAIRS):
        if abs(hol[i] * np.conj(hol[j]) - 1) > 1e-12:
            tw += [12 + 2 * kk, 13 + 2 * kk]
    for I in range(3):
        for a in range(2):
            tw += [24 + 2 * (2 * I + a), 25 + 2 * (2 * I + a)]
    return sorted(tw)


TW = twisted_idx()
UN = [k for k in range(40) if k not in TW]


def tw_norm(q):
    return float(np.linalg.norm(q[TW]))


def main():
    rng = np.random.default_rng(20261104)
    print('twisted coordinates: %d (expect 6 S + 12 X = 18)' % len(TW))
    # C1
    xd = np.zeros(40); xd[24 + 2 * (2 * 3 + 0)] = 1.0
    c1 = abs(M.V(xd) - (-1.0)) < 1e-12
    # m_u
    def Vu(u):
        q = np.zeros(40); q[UN] = u; return M.V(q)
    best_u, qu = np.inf, None
    for _ in range(300):
        res = minimize(Vu, rng.normal(size=len(UN)) * rng.uniform(0.2, 1.5), method='L-BFGS-B')
        if res.fun < best_u:
            best_u, qu = res.fun, res.x
    q_u = np.zeros(40); q_u[UN] = qu
    F, S, X = T.unpack(q_u)
    c1 &= best_u <= -1.0 + 1e-9
    print('C1 V(D5) = %.12f ; m_u = %.12f (<= V(D5)) : %s' % (M.V(xd), best_u, c1))
    print('C3 untwisted minimiser: |F| %.4f, |S| %.4f, X colour rows %.1e, lepton row %s'
          % (np.linalg.norm(F), np.linalg.norm(S), np.linalg.norm(X[:3]), np.round(X[3], 5)))
    out = {}
    for s in (0.5, 1.2, 1.5, 2.14, 3.0, 5.0):
        lam = 2 * C2 * s
        best, worst_tw, near = np.inf, 0.0, 0
        for _ in range(400):
            res = minimize(W, rng.normal(size=40) * rng.uniform(0.2, 1.5), args=(lam,), method='L-BFGS-B')
            res = minimize(W, res.x, args=(lam,), method='BFGS', options=dict(gtol=1e-12, maxiter=20000))
            best = min(best, res.fun)
            if res.fun < best_u + 1e-7 * abs(best_u):
                near += 1
                worst_tw = max(worst_tw, tw_norm(res.x))
        ok = best >= best_u - 1e-9 * abs(best_u) and worst_tw < 1e-4
        out[s] = (best, ok)
        print('sigma %.2f: m %.12f (m_u %.12f) diff %.2e ; near-min %d, max twisted norm %.2e : %s'
              % (s, best, best_u, best - best_u, near, worst_tw, 'PASS' if ok else 'no pass'))
    c2 = out[0.5][0] < best_u - 1e-6
    print('C2 sensitivity at sigma 0.5: %s' % c2)
    hi = [s for s in out if s >= 2.14]
    if not (c1 and c2):
        v = 'INCONCLUSIVE (controls)'
    elif all(out[s][1] for s in hi):
        v = 'FS-UNIQUE'
    elif any(out[s][0] < best_u - 1e-9 * abs(best_u) for s in hi):
        v = 'FS-FAIL'
    else:
        v = 'FS-PARTIAL'
    print('VERDICT: %s' % v)


if __name__ == '__main__':
    main()
