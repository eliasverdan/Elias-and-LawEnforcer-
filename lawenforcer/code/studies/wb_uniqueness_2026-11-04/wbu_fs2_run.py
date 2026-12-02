"""Test WBU-FS2 (PROTOCOL_FS2.txt). Writes progress lines as it goes (flush)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_extract2 as T  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
import wbu_fs_run as FS  # noqa: E402  (W's twisted masks and coordinate split; FS's main() is not called)

C2, C4 = 2.0, 1.0


def run_eps(eps, rng):
    v = eps / 2
    M = T.Model(T.CCVS_Y, C2, C4, delta=C2 - 8 * C4 * v * v)
    q0 = T.aligned_point(v, 2.0, 1.0)
    XU = [24 + 2 * (2 * 3 + a) + p for a in range(2) for p in range(2)]
    VAR = sorted(FS.TW + XU)

    def W(z, lam):
        q = q0.copy(); q[VAR] = z
        B, H = T.Bof(*T.unpack(q)[:2], M.Y), T.composite(T.unpack(q)[2])
        return M.V(q) + lam * (2 * np.sum(np.abs(B[FS.TWB]) ** 2) + np.sum(np.abs(H[FS.TWH]) ** 2))

    z0 = q0[VAR]
    W0 = W(z0, 0.0)
    g = np.array([(W(z0 + 1e-6 * e, 3.0) - W(z0 - 1e-6 * e, 3.0)) / 2e-6 for e in np.eye(len(VAR))])
    k1 = np.max(np.abs(g)) < 1e-6
    print('eps %.0e: W(q0) %.12f ; K1 max|grad| %.1e : %s' % (eps, W0, np.max(np.abs(g)), k1), flush=True)
    # K3: shape direction X_{0,1} (colour row 0, isospin 1), real part
    lam = 2 * C2 * 2.04
    d = np.zeros(len(VAR)); d[VAR.index(24 + 2 * (2 * 0 + 1))] = 1.0
    h = 1e-4
    curv = (W(z0 + h * d, lam) - 2 * W(z0, lam) + W(z0 - h * d, lam)) / h ** 2
    Gdd = M.metric(q0, [np.eye(40)[24 + 2 * (2 * 0 + 1)]])[0, 0]
    pred = (-2 * C2 + 4 * C4 * (2 * v) ** 2 + lam) * Gdd / 2 * 2  # Hessian of (1/2) m^2 G z^2 is m^2 G
    k3 = abs(curv - pred) < 1e-4 * abs(pred)
    print('  K3 shape curvature %.8f, predicted %.8f : %s' % (curv, pred, k3), flush=True)
    res_all = {}
    for s in (0.5, 1.2, 1.5, 2.04, 3.0):
        lam = 2 * C2 * s
        best, worst_tw, near = np.inf, 0.0, 0
        for _ in range(300):
            z = z0 + rng.normal(size=len(VAR)) * rng.uniform(0.1, 1.5)
            r = minimize(W, z, args=(lam,), method='L-BFGS-B')
            r = minimize(W, r.x, args=(lam,), method='BFGS', options=dict(gtol=1e-12, maxiter=20000))
            best = min(best, r.fun)
            if r.fun < W0 + 1e-7 * abs(W0):
                near += 1
                q = q0.copy(); q[VAR] = r.x
                worst_tw = max(worst_tw, FS.tw_norm(q))
        ok = best >= W0 - 1e-9 * abs(W0) and worst_tw < 1e-4
        res_all[s] = (best, ok)
        print('  sigma %.2f: min W %.12f diff %.2e ; near-min %d, max twisted norm %.2e : %s'
              % (s, best, best - W0, near, worst_tw, 'PASS' if ok else 'no pass'), flush=True)
    k2 = res_all[0.5][0] < W0 - 1e-6 * abs(W0)
    print('  K2 sensitivity: %s' % k2, flush=True)
    return k1 and k2 and k3, res_all, W0


def main():
    rng = np.random.default_rng(20261105)
    allok, verdicts, W0s = True, [], []
    for eps in (1e-2, 1e-3):
        ok, res, W0 = run_eps(eps, rng)
        allok &= ok
        verdicts.append(res); W0s.append(W0)
    if not allok:
        print('VERDICT: INCONCLUSIVE (controls)')
        return
    below = any(r[s][0] < W0s[i] - 1e-9 * abs(W0s[i]) for i, r in enumerate(verdicts) for s in (2.04, 3.0))
    pass204 = all(r[2.04][1] for r in verdicts)
    pass3 = all(r[3.0][1] for r in verdicts)
    if below:
        print('VERDICT: FS2-FAIL')
    elif pass204 and pass3:
        print('VERDICT: FS2-UNIQUE')
    elif pass3:
        print('VERDICT: FS2-PARTIAL')
    else:
        print('VERDICT: NOT CERTIFIED (no lower point found, tolerance not met)')


if __name__ == '__main__':
    main()
