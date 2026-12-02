"""Post hoc (not pre-registered; cannot change the FS2 verdict): the soft twisted-S modes in physical field units.
S enters B = 1 (x) (...) + S (x) (F (x) (Yn - Yu) + ...), i.e. only through S*F, and F ~ v at q0. TS's kinetic metric is
G = 4|dB|^2 + 2|dH|^2 (no separate S term), so the physical mass^2 is the generalized eigenvalue Hess u = mu G u."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_extract2 as T  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg as sl  # noqa: E402
import wbu_fs_run as FS  # noqa: E402
C2, C4 = 2.0, 1.0
for eps in (1e-2, 1e-3, 1e-4):
    v = eps / 2
    M = T.Model(T.CCVS_Y, C2, C4, delta=C2 - 8 * C4 * v * v)
    q0 = T.aligned_point(v, 2.0, 1.0)
    XU = [24 + 2 * (2 * 3 + a) + p for a in range(2) for p in range(2)]
    VAR = sorted(FS.TW + XU); n = len(VAR); E40 = np.eye(40)
    G = M.metric(q0, [E40[k] for k in VAR])
    for s in (1.2, 2.04, 3.0):
        lam = 2 * C2 * s
        def W(z):
            q = q0.copy(); q[VAR] = z
            B, H = T.Bof(*T.unpack(q)[:2], M.Y), T.composite(T.unpack(q)[2])
            return M.V(q) + lam * (2 * np.sum(np.abs(B[FS.TWB]) ** 2) + np.sum(np.abs(H[FS.TWH]) ** 2))
        z0 = q0[VAR]; h = 1e-4; Hm = np.zeros((n, n)); E = np.eye(n)
        for i in range(n):
            for j in range(i, n):
                Hm[i, j] = Hm[j, i] = (W(z0+h*E[i]+h*E[j]) - W(z0+h*E[i]-h*E[j]) - W(z0-h*E[i]+h*E[j]) + W(z0-h*E[i]-h*E[j])) / (4*h*h)
        gev, gU = np.linalg.eigh(G)
        keep = gev > 1e-12 * gev.max()
        P = gU[:, keep] / np.sqrt(gev[keep])           # G-orthonormal basis of G's range
        mu = np.linalg.eigvalsh(P.T @ Hm @ P)
        ker = (~keep).sum()
        sw = [VAR.index(k) for k in FS.TW if 12 <= k < 24]
        Gs = np.linalg.eigvalsh(G[np.ix_(sw, sw)])
        print('eps %.0e sigma %.2f: G-kernel dim %d ; G on twisted S: %.3e..%.3e (4v^2 = %.1e) ; physical mu^2 %s'
              % (eps, s, ker, Gs.min(), Gs.max(), 4 * v * v, np.round(np.unique(np.round(mu, 4)), 4)), flush=True)
