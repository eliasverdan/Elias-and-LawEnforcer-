"""Post hoc (not pre-registered; cannot change the FS2 verdict): Hessian of W at q0 on the 22 varied coordinates."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_extract2 as T  # noqa: E402
import numpy as np  # noqa: E402
import wbu_fs_run as FS  # noqa: E402
C2, C4 = 2.0, 1.0
for eps in (1e-2, 1e-3, 1e-4):
    v = eps / 2
    M = T.Model(T.CCVS_Y, C2, C4, delta=C2 - 8 * C4 * v * v)
    q0 = T.aligned_point(v, 2.0, 1.0)
    XU = [24 + 2 * (2 * 3 + a) + p for a in range(2) for p in range(2)]
    VAR = sorted(FS.TW + XU)
    for s in (2.04, 3.0):
        lam = 2 * C2 * s
        def W(z):
            q = q0.copy(); q[VAR] = z
            B, H = T.Bof(*T.unpack(q)[:2], M.Y), T.composite(T.unpack(q)[2])
            return M.V(q) + lam * (2 * np.sum(np.abs(B[FS.TWB]) ** 2) + np.sum(np.abs(H[FS.TWH]) ** 2))
        z0 = q0[VAR]; n = len(VAR); h = 1e-4; Hm = np.zeros((n, n)); E = np.eye(n)
        for i in range(n):
            for j in range(i, n):
                Hm[i, j] = Hm[j, i] = (W(z0+h*E[i]+h*E[j]) - W(z0+h*E[i]-h*E[j]) - W(z0-h*E[i]+h*E[j]) + W(z0-h*E[i]-h*E[j])) / (4*h*h)
        ev, U = np.linalg.eigh(Hm)
        tw = [VAR.index(k) for k in FS.TW]
        soft = [(round(e, 6), round(float(np.linalg.norm(U[tw, k])), 3)) for k, e in enumerate(ev) if abs(e) < 0.5]
        print('eps %.0e sigma %.2f: eigs %s' % (eps, s, np.round(ev, 5)))
        print('   soft modes (eig, twisted weight): %s' % soft, flush=True)
