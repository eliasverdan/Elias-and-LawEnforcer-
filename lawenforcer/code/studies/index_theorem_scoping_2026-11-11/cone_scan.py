"""Scan of truncations with the cone angle free (and tied): is there one in which the canonical contour and the LMS
contour are both admissible when I'' > 0, for every alpha in the window?

Bookkeeping (V modulo gauge W, form Q = [[0, C], [C^T, Q~]] in (lapse; b, c)):
  negative index of Q            = rank C + (negative directions of the effective form on ker C modulo gauge)
  canonical contour admissible  <=> effective form positive definite on ker C modulo gauge
  LMS contour admissible         => negative index of G on the slice = negative index of Q
Degrees (da, db, dc):  a = (r - R) p_a/q,  b = p_b/q,  c = (r - R) p_c.
"""
import sys
import numpy as np
import scipy.linalg as sla
import cone_repair as cr


def analyse(s, rh, R, da, db, dc, alphas=(-0.55, -1.2, -1.9), tied=False, bwall=False):
    T = cr.Trunc(s, rh, R, max(da, db, dc), da=da, db=db, dc=dc, bwall=bwall)
    Q = T.Q
    n = T.n
    nW = T.W.shape[1]
    ginv = np.linalg.norm(Q @ T.W, 2) / (np.linalg.norm(Q, 2) * np.linalg.norm(T.W, 2)) if nW else 0.0
    Cm = Q[T.ia, T.iy]
    Qt = Q[T.iy, T.iy]
    Wy = T.W[T.iy]
    G0 = T.G(0.0)[T.iy, T.iy]
    if tied:
        A0 = sla.null_space(T.a_h[None, T.ia])
        e = T.a_h[T.ia] / (T.a_h[T.ia] @ T.a_h[T.ia])
        Ceff = A0.T @ Cm
        bh = T.b_h[T.iy]
        F = Qt + np.outer(bh, e @ Cm) + np.outer(e @ Cm, bh)
    else:
        Ceff = Cm
        F = Qt
    rank = np.linalg.matrix_rank(Ceff, tol=1e-10 * np.linalg.norm(Ceff, 2))
    Z = sla.null_space(Ceff, rcond=1e-10)
    St = sla.null_space((Wy.T @ G0) @ Z, rcond=1e-10) if nW else np.eye(Z.shape[1])
    Zs = Z @ St
    ev = np.sort(sla.eigh(Zs.T @ F @ Zs, Zs.T @ G0 @ Zs, eigvals_only=True)) if Zs.shape[1] else np.array([])
    lms = []
    for alpha in alphas:
        Gm = T.G(alpha / 2)
        Acon = T.W.T @ Gm if nW else np.zeros((0, n))
        if tied:
            Acon = np.vstack([Acon, T.tie[None, :]])
        Sb = sla.null_space(Acon, rcond=1e-12) if Acon.shape[0] else np.eye(n)
        Qs, Gs = Sb.T @ Q @ Sb, Sb.T @ Gm @ Sb
        mu = sla.eig(Qs, Gs, right=False)
        mu = mu[np.isfinite(mu)]
        sc = np.median(np.abs(mu))
        nbad = int(np.sum(mu.real <= 1e-9 * sc))
        gneg = cr.inertia(Gs)[1]
        qneg = cr.inertia(Qs)[1]
        lms.append((alpha, nbad, gneg, qneg))
    return dict(dims=(T.na, T.nb, T.nc, nW), ginv=ginv, rank=rank, ker=Zs.shape[1], ev=ev, lms=lms)


def line(tag, o):
    return '%s dims a,b,c,gauge = %s; gauge residual %.0e; rank C %d; ker C mod gauge: dim %d, form eigenvalues [%s]; LMS (alpha: bad, G-neg, Q-neg): %s' % (
        tag, o['dims'], o['ginv'], o['rank'], o['ker'], ' '.join('%.3g' % v for v in o['ev']),
        '  '.join('%.2f: %d, %d, %d' % t for t in o['lms']))


if __name__ == '__main__':
    N = 10
    print('FLAT, stable r_h = 1, R = 1.2  (I\'\' > 0)   and unstable R = 2')
    for (rh, R) in ((1.0, 1.2), (1.0, 2.0)):
        for (da, db, dc) in ((N - 1, N, N - 1), (N, N, N - 1), (N, N + 1, N - 1), (N - 1, N + 1, N - 1), (N - 2, N, N - 1), (N + 2, N + 2, N - 1)):
            for tied in (False, True):
                o = analyse(0, rh, R, da, db, dc, tied=tied)
                print(line('  R=%.1f deg(%d,%d,%d) %s:' % (R, da, db, dc, 'tied' if tied else 'free'), o))
                sys.stdout.flush()
    print('AdS, stable r_h = 1, R = 4;  stable r_h = 0.3, R = 0.45;  unstable r_h = 0.3, R = 1')
    for (rh, R) in ((1.0, 4.0), (0.3, 0.45), (0.3, 1.0)):
        for (da, db, dc) in ((N + 1, N + 2, N - 1), (N + 2, N + 2, N - 1), (N, N + 2, N - 1), (N - 1, N + 2, N - 1), (N + 1, N + 3, N - 1)):
            for tied in (False, True):
                o = analyse(1, rh, R, da, db, dc, tied=tied)
                print(line('  rh=%.1f R=%.2f deg(%d,%d,%d) %s:' % (rh, R, da, db, dc, 'tied' if tied else 'free'), o))
                sys.stdout.flush()
