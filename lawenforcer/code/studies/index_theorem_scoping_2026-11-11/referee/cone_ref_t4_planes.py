"""Referee test 4: in the gauge-fixed truncation ISO (cone_ref_t3_break.iso_space) build BOTH planes explicitly on
V/W, check Re Q > 0 on each, and compare the two Gaussian integrals (FIRST_PRINCIPLES.md section 5, Lemma).

V = U + W, U = {(a,0,0)} + {(0,phi,phi)} + York tangent, W = M exact gauge directions.  Q is gauge invariant, so
Q on V/W is Q restricted to U.  LMS plane: eigenvectors of the pencil (Q, G_alpha) on the slice G-orthogonal to W,
G-negative ones rotated by i, then mapped to V/W (drop the W components)."""
import sys
import numpy as np
import scipy.linalg as sla
import cone_ref_lib as L
from cone_ref_t3_break import iso_space


def planes(g, n, M, alpha, verbose=True, space=None):
    S = iso_space(g, n, M=M) if space is None else space
    Q = S.Q()
    G = S.G(alpha)
    iw, ia = S.idx('w'), S.idx('a')
    iu = np.array([i for i in range(S.n) if i not in set(iw)])
    na = len(ia)
    QU = Q[np.ix_(iu, iu)]
    nu = len(iu)
    # ---- LMS plane
    Wm = np.eye(S.n)[:, iw]
    Sb = sla.null_space(Wm.T @ G, rcond=1e-12) if len(iw) else np.eye(S.n)
    Qs, Gs = Sb.T @ Q @ Sb, Sb.T @ G @ Sb
    mu, vec = sla.eig(Qs, Gs)
    ncplx = int(np.sum(np.abs(mu.imag) > 1e-8 * np.abs(mu)))
    nbad = int(np.sum(mu.real <= 0))
    res = dict(ncplx=ncplx, nbad=nbad, mu_min=mu.real.min())
    if ncplx or nbad:
        return res
    vec = vec.real
    gn = np.einsum('ij,ij->j', vec, Gs @ vec)
    vec = vec / np.sqrt(np.abs(gn))
    X = (Sb @ vec)[iu, :]                                  # representatives in U = V/W
    Bl = X * np.where(gn > 0, 1.0, 1j)
    Ml = Bl.T @ QU @ Bl
    wl = np.linalg.eigvalsh((Ml + Ml.conj().T).real / 2)
    res.update(lms_rot=int(np.sum(gn < 0)), lms_min=wl.min(), lms_max=wl.max(),
               lms_offdiag=np.max(np.abs(Ml - np.diag(np.diag(Ml)))) / np.max(np.abs(np.diag(Ml))),
               gorth=np.max(np.abs(vec.T @ Gs @ vec - np.diag(np.sign(gn)))))
    # ---- canonical tilted plane in U: coordinates (a; y)
    pa = [list(iu).index(i) for i in ia]
    py = [k for k in range(nu) if k not in set(pa)]
    perm = pa + py
    QP = QU[np.ix_(perm, perm)]
    C = QP[:na, na:]
    D = QP[na:, na:]
    cs = np.linalg.norm(C, 2)
    C = C / cs
    # rescale: a -> a/cs  (frame built in the scaled coordinates, then scaled back)
    ny = D.shape[0]
    t, found = 1.0, False
    while t < 1e16:
        if np.linalg.eigvalsh(2 * t * C.T @ C + D).min() > 0:
            found = True
            break
        t *= 4
    res['can_found'] = found
    if not found:
        return res
    t *= 4
    tp = 1.0
    CC = C @ C.T
    while tp > 1e-40:
        Ma = 2 * tp * CC - tp ** 2 * C @ D @ C.T - 2 * t * tp ** 2 * CC @ CC
        if np.linalg.eigvalsh(Ma).min() > 0:
            break
        tp /= 4
    tp /= 4
    Bf = np.zeros((nu, nu), complex)
    Bf[:na, :ny] = t * C
    Bf[na:, :ny] = np.eye(ny)
    Bf[:na, ny:] = 1j * np.eye(na) - 1j * t * tp * CC
    Bf[na:, ny:] = -1j * tp * C.T
    Qsc = np.block([[np.zeros((na, na)), C], [C.T, D]])
    Mc = Bf.T @ Qsc @ Bf
    wc = np.linalg.eigvalsh((Mc + Mc.conj().T) / 2)
    res.update(t=t, tp=tp, can_min=wc.min(), can_max=wc.max())
    # ---- the two Gaussian integrals  pi^(n/2) det B / sqrt(det(B^T Q B)),  in the SAME coordinates (scaled)
    # LMS frame in scaled, permuted coordinates
    Blp = Bl[perm, :].copy()
    Blp[:na, :] *= cs                                       # a_scaled = cs * a  (since C_scaled = C/cs)
    Mlp = Blp.T @ Qsc @ Blp

    def logint(B, Mq):
        sgn, ld = np.linalg.slogdet(B)
        ev = np.linalg.eigvals(Mq)                          # Re part positive definite => eigenvalues in right half-plane
        return np.log(sgn + 0j) + ld - 0.5 * np.sum(np.log(ev))
    li_l, li_c = logint(Blp, Mlp), logint(Bf, Mc)
    d = li_l - li_c
    res.update(dlog_re=d.real, dlog_im_over_pi=d.imag / np.pi, detQ=np.linalg.slogdet(Qsc))
    return res


if __name__ == '__main__':
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 4.0), (1, 0.3, 0.45)]:
        g = L.Geom(s, rh, R)
        for (n, M) in ((4, 4), (6, 6), (8, 8)):
            for alpha in (-0.51, -0.55, -0.7, -1.2, -1.9):
                r_ = planes(g, n, M, alpha)
                tag = '%s rh=%.2f R=%.2f n=%d M=%d alpha=%.2f:' % ('AdS ' if s else 'flat', rh, R, n, M, alpha)
                if r_['ncplx'] or r_['nbad']:
                    print(tag, 'spectrum has %d complex, %d with Re mu <= 0 (min Re mu %.4g): LMS plane not built' % (r_['ncplx'], r_['nbad'], r_['mu_min']))
                    continue
                print(tag, 'LMS plane: %d rotated, Re Q in [%.3e, %.3e], offdiag %.1e, G-orthonormality %.1e;' % (
                    r_['lms_rot'], r_['lms_min'], r_['lms_max'], r_['lms_offdiag'], r_['gorth']),
                      ('canonical plane (t=%.1e, t\'=%.1e): Re Q in [%.3e, %.3e]; log(I_LMS/I_can) = %.2e + i pi * %.6f' % (
                          r_['t'], r_['tp'], r_['can_min'], r_['can_max'], r_['dlog_re'], r_['dlog_im_over_pi'])) if r_['can_found'] else 'canonical: none')
                sys.stdout.flush()
