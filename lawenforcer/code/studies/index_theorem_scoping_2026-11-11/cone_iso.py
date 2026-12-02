"""Rebuild, with cone_repair.py's machinery, of the truncation found by the referee of CONE.md (family ISO):

    V = { (a, 0, 0) : a in S }  +  { (0, phi, phi) : phi in S }  +  span{u0}  +  W_M,      S = (r - R) P_n,

u0 = York's exact tangent (c = (R - r)/(R - r_h), b the regular solution of the constraint), W_M the exact gauge
directions xi = r (r - r_h)(r - R) eta, eta in P_{M-1}.  Cone angle free.  Not a product of function spaces.

For each case: gauge residual; rank of the lapse pairing; constraint surface modulo gauge (dimension, eigenvalue signs,
action against (1/2) I'' dr_h^2); inertia of Q; LMS operator on the slice at several alpha (bad count, complex count,
negative index of G and of Q); the LMS eigenvalue nearest the engine's lowest at alpha = -1.
"""
import sys
import numpy as np
import scipy.linalg as sla
from numpy.polynomial import Chebyshev as Ch
import cone_repair as cr


def coef_into(T, sl, poly):
    co = poly.coef
    assert len(co) <= sl.stop - sl.start, (len(co), sl)
    v = np.zeros(T.n)
    v[sl.start:sl.start + len(co)] = co
    return v


def build(s, rh, R, n, M):
    D = max(n, M) + 6
    T = cr.Trunc(s, rh, R, D, da=D, db=D, dc=D)
    assert T.W.shape[1] >= M
    rC = Ch.identity(domain=T.dom)
    qC = 1 + s * (rC ** 2 + rC * rh + rh ** 2)
    A, Phi = [], []
    for k in range(n + 1):
        Tk = Ch.basis(k, domain=T.dom)
        A.append(coef_into(T, T.ia, qC * Tk))                                  # a = (r - R) T_k
        Phi.append(coef_into(T, T.ib, (rC - R) * qC * Tk) + coef_into(T, T.ic, Tk))   # b = c = (r - R) T_k
    A, Phi = np.array(A).T, np.array(Phi).T
    # York's tangent: c = (R - r)/(R - r_h), b from the exact constraint (solved in the big product space)
    chi = np.zeros(T.n)
    chi[T.ic.start] = -1.0 / (R - rh)
    Cm = T.Q[T.ia, :]
    sol, res, rk, sv = np.linalg.lstsq(Cm[:, T.ib], -Cm @ chi, rcond=None)
    u0 = chi.copy()
    u0[T.ib] = sol
    con_res = np.linalg.norm(Cm @ u0) / np.linalg.norm(Cm @ chi)
    W = T.W[:, :M]
    return T, A, Phi, u0, W, con_res


def analyse(s, rh, R, n, M, alphas):
    T, A, Phi, u0, W, con_res = build(s, rh, R, n, M)
    d1, d2 = cr.d2I_york(s, rh, R)
    Q = T.Q
    Y = np.column_stack([Phi, u0, W])
    E = np.column_stack([A, Y])
    gres = np.linalg.norm(Q @ W, 2) / (np.linalg.norm(Q, 2) * np.linalg.norm(W, 2)) if M else 0.0
    Cp = A.T @ Q @ Y                                                           # lapse pairing
    rank = np.linalg.matrix_rank(Cp, tol=1e-9 * np.linalg.norm(Cp, 2))
    Z = sla.null_space(Cp, rcond=1e-9)
    K = Y @ Z                                                                  # constraint surface, gauge included
    # quotient by gauge: L2 metric, complement of W inside K
    G0 = T.G(0.0)
    if M:
        St = sla.null_space((W.T @ G0) @ K, rcond=1e-9)
        Ks = K @ St
    else:
        Ks = K
    ev = np.sort(sla.eigh(Ks.T @ Q @ Ks, Ks.T @ G0 @ Ks, eigvals_only=True))
    # action on York's tangent with a random lapse from S
    rng = np.random.default_rng(1)
    z = u0 + A @ rng.normal(size=A.shape[1])
    dr = rh * (T.c_h @ u0) / 2
    york = (z @ Q @ z) / (0.5 * d2 * dr ** 2) - 1
    Qe = E.T @ Q @ E
    pQ, nQ, zQ = cr.inertia(Qe, tol=1e-8)
    out = []
    for alpha in alphas:
        Gm = T.G(alpha / 2)
        Sb = sla.null_space(W.T @ Gm @ E, rcond=1e-11) if M else np.eye(E.shape[1])
        ES = E @ Sb
        Qs, Gs = ES.T @ Q @ ES, ES.T @ Gm @ ES
        mu = sla.eig(Qs, Gs, right=False)
        mu = mu[np.isfinite(mu)]
        sc = np.median(np.abs(mu))
        nbad = int(np.sum(mu.real <= 1e-9 * sc))
        ncp = int(np.sum(np.abs(mu.imag) > 1e-7 * np.abs(mu)))
        out.append((alpha, nbad, ncp, cr.inertia(Gs, tol=1e-8)[1], cr.inertia(Qs, tol=1e-8)[1], np.sort(mu.real) * 16 / T.P))
    return dict(stable=d2 > 0, gres=gres, con_res=con_res, rank=rank, nlapse=A.shape[1], kdim=Ks.shape[1], ev=ev, york=york,
                inertia=(pQ, nQ, zQ), lms=out)


if __name__ == '__main__':
    geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 4.0), (1, 0.3, 0.45), (0, 1.0, 2.0), (1, 0.3, 1.0)]
    eng_low = {(0, 1.0, 1.2): 2.886267, (0, 1.0, 2.0): -0.617297, (1, 0.3, 1.0): -5.790579, (1, 1.0, 4.0): 1.702851}
    alphas = (-0.51, -0.55, -0.8, -1.0001, -1.2, -1.6, -1.9)
    nboth = ntot = nun = nunok = 0
    for (s, rh, R) in geoms:
        for (n, M) in ((6, 6), (10, 10), (12, 12), (10, 5), (6, 24)):
            o = analyse(s, rh, R, n, M, alphas)
            can = (o['kdim'] == 1 and o['ev'][0] > 0)
            bads = [t[1] for t in o['lms']]
            tag = '%s rh=%.2f R=%.2f (I\'\' %s 0) n=%2d M=%2d' % ('AdS ' if s else 'flat', rh, R, '>' if o['stable'] else '<', n, M)
            near = ''
            if (s, rh, R) in eng_low:
                mu1 = [t for t in o['lms'] if abs(t[0] + 1.0001) < 1e-9][0][5]
                near = '; LMS eigenvalue nearest the engine lowest (alpha = -1): %.6f vs %.6f' % (mu1[np.argmin(np.abs(mu1 - eng_low[(s, rh, R)]))], eng_low[(s, rh, R)])
            print('%s: gauge residual %.0e; York constraint residual %.0e; lapse pairing rank %d of %d; constraint surface mod gauge: dim %d, eigenvalues [%s]; York action error %.1e; inertia of Q (+%d, -%d, 0: %d); canonical admissible: %s; LMS (alpha: bad, complex, G-neg, Q-neg): %s%s' % (
                tag, o['gres'], o['con_res'], o['rank'], o['nlapse'], o['kdim'], ' '.join('%.3g' % v for v in o['ev']), o['york'],
                o['inertia'][0], o['inertia'][1], o['inertia'][2], can,
                '  '.join('%.4g: %d, %d, %d, %d' % t[:5] for t in o['lms']), near))
            sys.stdout.flush()
            if M <= n + 1:
                if o['stable']:
                    ntot += 1
                    nboth += (can and all(b == 0 for b in bads))
                else:
                    nun += 1
                    nunok += ((not can) and all(b == 1 for b in bads))
    print('gauge set not over-resolved (M <= n + 1): stable truncations with BOTH contours admissible at all %d alpha: %d of %d; unstable with canonical not admissible and exactly one bad LMS eigenvalue: %d of %d' % (
        len(alphas), nboth, ntot, nunok, nun))
