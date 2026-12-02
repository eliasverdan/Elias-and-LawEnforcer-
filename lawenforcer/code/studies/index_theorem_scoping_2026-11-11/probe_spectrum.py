"""Scoping probe 1 (11 Nov 2026): anatomy of the LMS physical spectrum in Lambda <= 0 cavities.

Questions:
 (a) is the physical spectrum real throughout the window?
 (b) does any physical mode have negative norm and Re mu < 0 (excess)?
 (c) is any physical mode traceless (a pure TT mode with the wall conditions)?
 (d) sign of the wall flux B = oint conj(t) d_n t in the trace identity
       (1+lam)(|grad t|^2 - B) = (kappa + mu*sigma)|t|^2,  sigma = -(1+n lam)/(n-2).
Uses the 15 Oct engine unchanged.
"""
import os
import sys

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng  # noqa: E402


def phys_modes(M, betas=(1.0, 2.7)):
    Z = sla.null_space(M['C'])
    Hr, Nr, Kr = Z.T @ M['hess'] @ Z, Z.T @ M['norm'] @ Z, Z.T @ M['gauge'] @ Z
    w1, V1 = sla.eig(Hr + betas[0] * Kr, Nr)
    w2 = sla.eig(Hr + betas[1] * Kr, Nr, right=False)
    w2 = w2[np.isfinite(w2)]
    out = []
    for k, w in enumerate(w1):
        if not np.isfinite(w):
            continue
        if np.min(np.abs(w2 - w)) / max(1.0, abs(w)) < 1e-6:
            v = Z @ V1[:, k]
            nrm = np.real(np.conj(v) @ M['norm'] @ v)
            out.append((w, v, nrm))
    out.sort(key=lambda m: m[0].real)
    return out


def case(n, s, rh, R, alpha, N=40):
    sec = eng.sector(n, 'sph')
    mu0 = rh ** (n - 3) * (1 + s * rh ** 2)
    fnum, Lam = eng.background(n, s, mu0)
    dom = eng.Domain(rh, R, N, kind='r')
    M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    modes = phys_modes(M)
    lam = alpha / 2
    kappa = 2 * Lam / (n - 2)
    sigma = -(1 + n * lam) / (n - 2)
    N1 = N + 1
    r0, r1, _ = dom.rows(0, dom.rq, dom.I)
    f = fnum[0](dom.rq)
    wq = dom.wq * dom.rq ** (n - 2)
    res = []
    for (w, v, nrm) in modes:
        a, b, c = v[:N1], v[N1:2 * N1], v[2 * N1:]
        t = a + b + (n - 2) * c
        tq, dtq = r0 @ t, r1 @ t
        hq2 = np.abs(r0 @ a) ** 2 + np.abs(r0 @ b) ** 2 + (n - 2) * np.abs(r0 @ c) ** 2
        t2 = np.sum(wq * np.abs(tq) ** 2)
        g2 = np.sum(wq * f * np.abs(dtq) ** 2)
        h2 = np.sum(wq * hq2)
        tfrac = t2 / (n * h2)                      # 1 for pure trace, 0 for traceless
        B = g2 - (kappa + w * sigma) * t2 / (1 + lam) if t2 > 0 else 0.0
        res.append(dict(mu=w, norm=nrm, tfrac=tfrac, Bre=np.real(B) / max(t2, 1e-300), g2=g2 / max(t2, 1e-300)))
    return res


def main():
    n = 4
    geoms = [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 2.0), ('flat', 0, 1.0, 3.0),
             ('AdS', 1, 1.0, 1.5), ('AdS', 1, 1.0, 4.0), ('AdS', 1, 0.3, 1.0), ('AdS', 1, 0.3, 3.0)]
    alphas = [-0.55, -0.7, -1.0, -1.3, -1.6, -1.9]
    tot_complex = tot_excess = tot_traceless = 0
    for (name, s, rh, R) in geoms:
        for al in alphas:
            res = case(n, s, rh, R, al)
            keep = [m for m in res if abs(m['mu']) < 400]      # resolved part of the spectrum
            cplx = [m for m in keep if abs(m['mu'].imag) > 1e-7 * max(1, abs(m['mu']))]
            real = [m for m in keep if m not in cplx]
            neg = [m for m in keep if m['mu'].real < 0]
            excess = [m for m in real if m['mu'].real < 0 and m['norm'] < 0]
            negnorm = [m for m in real if m['norm'] < 0]
            posnorm = [m for m in real if m['norm'] > 0]
            mint = min(m['tfrac'] for m in keep)
            tot_complex += len(cplx)
            tot_excess += len(excess)
            tot_traceless += sum(1 for m in keep if m['tfrac'] < 1e-6)
            bneg = [m['Bre'] for m in negnorm]
            bpos = [m['Bre'] for m in posnorm]
            print('%-4s rh=%.1f R=%.1f a=%+.2f | kept %3d complex %d (minRe %s) | count %d excess %d | N<0: %3d N>0: %3d |'
                  ' min tfrac %.2e | B/|t|^2: N<0 [%.3g, %.3g]  N>0 [%.3g, %.3g] | lowest %s'
                  % (name, rh, R, al, len(keep), len(cplx),
                     ('%.3g' % min(m['mu'].real for m in cplx)) if cplx else '-',
                     len(neg), len(excess), len(negnorm), len(posnorm), mint,
                     min(bneg) if bneg else 0, max(bneg) if bneg else 0,
                     min(bpos) if bpos else 0, max(bpos) if bpos else 0,
                     ' '.join('%.4g%s' % (m['mu'].real, '+' if m['norm'] > 0 else '-') for m in keep[:3])))
        print()
    print('TOTAL complex %d, excess %d, traceless %d' % (tot_complex, tot_excess, tot_traceless))


if __name__ == '__main__':
    main()
