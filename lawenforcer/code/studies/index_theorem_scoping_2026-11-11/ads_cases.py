"""Beyond r*: the exact formula
   Im(mu W) |f + q m|^2/(R Im mu) = P = (3l+1)(q l + f) + 3 q (Im mu)^2 a1^2 + (Delta/2)... written as
   P = f + 3 q |m|^2 - (q + 3 f) j + 6 f Re(mu) a1,      m = mu a1 - j,   a1 = Im m/Im mu,   j = Re(mu) a1 - Re m,
and the sufficient conditions   (alpha) a1 >= 0 and j > f/q      (beta) a1 <= 0 and j < 1/3.
Classify points of the second quadrant for AdS cavities with R > r*."""
import sys
import numpy as np
import ads_beyond as ab

res = np.concatenate([[0.0], np.logspace(-2, 2.5, 14)]); ims = np.logspace(-3, 2.5, 14)
geoms = [(1, 0.6, y) for y in (1.3, 1.6, 2.4, 4.0, 8.0)] + [(1, 1.0, y) for y in (3.2, 4.0, 6.0, 12.0, 30.0)] + \
        [(1, 2.0, y) for y in (16.0, 25.0, 60.0)] + [(1, 0.58, y) for y in (1.2, 2.0, 5.0)] + \
        [(1, 0.3, y) for y in (0.55, 1.0, 3.0)] + [(0, 1.0, y) for y in (1.6, 3.0)]
for (s, rh, R) in geoms:
    m_, f = ab.setup(s, rh); rs = 1.5 * m_
    fR = f(R); p = R * (2 * s * R + m_ / R ** 2); q = p / 2 + 2 * fR
    nA = nB = nN = nPneg = tot = 0; minP = np.inf
    for re in res:
        for im in ims:
            mu = complex(-re, im)
            b, c = ab.solve_bc(mu, s, rh, R)
            m = c / b
            a1 = m.imag / im; j = -re * a1 - m.real
            P = fR + 3 * q * abs(m) ** 2 - (q + 3 * fR) * j + 6 * fR * (-re) * a1
            W = R * (1 + 3 * m) / (fR + q * m)
            chk = (mu * W).imag * abs(fR + q * m) ** 2 / (R * im)
            assert abs(chk - P) < 1e-6 * max(1, abs(P)), (chk, P)
            tot += 1
            A = (a1 >= 0 and j > fR / q); B = (a1 <= 0 and j < 1 / 3)
            nA += A; nB += B; nN += not (A or B); nPneg += P <= 0
            minP = min(minP, P / (fR + 3 * q * abs(m) ** 2))
    print('%-4s rh=%.2f R=%6.2f (R/r*=%5.2f) C%s0 | alpha %3d  beta %3d  neither %3d of %d | P <= 0 at %d, min P (normalised) %.3g'
          % ('flat' if s == 0 else 'AdS', rh, R, R / rs, '>' if ab.stable(s, rh, R) else '<', nA, nB, nN, tot, nPneg, minP))
    sys.stdout.flush()
