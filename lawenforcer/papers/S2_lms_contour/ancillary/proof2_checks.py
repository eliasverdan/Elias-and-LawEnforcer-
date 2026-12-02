"""Second proof inside r*: checks of  a1 > 0,  j > 1/3  and  P > 0  (hence Im(mu W) > 0) on the closed second quadrant,
and of the exact formula for Im(mu W).  Uses the integrator of ads_beyond.py."""
import numpy as np
import ads_beyond as ab
geoms = [(0, 1.0, 1.1), (0, 1.0, 1.3), (0, 1.0, 1.45), (0, 1.0, 1.49),
         (1, 0.3, 0.36), (1, 0.3, 0.48), (1, 1.0, 1.5), (1, 1.0, 2.9), (1, 3.0, 6.0), (1, 3.0, 30.0)]
res = np.concatenate([[0.0], np.logspace(-3, 2.5, 20)]); ims = np.logspace(-4, 2.5, 20)
tot = bad_a = bad_j = bad_P = 0; err = 0; jmin = np.inf; Pmin = np.inf
for (s, rh, R) in geoms:
    m_, f = ab.setup(s, rh); fR = f(R); p = R * (2 * s * R + m_ / R ** 2); q = p / 2 + 2 * fR
    for re in res:
        for im in ims:
            mu = complex(-re, im)
            b, c = ab.solve_bc(mu, s, rh, R); m = c / b
            a1 = m.imag / im; j = -re * a1 - m.real
            P = fR + 3 * q * abs(m) ** 2 - (q + 3 * fR) * j + 6 * fR * (-re) * a1
            W = R * (1 + 3 * m) / (fR + q * m)
            chk = (mu * W).imag * abs(fR + q * m) ** 2 / (R * im)
            err = max(err, abs(chk - P) / max(1, abs(P)))
            lower = (3 * (j + re * a1) - 1) * (q * (j + re * a1) - fR)          # the bound used in the proof
            tot += 1; bad_a += not a1 > 0; bad_j += not j > 1 / 3; bad_P += not (P > 0 and P >= lower * (1 - 1e-9))
            jmin = min(jmin, j); Pmin = min(Pmin, P / (fR + 3 * q * abs(m) ** 2))
print('points %d | formula error %.1e | a1 <= 0: %d | j <= 1/3: %d (min j %.4f) | P fails: %d (min normalised P %.3g)'
      % (tot, err, bad_a, bad_j, jmin, bad_P, Pmin))
