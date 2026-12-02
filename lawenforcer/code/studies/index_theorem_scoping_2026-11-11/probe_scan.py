"""Scoping probe 3: wide scan for violations of
  (W1) real negative-norm physical modes have mu >= (n-2)|kappa|/|1+n lam|   (equivalently L(mu) >= 0),
  (W2) complex physical modes have Re mu > 0, and how close they come,
in flat and AdS cavities, n = 4 and 5.  Resolved modes only: must agree between N and N+10."""
import sys
import numpy as np
import probe_spectrum as ps

def resolved(n, s, rh, R, al, N=36):
    A = ps.case(n, s, rh, R, al, N=N)
    Bm = np.array([m['mu'] for m in ps.case(n, s, rh, R, al, N=N + 10)])
    return [m for m in A if np.min(np.abs(Bm - m['mu'])) < 1e-5 * max(1.0, abs(m['mu']))]

worst_w1 = (np.inf, None); worst_w2 = (np.inf, None); ncpx = 0; nneg = 0; ncase = 0; excess = 0
for n in (4, 5):
    geoms = []
    for y in (1.05, 1.2, 1.45, 1.6, 2.0, 3.0, 5.0, 8.0):
        geoms.append((0, 1.0, y))
    for rh in (0.15, 0.4, 0.7, 1.0, 2.0, 5.0):
        for y in (1.1, 1.5, 2.5, 5.0):
            geoms.append((1, rh, rh * y))
    for (s, rh, R) in geoms:
        for al in np.linspace(-1.95, -2.0 / n - 0.03, 12):
            lam = al / 2
            kap = -(n - 1) * s
            bound = (n - 2) * abs(kap) / abs(1 + n * lam)
            try:
                res = resolved(n, s, rh, R, al)
            except Exception as e:
                print('FAIL', n, s, rh, R, al, e); continue
            ncase += 1
            for m in res:
                w = m['mu']
                if abs(w.imag) > 1e-7 * max(1, abs(w)):
                    ncpx += 1
                    if w.real < worst_w2[0]:
                        worst_w2 = (w.real, (n, s, rh, R, round(al, 3), w))
                else:
                    if m['norm'] < 0:
                        nneg += 1
                        marg = (w.real - bound) / max(1.0, bound)
                        if marg < worst_w1[0]:
                            worst_w1 = (marg, (n, s, rh, R, round(al, 3), w.real, bound))
                        if w.real < 0:
                            excess += 1
    print('n=%d done: cases %d, neg-norm modes %d, complex %d, excess %d' % (n, ncase, nneg, ncpx, excess)); sys.stdout.flush()
print('W1 worst relative margin', worst_w1)
print('W2 smallest Re mu among complex modes', worst_w2)
