"""Check of the referee's M1 for ALPHA.md: the reduced DeWitt form on the LAPSE block alone (all lapses, and lapses
vanishing at the bolt), just above and below alpha = -1.  Own machinery (cone_alpha.py)."""
import io
import contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import cone_alpha as ca

for (s, rh, R) in ((0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 1.0)):
    geo = ca.Geo(s, rh, R, nq=900, power=6)
    W = ca.orthonormalise(geo, geo.gauges(40, 10, jmax=3))
    n = 12
    E0, theta = geo.low(n)
    lap = E0[:n + 1]
    th = theta[:n + 1]
    Nt = np.linalg.svd(th[None, :])[2][1:].T          # lapses vanishing at the bolt
    out = []
    for al in (-0.98, -1.00, -1.02, -1.2, -1.9):
        Gr, _ = ca.reduced(geo, lap, W, al / 2)
        w = np.linalg.eigvalsh((Gr + Gr.T) / 2)
        w0 = np.linalg.eigvalsh(Nt.T @ ((Gr + Gr.T) / 2) @ Nt)
        out.append('%.2f: %d of %d negative (min %.1e); vanishing at the bolt: %d of %d' % (
            al, int(np.sum(w < 0)), len(w), w.min(), int(np.sum(w0 < 0)), len(w0)))
    print('%s rh=%.2f R=%.2f lapse block, reduced over gauge:  %s' % ('AdS ' if s else 'flat', rh, R, '  |  '.join(out)))
