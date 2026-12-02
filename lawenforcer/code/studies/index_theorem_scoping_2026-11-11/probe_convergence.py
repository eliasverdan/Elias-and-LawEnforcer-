"""Scoping probe 2: are the in-window complex pairs for Lambda <= 0 converged in N?  And the lower bound
mu >= (n-2)|kappa|/|1+n lam| for negative-norm modes."""
import numpy as np
import probe_spectrum as ps

n = 4
for (name, s, rh, R, al) in [('flat', 0, 1.0, 1.2, -1.6), ('AdS', 1, 1.0, 1.5, -1.6), ('flat', 0, 1.0, 3.0, -1.3),
                             ('flat', 0, 1.0, 1.2, -1.45), ('flat', 0, 1.0, 1.2, -1.3)]:
    for N in (30, 40, 56):
        res = ps.case(n, s, rh, R, al, N=N)
        low = res[:6]
        print('%-4s R=%.1f a=%+.2f N=%2d | ' % (name, R, al, N) + '  '.join(
            ('(%.5g%+.4gi)' % (m['mu'].real, m['mu'].imag)) if abs(m['mu'].imag) > 1e-7 else
            ('%.5g%s' % (m['mu'].real, '+' if m['norm'] > 0 else '-')) for m in low))
    print()

print('lower bound check: min mu over negative-norm real modes vs (n-2)|kappa|/|1+n lam|')
worst = np.inf
for (name, s, rh, R) in [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 3.0), ('AdS', 1, 1.0, 1.5), ('AdS', 1, 1.0, 4.0),
                         ('AdS', 1, 0.3, 1.0), ('AdS', 1, 0.3, 3.0), ('AdS', 1, 2.0, 2.5), ('AdS', 1, 2.0, 6.0)]:
    for al in (-0.55, -0.7, -1.0, -1.3, -1.6, -1.9):
        res = [m for m in ps.case(n, s, rh, R, al) if abs(m['mu'].imag) < 1e-7 and m['norm'] < 0 and abs(m['mu']) < 400]
        kap = -3.0 * s
        bound = (n - 2) * abs(kap) / abs(1 + n * al / 2)
        mn = min(m['mu'].real for m in res)
        worst = min(worst, mn - bound)
        print('%-4s rh=%.1f R=%.1f a=%+.2f  min mu(N<0) = %8.4f   bound %7.4f   %s' % (name, rh, R, al, mn, bound, 'ok' if mn >= bound else 'VIOLATED'))
print('worst margin', worst)
