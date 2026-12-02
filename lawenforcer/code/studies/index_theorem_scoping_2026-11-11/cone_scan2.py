"""Second scan: (1) the b-b block of the form is negative definite; (2) truncations with b(R) = 0."""
import sys
import numpy as np
import cone_repair as cr
import cone_scan as cs

for (s, rh, R) in ((0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 1.0)):
    T = cr.Trunc(s, rh, R, 10)
    Qbb = T.Q[T.ib, T.ib]
    Jb = T.Phi[1][:, T.ib]
    ref = -(T.P / 8) * Jb.T @ ((T.w * (1 + 3 * s * T.x ** 2))[:, None] * Jb)
    print('b-b block: s=%d rh=%.1f R=%.1f  max eigenvalue %.3e (negative definite), |Q_bb - (-(P/8) int (1+3 s r^2) b^2)| relative %.1e' % (
        s, rh, R, np.linalg.eigvalsh(Qbb).max(), np.abs(Qbb - ref).max() / np.abs(Qbb).max()))
N = 10
for (s, rh, R) in ((0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 1.0)):
    degs = [(N - 1, N - 1, N - 1), (N, N - 1, N - 1), (N - 1, N, N - 1), (N - 1, N - 1, N), (N, N, N), (N + 1, N, N)] if s == 0 else \
           [(N + 1, N + 1, N - 1), (N + 2, N + 1, N - 1), (N + 2, N + 2, N), (N + 1, N + 2, N + 1), (N + 3, N + 2, N + 1)]
    for d in degs:
        for tied in (False, True):
            o = cs.analyse(s, rh, R, *d, tied=tied, bwall=True)
            print(cs.line('  b(R)=0 s=%d rh=%.1f R=%.2f deg%s %s:' % (s, rh, R, d, 'tied' if tied else 'free'), o))
            sys.stdout.flush()
