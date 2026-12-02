"""Referee check r6b: M4 in N's natural (5,3) class is unbounded below for EVERY a/b, not only for 0.89 < a/b < 2.05.

Along z || y the quartic is 20 |z|^4/a^4 + 6 |y|^4/b^4 - 30 |z|^2 |y|^2/(a^2 b^2). The note (and post-run note N3) fixed
|z| = |y|, which gives the band. With |z|^2/|y|^2 = (3/4)(a/b)^2 the quartic is -5.25 |y|^4/b^4 < 0 for all a, b.
Brute force with the referee's own so(10) construction (base points e0 and e6), w = 0.
"""
import numpy as np

out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


def E(i, j, n=10):
    M = np.zeros((n, n)); M[i, j], M[j, i] = 1.0, -1.0
    return M


def comm(A, B):
    return A @ B - B @ A


# [P_a, P_b] = -E(a, b) for P_a = E(0, a) (S^5) and P_alpha = E(6, alpha) (S^3); rho = inclusion
def V(z0, y0, a, b, s=-1.0):
    ph5 = [z0 * E(i, 0) for i in range(1, 6)]
    ph3 = [y0 * E(al, 0) for al in range(7, 10)]
    t5 = sum(np.sum((comm(E(0, i), E(0, j)) - comm(ph5[i - 1], ph5[j - 1])) ** 2) for i in range(1, 6) for j in range(i + 1, 6))
    t3 = sum(np.sum((comm(E(6, i), E(6, j)) - comm(ph3[i - 7], ph3[j - 7])) ** 2) for i in range(7, 10) for j in range(i + 1, 10))
    tm = sum(np.sum(comm(p, q) ** 2) for p in ph5 for q in ph3)
    return t5 / a ** 4 + t3 / b ** 4 + s * tm / (a * a * b * b)


say('natural class, w = 0, direction z || y with |z|^2/|y|^2 = (3/4)(a/b)^2:')
for ab in (0.3, 0.5, 0.8, 1.322, 2.5, 4.0, 10.0):
    ratio = np.sqrt(0.75) * ab
    vals = []
    for t in (10.0, 20.0, 40.0):
        y0 = t / np.sqrt(1 + ratio ** 2)
        z0 = ratio * y0
        vals.append(V(z0, y0, ab, 1.0))
    c4 = vals[2] / (40.0 / np.sqrt(1 + ratio ** 2)) ** 4
    say(f'  a/b = {ab:6.3f}: V(t=10, 20, 40) = ({vals[0]:.4g}, {vals[1]:.4g}, {vals[2]:.4g}); V/|y|^4 at t = 40: {c4:+.4f} (closed form -5.25)')
say('=> unbounded below at every a/b; the 0.890-2.051 band is the |z| = |y| slice only. Frozen claim A6 holds as stated.')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
