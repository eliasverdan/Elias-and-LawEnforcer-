"""Derivation-stage check (physics referee item 6f): the sequential stage scheme against a coupled common-z Boltzmann
solve for two heavy neutrinos, N2 producing and N1 washing out, both three-flavour, mass ratio r = M2/M1.
Generic inputs only (no card of Test BAU).  Output: ratio sequential/coupled for the washed flavour."""
import sys
import pathlib
import math

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts' / '_deps'))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.special import kv, kve  # noqa: E402


def neq(z):
    return 0.5 * z * z * kv(2, z)


def D(K, z):
    return K * z * kve(1, z) / kve(2, z)


def W(K, z):
    return 0.25 * K * z ** 3 * kv(1, z)


def coupled(r, K2, K1a, init, z0=1e-4, zend=200.0):
    """z = M1/T; N2 at z2 = r z.  One flavour a: production eps = 1 by N2 (P0_2a = 1), washout by N2 and by N1."""
    def rhs(z, y):
        z2 = r * z
        d2 = D(K2, z2) * (y[0] - neq(z2)) * r
        out = np.empty(2)
        out[0] = -d2
        out[1] = d2 - (r * W(K2, z2) + W(K1a, z)) * y[1]
        return out
    y0 = [neq(r * z0) if init == 'thermal' else 0.0, 0.0]
    sol = solve_ivp(rhs, (z0, zend), y0, method='Radau', rtol=1e-10, atol=1e-16)
    return sol.y[1, -1]


def sequential(r, K2, K1a, init, z0=1e-4):
    def rhs2(z2, y):
        d2 = D(K2, z2) * (y[0] - neq(z2))
        return [-d2, d2 - W(K2, z2) * y[1]]
    y0 = [neq(r * z0) if init == 'thermal' else 0.0, 0.0]
    s2 = solve_ivp(rhs2, (r * z0, 200.0 * r), y0, method='Radau', rtol=1e-10, atol=1e-16)
    prod = s2.y[1, -1]
    s1 = solve_ivp(lambda z, y: [-W(K1a, z) * y[0]], (z0, 200.0), [1.0], method='Radau', rtol=1e-10, atol=1e-16)
    return prod * s1.y[0, -1]


print('ratio sequential/coupled (N2 production washed by N2 itself and by N1 in one flavour)')
print('  %-6s %-6s %-5s %s' % ('init', 'K2', 'K1a', '  r=3      r=5      r=10     r=100'))
for init in ('zero', 'thermal'):
    for K2 in (1.0, 10.0, 50.0):
        for K1a in (0.1, 0.3, 1.0, 3.0, 10.0):
            row = []
            for r in (3, 5, 10, 100):
                c = coupled(r, K2, K1a, init)
                s = sequential(r, K2, K1a, init)
                row.append(s / c if c != 0 else float('nan'))
            print('  %-6s %-6g %-5g %s' % (init, K2, K1a, '  '.join('%7.4f' % x for x in row)))
