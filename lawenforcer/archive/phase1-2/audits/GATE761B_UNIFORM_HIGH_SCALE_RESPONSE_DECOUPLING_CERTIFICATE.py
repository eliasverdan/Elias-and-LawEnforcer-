#!/usr/bin/env python3
"""Dependency-free checks for the Gate-761B uniform-decoupling theorem.

This certificate does *not* certify the synthetic Card: that Card contains one
short length and no large-W trajectory.  It checks the finite-dimensional
algebra and the explicit low/high momentum majorants used in the accompanying
conditional theorem.  Exact algebra is performed with Fraction; the final
illustrative determinant integral uses only the Python standard library.
"""

from __future__ import annotations

from fractions import Fraction as F
from math import comb, cos, exp, isfinite, log, pi, sin


def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def add(a, b):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def sub(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def mul(a, b):
    bt = transpose(b)
    return [[sum((x * y for x, y in zip(row, col)), F(0)) for col in bt]
            for row in a]


def inv(a):
    n = len(a)
    aug = [list(row) + list(erow) for row, erow in zip(a, eye(n))]
    for col in range(n):
        pivot = next(i for i in range(col, n) if aug[i][col] != 0)
        aug[col], aug[pivot] = aug[pivot], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for i in range(n):
            if i == col:
                continue
            c = aug[i][col]
            if c:
                aug[i] = [x - c * y for x, y in zip(aug[i], aug[col])]
    return [row[n:] for row in aug]


def gram(c):
    return mul(transpose(c), c)


def cayley(q, m):
    qi = scale(q, eye(len(m)))
    return mul(sub(qi, m), inv(add(qi, m)))


def exact_cayley_checks():
    # Each M=C^T C is positive definite by an explicit rational Gram witness.
    witnesses = [
        [[F(1), F(1, 3)], [F(0), F(2)]],
        [[F(2), F(-1, 2)], [F(1, 4), F(3, 2)]],
        [[F(1), F(1, 5), F(0)], [F(0), F(3, 2), F(1, 7)],
         [F(1, 3), F(0), F(4, 3)]],
    ]
    qs = [F(1), F(3, 2), F(2)]
    for c, q in zip(witnesses, qs):
        m = gram(c)
        r = cayley(q, m)
        a_inv = inv(add(scale(q, eye(len(m))), m))
        lhs = sub(eye(len(m)), mul(transpose(r), r))
        rhs = scale(4 * q, mul(mul(transpose(a_inv), m), a_inv))
        assert lhs == rhs

        # Exact hard-wall and soft-stub identities used for the scaled-DtN
        # sufficient criterion.
        w = F(11)
        m_d = scale(w, m)
        r_d = cayley(q, m_d)
        rhs_d = scale(2 * q, inv(add(scale(q, eye(len(m))), m_d)))
        assert add(r_d, eye(len(m))) == rhs_d

        m_n = scale(q * q / w, m)
        r_n = cayley(q, m_n)
        rhs_n = scale(-2, mul(m_n, inv(add(scale(q, eye(len(m))), m_n))))
        assert sub(r_n, eye(len(m))) == rhs_n
    return len(witnesses)


def j_low_exact(a, q):
    """Integral_0^q x^2(1+x)^a dx, exact for integer a,q."""
    return sum((F(comb(a, k), k + 3) * q ** (k + 3)
                for k in range(a + 1)), F(0))


def j_curvature_exact(a, q, c1=F(1), c2=F(1)):
    """Exact integral of the elementary q->0 curvature majorant."""
    # c2*(x/4+x^2/2)+2*c1^2*(1/8+x/4), times (1+x)^a.
    coeff = {
        0: c1 * c1 / 4,
        1: c2 / 4 + c1 * c1 / 2,
        2: c2 / 2,
    }
    out = F(0)
    for k in range(a + 1):
        b = F(comb(a, k))
        for power, value in coeff.items():
            out += b * value * q ** (k + power + 1) / (k + power + 1)
    return out


def i3(lam, q):
    """Exact closed form (in floating arithmetic) for int_q^inf x^3 e^-lam*x."""
    return exp(-lam * q) * (
        q ** 3 / lam + 3 * q ** 2 / lam ** 2
        + 6 * q / lam ** 3 + 6 / lam ** 4
    )


def simpson(f, a, b, panels):
    if panels % 2:
        panels += 1
    h = (b - a) / panels
    total = f(a) + f(b)
    for i in range(1, panels):
        total += (4 if i % 2 else 2) * f(a + i * h)
    return total * h / 3


def det2(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def mm2(a, b):
    return [[a[0][0] * b[0][0] + a[0][1] * b[1][0],
             a[0][0] * b[0][1] + a[0][1] * b[1][1]],
            [a[1][0] * b[0][0] + a[1][1] * b[1][0],
             a[1][0] * b[0][1] + a[1][1] * b[1][1]]]


def tr2(a):
    return [[a[0][0], a[1][0]], [a[0][1], a[1][1]]]


def scattering_log(w, q, theta, limiting=False):
    # Exact massless Neumann/Dirichlet stub reflections:
    # r_N=+exp(-pi*q/W), r_D=-exp(-pi*q/W), with limits +/-1.
    ew = 1.0 if limiting else exp(-pi * q / w)
    rw = [[ew, 0.0], [0.0, -ew]]
    u = [[cos(theta), -sin(theta)], [sin(theta), cos(theta)]]
    rl = [[0.6, 0.0], [0.0, -0.4]]
    p = mm2(mm2(mm2(u, rl), tr2(u)), [[exp(-2 * q), 0.0], [0.0, exp(-2 * q)]])
    x = mm2(rw, p)
    k = [[1.0 - x[0][0], -x[0][1]], [-x[1][0], 1.0 - x[1][1]]]
    d = det2(k)
    assert d > 0.0
    return log(d)


def potential_difference(w, theta):
    def f(q):
        fw = scattering_log(w, q, theta) - scattering_log(w, q, 0.0)
        fi = scattering_log(w, q, theta, True) - scattering_log(w, q, 0.0, True)
        return q ** 3 * (fw - fi)
    return simpson(f, 0.0, 24.0, 4000)


def theorem_bound(w, d=2, c=pi, a=1, alpha=1):
    q = alpha * log(w) / 2
    j = float(j_low_exact(a, F.from_float(q)))
    low = d * c * j / w ** alpha
    den = 1.0 - exp(-2 * q)
    tail = 4 * d * i3(2.0, q) / den
    return q, low + tail


def main():
    exact_trials = exact_cayley_checks()

    # Exact polynomial antiderivative checks at rational endpoints.
    assert j_low_exact(0, F(3, 2)) == F(9, 8)
    assert j_low_exact(1, F(1)) == F(7, 12)
    assert j_curvature_exact(0, F(1)) == F(19, 24)

    # The exponential-tail antiderivative is checked against high-resolution
    # quadrature.  This is a regression test, not an interval proof.
    q0 = 2.75
    numeric_tail = simpson(lambda x: x ** 3 * exp(-2 * x), q0, 30.0, 4000)
    tail_error = abs(numeric_tail - i3(2.0, q0))
    assert tail_error < 2.0e-11

    rows = []
    previous_actual = None
    previous_bound = None
    for w in (100.0, 1000.0, 10000.0):
        actual = max(abs(potential_difference(w, k * pi / 24)) for k in range(25))
        split, bound = theorem_bound(w)
        assert actual <= bound
        if previous_actual is not None:
            assert actual < previous_actual
            assert bound < previous_bound
        previous_actual, previous_bound = actual, bound
        rows.append((w, split, actual, bound))

    assert all(isfinite(x) for row in rows for x in row)
    print("GATE761B UNIFORM HIGH-SCALE RESPONSE DECOUPLING CERTIFICATE: PASS")
    print(f"exact rational Cayley/Gram trials: {exact_trials}")
    print(f"tail antiderivative regression error: {tail_error:.3e}")
    print("illustrative two-channel stub (integral lacks the common 1/(8*pi^2) factor):")
    for w, split, actual, bound in rows:
        print(f"  W={w:7.0f}  Q_W={split:.6f}  sup-grid actual={actual:.6e}  theorem-bound={bound:.6e}")
    print("scope: theorem algebra/majorants only; the synthetic Card has no serialized W-family")


if __name__ == "__main__":
    main()
