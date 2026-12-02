"""Backgrounds, vector fields and test tensors for the referee CB scripts. All rational."""
import sympy as sp

R = sp.Rational


def coords(n):
    return sp.symbols('x0:%d' % n)


def eta(n):
    return sp.diag(-1, *([1] * (n - 1)))


def bg_conformal(n=4):
    """Conformally flat, not Einstein: g = Omega * eta, Omega a polynomial."""
    X = coords(n)
    Om = 1 + X[0] ** 2 / 3 + X[1] * X[2] / 5 + X[n - 1] ** 2 / 7 + X[0] * X[1] / 11
    return X, Om * eta(n), {X[i]: R(i + 1, 5 + i) for i in range(n)}


def bg_generic(n=4):
    """Generic non-diagonal polynomial metric near eta: not Einstein, Weyl nonzero."""
    X = coords(n)
    g = sp.Matrix(eta(n))
    k = 0
    for a in range(n):
        for b in range(a, n):
            k += 1
            pert = R(1, 7 + k) * X[(a + b) % n] + R(1, 11 + 2 * k) * X[(a + 1) % n] * X[(b + 2) % n] \
                + R(1, 13 + k) * X[(k) % n] ** 2 + R(1, 30 + k) * X[(k + 1) % n] ** 3
            g[a, b] += pert
            if a != b:
                g[b, a] += pert
    return X, g, {X[i]: R(i + 1, 9 + 2 * i) for i in range(n)}


def bg_sds(m, Lam):
    """Schwarzschild-de Sitter in (t, r, x = cos theta, phi): rational. Ric = Lam g. m, Lam rational."""
    X = coords(4)
    t, r, x, ph = X
    f = 1 - 2 * m / r - Lam * r ** 2 / 3
    g = sp.diag(-f, 1 / f, r ** 2 / (1 - x ** 2), r ** 2 * (1 - x ** 2))
    return X, g, {t: R(1, 3), r: R(7, 2), x: R(2, 5), ph: R(3, 7)}


def bg_ds(n=4, sign=1):
    """de Sitter (sign=+1): g = eta / t^2, Ric = (n-1) g.  Anti-de Sitter (sign=-1): g = eta / z^2
    with z the last coordinate, Ric = -(n-1) g."""
    X = coords(n)
    c = X[0] if sign == 1 else X[n - 1]
    return X, eta(n) / c ** 2, {X[i]: R(i + 2, 3 + i) for i in range(n)}


def xi_generic(X, seed=0):
    """Polynomial vector field of degree three with generic rational coefficients (upper index)."""
    n = len(X)
    out = []
    k = seed
    for a in range(n):
        e = R(a + 1, 3 + seed)
        for b in range(n):
            k += 1
            e += R((-1) ** k * (k % 5 + 1), 4 + (k % 7)) * X[b]
            for c in range(b, n):
                k += 1
                e += R((-1) ** (k // 2) * (k % 3 + 1), 6 + (k % 5)) * X[b] * X[c]
        e += R(1, 9 + a) * X[a] * X[(a + 1) % n] * X[(a + 2) % n] + R(1, 12 + a + seed) * X[(a + 1) % n] ** 3
        out.append(e)
    return sp.Matrix(n, 1, out)


def h_generic(X, seed=0):
    """Polynomial symmetric tensor of degree two with generic rational coefficients (lower indices)."""
    n = len(X)
    h = sp.zeros(n, n)
    k = seed
    for a in range(n):
        for b in range(a, n):
            k += 1
            e = R(k % 4 + 1, 5 + (k % 3))
            for c in range(n):
                k += 1
                e += R((-1) ** k * (k % 5 + 1), 7 + (k % 4)) * X[c]
                e += R((-1) ** (k // 3) * (k % 4 + 1), 9 + (k % 5)) * X[c] * X[(c + a + 1) % n]
            h[a, b] = e
            h[b, a] = e
    return h
