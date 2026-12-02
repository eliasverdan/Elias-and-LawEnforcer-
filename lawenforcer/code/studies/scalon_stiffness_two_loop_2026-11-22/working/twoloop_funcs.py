"""Two-loop effective-potential loop functions, MS-bar, Landau gauge: S.P. Martin, Phys. Rev. D 65, 116003 (2002),
hep-ph/0111209, eqs. (2.17)-(2.28) and (4.12)-(4.29), as transcribed in MARTIN_FORMULAS.txt (main session, CB).
Vectorised numpy; arguments are masses-squared >= 0 (arrays, broadcast) and the scale Q2.
Zero arguments use the paper's special-case and massless-limit formulas. "Zero" means below TOL times the largest
argument (or below 1e-300).
"""
import numpy as np
from scipy.special import spence

TOL = 1e-11
# rev. 22 Nov (after test_twoloop_limits run 2): the f functions with 1/z, 1/(4xy), 1/(4xyz) prefactors switch to the
# massless-limit formulas below TOLF times the largest argument (error there ~ r |ln r| < 2e-7); with two small vector
# masses (both below TS2 times the largest argument) they use the first-order additive form
# f(x, y, Z) = f(x, 0, Z) + f(0, y, Z) - f(0, 0, Z) (error O(r^2 ln^2 r)).
TOLF = 1e-8
TS2 = 3e-5
PI2 = np.pi ** 2


def _arr(*a):
    b = np.broadcast_arrays(*[np.asarray(x, dtype=float) for x in a])
    return [np.array(x, dtype=float) for x in b]


def Li2(w):
    """dilogarithm, Li2(w) = spence(1 - w) (scipy's convention); the power series for |w| < 1e-2, where forming 1 - w
    would lose w's low digits (rev. 22 Nov, after test_twoloop_funcs (f))."""
    w = np.asarray(w)
    out = np.array(spence(1.0 - w))
    small = np.abs(w) < 1e-2
    if np.any(small):
        ws = w[small]
        acc = np.zeros_like(ws); p = np.ones_like(ws)
        for k in range(1, 13):
            p = p * ws
            acc = acc + p / (k * k)
        out[small] = acc
    return out


def lnbar(x, Q2=1.0):
    return np.log(x / Q2)


def J(x, Q2=1.0):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = x[m] * (np.log(x[m] / Q2) - 1.0)
    return out


def Jxy(x, y, Q2=1.0):
    return J(x, Q2) * J(y, Q2)


def _I00x(x, Q2):
    L = np.log(x / Q2)
    return -0.5 * x * L * L + 2 * x * L - 2.5 * x - PI2 / 6 * x


def _I0xx(x, Q2):
    L = np.log(x / Q2)
    return -x * L * L + 4 * x * L - 5 * x


def _I0xy(x, y, Q2):
    """(2.26), x > y > 0."""
    Lx = np.log(x / Q2); Ly = np.log(y / Q2); Lxy = np.log((x - y) / Q2)
    return ((x - y) * (Li2(y / x).real - np.log(x / y) * Lxy + 0.5 * Lx * Lx - PI2 / 6) - 2.5 * (x + y)
            + 2 * x * Lx + 2 * y * Ly - x * Lx * Ly)


def _xi(x, y, z, R):
    # A = (z + x - y - R)/(2z) and B = (z + y - x - R)/(2z), in the cancellation-free forms A = 2x/(z + x - y + R),
    # B = 2y/(z + y - x + R) (A A' = x/z, B B' = y/z for the conjugate roots; rev. 22 Nov, after test (f))
    A = 2 * x / (z + x - y + R); B = 2 * y / (z + y - x + R)
    return R * (2 * np.log(A) * np.log(B) - np.log(x / z) * np.log(y / z) - 2 * Li2(A) - 2 * Li2(B) + PI2 / 3)


def _Igen(x, y, z, Q2):
    """(2.19)-(2.21) for 0 < x <= y <= z. Above threshold (R^2 >= 0) in real arithmetic (A, B in (0, 1]); below it in
    complex arithmetic (rev. 22 Nov: the real branch is the same formula, split out for speed)."""
    Lx = np.log(x / Q2); Ly = np.log(y / Q2); Lz = np.log(z / Q2)
    R2 = x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z
    xi = np.empty_like(x)
    re = R2 >= 0
    if re.any():
        xi[re] = _xi(x[re], y[re], z[re], np.sqrt(R2[re]))
    if (~re).any():
        cm = ~re
        xi[cm] = _xi(x[cm], y[cm], z[cm], np.sqrt(R2[cm].astype(complex))).real
    return (0.5 * (x - y - z) * Ly * Lz + 0.5 * (y - x - z) * Lx * Lz + 0.5 * (z - x - y) * Lx * Ly
            + 2 * (x * Lx + y * Ly + z * Lz) - 2.5 * (x + y + z) - 0.5 * xi)


def I(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    s = np.sort(np.stack([x, y, z]), axis=0)
    a, b, c = s[0], s[1], s[2]
    out = np.zeros_like(a)
    thr = TOL * c
    all0 = c <= 1e-300
    two0 = (~all0) & (b <= thr)
    one0 = (~all0) & (~two0) & (a <= thr)
    gen = (~all0) & (~two0) & (~one0)
    if two0.any():
        out[two0] = _I00x(c[two0], Q2)
    if one0.any():
        eq = one0 & (np.abs(c - b) <= TOL * c)
        ne = one0 & ~eq
        if eq.any():
            out[eq] = _I0xx(c[eq], Q2)
        if ne.any():
            out[ne] = _I0xy(c[ne], b[ne], Q2)
    if gen.any():
        out[gen] = _Igen(a[gen], b[gen], c[gen], Q2)
    return out


def I0xy(x, y, Q2=1.0):
    return I(np.zeros_like(np.asarray(x, dtype=float)), x, y, Q2)


# ------------------------------------------------------------------------------------------------ f functions
def f_SSS(x, y, z, Q2=1.0):
    return -I(x, y, z, Q2)


def f_SS(x, y, Q2=1.0):
    return J(x, Q2) * J(y, Q2)


def f_FFS(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    return Jxy(x, y, Q2) - Jxy(x, z, Q2) - Jxy(y, z, Q2) + (x + y - z) * I(x, y, z, Q2)


def f_FFbarS(x, y, z, Q2=1.0):
    return 2 * I(x, y, z, Q2)


def f_SSV(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    out = np.zeros_like(x)
    scale = np.maximum(np.maximum(x, y), z)
    z0 = z <= TOLF * np.maximum(scale, 1e-300)
    g = ~z0
    if g.any():
        X, Y, Z = x[g], y[g], z[g]
        out[g] = ((1 / Z) * ((-X * X - Y * Y - Z * Z + 2 * X * Y + 2 * X * Z + 2 * Y * Z) * I(X, Y, Z, Q2)
                             + (X - Y) ** 2 * I0xy(X, Y, Q2) + (Y - X - Z) * Jxy(X, Z, Q2) + (X - Y - Z) * Jxy(Y, Z, Q2)
                             + Z * Jxy(X, Y, Q2))
                  + 2 * (X + Y - Z / 3) * J(Z, Q2))
    if z0.any():
        X, Y = x[z0], y[z0]
        out[z0] = ((X + Y) ** 2 + 3 * (X + Y) * I(X, Y, np.zeros_like(X), Q2) + 3 * Jxy(X, Y, Q2)
                   - 2 * X * J(X, Q2) - 2 * Y * J(Y, Q2))
    return out


def f_VS(x, y, Q2=1.0):
    x, y = _arr(x, y)
    return 3 * Jxy(x, y, Q2) + 2 * x * J(y, Q2)


def _fVVS_gen(x, y, z, Q2):
    return ((1 / (4 * x * y)) * ((-x * x - y * y - z * z - 10 * x * y + 2 * x * z + 2 * y * z) * I(x, y, z, Q2)
                                 + (x - z) ** 2 * I0xy(x, z, Q2) + (y - z) ** 2 * I0xy(y, z, Q2)
                                 - z * z * I(np.zeros_like(z), np.zeros_like(z), z, Q2)
                                 + (z - x - y) * Jxy(x, y, Q2) + y * Jxy(x, z, Q2) + x * Jxy(y, z, Q2))
            + 0.5 * J(x, Q2) + 0.5 * J(y, Q2) + 2 * J(z, Q2) - x - y - z)


def _fVVS_x0z(x, z, Q2):
    """(4.25): f_VVS(x, 0, z), x > 0."""
    I00z = I(np.zeros_like(z), np.zeros_like(z), z, Q2)
    return (-0.75 * x - 0.5 * z - (3 * z / (4 * x)) * I00z + (3 * z / (4 * x) - 2.25) * I0xy(x, z, Q2)
            + (3 / (4 * x)) * Jxy(x, z, Q2) + 2 * J(z, Q2))


def _fVVS_00z(Z, Q2):
    """(4.26): f_VVS(0, 0, z)."""
    return -3 * I(np.zeros_like(Z), np.zeros_like(Z), Z, Q2) + 3.5 * J(Z, Q2) - 1.25 * Z


def f_VVS(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    out = np.zeros_like(x)
    scale = np.maximum(np.maximum(np.maximum(x, y), z), 1e-300)
    xz = x <= TOLF * scale; yz = y <= TOLF * scale
    both = xz & yz; onlyx = xz & ~yz; onlyy = yz & ~xz; gen = ~xz & ~yz
    add = gen & (np.maximum(x, y) <= TS2 * scale)
    gen = gen & ~add
    if gen.any():
        out[gen] = _fVVS_gen(x[gen], y[gen], z[gen], Q2)
    if add.any():
        Z = z[add]
        out[add] = _fVVS_x0z(x[add], Z, Q2) + _fVVS_x0z(y[add], Z, Q2) - _fVVS_00z(Z, Q2)
    if onlyy.any():
        out[onlyy] = _fVVS_x0z(x[onlyy], z[onlyy], Q2)
    if onlyx.any():
        out[onlyx] = _fVVS_x0z(y[onlyx], z[onlyx], Q2)
    if both.any():
        out[both] = _fVVS_00z(z[both], Q2)
    return out


def f_FFV(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    out = np.zeros_like(x)
    scale = np.maximum(np.maximum(np.maximum(x, y), z), 1e-300)
    g = z > TOLF * scale
    if g.any():
        X, Y, Z = x[g], y[g], z[g]
        out[g] = ((1 / Z) * ((X * X + Y * Y - 2 * Z * Z - 2 * X * Y + X * Z + Y * Z) * I(X, Y, Z, Q2)
                             - (X - Y) ** 2 * I0xy(X, Y, Q2) + (X - Y - 2 * Z) * Jxy(X, Z, Q2)
                             + (Y - X - 2 * Z) * Jxy(Y, Z, Q2) + 2 * Z * Jxy(X, Y, Q2))
                  + 2 * (-X - Y + Z / 3) * J(Z, Q2) - 2 * X * J(X, Q2) - 2 * Y * J(Y, Q2) + (X + Y) ** 2 - Z * Z)
    return out


def f_FFbarV(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    return 6 * I(x, y, z, Q2) + 2 * (x + y + z) - 4 * J(x, Q2) - 4 * J(y, Q2)


def _Fg(x, y, z, Q2):
    I00x = I(np.zeros_like(x), np.zeros_like(x), x, Q2)
    return ((1 / (4 * x * y * z)) * ((-x ** 4 - 8 * x ** 3 * y - 8 * x ** 3 * z + 32 * x * x * y * z + 18 * y * y * z * z) * I(x, y, z, Q2)
                                     + (y - z) ** 2 * (y * y + 10 * y * z + z * z) * I0xy(y, z, Q2)
                                     + x * x * (2 * y * z - x * x) * I00x
                                     + (x * x - 9 * y * y - 9 * z * z + 9 * x * y + 9 * x * z + 14 * y * z) * x * Jxy(y, z, Q2)
                                     + 4 * x ** 3 * y * z + 48 * x * y * y * z * z
                                     + (22 * y + 22 * z - 16 * x / 3) * x * y * z * J(x, Q2)))


def _fg_one(X, Y, Q2):
    """(4.28): f_gauge(x, y, 0)."""
    return ((1 / (4 * X * Y)) * ((43 * X * X * Y + 43 * X * Y * Y - 7 * X ** 3 - 7 * Y ** 3) * I0xy(X, Y, Q2)
                                 + (2 * Y + 7 * X) * X * X * I(np.zeros_like(X), np.zeros_like(X), X, Q2)
                                 + (2 * X + 7 * Y) * Y * Y * I(np.zeros_like(Y), np.zeros_like(Y), Y, Q2)
                                 + (34 * X * Y - 7 * X * X - 7 * Y * Y) * Jxy(X, Y, Q2))
            + 4 * X * X + 4 * Y * Y + 17.5 * X * Y - (19 / 3) * (X * J(X, Q2) + Y * J(Y, Q2))
            + 5 * (Y * J(X, Q2) + X * J(Y, Q2)))


def _fg_two(X, Q2):
    """(4.29): f_gauge(x, 0, 0)."""
    return 13 * X * I(np.zeros_like(X), np.zeros_like(X), X, Q2) - (59 / 6) * X * J(X, Q2) + 5.75 * X * X


def f_gauge(x, y, z, Q2=1.0):
    x, y, z = _arr(x, y, z)
    s = np.sort(np.stack([x, y, z]), axis=0)[::-1]           # descending: zeros last
    a, b, c = s[0], s[1], s[2]
    out = np.zeros_like(a)
    scale = np.maximum(a, 1e-300)
    c0 = c <= TOLF * scale; b0 = b <= TOLF * scale
    allz = a <= 1e-300
    gen = ~c0
    add = gen & (b <= TS2 * scale)
    gen = gen & ~add
    one = c0 & ~b0
    two = b0 & ~allz
    if gen.any():
        A, B, Cc = a[gen], b[gen], c[gen]
        out[gen] = _Fg(A, B, Cc, Q2) + _Fg(B, A, Cc, Q2) + _Fg(Cc, B, A, Q2)
    if add.any():
        X = a[add]
        out[add] = _fg_one(X, b[add], Q2) + _fg_one(X, c[add], Q2) - _fg_two(X, Q2)
    if one.any():
        out[one] = _fg_one(a[one], b[one], Q2)
    if two.any():
        out[two] = _fg_two(a[two], Q2)
    return out
