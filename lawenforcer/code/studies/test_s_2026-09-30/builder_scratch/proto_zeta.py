"""Prototype: zeta data of character-resolved sphere/lens spectra by two paths (Hurwitz closed form, Mellin heat trace)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
from fractions import Fraction as Fr
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp
mp.mp.dps = 40


# ---------------------------------------------------------------- multiplicities
def s3_scalar_mult(l, c):
    return (l + 1) * sum(1 for twom in range(-l, l + 1, 2) if twom % 3 == c)


def s3_coexact_mult(k, c):
    tot = 0
    for jL2, jR2 in ((k + 1, k - 1), (k - 1, k + 1)):
        tot += (jL2 + 1) * sum(1 for twom in range(-jR2, jR2 + 1, 2) if twom % 3 == c)
    return tot


def s5_mult(l, c):
    return sum((p + 1) * (l - p + 1) * (l + 2) // 2 for p in range(l + 1) if (p - (l - p)) % 3 == c)


def fit_quasipoly(dfun, nu0, deg, period=3, nfit=None):
    """exact rational a_k(rho): d(nu) = sum_k a_k(nu mod period) nu^k for nu >= nu0 (verified on a long range)."""
    coef = {}
    for rho in range(period):
        nus = [nu for nu in range(nu0, nu0 + period * (deg + 1) * 4) if nu % period == rho][:deg + 1]
        # solve Vandermonde exactly
        A = [[Fr(nu) ** k for k in range(deg + 1)] for nu in nus]
        b = [Fr(dfun(nu)) for nu in nus]
        n = deg + 1
        M = [row[:] + [bb] for row, bb in zip(A, b)]
        for i in range(n):
            piv = next(r for r in range(i, n) if M[r][i] != 0)
            M[i], M[piv] = M[piv], M[i]
            for r in range(n):
                if r != i and M[r][i] != 0:
                    f = M[r][i] / M[i][i]
                    M[r] = [x - f * y for x, y in zip(M[r], M[i])]
        coef[rho] = [M[i][n] / M[i][i] for i in range(n)]
    for nu in range(nu0, nu0 + 400):
        v = sum(coef[nu % period][k] * nu ** k for k in range(deg + 1))
        assert v == dfun(nu), (nu, v, dfun(nu))
    return coef


# ---------------------------------------------------------------- path A: Hurwitz closed form
def hz(z, rho):
    """sum_{n>=0} (3n + b)^{-z} with b = rho for rho in {1,2}, b = 3 for rho = 0 -> 3^{-z} zeta_H(z, b/3)."""
    b = rho if rho else 3
    return mp.power(3, -z) * mp.zeta(z, mp.mpf(b) / 3)


def S_of(coef, nu0, w, deriv=0):
    """S(w) = sum_{nu >= nu0} d(nu) nu^{-w} (analytically continued); deriv=1 -> dS/dw."""
    def f(ww):
        t = mp.mpf(0)
        for rho, ak in coef.items():
            for k, a in enumerate(ak):
                if a == 0:
                    continue
                t += mp.mpf(a.numerator) / a.denominator * hz(ww - k, rho)
        # subtract nu < nu0 (all residue classes start at nu = 1,2,3)
        for nu in range(1, nu0):
            d = sum(coef[nu % 3][k] * nu ** k for k in range(len(coef[0])))
            t -= mp.mpf(d.numerator) / d.denominator * mp.power(nu, -ww)
        return t
    if deriv == 0:
        return f(w)
    return mp.diff(f, w)


def zeta_closed(coef, nu0, c0):
    """zeta(0), zeta'(0) of lambda = nu^2 - c0, nu >= nu0 (c0/nu0^2 < 1)."""
    deg = len(coef[0]) - 1
    poles = set(k + 1 for k in range(deg + 1))                 # poles of S at w = k+1
    eps = mp.mpf('1e-15')
    z0 = S_of(coef, nu0, 0)
    zp = 2 * S_of(coef, nu0, 0, deriv=1)
    j = 1
    c0 = mp.mpf(c0)
    while True:
        w = 2 * j
        H = sum(mp.mpf(1) / i for i in range(1, j))
        if w in poles:
            A = (S_of(coef, nu0, w + eps) - S_of(coef, nu0, w - eps)) * eps / 2
            FP = (S_of(coef, nu0, w + eps) + S_of(coef, nu0, w - eps)) / 2
            z0 += c0 ** j * A / (2 * j)
            zp += c0 ** j * (FP / j + A * H / (2 * j))
        else:
            term = c0 ** j * S_of(coef, nu0, w) / j
            zp += term
            if abs(term) < mp.mpf('1e-30') and w > max(poles):
                break
        j += 1
        if j > 400:
            break
    return z0, zp


# ---------------------------------------------------------------- path B: Mellin / heat trace
def zeta_mellin(coef, nu0, c0, tc=mp.mpf('0.01'), P=12, MMAX=18, NU=600):
    deg = len(coef[0]) - 1
    # small-t expansion of Q(t) = sum_{nu>=nu0} d(nu) e^{-t nu^2} as dict power -> coefficient
    Q = {}
    for rho, ak in coef.items():
        b = rho if rho else 3
        for k, a in enumerate(ak):
            if a == 0:
                continue
            af = mp.mpf(a.numerator) / a.denominator
            p = -mp.mpf(k + 1) / 2
            Q[p] = Q.get(p, 0) + af * mp.gamma(mp.mpf(k + 1) / 2) / 6
            for m in range(MMAX):
                Q[mp.mpf(m)] = Q.get(mp.mpf(m), 0) + af * (-1) ** m / mp.factorial(m) * mp.power(3, k + 2 * m) * mp.zeta(-k - 2 * m, mp.mpf(b) / 3)
    for nu in range(1, nu0):
        d = sum(coef[nu % 3][k] * nu ** k for k in range(deg + 1))
        df = mp.mpf(d.numerator) / d.denominator
        for m in range(MMAX):
            Q[mp.mpf(m)] = Q.get(mp.mpf(m), 0) - df * (-nu * nu) ** m / mp.factorial(m)
    # multiply by e^{c0 t}
    K = {}
    for p, c in Q.items():
        for m in range(MMAX):
            q = p + m
            K[q] = K.get(q, 0) + c * mp.power(c0, m) / mp.factorial(m)
    keep = {p: c for p, c in K.items() if p <= P}
    z0 = keep.get(mp.mpf(0), 0)
    zp = z0 * (mp.euler + mp.log(tc))
    for p, c in keep.items():
        if p != 0:
            zp += c * mp.power(tc, p) / p
    nus = np.arange(nu0, NU)
    dd = np.array([float(sum(coef[nu % 3][k] * nu ** k for k in range(deg + 1))) for nu in nus])
    lam = nus.astype(float) ** 2 - float(c0)

    def Kt(t):
        return mp.mpf(float(np.sum(dd * np.exp(-float(t) * lam))))
    tail = mp.quad(lambda t: Kt(t) / t, [tc, 0.05, 0.2, 1, 5, 40])
    zp += tail
    return z0, zp


def zeta_direct(coef, nu0, c0, s, NU=200000):
    nus = np.arange(nu0, NU, dtype=float)
    dd = np.zeros_like(nus)
    for rho in range(3):
        m = (nus.astype(int) % 3) == rho
        for k, a in enumerate(coef[rho]):
            dd[m] += float(a) * nus[m] ** k
    return float(np.sum(dd * (nus ** 2 - c0) ** (-s)))


def zeta_closed_s(coef, nu0, c0, s):
    """zeta(s) at a convergent s via the binomial series in closed form (check)."""
    t = mp.mpf(0)
    for j in range(0, 200):
        t += mp.rf(s, j) / mp.factorial(j) * mp.power(c0, j) * S_of(coef, nu0, 2 * s + 2 * j)
    return t


if __name__ == '__main__':
    # full S^3 scalar: d(nu) = nu^2, lambda = nu^2 - 1, nu >= 2
    full = {0: [Fr(0), Fr(0), Fr(1)], 1: [Fr(0), Fr(0), Fr(1)], 2: [Fr(0), Fr(0), Fr(1)]}
    zA = zeta_closed(full, 2, 1)
    zB = zeta_mellin(full, 2, 1)
    ex = -mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi)
    print('full S3 scalar: A', mp.nstr(zA[0], 15), mp.nstr(zA[1], 18), ' B', mp.nstr(zB[0], 15), mp.nstr(zB[1], 18), ' exact', mp.nstr(ex, 18))
    res = {}
    for c in range(3):
        co = fit_quasipoly(lambda nu, c=c: s3_scalar_mult(nu - 1, c), 2 if c == 0 else 1, 2)
        nu0 = 2 if c == 0 else 1
        # for twisted characters the l=0 (nu=1) multiplicity is 0 anyway; exclude only the zero mode
        zA = zeta_closed(co, 2, 1)
        zB = zeta_mellin(co, 2, 1)
        res[('s', c)] = zA
        print('L31 scalar c=%d coef %s: A (%s, %s) B (%s, %s) diff %.1e' % (c, co, mp.nstr(zA[0], 12), mp.nstr(zA[1], 16),
              mp.nstr(zB[0], 12), mp.nstr(zB[1], 16), float(abs(zA[1] - zB[1]))))
        ds = zeta_direct(co, 2, 1, 3.0); cs = zeta_closed_s(co, 2, 1, 3)
        print('    direct zeta(3) %.12f closed %.12f' % (ds, float(cs)))
    for c in range(3):
        co = fit_quasipoly(lambda nu, c=c: s3_coexact_mult(nu - 1, c), 2, 2)
        zA = zeta_closed(co, 2, 0)
        zB = zeta_mellin(co, 2, 0)
        res[('co', c)] = zA
        print('L31 coexact c=%d coef %s: A (%s, %s) B (%s, %s) diff %.1e' % (c, co, mp.nstr(zA[0], 12), mp.nstr(zA[1], 16),
              mp.nstr(zB[0], 12), mp.nstr(zB[1], 16), float(abs(zA[1] - zB[1]))))
    # S5/Z3 scalars: lambda = l(l+4) = nu^2 - 4, nu = l+2, zero mode l=0 (nu=2) in c=0
    for c in range(3):
        co = fit_quasipoly(lambda nu, c=c: s5_mult(nu - 2, c), 3, 4)
        zA = zeta_closed(co, 3, 4)
        zB = zeta_mellin(co, 3, 4)
        res[('s5', c)] = zA
        print('S5/Z3 scalar c=%d: A (%s, %s) B (%s, %s) diff %.1e' % (c, mp.nstr(zA[0], 12), mp.nstr(zA[1], 16),
              mp.nstr(zB[0], 12), mp.nstr(zB[1], 16), float(abs(zA[1] - zB[1]))))
    # S5 full control
    fullS5 = fit_quasipoly(lambda nu: (nu - 1) * nu * nu * (nu + 1) // 12, 3, 4)
    zA = zeta_closed(fullS5, 3, 4); zB = zeta_mellin(fullS5, 3, 4)
    print('S5 full: A', mp.nstr(zA[0], 12), mp.nstr(zA[1], 16), 'B', mp.nstr(zB[0], 12), mp.nstr(zB[1], 16))
    muR = mp.e ** ((res[('s', 0)][1] - res[('s', 1)][1]) / 2)
    print('scalar-tower t_K L31 =', mp.nstr(muR / mp.sqrt(3), 12))
    muS5 = mp.e ** ((res[('s5', 0)][1] - res[('s5', 1)][1]) / 2)
    print('scalar-tower t_K S5/Z3 =', mp.nstr(muS5 / mp.sqrt(5), 12), ' mu a =', mp.nstr(muS5, 12))
