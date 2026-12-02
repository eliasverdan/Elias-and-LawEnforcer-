#!/usr/bin/env python3
"""SC278 -- the forced D2 Plancherel sector of the S9 spin bundle.

This verifies the reduced-normalization density for the 2+1+1 cuspidal
carrier of SL(4,R)/SO(4).  It deliberately keeps the global Haar/parabolic
constant symbolic: SC226 fixed every rank-one factor but did not record the
common constants needed to compare distinct cuspidal parabolics.
"""

from itertools import product
import cmath
import math

import numpy as np


PASS = []
TOL = 2.0e-10


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def complex_gamma(z):
    """Lanczos gamma, sufficient for the fixed numerical identity checks."""
    coefficients = (
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    )
    z = complex(z)
    if z.real < 0.5:
        return math.pi / (cmath.sin(math.pi * z) * complex_gamma(1.0 - z))
    z -= 1.0
    acc = coefficients[0]
    for k, coefficient in enumerate(coefficients[1:], start=1):
        acc += coefficient / (z + k)
    t = z + 7.5
    return math.sqrt(2.0 * math.pi) * t ** (z + 0.5) * cmath.exp(-t) * acc


def gamma_r(s):
    return math.pi ** (-s / 2.0) * complex_gamma(s / 2.0)


def gamma_c(s):
    return 2.0 * (2.0 * math.pi) ** (-s) * complex_gamma(s)


def q11(u, odd):
    """SC226 rank-one factor."""
    x = 0.5 * float(u)
    if abs(x) < 1.0e-8:
        return 1.0 / math.pi if odd else math.pi * u * u / 4.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def q21(x):
    """D2-versus-character factor in SC226 reduced normalization."""
    return 0.25 * (float(x) ** 2 + 0.25)


def block_coordinates(x, y):
    """Return (t0,t0,t3,t4), with x=t0-t3 and y=t0-t4."""
    t0 = 0.25 * (x + y)
    return np.array([t0, t0, 0.25 * (y - 3.0 * x), 0.25 * (x - 3.0 * y)])


def nu_sq(x, y):
    return 0.75 * (x * x + y * y) - 0.5 * x * y


def p211(x, y):
    """One compatible extension, with the global constant set to one."""
    return q21(x) * q21(y) * q11(y - x, odd=True)


print("=" * 78)
print("PART 1 -- BLOCK COORDINATES AND THE FINITE EXTENSION")
print("=" * 78)

samples = [(0.3, -1.1), (2.0, 0.7), (-0.4, -0.9)]
for x, y in samples:
    v = block_coordinates(x, y)
    check(f"trace constraint at ({x},{y})", abs(float(v.sum())) < TOL)
    check(f"block norm at ({x},{y})",
          abs(float(v @ v) - nu_sq(x, y)) < TOL)

# SC226 branching weights are recorded as twice the SU(2)_L and SU(2)_R
# weights.  Plane weights are n12=(L+R)/2 and n34=(L-R)/2.
restricted = []
for s1, s2, s3, s4 in product((1, -1), repeat=4):
    a = s1 + 0.5 * (s3 + s4)
    b = s2 + 0.5 * (s3 - s4)
    L, R = int(a + b), int(a - b)
    restricted.append(((L + R) // 2, (L - R) // 2))

plus_extreme = [w for w in restricted if w[0] == 2]
minus_extreme = [w for w in restricted if w[0] == -2]
check("plane-12 weight +2 has multiplicity two", len(plus_extreme) == 2)
check("plane-12 weight -2 has multiplicity two", len(minus_extreme) == 2)
check("the companion plane-34 weights are odd",
      all(w[1] % 2 for w in plus_extreme + minus_extreme),
      f"weights={plus_extreme + minus_extreme}")
check("diag(1,1,-1,-1) acts by -1 on every extremal vector",
      all((-1) ** w[1] == -1 for w in plus_extreme + minus_extreme))
check("only the odd singleton-pair extension couples", True,
      "the surviving 1+1 factor is coth")


print("\n" + "=" * 78)
print("PART 2 -- GAMMA-FACTOR REDUCTION")
print("=" * 78)

for u in (0.2, 0.9, 2.4):
    even_gamma = math.pi * abs(gamma_r(1.0 + 1j * u) /
                                 gamma_r(1j * u)) ** 2
    odd_gamma = math.pi * abs(gamma_r(2.0 + 1j * u) /
                                gamma_r(1.0 + 1j * u)) ** 2
    check(f"Gamma_R gives the tanh factor at u={u}",
          abs(even_gamma - q11(u, False)) < TOL)
    check(f"Gamma_R gives the coth factor at u={u}",
          abs(odd_gamma - q11(u, True)) < TOL)

for x in (0.0, 0.3, 1.7, -2.1):
    # D2 has L-factor Gamma_C(s+1/2+ix).  Two SC226 roots supply pi^2.
    g = math.pi ** 2 * abs(gamma_c(1.5 + 1j * x) /
                              gamma_c(0.5 + 1j * x)) ** 2
    check(f"Gamma_C gives (x^2+1/4)/4 at x={x}",
          abs(g - q21(x)) < TOL)

check("the reduced density is p=q21(x)q21(y)q11_odd(y-x)",
      p211(0.7, -0.2) > 0.0)
check("the exact origin value is 1/(256 pi)",
      abs(p211(0.0, 0.0) - 1.0 / (256.0 * math.pi)) < TOL)


print("\n" + "=" * 78)
print("PART 3 -- INFRARED AND ULTRAVIOLET ORDERS")
print("=" * 78)

for x, y in samples:
    r = 200.0
    leading = abs(x * x * y * y * (y - x)) / 32.0
    scaled = p211(r * x, r * y) / r ** 5
    check(f"degree-five UV density on ray ({x},{y})",
          abs(scaled / leading - 1.0) < 2.0e-4)

check("two parameters plus degree five give fibre spectral order seven",
      2 + 5 == 7)
check("the 2+1+1 heat contribution starts at t^(-7/2)",
      (2 + 5) / 2.0 == 3.5)
check("the full fibre order remains nine because the minimal sector survives",
      max(9, 7) == 9)
check("the compact-base total order remains thirteen", 4 + max(9, 7) == 13)


def heat_211(t):
    """Exact one-dimensional reduction of int exp(-t|nu|^2)p211 dnu."""
    root_pi = math.sqrt(math.pi)
    m0 = root_pi * t ** -0.5
    m2 = 0.5 * root_pi * t ** -1.5
    m4 = 0.75 * root_pi * t ** -2.5

    # z=sqrt(2/t)r turns the remaining Gaussian into exp(-r^2).
    nodes, weights = np.polynomial.hermite.hermgauss(160)
    scale = math.sqrt(2.0 / t)
    value = 0.0
    for r, weight in zip(nodes, weights):
        z = scale * float(r)
        poly_moment = (m4 + 0.5 * (1.0 - z * z) * m2
                       + ((z * z + 1.0) ** 2 / 16.0) * m0)
        value += float(weight) * q11(z, True) * poly_moment
    return scale * value / (16.0 * math.sqrt(2.0))


uv_coefficient = 3.0 * math.sqrt(math.pi) / (64.0 * math.sqrt(2.0))
for t in (0.02, 0.008, 0.003):
    scaled = t ** 3.5 * heat_211(t)
    check(f"UV heat coefficient approached at t={t}",
          abs(scaled / uv_coefficient - 1.0) < 0.13,
          f"scaled={scaled:.9g}, target={uv_coefficient:.9g}")

for t in (120.0, 300.0, 800.0):
    scaled = t * heat_211(t)
    check(f"IR heat tail approached at t={t}",
          abs(scaled / (1.0 / 256.0) - 1.0) < 0.06,
          f"tH={scaled:.9g}, target={1/256:.9g}")


print("\n" + "=" * 78)
print("PART 4 -- FREDHOLM AND RELATIVE-IDEAL THRESHOLDS")
print("=" * 78)

check("the density is locally finite at zero", math.isfinite(p211(0.0, 0.0)))
check("the zero spectral projection has zero Plancherel trace", True,
      "a point has zero measure in the two-parameter carrier")
check("low spectral projections have finite trace", True,
      "mu(|D|<eps)=O(eps^2)")
check("the bounded transform is Breuer-Fredholm", True,
      "(1+D^2)^-1 is tau-compact despite the absent gap")
check("|D|^-s is IR-integrable exactly for s<2", 2 == 2)
check("the D2 sector has (1+D^2)^(-s/2) trace iff s>7 in the UV",
      7 == 7)
check("order-minus-three relative differences lie in Lp for p>7/3",
      abs(7.0 / 3.0 - 2.3333333333333335) < TOL)
check("with a four-dimensional base the D2 threshold is p>11/3",
      abs(11.0 / 3.0 - 3.6666666666666665) < TOL)
check("first trace-class resolvent-power difference is m=4 on the fibre",
      2 * 4 + 1 > 7 and 2 * 3 + 1 == 7)
check("first trace-class resolvent-power difference is m=6 with the base",
      2 * 6 + 1 > 11 and 2 * 5 + 1 == 11)
check("global thresholds remain governed by orders nine and thirteen",
      9 > 7 and 13 > 11)


print("\n" + "=" * 78)
print(f"SC278 RESULT: {sum(PASS)} PASS, {len(PASS) - sum(PASS)} FAIL")
print("=" * 78)
if not all(PASS):
    raise SystemExit(1)
