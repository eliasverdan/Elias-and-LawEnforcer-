"""Referee check R1 (CB): an independent test of Martin's I(x,y,z) as transcribed and as coded in twoloop_funcs.py.

Idea. The bare sunset S(x,y,z) = (16 pi^2)^2 int d^dk d^dq / (2pi)^2d 1/[(k^2+x)(q^2+y)((k+q)^2+z)] has poles that are
sums of single-mass functions. So every mixed derivative of I in two or three different masses is fixed by a UV-finite
4-d integral, whatever the MS-bar convention:
  d^3 I / dx dy dz      = - sig * F3(x,y,z),  F3 = int_simplex u1 u2 u3 / [U^2 (u.m)^2],
  d^2 I(0,y,z) / dy dz  = + sig * F2(y,z),    F2 = int_simplex u2 u3 / [U^2 (u2 y + u3 z)],
with U = u1 u2 + u2 u3 + u3 u1 and sig = +1 or -1 (the sign convention of I). Both use the same sig. Together with the
one-zero-mass limit this fixes I up to nothing (a function with vanishing mixed third derivative and the right
one-zero limits is zero), so it tests xi of (2.20) at generic masses, which the CB tests (mpmath re-implementation of
the same formula; the Wess-Zumino identity, which is algebraic in I) do not.

The derivatives use an mpmath (40 digits) re-implementation of (2.19)-(2.21) and (2.26) written here from
MARTIN_FORMULAS.txt, and also the production library TF.I (double precision, larger step) as a cross-check.
The integrals use scipy dblquad on the unit square (u1 = a, u2 = (1-a) b, u3 = (1-a)(1-b), Jacobian 1-a).

EXPECTED OUTCOME (written before the first run): the ratios D3/F3 and D2/F2 are -sig and +sig with one common sig, to
1e-6 or better, at every test point, above and below threshold.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import mpmath as mp
import numpy as np
from scipy.integrate import dblquad

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import twoloop_funcs as TF   # noqa: E402

mp.mp.dps = 40


def I_gen(x, y, z):
    """(2.19)-(2.21) at Q^2 = 1, x <= y <= z after sorting, all > 0."""
    x, y, z = sorted([mp.mpf(x), mp.mpf(y), mp.mpf(z)])
    Lx, Ly, Lz = mp.log(x), mp.log(y), mp.log(z)
    R = mp.sqrt(mp.mpc(x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z))
    A = (z + x - y - R) / (2 * z)
    B = (z + y - x - R) / (2 * z)
    xi = R * (2 * mp.log(A) * mp.log(B) - mp.log(x / z) * mp.log(y / z) - 2 * mp.polylog(2, A) - 2 * mp.polylog(2, B)
              + mp.pi ** 2 / 3)
    val = (mp.mpf(1) / 2 * (x - y - z) * Ly * Lz + mp.mpf(1) / 2 * (y - x - z) * Lx * Lz
           + mp.mpf(1) / 2 * (z - x - y) * Lx * Ly + 2 * (x * Lx + y * Ly + z * Lz) - mp.mpf(5) / 2 * (x + y + z)
           - xi / 2)
    return mp.re(val)


def I_0xy(x, y):
    """(2.26), I(0,x,y), x > y > 0, Q^2 = 1 (symmetric in x, y)."""
    x, y = mp.mpf(x), mp.mpf(y)
    if x < y:
        x, y = y, x
    Lx, Ly = mp.log(x), mp.log(y)
    return ((x - y) * (mp.polylog(2, y / x) - mp.log(x / y) * mp.log(x - y) + Lx * Lx / 2 - mp.pi ** 2 / 6)
            - mp.mpf(5) / 2 * (x + y) + 2 * x * Lx + 2 * y * Ly - x * Lx * Ly)


def D3_mp(x, y, z, h=mp.mpf('1e-7')):
    tot = mp.mpf(0)
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                tot += sx * sy * sz * I_gen(x + sx * h, y + sy * h, z + sz * h)
    return tot / (8 * h ** 3)


def D3_lib(x, y, z, h=2e-3):
    tot = 0.0
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                tot += sx * sy * sz * float(TF.I(x + sx * h, y + sy * h, z + sz * h, 1.0))
    return tot / (8 * h ** 3)


def D2_mp(y, z, h=mp.mpf('1e-7')):
    tot = mp.mpf(0)
    for sy in (1, -1):
        for sz in (1, -1):
            tot += sy * sz * I_0xy(y + sy * h, z + sz * h)
    return tot / (4 * h * h)


def D2_lib(y, z, h=1e-4):
    tot = 0.0
    for sy in (1, -1):
        for sz in (1, -1):
            tot += sy * sz * float(TF.I(0.0, y + sy * h, z + sz * h, 1.0))
    return tot / (4 * h * h)


def F3(x, y, z):
    def f(b, a):
        u1 = a; u2 = (1 - a) * b; u3 = (1 - a) * (1 - b)
        U = u1 * u2 + u2 * u3 + u3 * u1
        m = u1 * x + u2 * y + u3 * z
        return (1 - a) * u1 * u2 * u3 / (U * U * m * m)
    v, err = dblquad(f, 0.0, 1.0, 0.0, 1.0, epsabs=1e-14, epsrel=1e-12)
    return v, err


def F2(y, z):
    def f(b, a):
        u1 = a; u2 = (1 - a) * b; u3 = (1 - a) * (1 - b)
        U = u1 * u2 + u2 * u3 + u3 * u1
        m = u2 * y + u3 * z
        return (1 - a) * u2 * u3 / (U * U * m)
    v, err = dblquad(f, 0.0, 1.0, 0.0, 1.0, epsabs=1e-14, epsrel=1e-12)
    return v, err


print('R1: mixed derivatives of I against finite 4-d integrals (Q^2 = 1)')
print(' check of the mpmath re-implementation against the library at a few points:')
for p in [(1.0, 1.0, 1.0), (0.3, 0.7, 1.9), (0.1, 0.2, 3.0)]:
    print(f'   I{p}: mp {float(I_gen(*p)):+.15f}  lib {float(TF.I(*p, 1.0)):+.15f}')
print(' three masses (sig from d3 I = -sig F3):')
P3 = [(1.0, 1.0, 1.0), (0.3, 0.7, 1.9), (0.05, 2.0, 2.5), (0.1, 0.2, 3.0), (1.0, 1.0, 5.0), (0.6, 0.6, 0.6),
      (2.0, 0.4, 0.9)]
sigs = []
for p in P3:
    x, y, z = p
    R2 = x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z
    d3 = float(D3_mp(*p)); d3l = D3_lib(*p); f3, e3 = F3(*p)
    sig = -d3 / f3
    sigs.append(sig)
    print(f'   {p}  R^2 {R2:+.3f} ({"above" if R2 >= 0 else "below"} threshold): d3I (mp) {d3:+.12e}  d3I (lib, h 2e-3)'
          f' {d3l:+.6e}  F3 {f3:.12e} (+-{e3:.1e})  -d3I/F3 = {sig:+.10f}')
print(' one zero mass (sig from d2 I(0,y,z) = +sig F2):')
for p in [(1.0, 1.0 + 1e-3), (0.3, 2.0), (1.0, 4.0), (0.05, 0.9)]:
    y, z = p
    d2 = float(D2_mp(*p)); d2l = D2_lib(*p); f2, e2 = F2(*p)
    sig = d2 / f2
    sigs.append(sig)
    print(f'   (0, {y}, {z}): d2I (mp, (2.26)) {d2:+.12e}  d2I (lib) {d2l:+.6e}  F2 {f2:.12e} (+-{e2:.1e})  d2I/F2 = {sig:+.10f}')
dev = max(abs(abs(s_) - 1) for s_ in sigs)
same = all(np.sign(s_) == np.sign(sigs[0]) for s_ in sigs)
print(f'max | |sig| - 1 | = {dev:.2e}; one common sign: {same} (sig = {np.sign(sigs[0]):+.0f})')
print('VERDICT R1: ' + ('PASS' if (dev < 1e-6 and same) else 'FAIL'))
