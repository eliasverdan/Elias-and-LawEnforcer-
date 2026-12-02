"""Computation CB, control V1 continued: the massless-limit formulas (4.24)-(4.29) against a high-precision mpmath
evaluation of the general formulas (4.16), (4.18), (4.19), (4.21), and the double-precision general formulas against the
same reference at small mass ratios. Also the Q-derivatives of the limit formulas against App. B at zero arguments.
Writes test_twoloop_limits_run<N>_output.txt.

EXPECTED OUTCOME (written before the first run):
 - each limit formula agrees with the 60-digit general formula at eps = 1e-20, to 1e-15 relative;
 - each limit formula's Q-derivative equals App. B's at zero arguments (f_VVS with the dimension-corrected
   +9x/2 + 9y/2 - z) to 1e-10.

RUN 1 (22 Nov; output test_twoloop_limits_run1_output.txt): the limit formulas disagreed with the reference by O(1).
 Test bug: the reference replaced the explicit I(0,x,y), I(0,0,z) of the general formulas by I(eps,x,y), I(eps,1.3eps,z),
 with eps equal to the small mass itself. I(eps,x,y) - I(0,x,y) = O(eps ln eps), and the prefactor 1/eps turns that into
 an O(ln eps) error. The Q-derivative checks passed (5 of 5).
RUN 2 changes: the reference uses exact zero-argument forms (2.26)-(2.28) for every explicit zero; 80 digits; a scan of
 the double-precision error at mass ratios 1e-2 ... 1e-10, after the cancellation-free A, B in twoloop_funcs._Igen and the
 series Li2 for small |w| (rev. 22 Nov).
EXPECTED OUTCOME FOR RUN 2 (written before it):
 - the two items above;
 - one small argument (ratio r): the double-precision general formula agrees with the reference to < 1e-12 / r;
 - two small arguments (ratios r, 1.3r or 1.4r): to < 1e-12 / r^2;
 - the limit formula used at ratio r is off by ~ r |ln r| (relative), so the switch-over ratio is near 1e-8.
RUN 2 RESULT (test_twoloop_limits_run2_output.txt): Parts A and C pass. I(x,y,z) is now accurate to ~1e-15 at every
 ratio. One small argument: f_SSV, f_VVS, f_gauge within ~3e-11 down to r = 1e-6; f_FFV(x,y,r) -> 0, so its relative
 error grows as 1/r^2 (absolute ~1e-16/r). Two small arguments: f_VVS(r,1.3r,z) 9e-6 at r = 1e-5 and f_gauge(x,r,1.4r)
 1e-6: worse than the 1e-12/r^2 expected. Library revised: limit formulas below TOLF = 1e-8; the first-order additive
 form below TS2 = 3e-5 for two small vector masses.
RUN 3 changes: the same scan with the revised library, plus f_SSV with two small arguments and the fermion functions
 with small fermion masses and a heavy boson (the only fermion terms the matching keeps).
EXPECTED OUTCOME FOR RUN 3 (written before it):
 - one small argument: < 1e-12/r for r >= 1e-8, < 2e-7 below (limit formula);
 - two small vector masses (f_VVS, f_gauge): < 3e-6 at every r (additive form below 3e-5, error ~ r^2 ln^2 r);
 - f_SSV(x,r,1.3r), f_SSV(r,1.3r,z): < 1e-12/r; the fermion functions: < 1e-13 at every r.
RUN 3 RESULT: as scored in test_twoloop_limits_SCORE.txt (pass, except f_FFV(x,y,r) in relative terms, unused in V2).
RUN 4 (after splitting _Igen into real and complex branches, for speed; same formula). EXPECTED OUTCOME (written before
 it): the run-3 numbers to rounding.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twoloop_funcs as TF   # noqa: E402

RUN = 4
mp.mp.dps = 80
out = []
Z0 = mp.mpf(0)


def log(s):
    print(s, flush=True); out.append(s)


def L(x, q): return mp.log(x / q)
def J(x, q): return x * (L(x, q) - 1) if x != 0 else Z0


def I_mp(x, y, z, q):
    a, b, c = sorted([mp.mpf(x), mp.mpf(y), mp.mpf(z)])
    if c == 0:
        return Z0
    Lc = L(c, q)
    if b == 0:                                                    # (2.28)
        return -c * Lc * Lc / 2 + 2 * c * Lc - mp.mpf(5) / 2 * c - mp.pi ** 2 / 6 * c
    if a == 0:
        if b == c:                                                # (2.27)
            return -c * Lc * Lc + 4 * c * Lc - 5 * c
        X, Y = c, b                                               # (2.26), X > Y > 0
        LX, LY = L(X, q), L(Y, q)
        return ((X - Y) * (mp.polylog(2, Y / X) - mp.log(X / Y) * L(X - Y, q) + LX * LX / 2 - mp.pi ** 2 / 6)
                - mp.mpf(5) / 2 * (X + Y) + 2 * X * LX + 2 * Y * LY - X * LX * LY)
    x, y, z = a, b, c
    Lx, Ly, Lz = L(x, q), L(y, q), L(z, q)
    R = mp.sqrt(mp.mpc(x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z))
    A = (z + x - y - R) / (2 * z); B = (z + y - x - R) / (2 * z)
    xi = R * (2 * mp.log(A) * mp.log(B) - mp.log(x / z) * mp.log(y / z) - 2 * mp.polylog(2, A) - 2 * mp.polylog(2, B)
              + mp.pi ** 2 / 3)
    return ((x - y - z) * Ly * Lz / 2 + (y - x - z) * Lx * Lz / 2 + (z - x - y) * Lx * Ly / 2
            + 2 * (x * Lx + y * Ly + z * Lz) - mp.mpf(5) / 2 * (x + y + z) - xi.real / 2)


def fSSV(x, y, z, q):
    return ((1 / z) * ((-x * x - y * y - z * z + 2 * x * y + 2 * x * z + 2 * y * z) * I_mp(x, y, z, q)
                       + (x - y) ** 2 * I_mp(Z0, x, y, q) + (y - x - z) * J(x, q) * J(z, q) + (x - y - z) * J(y, q) * J(z, q)
                       + z * J(x, q) * J(y, q)) + 2 * (x + y - z / 3) * J(z, q))


def fVVS(x, y, z, q):
    return ((1 / (4 * x * y)) * ((-x * x - y * y - z * z - 10 * x * y + 2 * x * z + 2 * y * z) * I_mp(x, y, z, q)
                                 + (x - z) ** 2 * I_mp(Z0, x, z, q) + (y - z) ** 2 * I_mp(Z0, y, z, q)
                                 - z * z * I_mp(Z0, Z0, z, q)
                                 + (z - x - y) * J(x, q) * J(y, q) + y * J(x, q) * J(z, q) + x * J(y, q) * J(z, q))
            + J(x, q) / 2 + J(y, q) / 2 + 2 * J(z, q) - x - y - z)


def fFFV(x, y, z, q):
    return ((1 / z) * ((x * x + y * y - 2 * z * z - 2 * x * y + x * z + y * z) * I_mp(x, y, z, q)
                       - (x - y) ** 2 * I_mp(Z0, x, y, q) + (x - y - 2 * z) * J(x, q) * J(z, q)
                       + (y - x - 2 * z) * J(y, q) * J(z, q) + 2 * z * J(x, q) * J(y, q))
            + 2 * (-x - y + z / 3) * J(z, q) - 2 * x * J(x, q) - 2 * y * J(y, q) + (x + y) ** 2 - z * z)


def Fg(x, y, z, q):
    return ((1 / (4 * x * y * z)) * ((-x ** 4 - 8 * x ** 3 * y - 8 * x ** 3 * z + 32 * x * x * y * z + 18 * y * y * z * z) * I_mp(x, y, z, q)
                                     + (y - z) ** 2 * (y * y + 10 * y * z + z * z) * I_mp(Z0, y, z, q)
                                     + x * x * (2 * y * z - x * x) * I_mp(Z0, Z0, x, q)
                                     + (x * x - 9 * y * y - 9 * z * z + 9 * x * y + 9 * x * z + 14 * y * z) * x * J(y, q) * J(z, q)
                                     + 4 * x ** 3 * y * z + 48 * x * y * y * z * z + (22 * y + 22 * z - 16 * x / 3) * x * y * z * J(x, q)))


def fgauge(x, y, z, q):
    return Fg(x, y, z, q) + Fg(y, x, z, q) + Fg(z, y, x, q)


def fFFS(x, y, z, q):
    return J(x, q) * J(y, q) - J(x, q) * J(z, q) - J(y, q) * J(z, q) + (x + y - z) * I_mp(x, y, z, q)


def fFFbarV(x, y, z, q):
    return 6 * I_mp(x, y, z, q) + 2 * (x + y + z) - 4 * J(x, q) - 4 * J(y, q)


q = mp.mpf('0.7'); qf = 0.7
X, Y, Z = mp.mpf('0.9'), mp.mpf('1.6'), mp.mpf('2.2')
xf, yf, zf = 0.9, 1.6, 2.2
e20 = mp.mpf('1e-20')

log(f'RUN {RUN}')
log('Part A: limit formulas (double, exact zeros) against the 80-digit general formula at 1e-20 (and 1.3e-20, 1.4e-20)')
cases = [
    ('f_SSV(x,y,0)', fSSV(X, Y, e20, q), TF.f_SSV(xf, yf, 0.0, qf)),
    ('f_VVS(x,0,z)', fVVS(X, e20, Z, q), TF.f_VVS(xf, 0.0, zf, qf)),
    ('f_VVS(0,0,z)', fVVS(e20, e20 * mp.mpf('1.3'), Z, q), TF.f_VVS(0.0, 0.0, zf, qf)),
    ('f_FFV(x,y,0)', fFFV(X, Y, e20, q), TF.f_FFV(xf, yf, 0.0, qf)),
    ('f_gauge(x,y,0)', fgauge(X, Y, e20, q), TF.f_gauge(xf, yf, 0.0, qf)),
    ('f_gauge(x,0,0)', fgauge(X, e20, e20 * mp.mpf('1.4'), q), TF.f_gauge(xf, 0.0, 0.0, qf)),
]
for nm, ref, val in cases:
    ref = float(ref); val = float(val)
    log(f'  {nm:15s}: reference {ref:+.15e}; limit formula {val:+.15e}; rel {abs(ref - val) / max(abs(ref), 1e-30):.2e}')

log('Part B: double-precision general formula (dbl) and limit formula (lim) against the reference at mass ratio r')
log('  columns: rel error of dbl | rel error of lim used at r')
scan = [
    ('I(r,y,z)', lambda r: I_mp(r, Y, Z, q), lambda r: TF.I(r, yf, zf, qf), lambda: TF.I(0.0, yf, zf, qf)),
    ('I(r,y,y+1e-3)', lambda r: I_mp(r, Y, Y + mp.mpf('1e-3'), q), lambda r: TF.I(r, yf, yf + 1e-3, qf),
     lambda: TF.I(0.0, yf, yf + 1e-3, qf)),
    ('f_SSV(x,y,r)', lambda r: fSSV(X, Y, r, q), lambda r: TF.f_SSV(xf, yf, r, qf), lambda: TF.f_SSV(xf, yf, 0.0, qf)),
    ('f_SSV(x,x,r)', lambda r: fSSV(X, X, r, q), lambda r: TF.f_SSV(xf, xf, r, qf), lambda: TF.f_SSV(xf, xf, 0.0, qf)),
    ('f_VVS(x,r,z)', lambda r: fVVS(X, r, Z, q), lambda r: TF.f_VVS(xf, r, zf, qf), lambda: TF.f_VVS(xf, 0.0, zf, qf)),
    ('f_FFV(x,y,r)', lambda r: fFFV(X, Y, r, q), lambda r: TF.f_FFV(xf, yf, r, qf), lambda: TF.f_FFV(xf, yf, 0.0, qf)),
    ('f_gauge(x,y,r)', lambda r: fgauge(X, Y, r, q), lambda r: TF.f_gauge(xf, yf, r, qf), lambda: TF.f_gauge(xf, yf, 0.0, qf)),
    ('f_VVS(r,1.3r,z)', lambda r: fVVS(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_VVS(r, 1.3 * r, zf, qf),
     lambda: TF.f_VVS(0.0, 0.0, zf, qf)),
    ('f_gauge(x,r,1.4r)', lambda r: fgauge(X, r, mp.mpf('1.4') * r, q), lambda r: TF.f_gauge(xf, r, 1.4 * r, qf),
     lambda: TF.f_gauge(xf, 0.0, 0.0, qf)),
    ('f_SSV(x,r,1.3r)', lambda r: fSSV(X, r, mp.mpf('1.3') * r, q), lambda r: TF.f_SSV(xf, r, 1.3 * r, qf),
     lambda: TF.f_SSV(xf, 0.0, 0.0, qf)),
    ('f_SSV(r,1.3r,z)', lambda r: fSSV(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_SSV(r, 1.3 * r, zf, qf),
     lambda: TF.f_SSV(0.0, 0.0, zf, qf)),
    ('f_FFS(r,1.3r,z)', lambda r: fFFS(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_FFS(r, 1.3 * r, zf, qf),
     lambda: TF.f_FFS(0.0, 0.0, zf, qf)),
    ('f_FFbarS(r,1.3r,z)', lambda r: 2 * I_mp(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_FFbarS(r, 1.3 * r, zf, qf),
     lambda: TF.f_FFbarS(0.0, 0.0, zf, qf)),
    ('f_FFV(r,1.3r,z)', lambda r: fFFV(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_FFV(r, 1.3 * r, zf, qf),
     lambda: TF.f_FFV(0.0, 0.0, zf, qf)),
    ('f_FFbarV(r,1.3r,z)', lambda r: fFFbarV(r, mp.mpf('1.3') * r, Z, q), lambda r: TF.f_FFbarV(r, 1.3 * r, zf, qf),
     lambda: TF.f_FFbarV(0.0, 0.0, zf, qf)),
]
worst = {}
for nm, fref, fdbl, flim in scan:
    row = []
    for ex in range(2, 11):
        r = 10.0 ** (-ex)
        rm = mp.mpf(10) ** (-ex)
        ref = fref(rm)
        d = float(fdbl(r)); lv = float(flim())
        e_d = abs(float(ref) - d) / abs(float(ref)); e_l = abs(float(ref) - lv) / abs(float(ref))
        row.append(f'1e-{ex}: {e_d:.1e} | {e_l:.1e}')
        worst[(nm, ex)] = (e_d, e_l)
    log(f'  {nm:18s} ' + '   '.join(row))


def hp(v, qq): return 0.5 * v * (math.log(v / qq) - 1) if v > 0 else 0.0


def dQ(f):
    e = 1e-5
    return (f(qf * math.exp(2 * e)) - f(qf * math.exp(-2 * e))) / (2 * e)


log('Part C: Q-derivatives of the limit formulas against App. B at zero arguments')
x, y, z = xf, yf, zf
lim = [
    ('f_SSV(x,y,0)', lambda qq: float(TF.f_SSV(x, y, 0.0, qq)),
     12 * x * hp(x, qf) + 12 * y * hp(y, qf) - 2 * x * x - 2 * y * y - 12 * x * y),
    ('f_VVS(x,0,z)', lambda qq: float(TF.f_VVS(x, 0.0, z, qq)), -9 * hp(x, qf) - 12 * hp(z, qf) + 4.5 * x - z),
    ('f_VVS(0,0,z)', lambda qq: float(TF.f_VVS(0.0, 0.0, z, qq)), -12 * hp(z, qf) - z),
    ('f_FFV(x,y,0)', lambda qq: float(TF.f_FFV(x, y, 0.0, qq)), 0.0),
    ('f_gauge(x,y,0)', lambda qq: float(TF.f_gauge(x, y, 0.0, qq)),
     9 * (x * hp(y, qf) + y * hp(x, qf)) + 52 * (x * hp(x, qf) + y * hp(y, qf)) - (19 / 3) * (x * x + y * y) - 63 * x * y),
    ('f_gauge(x,0,0)', lambda qq: float(TF.f_gauge(x, 0.0, 0.0, qq)), 52 * x * hp(x, qf) - (19 / 3) * x * x),
]
for nm, f, expect in lim:
    num = dQ(f)
    log(f'  Q dQ {nm:15s}: numerical {num:+.10e}  App. B at zero args {expect:+.10e}  '
        f'abs dev {abs(num - expect):.2e}')
(HERE / f'test_twoloop_limits_run{RUN}_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8', newline='\n')
