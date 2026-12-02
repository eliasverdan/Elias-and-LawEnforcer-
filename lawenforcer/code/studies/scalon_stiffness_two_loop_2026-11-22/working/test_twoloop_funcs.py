"""Computation CB, control V1 (PROTOCOL_CB s.1.7): tests of twoloop_funcs.py. Writes test_twoloop_funcs_output.txt.

EXPECTED OUTCOME (written before the first run):
 (a) I symmetric under all permutations to 1e-12 relative;
 (b) the general I approaches (2.26)-(2.28) as masses go to zero (differences shrink like eps ln eps);
 (c) I continuous across the threshold surfaces R^2 = 0 (both sides agree to 1e-8 at relative distance 1e-10);
 (d) an mpmath re-implementation of (2.19)-(2.20) at 30 digits agrees to 1e-11 at 20 random points, and
     I(1,1,1) = -15/2 + 2 sqrt3 Cl2(pi/3) (derived from (2.20));
 (e) every dimensionally consistent App. B Q-derivative holds to 1e-7 (finite differences in ln Q). f_VVS's is reported
     as computed;
 (f) every massless-limit formula (4.24)-(4.29) and f_FFV(x,y,0) = 0 is approached continuously from the general form;
 (g) the Wess-Zumino identity (8.29) holds to 1e-12.

RUN 1 (test_twoloop_funcs_run1_output.txt): (a)-(e), (g) passed; (f) failed (errors growing like 1/eps and 1/eps^2,
 from cancellations in the general formulas). Library revised (22 Nov): cancellation-free A, B in _Igen; series Li2 for
 |w| < 1e-2; limit formulas below TOLF = 1e-8; additive form for two small vector masses below TS2 = 3e-5
 (test_twoloop_limits runs 2-3).
EXPECTED OUTCOME FOR RUN 2 (written before it): (a)-(e), (g) as before; (f) the differences from the limit formulas
 shrink like eps |ln eps| at eps = 1e-5 and 1e-7, and are exactly 0 at 1e-9 (below TOLF the limit formula is used).
RUN 2 RESULT: all pass ((f): 2.2e-4 -> 3.5e-6 -> 0).
RUN 3 (after splitting _Igen into a real branch above threshold and a complex branch below, for speed; same formula):
 EXPECTED OUTCOME (written before it): the same numbers as run 2 to rounding, and a faster speed line.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twoloop_funcs as TF   # noqa: E402

out = []


def log(s):
    print(s, flush=True); out.append(s)


rng = np.random.default_rng(7)
Q2 = 0.7

# (a) symmetry
x, y, z = rng.uniform(0.01, 3, (3, 2000))
base = TF.I(x, y, z, Q2)
worst = 0.0
for p in [(x, z, y), (y, x, z), (y, z, x), (z, x, y), (z, y, x)]:
    worst = max(worst, float(np.max(np.abs(TF.I(*p, Q2) - base) / np.maximum(np.abs(base), 1e-12))))
log(f'(a) symmetry: max rel {worst:.2e}')

# (b) limits
for eps in (1e-4, 1e-6, 1e-8):
    yv, zv = 0.8, 2.3
    d1 = abs(TF.I(eps, yv, zv, Q2) - TF.I(0.0, yv, zv, Q2))
    d2 = abs(TF.I(eps, eps * 1.7, zv, Q2) - TF.I(0.0, 0.0, zv, Q2))
    d3 = abs(TF.I(eps, 1.1, 1.1 + 1e-13, Q2) - TF._I0xx(np.array(1.1), Q2))
    log(f'(b) eps {eps:.0e}: |I(eps,y,z)-I(0,y,z)| {float(d1):.2e}; |I(eps,1.7eps,z)-I(0,0,z)| {float(d2):.2e}; '
        f'|I(eps,x,x)-I(0,x,x)| {float(d3):.2e}')

# (c) thresholds
worst = 0.0
for _ in range(200):
    a, b = rng.uniform(0.05, 2, 2)
    zt = (math.sqrt(a) + math.sqrt(b)) ** 2
    lo = TF.I(a, b, zt * (1 - 1e-10), Q2); hi = TF.I(a, b, zt * (1 + 1e-10), Q2)
    worst = max(worst, float(abs(lo - hi) / max(abs(lo), 1e-12)))
log(f'(c) threshold continuity: max rel jump {worst:.2e}')

# (d) mpmath re-implementation
mp.mp.dps = 30


def I_mp(x, y, z, q2):
    x, y, z = sorted([mp.mpf(x), mp.mpf(y), mp.mpf(z)])
    q2 = mp.mpf(q2)
    Lx, Ly, Lz = mp.log(x / q2), mp.log(y / q2), mp.log(z / q2)
    R = mp.sqrt(mp.mpc(x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z))
    A = (z + x - y - R) / (2 * z); B = (z + y - x - R) / (2 * z)
    xi = R * (2 * mp.log(A) * mp.log(B) - mp.log(x / z) * mp.log(y / z) - 2 * mp.polylog(2, A) - 2 * mp.polylog(2, B)
              + mp.pi ** 2 / 3)
    return (mp.mpf(1) / 2 * (x - y - z) * Ly * Lz + mp.mpf(1) / 2 * (y - x - z) * Lx * Lz + mp.mpf(1) / 2 * (z - x - y) * Lx * Ly
            + 2 * (x * Lx + y * Ly + z * Lz) - mp.mpf(5) / 2 * (x + y + z) - xi.real / 2)


worst = 0.0
for _ in range(20):
    a, b, c = rng.uniform(0.01, 4, 3); q2 = rng.uniform(0.05, 20)
    v = float(TF.I(a, b, c, q2)); w = float(I_mp(a, b, c, q2))
    worst = max(worst, abs(v - w) / max(abs(w), 1e-12))
log(f'(d) mpmath re-implementation, 20 points: max rel {worst:.2e}')
cl2 = float(mp.clsin(2, mp.pi / 3))
exact = -7.5 + 2 * math.sqrt(3) * cl2
log(f'    I(1,1,1) = {float(TF.I(1.0, 1.0, 1.0, 1.0)):.15f} vs -15/2 + 2 sqrt3 Cl2(pi/3) = {exact:.15f}')

# (e) App. B Q-derivatives (finite differences in ln Q at fixed masses)


def dQ(f, *args, n=3):
    e = 1e-4
    q2p, q2m = Q2 * math.exp(2 * e), Q2 * math.exp(-2 * e)
    return (f(*args, q2p) - f(*args, q2m)) / (2 * e)


def hp(v):
    return 0.5 * v * (np.log(v / Q2) - 1)


xs, ys, zs = rng.uniform(0.1, 3, (3, 50))
checks = {
    'J': (lambda q: TF.J(xs, q), -2 * xs),
    'I': (lambda q: TF.I(xs, ys, zs, q), 4 * (hp(xs) + hp(ys) + hp(zs)) - 2 * (xs + ys + zs)),
    'f_SSS': (lambda q: TF.f_SSS(xs, ys, zs, q), -4 * (hp(xs) + hp(ys) + hp(zs)) + 2 * (xs + ys + zs)),
    'f_SS': (lambda q: TF.f_SS(xs, ys, q), -4 * ys * hp(xs) - 4 * xs * hp(ys)),
    'f_FFS': (lambda q: TF.f_FFS(xs, ys, zs, q), 4 * xs * hp(xs) + 4 * ys * hp(ys) + (8 * xs + 8 * ys - 4 * zs) * hp(zs)
              - 2 * xs ** 2 - 2 * ys ** 2 + 2 * zs ** 2 - 4 * xs * ys),
    'f_FFbarS': (lambda q: TF.f_FFbarS(xs, ys, zs, q), 8 * (hp(xs) + hp(ys) + hp(zs)) - 4 * (xs + ys + zs)),
    'f_SSV': (lambda q: TF.f_SSV(xs, ys, zs, q), 12 * xs * hp(xs) + 12 * ys * hp(ys) + (12 * xs + 12 * ys - 4 * zs) * hp(zs)
              - 2 * xs ** 2 - 2 * ys ** 2 - 12 * xs * ys - 6 * xs * zs - 6 * ys * zs + (10 / 3) * zs ** 2),
    'f_VS': (lambda q: TF.f_VS(xs, ys, q), -12 * ys * hp(xs) - 12 * xs * hp(ys) - 4 * xs * ys),
    'f_FFV': (lambda q: TF.f_FFV(xs, ys, zs, q), (12 * xs + 12 * ys - 8 * zs) * hp(zs) + 6 * xs * zs + 6 * ys * zs + 8 * zs ** 2 / 3),
    'f_FFbarV': (lambda q: TF.f_FFbarV(xs, ys, zs, q), 24 * (hp(xs) + hp(ys) + hp(zs)) - 4 * xs - 4 * ys - 12 * zs),
    'f_gauge': (lambda q: TF.f_gauge(xs, ys, zs, q), 9 * ((xs + ys) * hp(zs) + (xs + zs) * hp(ys) + (ys + zs) * hp(xs))
                + 52 * (xs * hp(xs) + ys * hp(ys) + zs * hp(zs)) - (19 / 3) * (xs ** 2 + ys ** 2 + zs ** 2) - 63 * (xs * ys + ys * zs + xs * zs)),
}
for nm, (f, expect) in checks.items():
    e = 1e-4
    num = (f(Q2 * math.exp(2 * e)) - f(Q2 * math.exp(-2 * e))) / (2 * e)
    rel = float(np.max(np.abs(num - expect)) / max(float(np.max(np.abs(expect))), 1e-12))
    log(f'(e) Q dQ {nm:9s}: max rel deviation from App. B {rel:.2e}')
num = (TF.f_VVS(xs, ys, zs, Q2 * math.exp(2e-4)) - TF.f_VVS(xs, ys, zs, Q2 * math.exp(-2e-4))) / 2e-4
cand = -9 * hp(xs) - 9 * hp(ys) - 12 * hp(zs) + 4.5 * xs + 4.5 * ys - zs
log(f'    f_VVS: computed Q dQ vs the dimensionally corrected guess -9h\'(x)-9h\'(y)-12h\'(z)+9x/2+9y/2-z: max rel '
    f'{float(np.max(np.abs(num - cand)) / np.max(np.abs(cand))):.2e}')

# (f) massless limits
for eps in (1e-5, 1e-7, 1e-9):
    X, Y, Z = 0.9, 1.6, 2.2
    d_ssv = abs(TF.f_SSV(X, Y, eps, Q2) - TF.f_SSV(X, Y, 0.0, Q2))
    d_vvs1 = abs(TF.f_VVS(X, eps, Z, Q2) - TF.f_VVS(X, 0.0, Z, Q2))
    d_vvs2 = abs(TF.f_VVS(eps, 1.3 * eps, Z, Q2) - TF.f_VVS(0.0, 0.0, Z, Q2))
    d_ffv = abs(TF.f_FFV(X, Y, eps, Q2))
    d_g1 = abs(TF.f_gauge(X, Y, eps, Q2) - TF.f_gauge(X, Y, 0.0, Q2))
    d_g2 = abs(TF.f_gauge(X, eps, 1.4 * eps, Q2) - TF.f_gauge(X, 0.0, 0.0, Q2))
    log(f'(f) eps {eps:.0e}: SSV {float(d_ssv):.2e}  VVS(x,0,z) {float(d_vvs1):.2e}  VVS(0,0,z) {float(d_vvs2):.2e}  '
        f'FFV(x,y,0) {float(d_ffv):.2e}  gauge(x,y,0) {float(d_g1):.2e}  gauge(x,0,0) {float(d_g2):.2e}')

# (g) Wess-Zumino
m2 = rng.uniform(0.1, 3, 20); qq = rng.uniform(0.1, 5, 20)
wz = m2 * TF.f_SSS(m2, m2, m2, qq) + TF.f_SS(m2, m2, qq) + TF.f_FFS(m2, m2, m2, qq)
log(f'(g) Wess-Zumino (8.29): max |sum| {float(np.max(np.abs(wz))):.2e} (scale {float(np.max(m2 * m2)):.1f})')

t0 = time.time()
xx, yy, zz = rng.uniform(0.0, 3, (3, 1000000))
TF.I(xx, yy, zz, 1.0)
log(f'speed: 1e6 evaluations of I in {time.time() - t0:.2f} s')
(HERE / 'test_twoloop_funcs_run3_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8', newline='\n')
