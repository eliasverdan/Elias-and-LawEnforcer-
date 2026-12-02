"""Orchestrator scratch (Test S-nu, 13 Oct 2026, before the freeze; referee S2): the W_R masses at which the sigma band of
a converged STRICT fixed point crosses sigma_hi and sigma_lo, on Test S's frozen primary chain.  Spectrum-independent, the
same class of quantity as fact (v) (grid_band.py).

A converged fixed point at M* has sum M^2 = 8 r^2 M*^2 with |r - 1| <= 2e-3 (FP_TOL); strict passes have
0.45 sum M^2 <= M_eff^2 <= sum M^2 (Test S sec. 1.6 (iv)(d)), so with x* = mu_*(M*)/M*, at r = 1:
    x*^2/(16 t_K^2) <= sigma <= x*^2/(7.2 t_K^2)       (the lower edge strict unless one state carries all of sum M^2)
Thresholds (r = 1; the tolerance moves the edge constants by at most 0.4 %):
    M_A: x^2/(16 t^2) = sigma_hi   (every strict fixed point at M* <= M_A has sigma >= sigma_hi)
    M_B: x^2/(16 t^2) = sigma_lo   (every strict fixed point at M* <  M_B has sigma >  sigma_lo)
    M_C: x^2/(7.2 t^2) = sigma_hi  (every strict fixed point at M* >  M_C has sigma <  sigma_hi)
    M_D: x^2/(7.2 t^2) = sigma_lo  (every strict fixed point at M* >= M_D has sigma <= sigma_lo)
x(M) decreases as M rises on the range (checked on a log grid below), so each threshold is one root, found by
bisection in log M.  Output: fp_thresholds_output.txt (this directory)."""
import sys
import math
import pathlib

SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import tss_common as T          # noqa: E402

OUT = pathlib.Path(__file__).resolve().parent / 'fp_thresholds_output.txt'
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


tk2 = T.T_K ** 2
c = T.Chain('MSbar', loops=2)
corner = c.corner()


def x_of(M):
    mu, flag, _ = c.mu_star(M, corner)
    return mu / M, flag


say('Test S primary chain (MS-bar, two loops): corner %.6e GeV ; t_K %.12f ; sigma_hi %.10f sigma_lo %.10f'
    % (corner, T.T_K, T.SIGMA_HI, T.SIGMA_LO))
# monotonicity of x on [1e10, 5.65e13] GeV (log grid of 60 points)
xs = []
for i in range(61):
    M = 10 ** (10 + (math.log10(5.65e13) - 10) * i / 60.0)
    xs.append((M, x_of(M)[0]))
mono = all(xs[i + 1][1] < xs[i][1] for i in range(60))
say('x(M) strictly decreasing on a 61-point log grid from 1e10 to 5.65e13 GeV: %s (x(1e10) %.4e, x(5.65e13) %.6f)'
    % (mono, xs[0][1], xs[-1][1]))


def root(cst, sig, lo=1.0e12, hi=5.0e13):
    f = lambda M: x_of(M)[0] ** 2 / (cst * tk2) - sig
    a, b = math.log(lo), math.log(hi)
    fa, fb = f(lo), f(hi)
    assert fa > 0 > fb, (fa, fb)
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = f(math.exp(m))
        if fm > 0:
            a = m
        else:
            b = m
        if b - a < 1e-14:
            break
    M = math.exp(0.5 * (a + b))
    return M, x_of(M)


for name, cst, sig, meaning in (('M_A', 16.0, T.SIGMA_HI, 'sigma >= sigma_hi for every strict fixed point at M* <= M_A'),
                                ('M_B', 16.0, T.SIGMA_LO, 'sigma > sigma_lo for every strict fixed point at M* < M_B'),
                                ('M_C', 7.2, T.SIGMA_HI, 'sigma < sigma_hi for every strict fixed point at M* > M_C'),
                                ('M_D', 7.2, T.SIGMA_LO, 'sigma <= sigma_lo for every strict fixed point at M* >= M_D')):
    M, (x, flag) = root(cst, sig)
    say('%s = %.6e GeV (x = %.9f, %s): %s' % (name, M, x, flag, meaning))
    say('   repr: M %r x %r' % (M, x))
OUT.write_text('\n'.join(lines) + '\n', encoding='utf-8')
