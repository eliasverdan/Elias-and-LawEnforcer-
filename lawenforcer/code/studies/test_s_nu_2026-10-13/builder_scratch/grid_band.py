"""Builder scratch (Test S-nu, 13 Oct 2026): the spectrum-INDEPENDENT sigma band of L1-consistent entries per grid point.

For the grid M_k = m_R 1.25^-k (k = 0..7) and its cells [M_k/sqrt(1.25), M_k sqrt(1.25)), with Test S's frozen primary
chain (tss_common.Chain('MSbar', loops=2), its corner) and pins (t_K, chat4 = 1/2, K_A7 = 8):
  x_k = mu_*(M_k)/M_k (mu_* at the leptogenesis W_R mass M_k, capped at the corner as evaluate_entry does);
  an L1-consistent entry has sum M^2 = 8 m_L1^2 with m_L1 in the cell, so 6.4 M_k^2 <= sum M^2 < 10 M_k^2, and
    M_eff^2 <= sum M^2         ->  sigma >  x_k^2 / (20 t_K^2)                    (any spectrum; the link-cap spectrum)
    M_eff^2 >= sum M^2 / 3     ->  sigma <= x_k^2 / (4.2667 t_K^2)               (Cauchy-Schwarz, any spectrum)
    M_eff^2 >= 0.45 sum M^2    ->  sigma <= x_k^2 / (5.76 t_K^2)                 (strict passes: Test S sec. 1.6 (iv)(d))
This is the analogue of Test S's fact (iv) at each grid point.  No heavy spectrum of any scan enters: the bounds hold
for every spectrum in the cell.  Output: grid_band_output.txt (this directory)."""
import sys
import math
import pathlib

SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import tss_common as T          # noqa: E402

OUT = pathlib.Path(__file__).resolve().parent / 'grid_band_output.txt'
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


M_R = T.M_R_GEN
Q = 1.25
tk2 = T.T_K ** 2
c = T.Chain('MSbar', loops=2)
corner = c.corner()
say('Test S primary chain (MS-bar, two loops): corner %.6e GeV ; t_K %.12f ; sigma_hi %.10f sigma_lo %.10f'
    % (corner, T.T_K, T.SIGMA_HI, T.SIGMA_LO))
say('%2s %14s %14s %14s %8s %10s %10s %10s %10s  %s' % ('k', 'M_k', 'cell lo', 'cell hi', 'x=mu/M', 'sig_min',
                                                         'sig_max_h', 'sig_max_g', 'Meff*', 'reading'))
for k in range(8):
    M = M_R * Q ** (-k)
    mu, flag, _ = c.mu_star(M, corner)
    x = mu / M
    smin = x * x / (20.0 * tk2)
    smax_h = x * x / (5.76 * tk2)
    smax_g = x * x / (4.0 * 3.2 / 3.0 * tk2)
    if smin >= T.SIGMA_HI:
        rd = 'every consistent entry >= sigma_hi'
    elif smax_h <= T.SIGMA_LO:
        rd = 'every consistent strict pass <= sigma_lo'
    else:
        rd = 'straddles'
    say('%2d %14.6e %14.6e %14.6e %8.4f %10.4f %10.4f %10.4f %10.4e  %s (%s)'
        % (k, M, M / math.sqrt(Q), M * math.sqrt(Q), x, smin, smax_h, smax_g, T.meff_star(mu), rd, flag))
    say('   repr: M %r mu %r x %r' % (M, mu, x))
OUT.write_text('\n'.join(lines) + '\n', encoding='utf-8')
