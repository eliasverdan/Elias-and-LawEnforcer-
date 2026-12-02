"""Referee GL-N, item 3: the neglected running of f between m_R and the vacuum scale, and g_R taken at m_R.

GL-N uses M_3 = f(m_R) M_WR / g_R(m_R). W1's M_WR is sqrt(M2[18,18]) at v n_D5 with the couplings at mu* (k3_scan.gw:
g, fam = unpack(su.sol(tstar))), i.e. M_WR = g_R(mu*) v/sqrt2. So the Majorana mass in W1's own convention is
M_N = f(mu) v/sqrt2 = [f(mu)/g_R(mu*)] M_WR, with mu = mu* (W1's scale) or mu = M_N (the mass's own scale).
Correction factor to GL-N's M_3:  K = [f(mu)/f(m_R)] [g_R(m_R)/g_R(mu*)].

Own one-loop system (re-derived; it agrees with the W1 referee's hand formulas, ref_yuk_check_output.txt):
  16 pi^2 dg_a/dt = -b_a g_a^3, b = (14/3, -11/3, -11/3)  (su4, su2_L, su2_R; W1 content B2)
  16 pi^2 df_i/dt = f_i [15/4 f_i^2 + 2 y_i^2 + 1/2 sum_j f_j^2 - 45/4 g4^2 - 9/4 (gL^2 + gR^2)]
  16 pi^2 dy/dt   = y [6 y^2 + 15/4 f_3^2 - 45/4 g4^2 - 9/4 (gL^2 + gR^2)]
Own RK4; nothing imported from W1. mu* values are read from W1's k3_scan_output.json and the W1 referee's output.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
K16 = 16 * math.pi ** 2
MR = 4.518e13
G0 = (0.568090, 0.540755, 0.540755)
Y3 = 0.458480
B = (14 / 3, -11 / 3, -11 / 3)
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def rhs(x):
    g4, gL, gR, f1, f2, f3, y = x
    sf2 = f1 * f1 + f2 * f2 + f3 * f3
    gauge = 45 / 4 * g4 ** 2 + 9 / 4 * (gL ** 2 + gR ** 2)
    df = [fi * (15 / 4 * fi ** 2 + (2 * y * y if i == 2 else 0.0) + 0.5 * sf2 - gauge) for i, fi in enumerate((f1, f2, f3))]
    dy = y * (6 * y * y + 15 / 4 * f3 ** 2 - gauge)
    dg = [-b * g ** 3 for b, g in zip(B, (g4, gL, gR))]
    return [v / K16 for v in dg + df + [dy]]


def run(x0, t):
    """RK4 from ln m_R over t = ln(mu/m_R), 400 steps per e-fold."""
    n = max(4, int(abs(t) * 400))
    h = t / n
    x = list(x0)
    for _ in range(n):
        k1 = rhs(x)
        k2 = rhs([a + h / 2 * b for a, b in zip(x, k1)])
        k3 = rhs([a + h / 2 * b for a, b in zip(x, k2)])
        k4 = rhs([a + h * b for a, b in zip(x, k3)])
        x = [a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(x, k1, k2, k3, k4)]
    return x


PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
W1 = pathlib.Path(str(_REPO / "code/studies/gauge_loop_so77_2026-11-05/w1"))
k3 = json.loads((W1 / 'k3_scan_output.json').read_text(encoding='utf-8'))
mustar_ratio = {}
for r in k3:
    if r['Lb'] == 1e16:
        for lN, M, mu in r['curve']:
            if M and mu:
                mustar_ratio.setdefault((r['fmax'], r['pattern']), []).append((lN, mu / M))
say('mu*/M_WR along W1\'s K3 curves at Lambda_b = 1e16 (lambda_N 0.3-30): ' + '; '.join(
    '%s %s %.4f-%.4f' % (k[0], k[1], min(v[1] for v in vs), max(v[1] for v in vs)) for k, vs in mustar_ratio.items()))
# in-band points: (f, pattern) and the M_WR values that bound their intervals (band entry 7.681e13; lambda_N = 1;
# lambda_N = 30, from W1 k3_scan and, for (0.4, D), (0.5, D), interpolated from GL-C's C1 records at lambda_N = 30)
cases = [
    (0.4, 'D', (7.681e13, 7.634e13, 5.90e13)),
    (0.5, 'D', (7.681e13, 7.155e13, 5.52e13)),
    (0.5681, 'S', (7.681e13, 7.521e13, 5.818e13)),
    (0.5681, 'H', (7.681e13, 7.520e13, 5.818e13)),
    (0.5681, 'D', (7.681e13, 6.621e13, 5.106e13)),
]
say('\nCorrection K = [f3(mu)/f3(m_R)] [gR(m_R)/gR(mu*)] to GL-N\'s M_3 (mu* = 0.98 M_WR; spread 0.97-0.99 moves K by < 0.03 %):')
worst = (1.0, 1.0)
for f, pat, Ms in cases:
    x0 = [*G0] + [f * m for m in PATS[pat]] + [Y3]
    for M in Ms:
        mus = 0.98 * M
        xs = run(x0, math.log(mus / MR))
        M3_gln = f * M / G0[2]
        xN = run(x0, math.log(M3_gln / MR))
        K_star = (xs[5] / f) * (G0[2] / xs[2])
        K_N = (xN[5] / f) * (G0[2] / xs[2])
        worst = (min(worst[0], K_star, K_N), max(worst[1], K_star, K_N) if M == Ms[0] else worst[1])
        say('  (%.4g, %s) M_WR %.4g: gR(mu*)/gR(m_R) = %.5f ; f3(mu*)/f3 = %.5f ; f3(M_3)/f3 = %.5f ; K(mu*) = %.5f ; K(M_3) = %.5f ; M_3: GL-N %.4g -> %.4g / %.4g'
            % (f, pat, M, xs[2] / G0[2], xs[5] / f, xN[5] / f, K_star, K_N, M3_gln, K_star * M3_gln, K_N * M3_gln))
say('  smallest K over all cases: %.5f' % worst[0])
# the decisive upper ends (M_WR = 7.681e13) against the record's edges
say('\nUpper ends of the in-band M_3 intervals (M_WR = 7.681e13) with the running included:')
for f, pat, _ in cases[:3] + cases[4:]:
    x0 = [*G0] + [f * m for m in PATS[pat]] + [Y3]
    xs = run(x0, math.log(0.98 * 7.681e13 / MR))
    M3 = f * 7.681e13 / G0[2]
    lo = min((xs[5] / f), (run(x0, math.log(M3 / MR))[5] / f)) * G0[2] / xs[2] * M3
    hi = max((xs[5] / f), (run(x0, math.log(M3 / MR))[5] / f)) * G0[2] / xs[2] * M3
    say('  f %.4g %s: GL-N %.4g -> %.4g-%.4g GeV ; vs 4.783e13 (run-1 strict, vt<0): %s ; vs 5.127e13 (V3-S): %s ; vs 6.212e13 (BAU-D H2): %s ; vs 7.089e13 (BAU-S superset): %s ; vs 8.892e13 (lightest admitted at pinned angles): %s'
        % (f, pat, M3, lo, hi, hi >= 4.783e13, hi >= 5.127e13, hi >= 6.212e13, hi >= 7.089e13, hi >= 8.892e13))
# Sigma content (GL-W): only the gauge part is estimated here
bR_sig = -26 / 3
for lnr in (math.log(1.11), math.log(1.7)):
    say('  with Sigma (b_R = -26/3): gR(mu*)/gR(m_R) at mu* = %.2f m_R: %.5f (one-loop, analytic)' % (
        math.exp(lnr), 1 / math.sqrt(1 + 2 * bR_sig * G0[2] ** 2 * lnr / K16)))
(pathlib.Path(__file__).with_name('r7_running_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
