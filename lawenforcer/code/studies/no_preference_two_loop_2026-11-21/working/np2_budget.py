"""Scoping NP2 (brief ../BRIEF_NP2.txt, frozen 2026-11-21T12:50:15Z): series check, start-sensitivity slope and the
projected precision budget. Written after INVENTORY_NP2.txt and the three np2_start_sens runs were read.

E3  The O(248) norm-coupling series in the engine's normalisation V = (lambda_N/4)(phi.phi)^2, with the record's
    coefficients b1..b5 = +3.2423, -0.36476, +0.61122, -0.52188, +0.98864 (GLW_REPORT l.219-224): the k-loop term over
    the one-loop term at lambda_N = 0.11 (the vacuum), 0.2 (a0 = 1), 0.3, 0.5, 1, 2. Also the share of the n^2 part in
    the textbook three-loop O(n) coefficient [33n^2 + 922n + 2960 + 96(5n+22) zeta(3)]/216, i.e. whether the three-loop
    term is an O(a^2/n) term (a = 2 n lambda_N/16 pi^2) and so part of the first 1/n correction.
S   The slope d ln rho'/d t0 from np2_start_sens_{0,1,2}.json, with t0 = 1/(b1 lambda_0) the one-loop time from the
    pole down to the start coupling lambda_0 (b1 = 3.2423 in the engine's normalisation).
B   The budget in ln rho' and in alpha_s (d ln rho'/d alpha_s = 40, MP-SC R3), two builds: (a) two-loop running only;
    (b) two-loop running plus the two-loop effective potential along D5. Components and their sources are printed.

EXPECTED OUTCOME (written before the first run):
  E3: the three-loop term exceeds the two-loop term at lambda_N = 1 (about 0.19 against 0.11), the terms shrink in
      order only below lambda_N ~ 0.5; the n^2 part is 80-85 % of the three-loop coefficient (an O(a^2/n) term).
  S:  slope 0.37-0.47 per e-fold at all three points, largest for the smallest t0.
  B:  build (a): band 0.007-0.009 in alpha_s (the scale-variation term stays, since u_d stands for the missing
      two-loop potential); build (b): 0.0023-0.0037.
"""
import json
import math
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent

# ------------------------------------------------------------------ E3
B = [3.2423, -0.36476, 0.61122, -0.52188, 0.98864]
print('E3  O(248) norm-coupling series, k-loop term / one-loop term (record coefficients):')
for lam in (0.11, 0.2, 0.3, 0.5, 1.0, 2.0):
    rel = [B[k] * lam ** k / B[0] for k in range(1, 5)]
    a0 = 250 * lam / (16 * math.pi)
    print(f'    lambda_N = {lam:4.2f} (a0 = {a0:5.2f}): 2L {rel[0]:+.4f}  3L {rel[1]:+.4f}  4L {rel[2]:+.4f}  5L {rel[3]:+.4f}')
n, z3 = 248, 1.2020569031595942
c3 = (33 * n ** 2 + 922 * n + 2960 + 96 * (5 * n + 22) * z3) / 216
kappa = 6 / (16 * math.pi ** 2)
print(f'    textbook three-loop coefficient c3 = {c3:.1f}; in lambda_N units b3 = c3 kappa^3 = {c3 * kappa ** 3:.5f} '
      f'(record +0.61122); n^2 share {33 * n ** 2 / 216 / c3:.3f}')

# ------------------------------------------------------------------ S
b1 = 3.2423
print('S   start sensitivity, slope d ln rho\'/d t0 (t0 = 1/(b1 lambda_0)):')
small = []
for i in range(3):
    d = json.loads((HERE / f'np2_start_sens_{i}.json').read_text(encoding='utf-8'))
    rows = d['rows']
    ref = math.log(rows[0]['rho_re'])
    parts = []
    for r in rows[1:]:
        t0 = 1 / (b1 * r['lam0']) - 1 / (b1 * rows[0]['lam0'])
        s = (math.log(r['rho_re']) - ref) / t0
        parts.append(f"lam0 {r['lam0']:g}: t0 {t0:.4f} slope {s:.3f}")
        if r['lam0'] == 100.0:
            small.append(s)
    print(f"    {tuple(d['case'])}: " + '; '.join(parts))
s_small = sum(small) / len(small)
print(f'    small-t0 slope (lambda_0 = 100), mean of three: {s_small:.3f}')

# ------------------------------------------------------------------ B
SL = 40.0                      # d ln rho'/d alpha_s (MP-SC R3)
L_mpsc = math.log(1.0623e15 / 3.4006e13)   # Lambda*/M_WR' at case D, F:0.5, 1L (np2_start_sens_0)
comp = {
    'scale variation, one loop (u_d at the MP-SC points, R2a)': (0.27, 0.33),
    'scale variation after a two-loop potential (u_d/5 to u_d/3) [H]': (0.27 / 5, 0.33 / 3),
    'start: truncation envelope, +-2 to +-3 % of L (Check LN s.0, 2.2)': (0.02 * L_mpsc, 0.03 * L_mpsc),
    'matching at m_R: own band u (MP-SC)': (0.016, 0.019),
    'M_W input (+-0.0133 GeV): 0.00068 in alpha_s (R3)': (0.00068 * SL, 0.00068 * SL),
}
print(f'B   budget (ln rho\' and alpha_s; L at the MP-SC point = {L_mpsc:.3f}):')
for k, (lo, hi) in comp.items():
    print(f'    {k}: ln rho\' {lo:.4f}-{hi:.4f}, alpha_s {lo / SL:.5f}-{hi / SL:.5f}')
keys = list(comp)
for label, use in (('(a) two-loop running only', [keys[0], keys[2], keys[3], keys[4]]),
                   ('(b) plus the two-loop potential', [keys[1], keys[2], keys[3], keys[4]])):
    lo = math.sqrt(sum(comp[k][0] ** 2 for k in use)) / SL
    hi = math.sqrt(sum(comp[k][1] ** 2 for k in use)) / SL
    print(f'    {label}: band in alpha_s {lo:.4f}-{hi:.4f} (quadrature)')
print('    not in the band: the scheme of "equal" (0.0008-0.0009 between MS-bar and DR-bar, fixed once named); the '
      'declared start choices (alpha_s^SC 0.1229/0.1237/0.1254 for H/S/D at F:0.5, a spread of 0.0025)')
