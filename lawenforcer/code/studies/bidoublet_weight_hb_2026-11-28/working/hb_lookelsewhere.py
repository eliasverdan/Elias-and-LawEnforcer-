"""Scoping HB: score the pre-registered structures (PREDICTIONS_HB.txt, frozen) against Test WR's windows and apply
the look-elsewhere control (coincidence scan background rate, DISPOSITIONS_SCAN l.32-33). Arithmetic only.
The (i) values are the ones computed in hb_core_output.txt (B2); the rest are exact group-theory / arithmetic."""
import sys, math
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
win = {'F1': (0.225, 0.315), 'R-STANDING': (0.188, 0.325), 'R-FLAGS': (0.125, 0.438)}
C10, C126 = 2.25, 6.25
lam, n = -0.5, 4
items = [
    ('i-a  geometric norms (1/5!, 252) vs spinor kinetic', 0.25),
    ('i-b  geometric, 126 independent sets', 1.0),
    ('i-c  geometric, no 1/5!', (1 / 240) ** 2),
    ('i-d  reversed assignment', 4.0),
    ('i-e  one structure for both', 1.0),
    ('ii-a (Tr X)^2', 1.0),
    ('ii-b Casimir-weighted form squared', (C10 / C126) ** 2),
    ('ii-c sqrt-Casimir weights', C10 / C126),
    ('ii-d composite (psi^dag h psi)^4', 1.0),
    ('ii-e inverse Casimir, squared', (C126 / C10) ** 2),
    ('ii-e inverse Casimir', C126 / C10),
    ('iii-b conformal xi both', 1.0),
    ('iv   |lam|', abs(lam)), ('iv   lam^2', lam ** 2), ('iv   |1+n lam|', abs(1 + n * lam)), ('iv   (1+n lam)^2', (1 + n * lam) ** 2),
    ('iv   1+lam', 1 + lam), ('iv   (1+lam)^2', (1 + lam) ** 2), ('iv   1/n', 1 / n), ('iv   1/n^2', 1 / n ** 2),
    ('iv   1/(n-1)', 1 / (n - 1)), ('iv   |lam|/(1+|lam|)', abs(lam) / (1 + abs(lam))), ('iv   |lam/(1+lam)|', abs(lam / (1 + lam))),
    ('v    (10/126)^2', (10 / 126) ** 2), ('v    10/126', 10 / 126), ('v    (10/126)^(1/2)', (10 / 126) ** 0.5),
    ('v    Dynkin 1/35', 1 / 35), ('v    (1/35)^(1/2)', (1 / 35) ** 0.5), ('v    4/10', 0.4), ('v    (4/10)^2', 0.16),
    ('v    (4/10)/(60/126)', 0.4 / (60 / 126)), ('v    its square', (0.4 / (60 / 126)) ** 2), ('v    PS Casimir (SQ, recorded)', 0.48 ** 2),
    ('vi-a Weyl phases', 1.0), ('vi-b HKT coefficient', 1.0),
]
print(f'{"structure":52s} {"pF/lN":>10s}  ' + '  '.join(f'{k:>10s}' for k in win))
hits = {k: [] for k in win}
for nm, v in items:
    row = []
    for k, (lo, hi) in win.items():
        ins = lo <= v <= hi
        row.append('HIT' if ins else '-')
        if ins: hits[k].append(nm)
    print(f'{nm:52s} {v:10.4g}  ' + '  '.join(f'{r:>10s}' for r in row))
N = len(items)
vals = sorted(set(round(v, 10) for _, v in items))
print(f'\n{N} registered entries, {len(vals)} distinct values; entries equal to 1 (featureless): {sum(1 for _, v in items if abs(v - 1) < 1e-12)}')
for k in win:
    print(f'  {k}: {len(hits[k])} hits: ' + '; '.join(hits[k]))
print('\nLook-elsewhere: coincidence-scan background 0.37-0.42 chance hits per 1 % target (0.17-0.58 with the list),'
      ' scaled by the window\'s log half-width / 0.01:')
for k, (lo, hi) in win.items():
    hw = 0.5 * math.log(hi / lo)
    f = hw / 0.01
    print(f'  {k}: log half-width {hw:.3f} (x{f:.1f}): expected chance hits {0.37 * f:.1f}-{0.42 * f:.1f} (range {0.17 * f:.1f}-{0.58 * f:.1f}); observed {len(hits[k])}')
# self-calibrated: the list's non-unit values, log-uniform over their own span
nonunit = [v for _, v in items if abs(v - 1) > 1e-12 and 1e-3 < v < 1e2]
span = math.log(max(nonunit) / min(nonunit))
for k, (lo, hi) in win.items():
    p = math.log(hi / lo) / span
    print(f'  self-calibrated {k}: P(one log-uniform value in window) = {p:.3f}; expected {p * len(nonunit):.1f} of {len(nonunit)} non-unit values; observed {sum(1 for v in nonunit if lo <= v <= hi)}')
print('\nSimple fractions p/q in each window:')
for qmax in (10, 12):
    for k, (lo, hi) in win.items():
        fr = sorted({Fraction(p, q) for q in range(1, qmax + 1) for p in range(1, q) if lo <= p / q <= hi})
        print(f'  q <= {qmax}, {k}: {len(fr)}: ' + ', '.join(str(f) for f in fr))
