"""rc5_margin.py -- the registered 'margin' (PROTOCOL sec. 5: largest S_R / (-sum_b b1_Rb alphahat_b) over all solutions)
recomputed from the A2 checkpoint for the bases, with the grid point where it occurs, and the same ratio restricted to
alphahat = (0, 1/2, 1/2). Reads ../working/spsf_a2_checkpoint.jsonl only.
Run:  python -u rc5_margin.py > rc5_margin_out.txt
"""
import json
import pathlib
from fractions import Fraction as Fr

import rc_lib as L

grid = [(i / 6, j / 6, (6 - i - j) / 6) for i in range(7) for j in range(7 - i)]
fam = [(('4', 2, 1), 3), (('4b', 1, 2), 3)]
DR, DLs, PHI = (('10', 1, 3), 2), (('10b', 3, 1), 2), (('1', 2, 2), 2)
B1 = {'B0': L.exact_b(fam, [DR, DLs, PHI])[1], 'BSr': L.exact_b(fam, [DR, DLs, PHI, (('15', 2, 2), 1)])[1],
      'BSc': L.exact_b(fam, [DR, DLs, PHI, (('15', 2, 2), 2)])[1]}
p = pathlib.Path(__file__).resolve().parent.parent / 'working' / 'spsf_a2_checkpoint.jsonl'
for ln in p.read_text(encoding='utf-8').splitlines():
    r = json.loads(ln)
    if r['label'] not in B1:
        continue
    b1 = B1[r['label']]
    best, best_mid = None, None
    for rho, v in r['rho'].items():
        for (g, mL, L4, LL, LR, y2) in v['sols']:
            if g >= len(grid):
                continue
            a = grid[g]
            two = -sum(float(b1[('R', b)]) * a[q] for q, b in enumerate(L.FACT))
            SR = LR - (-two)
            ratio = SR / two
            if best is None or ratio > best[0]:
                best = (ratio, rho, a, SR, two, mL)
            if g == 3 and (best_mid is None or ratio > best_mid[0]):
                best_mid = (ratio, rho, a, SR, two, mL)
    print(f"{r['label']}: largest S_R/two-loop over all A2 solutions = {best[0]:.3f} (rho {best[1]}, alphahat {best[2]},"
          f" S_R {best[3]:.3f}, two-loop {best[4]:.3f}, min L there {best[5]:.2f})")
    print(f"     at alphahat = (0, 1/2, 1/2) only: {best_mid[0]:.3f} (rho {best_mid[1]}, S_R {best_mid[3]:.3f}, "
          f"two-loop {best_mid[4]:.3f}, min L {best_mid[5]:.2f})")
