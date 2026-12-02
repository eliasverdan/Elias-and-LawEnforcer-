"""Referee: band-entry lambda_N for the two in-band grid patterns not covered by k3_scan.py ((0.4, D), (0.5, D) at
Lambda_b = 1e16), and M_WR(lambda_N) up to 30 at Lambda_b = 1e17 for the lowest-M_WR pattern (0.5681, D)."""
import sys, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_variants as V
import ref_rg_gw as R
from scipy.optimize import brentq
one = lambda v: R.beta_up(v)
for fm in (0.4, 0.5):
    m1 = V.gw_with(one, fm, 'D', 1e16, 1.0)['MWR']
    e = brentq(lambda l: math.log(V.gw_with(one, fm, 'D', 1e16, l)['MWR'] / R.BAND[1]), 0.3, 3.0, xtol=1e-4)
    print(f'Lb 1e16, f {fm} D: M_WR(lambda_N = 1) {m1:.4e}; band entered at lambda_N = {e:.4f}', flush=True)
for Lb in (3e16, 1e17):
    row = []
    for l in (1.0, 3.0, 10.0, 30.0):
        row.append(f'{l}: {V.gw_with(one, 0.5681, "D", Lb, l)["MWR"]:.3e}')
    print(f'Lb {Lb:.0e}, f 0.5681 D: M_WR by lambda_N ' + ', '.join(row), flush=True)
