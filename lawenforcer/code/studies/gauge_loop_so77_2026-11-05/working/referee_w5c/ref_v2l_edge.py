"""Referee W5C: V-2L (two-loop PS gauge running, W5 referee's UpRun(loops=2)) lower window edge for two cases,
class-N step c = -2.5, M_b = 8.6312e14, lambda_N = 300; compared with W5C's D2 (w5/w5c_edge_run1_output.txt) and with
W6's corrected scales (1.357 f, soft 1.919 f). Read-only import of working/referee_w5/ref_common.py (python -B)."""
import sys, math, json, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'working' / 'referee_w5'))
import ref_common as rc
Mb = 8.6312e14; f = math.sqrt(2) * Mb / 0.55552; T = np.array([4.0, 6.0, 6.0])
def crosses(case, Lb):
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb, db=-2.5 * T, loops=2, t_end=math.log(3e16))
    return rc.flow(up, Lb, 300.0, facs=(1.0,))
out = {}
for case, w5c in (((1e-5, 'H'), 6.4796e15), ((0.5681, 'D'), 7.4738e15)):
    lo, hi = 4.0e15, 2.0e16
    assert not crosses(case, lo)['crossing'] and crosses(case, hi)['crossing']
    for _ in range(16):
        mid = math.sqrt(lo * hi)
        if crosses(case, mid)['crossing']: hi = mid
        else: lo = mid
    r = crosses(case, 3.5 * f)
    m35 = r['MWR']['mu*'] / rc.MR if r['crossing'] and r['MWR'] else None
    print(f'V-2L {case}: edge {hi:.4e} = {hi / f:.3f} f (W5C D2 {w5c:.4e}); /1.919 f = {hi / (1.919 * f):.3f}, '
          f'/1.357 f = {hi / (1.357 * f):.3f}; M_WR at 3.5 f = {m35}')
    out[str(case)] = dict(edge=hi, in_f=hi / f, MWR_35f=m35)
json.dump(out, open(HERE / 'ref_v2l_edge_output.json', 'w'), indent=1)
print('done')
