"""At the reference (lambda_N 1e4, F_UV 100): (1) the grid points GL-Z booked RUNAWAY for Z-A D F(0.5) (8) and Z-F (1):
is there a D5 zero before the stop? (2) The upper edge of Z-A D F(0.5)'s reference window by my own brentq."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import rz_common as R
import rz_point as P

ctx = P.Ctx(); fit = R.gr.fit_F(0.5)
grid = list(np.logspace(14, math.log10(2.4e18), 41))
POLE = (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))
GLZ = HERE.parents[1] / 'glz'
ref = {}
for f in sorted(GLZ.glob('glz_run_REF_w*.jsonl')):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        ref[(r['variant'], r['pattern'], r['fit'])] = r
out = {}
for key, mk in ((('ZA', 'D', 'F:0.5'), lambda Lb: P.traj_ZA(ctx, Lb, 'D', fit, 100.0)),
                (('ZF', 'S', None), lambda Lb: P.traj_ZF(ctx, Lb, 100.0, ratios=POLE))):
    r = ref[key]
    pts = [g['Lb'] for g, s in zip(r['grid'], r['status']) if s == 'RUNAWAY']
    rows = []
    for Lb in pts:
        tr = mk(Lb)
        p, sol = P.gw(ctx, tr, Lb, 1e4)
        rows.append(dict(Lb=Lb, zero=p.get('mustar_over_Lb'), stop=p['stop_over_Lb'], w1=p['w1'],
                         MWR_over_mR=(p.get('MWR') or float('nan')) / R.MR))
        print(f"{key} REF RUNAWAY point {Lb:.4e}: D5 zero at {p.get('mustar_over_Lb')} Lambda_b, stop {p['stop_over_Lb']:.5f}; "
              f"W1 {p['w1']}, M_WR/m_R {rows[-1]['MWR_over_mR']:.3f}", flush=True)
    out[str(key)] = rows


def lnM(x):
    tr = P.traj_ZA(ctx, math.exp(x), 'D', fit, 100.0)
    p, _ = P.gw(ctx, tr, math.exp(x), 1e4)
    return math.log(p['MWR']) - math.log(1.7 * R.MR)


Lhi = math.exp(brentq(lnM, math.log(1.2447e15), math.log(1.30e15), xtol=1e-7))
print(f'Z-A D F(0.5) reference window upper edge (mine): {Lhi:.6e} (GL-Z 1.2462438e15)', flush=True)
out['L_hi'] = Lhi
json.dump(out, open(HERE / 'rz_refpoints_output.json', 'w'), indent=1, default=float)
