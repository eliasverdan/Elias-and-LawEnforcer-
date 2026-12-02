"""Item 10 (D1): the (y, s) fixed point at H*'s boundary b (a_H b^) found by GL-HE's plain iteration (y, s) <- fit(y, s)
and by Broyden's method, both the referee's own code (rb_fp), from the same perturbed start (y_H x 1.03, s_H x 0.97);
tolerance |f(x) - x|_1 < 1e-10. Usage: python rb9_fp_plain.py -> rb9_fp_plain.json"""
import sys, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_fp as FP

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
SV = FP.Solver(S, ix, be, st, H['Lb'], rc['sig'])
b = {int(k): v for k, v in rc['b_nonzero'].items()}
y0, s0 = rc['y'] * 1.03, rc['s'] * 0.97
res = {}
# plain iteration
y, s = y0, s0; hist = []
for it in range(80):
    lf = SV.fmap(y, s, b)
    dy, ds = lf['y'] - y, lf['s'] - s
    hist.append((it, y, s, abs(dy) + abs(ds), lf['RG']))
    if abs(dy) + abs(ds) < 1e-10:
        break
    y, s = lf['y'], lf['s']
res['plain'] = dict(y=y, s=s, RG=lf['RG'], iters=len(hist), last_res=hist[-1][3],
                    contraction=[hist[k + 1][3] / hist[k][3] for k in range(min(6, len(hist) - 1))])
R.log(f'plain: {len(hist)} evaluations; y {y:.12f} s {s:.12f} RG {lf["RG"]:+.3e}; contraction per step '
      f'{np.round(res["plain"]["contraction"], 3).tolist()}')
n0 = SV.nev
lfb, why = SV.fixed_point(b, y0, s0, tol=1e-10, itmax=40)
res['broyden'] = dict(y=lfb['x'][0], s=lfb['x'][1], RG=lfb['RG'], evaluations=SV.nev - n0, why=why)
R.log(f'Broyden: {SV.nev - n0} evaluations; y {lfb["x"][0]:.12f} s {lfb["x"][1]:.12f} RG {lfb["RG"]:+.3e}')
res['diff'] = dict(y=abs(res['plain']['y'] - res['broyden']['y']), s=abs(res['plain']['s'] - res['broyden']['s']))
res['record'] = dict(y=rc['y'], s=rc['s'], dy=abs(res['broyden']['y'] - rc['y']), ds=abs(res['broyden']['s'] - rc['s']))
R.log(f'plain vs Broyden: dy {res["diff"]["y"]:.2e} ds {res["diff"]["s"]:.2e}; Broyden vs record (record integrator RK45 '
      f'rtol 1e-9): dy {res["record"]["dy"]:.2e} ds {res["record"]["ds"]:.2e}')
R.jdump(res, HERE / 'rb9_fp_plain.json')
