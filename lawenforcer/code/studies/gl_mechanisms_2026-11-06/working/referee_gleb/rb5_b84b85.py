"""Item 3: is the tuning in b84, b85 a fine tuning or a hierarchy? At H* (P1's H record), with the referee's own
fixed-point and amplitude solver (rb_fp): (V) H*'s own direction at a_H (validation: R_G ~ 0); (B) b84 = b85 = 0 exactly
(b86, b93 along H*'s direction), R_G(a) scanned and any root refined; (A) b85 = 0 only, root near a_H refined.
At each root: the record pieces with GL-HS's formula and with dK1 (rb_eval.evaluate).
Usage: python rb5_b84b85.py  -> rb5_b84b85.json"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV
import rb_fp as FP

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
SUB = [84, 85, 86, 93]
bhat = {k: v for k, v in zip(SUB, H['bhat'])}
aH = rc['a']; y0, s0 = rc['y'], rc['s']
SV = FP.Solver(S, ix, be, st, H['Lb'], rc['sig'])
res = {}
R.log(f'H*: a_H {aH:.10f}, bhat {bhat}')
# (V) validation at H*'s own point
lf, _ = SV.RG_of_a(bhat, aH, y0, s0)
res['V'] = dict(RG=lf['RG'], y=lf['y'], s=lf['s'], tb=lf['tb'], E=lf['Enorm'])
# (B) b84 = b85 = 0
bB = {86: bhat[86], 93: bhat[93]}
R.log('(B) b84 = b85 = 0: R_G(a) scan')
scan = []
for a in (aH, 1.5, 2.5, 4.0, 6.0):
    lfB, why = SV.RG_of_a(bB, a, y0, s0)
    scan.append(dict(a=a, why=why, **({} if lfB is None else dict(RG=lfB['RG'], y=lfB['y'], s=lfB['s'], tb=lfB['tb'],
                                                                     E=lfB['Enorm'], d=lfB['d'].tolist(), u=lfB['u'].tolist()))))
res['B_scan'] = scan
ok = [x for x in scan if 'RG' in x]
for x0, x1 in zip(ok, ok[1:]):
    if x0['RG'] * x1['RG'] < 0:
        R.log(f'(B) sign change between a = {x0["a"]} and {x1["a"]}: refining')
        a_r, lfr = SV.solve_amp(bB, x0['a'], x1['a'], x0['y'], x0['s'])
        if a_r is not None:
            o = EV.evaluate(S, ix, be, st, H['Lb'], lfr['x'][0], lfr['x'][1], rc['sig'], {k: a_r * v for k, v in bB.items()})
            res.setdefault('B_roots', []).append(dict(a=a_r, rec={k: o[k] for k in ('tb', 'Enorm', 'lam_h', 'K', 'Lam_h', 'B',
                                                     'MWR_over_mR', 'lam_GLHS', 'Mh_GLHS', 'dK1')}, variants=o['variants']))
        break
# (A) b85 = 0, b84 kept
bA = {84: bhat[84], 86: bhat[86], 93: bhat[93]}
R.log('(A) b85 = 0: root near a_H')
a_r, lfr = SV.solve_amp(bA, 0.9 * aH, 1.15 * aH, y0, s0)
if a_r is None:
    R.log(f'(A) no sign change on [0.9, 1.15] a_H: {lfr}')
    res['A'] = dict(fail=str(lfr)[:400])
else:
    o = EV.evaluate(S, ix, be, st, H['Lb'], lfr['x'][0], lfr['x'][1], rc['sig'], {k: a_r * v for k, v in bA.items()})
    res['A'] = dict(a=a_r, y=lfr['x'][0], s=lfr['x'][1],
                    rec={k: o[k] for k in ('tb', 'Enorm', 'lam_h', 'K', 'Lam_h', 'B', 'MWR_over_mR', 'lam_GLHS', 'Mh_GLHS',
                                           'stab_GLHS', 'dK1', 'phi_u', 'd')}, variants=o['variants'])
    R.log(f'(A) root a {a_r:.8f} (a/a_H {a_r / aH:.6f}); M_h (GL-HS formula) {o["Mh_GLHS"]}, with dK1 {o["variants"]["a"]["Mh"]}')
res['runs'] = SV.nev
R.jdump(res, HERE / 'rb5_b84b85.json')
R.log('done')
