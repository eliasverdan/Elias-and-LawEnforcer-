"""Item 7 (continued): the in-domain screen sign change of rb6_one.py along the single invariant j = 86 (b = a e_86,
sign +), solved self-consistently with the referee's own solver (rb_fp): R_G(a) at the fixed point on a grid around
the screen root a ~ 0.0232, any sign change refined, then the record pieces (rb_eval.evaluate; GL-HS's formula and
with dK1). Usage: python rb6b_j86.py [sign] -> rb6b_j86_<sign>.json"""
import sys, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV
import rb_fp as FP

sg = int(sys.argv[1]) if len(sys.argv) > 1 else 1
HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
SV = FP.Solver(S, ix, be, st, H['Lb'], rc['sig'])
bh = {86: float(sg)}
res = dict(sign=sg, scan=[])
grid = [0.0215, 0.0225, 0.0229, 0.0232, 0.0235, 0.0240, 0.0250, 0.0270]
prev = None; root = None
for a in grid:
    lf, why = SV.RG_of_a(bh, a, rc['y'], rc['s'])
    row = dict(a=a, why=why)
    if lf is not None:
        row.update(RG=lf['RG'], y=lf['y'], s=lf['s'], tb=lf['tb'], E=lf['Enorm'], lam_h=lf['lam_h'], eig=lf['eig'].tolist())
    res['scan'].append(row)
    if lf is not None and prev is not None and prev[1]['RG'] * lf['RG'] < 0 and root is None:
        a_r, lfr = SV.solve_amp(bh, prev[0], a, *prev[1]['x'])
        if a_r is not None:
            root = (a_r, lfr)
    if lf is not None:
        prev = (a, lf)
if root is not None:
    a_r, lfr = root
    o = EV.evaluate(S, ix, be, st, H['Lb'], lfr['x'][0], lfr['x'][1], rc['sig'], {86: sg * a_r})
    res['root'] = dict(a=a_r, y=lfr['x'][0], s=lfr['x'][1], RG=lfr['RG'],
                       rec={k: o[k] for k in ('tb', 'Enorm', 'lam_h', 'M4_eig', 'K', 'Lam_h', 'B', 'MWR_over_mR', 'lam_GLHS',
                                              'Mh_GLHS', 'stab_GLHS', 'dK1', 'phi_u', 'd', 'two_field')},
                       variants=o['variants'])
    R.log(f'root a {a_r:.8f}: tb {o["tb"]:.5f} |E| {o["Enorm"]:.5f} K {o["K"]:.5f} Lam_h {o["Lam_h"]:.5f} MWR/mR '
          f'{o["MWR_over_mR"]}; GL-HS lambda {o["lam_GLHS"]:+.5f} M_h {o["Mh_GLHS"]}; with dK1 {o["variants"]["a"]["Mh"]}')
else:
    R.log('no self-consistent sign change on the grid')
res['runs'] = SV.nev
R.jdump(res, HERE / f'rb6b_j86_{"p" if sg > 0 else "m"}.json')
