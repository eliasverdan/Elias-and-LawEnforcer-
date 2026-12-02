"""Check IH-R: controls, label and predictions, scored as frozen (PROTOCOL_IHR s.3-s.5). Reads out/ihr_xi.json and
out/ihr_sm.json; computes nothing new.

Usage: py -3.11 ihr_score.py    Output: out/ihr_score.json; stdout to ihr_score_run<N>_output.txt. Results go to NOTE.md,
not into this file.
"""
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ihr_common as HC   # noqa: E402

XI = HC.load(HC.OUT / 'ihr_xi.json')
SM = HC.load(HC.OUT / 'ihr_sm.json')
K = [HC.key(k) for k in HC.K_ALL]
out = dict(provenance=HC.provenance(__file__, HERE / 'ihr_common.py', HC.OUT / 'ihr_xi.json', HC.OUT / 'ihr_sm.json'))

ctrl = dict(C1=bool(SM['C1']['PASS']), C2=bool(all(SM['k'][k]['C2']['PASS'] for k in K)),
            C3=bool(all(XI['k'][k]['C3']['PASS'] for k in K)))
ctrl['ALL'] = all(ctrl.values())
out['controls'] = ctrl
print('controls:', ctrl)

p = {k: bool(SM['k'][k]['passes']) for k in K}
if not ctrl['ALL']:
    label = 'NO LABEL (a control failed)'
elif all(p.values()):
    label = 'IHR-HOLDS'
elif p['1']:
    label = 'IHR-MARGINAL'
else:
    label = 'IHR-FAILS'
out['label'] = label
out['passes'] = p
print(f'label: {label}')
for k in K:
    s = SM['k'][k]
    print(f'  k = {k}: M_h {s["Mh"]:.3f}, xi_eff {s["xi_eff"]:+.5f}, H_max {s["H_max"]:.4e} ({s["ratio"]:.3f} H_K1), '
          f'pass {p[k]}')

x1 = SM['k']['1']
Q = {}
Q['Q1'] = dict(claim='controls pass after debugging (85 %)', value=ctrl['ALL'], verdict=ctrl['ALL'])
Q['Q2'] = dict(claim='xi_eff at k = 1 in [-0.060, -0.040] (75 %)', value=x1['xi_eff'],
               verdict=-0.060 <= x1['xi_eff'] <= -0.040)
dt = {k: XI['k'][HC.key(k)]['delta_thr'] for k in HC.K_ALL}
Q['Q3'] = dict(claim='delta_thr in the three ranges (75 %)', value=dt,
               verdict=all(HC.Q3_RANGES[k][0] <= dt[k] <= HC.Q3_RANGES[k][1] for k in HC.K_ALL))
Q['Q4'] = dict(claim='H_max >= H_K1 at k = 1 (75 %)', value=x1['ratio'], verdict=p['1'])
Q['Q5'] = dict(claim='H_max < H_K1 at k = 1/2 (80 %)', value=SM['k']['0.5']['ratio'], verdict=not p['0.5'])
Q['Q6'] = dict(claim='H_max >= H_K1 at k = 2 (75 %)', value=SM['k']['2']['ratio'], verdict=p['2'])
Q['Q7'] = dict(claim='label: MARGINAL 60 %, FAILS 25 %, HOLDS 15 %', value=label,
               verdict={'IHR-MARGINAL': 0.60, 'IHR-FAILS': 0.25, 'IHR-HOLDS': 0.15}.get(label))
Q['Q8'] = dict(claim='H_max / H_K1 at k = 1 in [1.2, 2.5] (65 %)', value=x1['ratio'],
               verdict=1.2 <= x1['ratio'] <= 2.5)
wi = {nm: x1['readings'][nm]['ratio'] for nm in HC.WAY_I}
Q['Q9'] = dict(claim='at k = 1 every way-(i) variation passes (60 %)', value=wi, verdict=all(v >= 1 for v in wi.values()))
Q['Q10'] = dict(claim='nothing lowers the input count (99 %)', value='no input is added or removed by this check',
                verdict=True)
out['predictions'] = Q
for kq, q in Q.items():
    print(f'{kq}: {q["claim"]}: value {q["value"]}; {q["verdict"]}')
HC.save(HC.OUT / 'ihr_score.json', out)
print('done')
