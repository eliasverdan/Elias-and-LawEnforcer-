"""Check IH: controls, labels and predictions, scored as frozen (PROTOCOL_IH s.3-s.5). Reads out/ih_xi.json and
out/ih_sm.json; computes nothing new.

Usage: py -3.11 ih_score.py    Output: out/ih_score.json; stdout to ih_score_run<N>_output.txt. Results go to NOTE.md, not
into this file.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ih_common as IC   # noqa: E402

XI = IC.load(IC.OUT / 'ih_xi.json')
SM = IC.load(IC.OUT / 'ih_sm.json')
cases = SM['cases']
cen = cases['central']
D = SM['D']
out = dict(provenance=IC.provenance(__file__, HERE / 'ih_common.py', IC.OUT / 'ih_xi.json', IC.OUT / 'ih_sm.json'))

# ---------------------------------------------------------------- controls
ctrl = dict(C1=bool(XI['C1']['PASS']),
            C2=bool(all(XI['x'][IC.key(x)]['C2']['PASS'] for x in IC.X_ALL)),
            C3=bool(SM['C3']['PASS']), C4=bool(SM['C4']['PASS']), C5=bool(XI['C5']['PASS']), C6=bool(SM['C6']['PASS']))
ctrl['ALL'] = all(ctrl.values())
out['controls'] = ctrl
print('controls:', ctrl)

# ---------------------------------------------------------------- labels
names = ['central'] + [f'V{i}' for i in range(1, 15)]
passes = {n: bool(cases[n]['pass_K1']) for n in names}
if not ctrl['ALL']:
    label = 'NO LABEL (a control failed)'
elif all(passes.values()):
    label = 'IH-SAFE'
elif not any(passes.values()):
    label = 'IH-VIOLATED'
else:
    label = 'IH-MARGINAL'
out['label'] = label
out['passes'] = passes
out['H_max'] = {n: cases[n]['H_max'] for n in names}
out['H_cl'] = {n: cases[n]['H_cl'] for n in names}
out['ratio_to_H_K1'] = {n: (cases[n]['H_max'] / IC.H_K1 if cases[n]['H_max'] else None) for n in names}
print(f'label: {label}')
fmt = lambda v, f='.4e': 'None' if v is None else format(v, f)
for n in names:
    c = cases[n]
    print(f'  {n:8s} {c["spec"]["desc"]:34s} H_max {fmt(c["H_max"])}  H_max/H_K1 '
          f'{fmt(out["ratio_to_H_K1"][n], ".4f")}  H_cl {fmt(c["H_cl"])}  pass {passes[n]}  {c["flags"]}')

# ---------------------------------------------------------------- predictions (s.5)
xe = XI['xi_eff']['two_x1']
d1 = XI['x']['1']['delta_thr']
hm = cen['H_max']
xr = D.get('xi_req')
Q = {}
Q['Q1'] = dict(claim='controls pass after debugging (85 %)', value=ctrl['ALL'], verdict=ctrl['ALL'])
Q['Q2'] = dict(claim='xi_eff(m_R) central in [-0.045, -0.020] (85 %)', value=xe['xi_eff'],
               verdict=-0.045 <= xe['xi_eff'] <= -0.020)
Q['Q3'] = dict(claim='|delta_thr(1)| < 0.005 (70 %)', value=d1, verdict=abs(d1) < 0.005)
Q['Q4'] = dict(claim='|xi(1e10) - xi(m_R)| < 0.005 central (90 %)', value=cen['xi_1e10'] - cen['xi_x'],
               verdict=abs(cen['xi_1e10'] - cen['xi_x']) < 0.005)
Q['Q5'] = dict(claim='Lambda_eff >= 3 Lambda_I central (60 %)', value=cen['Lambda_eff'] / cen['Lambda_I'],
               verdict=cen['Lambda_eff'] / cen['Lambda_I'] >= 3)
Q['Q6'] = dict(claim='central H_max in [1e9, 1e10] GeV (75 %)', value=hm, verdict=1e9 <= hm <= 1e10)
Q['Q7'] = dict(claim='central H_max > 1e9 GeV (70 %)', value=hm, verdict=hm > 1e9)
Q['Q8'] = dict(claim='central H_max < H_K1 (80 %)', value=hm / IC.H_K1, verdict=hm < IC.H_K1)
Q['Q9'] = dict(claim='label: VIOLATED 45 %, MARGINAL 50 %, SAFE 5 %', value=label,
               verdict={'IH-VIOLATED': 0.45, 'IH-MARGINAL': 0.50, 'IH-SAFE': 0.05}.get(label))
Q['Q10'] = dict(claim='needed m_phi / H in [2, 15] (65 %)', value=D['m_phi_over_Hmax'],
                verdict=2 <= D['m_phi_over_Hmax'] <= 15)
Q['Q11'] = dict(claim='xi_req in [-0.03, +0.03] (65 %)', value=xr if xr is not None else D.get('xi_req_note'),
                verdict=(-0.03 <= xr <= 0.03) if xr is not None else 'UNDEFINED')
r12 = cases['V12']['H_max'] / hm
Q['Q12'] = dict(claim='V12 moves H_max by < 20 % (80 %)', value=r12 - 1, verdict=abs(r12 - 1) < 0.2)
Q['Q13'] = dict(claim='nothing lowers the input count (99 %)', value='no input is added or removed by this check',
                verdict=True)
out['predictions'] = Q
for k, q in Q.items():
    print(f'{k}: {q["claim"]}: value {q["value"]}; {q["verdict"]}')

out['readings'] = dict(
    xi_eff={k: v['xi_eff'] for k, v in XI['xi_eff'].items()},
    delta_thr={k: v['delta_thr'] for k, v in XI['x'].items()},
    K2B_X={k: v['k2b']['K2B'] for k, v in XI['x'].items()},
    central=dict(H_max=hm, H_cl=cen['H_cl'], B_at_H_K1=cen['at_H_K1']['B'], at_H_K1=cen['at_H_K1'],
                 at_H_max=cen['at_H_max'], Lambda_I=cen['Lambda_I'], Lambda_eff=cen['Lambda_eff'],
                 xi_x=cen['xi_x'], xi_1e10=cen['xi_1e10'], Mh=cen['Mh']),
    D=D)
IC.save(IC.OUT / 'ih_score.json', out)
print('done')
