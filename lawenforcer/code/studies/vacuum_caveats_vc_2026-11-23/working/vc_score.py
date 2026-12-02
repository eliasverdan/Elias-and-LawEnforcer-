"""Check VC: the controls, the frozen labels (PROTOCOL_VC s.2.5 and s.3.5) and the predictions Q1-Q9 (s.5), from
out/vc_controls.json, out/vc_t_x<x>_<conv>.json and out/vc_h.json, with the record's history facts of PROTOCOL_VC s.3.4
(RECORD below, copied from the protocol). Bookkeeping only.

Usage: py -3.11 vc_score.py    Output: out/vc_score.json; stdout to vc_score_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
OUT = pathlib.Path(__file__).resolve().parent / 'out'
MR = 4.518e13
S_CRIT = 4 * math.log(6.62e41 * MR)
# PROTOCOL_VC s.3.4: what the record fixes for the benchmark's history (GeV; None = not fixed by the record)
RECORD = dict(T_RH=5.617e8, T_max=None, H_inf=None)


def load(n):
    f = OUT / n
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


ctl = load('vc_controls.json')
T = {(x, c): load(f'vc_t_x{x:g}_{c}.json') for x in (0.5, 1.0, 2.0) for c in ('H', 'F')}
Hh = load('vc_h.json')
controls_pass = bool(ctl and ctl.get('all_pass'))
print(f'controls: {controls_pass}', flush=True)
rows = {}
for k, d in T.items():
    if d is None or 'T2' not in d or 'S_lower' not in d['T2']:
        continue
    rows[k] = dict(ratio=d['T1']['deepest']['ratio'], s_tv=d['T1']['deepest']['s'], lam_min=d['T2']['lam_min'],
                   S_lower=d['T2']['S_lower'], S_upper=d.get('T3', {}).get('S_upper'))
    print(f"x {k[0]:<4g} {k[1]}: deepest V/V_fv {rows[k]['ratio']:.4f} (s {rows[k]['s_tv']:+.4f}); lambda~_min "
          f"{rows[k]['lam_min']:+.5f}; S_lower {rows[k]['S_lower']:.1f}; S_upper {rows[k]['S_upper']}", flush=True)
label_T = None
if len(rows) == 6:
    if all(r['S_lower'] >= 1.25 * S_CRIT for r in rows.values()):
        label_T = 'VC-T-SAFE'
    elif rows[(1.0, 'H')]['S_upper'] is not None and rows[(1.0, 'H')]['S_upper'] < 0.8 * S_CRIT:
        label_T = 'VC-T-FAILS'
    else:
        label_T = 'VC-T-OPEN'
print(f'label T (frozen rules): {label_T}  (S_crit {S_CRIT:.1f}; SAFE needs S_lower >= {1.25 * S_CRIT:.1f} everywhere)',
      flush=True)
label_H = None
cond = {}
if Hh is not None and 'H4' in Hh:
    Tsp = Hh['H2'].get('T_sp_D5')
    Tsp_GeV = Tsp * MR if Tsp else math.inf
    Tmax = Hh['H4']['T_max_bound_GeV']
    S3T = Hh['H2']['kappa']['S3_over_T_estimate']
    BHM = Hh['H3']['B_HM_light_estimate']
    HD5 = Hh['H3']['H_D5']
    lost_first = not Hh['H3']['D5_branch'][0]['D5']
    HM = Hh['H3']['mirror_barrier']['H_M']
    cond = dict(T_sp_D5_GeV=Tsp_GeV, T_max_bound_GeV=Tmax, S3_over_T=S3T, B_HM=BHM, H_D5=HD5, H_M=HM,
                D5_lost_at_first_H=lost_first)
    viol = []
    if Tmax >= Tsp_GeV:
        viol.append(f'T_max,bound {Tmax:.3e} >= T_sp,D5 {Tsp_GeV:.3e}')
    if BHM < 180:
        viol.append(f'B_HM {BHM:.1f} < 180')
    if S3T < 150:
        viol.append(f'S_3/T estimate {S3T:.1f} < 150')
    if lost_first:
        viol.append('D5 branch lost at H = 0.02 m_R')
    if viol:
        label_H = 'VC-H-VIOLATED'
    elif Tmax <= Tsp_GeV / 2 and (HD5 is None or HM >= HD5):
        label_H = 'VC-H-MET'
    else:
        label_H = 'VC-H-CONDITIONAL'
    cond['violations'] = viol
    print(f'conditions: {cond}', flush=True)
print(f'label H (frozen rules): {label_H}', flush=True)
r1 = rows.get((1.0, 'H'), {})
d1 = T[(1.0, 'H')]['T1']['deepest'] if T.get((1.0, 'H')) else None
deeper = bool(d1 and d1['ratio'] > 1 and d1['s'] < 0.05 * T[(1.0, 'H')]['fv']['s0'])
Q = dict(Q1=controls_pass,
         Q2a=deeper, Q2b=bool(deeper and d1['ratio'] > 2.30),
         Q3a=bool(r1 and -0.03 <= r1['lam_min'] <= -0.008), Q3b=bool(r1 and r1['S_lower'] > 1000),
         Q4=label_T, Q5=bool(r1 and r1['S_upper'] is not None and r1['S_upper'] < 2636),
         Q6=bool(Hh and Hh['H2'].get('T_sp_D5') is not None and 0.1 <= Hh['H2']['T_sp_D5'] <= 0.6),
         Q7=bool(Hh and Hh['H3'].get('H_D5') is not None and abs(Hh['H3']['H_D5'] / Hh['H3']['H_GLI'] - 1) <= 0.3),
         Q8=label_H, Q9=True)
for k, v in Q.items():
    print(f'  {k}: {v}', flush=True)
(OUT / 'vc_score.json').write_text(json.dumps(dict(controls_pass=controls_pass, rows={f'{k[0]:g}_{k[1]}': v for k, v in
                                                                                       rows.items()},
                                                   label_T=label_T, label_H=label_H, conditions=cond, record=RECORD,
                                                   predictions=Q, S_crit=S_CRIT), indent=1, default=str),
                                   encoding='utf-8')
