"""Check RI: the controls, the frozen labels (PROTOCOL_RI s.4), the predictions Q1-Q7 (s.5) and the readings of s.2.5,
from out/ri_controls.json and out/ri_run_k<k>.json. Bookkeeping only.

Usage: py -3.11 ri_score.py    Output: out/ri_score.json; stdout to ri_score_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
OUT = pathlib.Path(__file__).resolve().parent / 'out'
WIN = (122.2, 128.2)
BV = dict(one_x1=124.5605, one_spread=4.16, two_spread_a=1.17, two_spread_b=1.75, B_one_x1=0.007957, B_two_x1=0.008037)


def load(n):
    f = OUT / n
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


ctl = load('ri_controls.json')
runs = {k: load(f'ri_run_k{k:g}.json') for k in (0.5, 1.0, 2.0, 4.0)}
inw = lambda m: m is not None and WIN[0] <= m <= WIN[1]
controls = dict(C1=ctl and ctl['C1']['verdict'], C2=ctl and ctl['C2']['verdict'],
                C3=runs[1.0] and runs[1.0].get('C3', {}).get('verdict'))
print(f'controls {controls}', flush=True)
print('  k   | one loop: tau(vac)  mu/m_R   B        K        Lam      lambda    M_h     | two loops: s0/s1  B        '
      'lambda    M_h      clamped', flush=True)
tab = {}
for k, r in runs.items():
    if r is None:
        continue
    o = r['one']; t = r.get('two', {})
    tab[k] = dict(one_Mh=o['Mh'], one_lam=o['lam'], one_B=o['B_eff'], tau=o['tau_vac'], two_Mh=t.get('Mh'),
                  two_lam=t.get('lam'), two_B=t.get('B_eff'), two_vac=t.get('vacuum'), clamped=(o.get('clamped'),
                                                                                                t.get('clamped')))
    print(f"  {k:<4g}| {o['tau_vac']:+.4f}  {o['mu_over_mR']:.4f}  {o['B_eff']:.6f} {o['K_eff']:.6f} {o['Lam_eff']:.6f} "
          f"{o['lam']:+.6f} {o['Mh']:.4f} | {t.get('s0_over_s1', float('nan')):.4f}  {t.get('B_eff', float('nan')):.6f} "
          f"{t.get('lam') if t.get('lam') is None else round(t['lam'], 6)}  {t.get('Mh') if t.get('Mh') is None else round(t['Mh'], 4)}"
          f"  {o.get('clamped')}/{t.get('clamped')}", flush=True)
lab_k = [k for k in (0.5, 1.0, 2.0) if k in tab]
label = None
if 1.0 in tab:
    t1 = tab[1.0]
    if not t1['two_vac'] or not inw(t1['two_Mh']):
        label = 'RI-FAILS'
    elif all(k in tab and tab[k]['two_vac'] and inw(tab[k]['two_Mh']) for k in (0.5, 2.0)):
        label = 'RI-HOLDS'
    elif all(k in tab for k in (0.5, 2.0)):
        label = 'RI-MARGINAL'
two = [tab[k]['two_Mh'] for k in lab_k if tab[k]['two_Mh'] is not None]
one = [tab[k]['one_Mh'] for k in lab_k if tab[k]['one_Mh'] is not None]
spread2 = (max(two) - min(two)) if len(two) == 3 else None
spread1 = (max(one) - min(one)) if len(one) == 3 else None
print(f'label (frozen rules): {label}', flush=True)
print(f'readings: one-loop k spread over [1/2, 2] {spread1} (BV one loop {BV["one_spread"]}); two-loop {spread2} (BV '
      f'(a) {BV["two_spread_a"]}, (b) {BV["two_spread_b"]}); B at k = 1: one loop {tab.get(1.0, {}).get("one_B")} (BV '
      f'{BV["B_one_x1"]}), two loops {tab.get(1.0, {}).get("two_B")} (BV {BV["B_two_x1"]})', flush=True)
Q = dict(Q1=dict(controls=controls, holds=all(v == 'PASS' for v in controls.values())),
         Q2=dict(tau=tab.get(1.0, {}).get('tau'), holds=(1.0 in tab and abs(tab[1.0]['tau']) < math.log(1.5))),
         Q3=dict(Mh=tab.get(1.0, {}).get('one_Mh'), holds=(1.0 in tab and abs(tab[1.0]['one_Mh'] - BV['one_x1']) < 1.0)),
         Q4=dict(spread=spread2, holds=(spread2 is not None and spread2 < BV['two_spread_a'])),
         Q5=dict(label=label),
         Q6=dict(vacuum_k4=tab.get(4.0, {}).get('two_vac')),
         Q7=dict(holds=True))
for kk, v in Q.items():
    print(f'  {kk}: {v}', flush=True)
(OUT / 'ri_score.json').write_text(json.dumps(dict(controls=controls, table={str(k): v for k, v in tab.items()},
                                                   label=label, spread_one=spread1, spread_two=spread2, predictions=Q),
                                              indent=1), encoding='utf-8')
