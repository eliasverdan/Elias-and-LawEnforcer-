"""Scoping MD: the controls, the frozen labels (PROTOCOL_MD s.4) and the predictions Q1-Q9 (s.5), scored as written,
from out/md_controls.json, md_space.json, md_p1.json, md_chains_*.json, md_typ.json and md_d2.json. Bookkeeping only.

Usage: py -3.11 md_score.py    Output: out/md_score.json; stdout to md_score_run<N>_output.txt.
"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
OUT = pathlib.Path(__file__).resolve().parent / 'out'
WIN = (122.2, 128.2)


def load(n):
    f = OUT / n
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


ctl, sp, p1, typ, d2 = load('md_controls.json'), load('md_space.json'), load('md_p1.json'), load('md_typ.json'), load('md_d2.json')
ch = {w: load(f'md_chains_{w}.json') for w in ('attractor', 'u84', 'u85', 'u86', 'u93', 'K1')}
controls = dict(C1=ctl and ctl['C1']['verdict'], C2=ctl and ctl['C2']['verdict'], C3=ctl and ctl['C3']['verdict'],
                C4=p1 and p1.get('C4', {}).get('verdict'), C5=sp and sp['C5']['verdict'])
K1chk = ch['K1'] and ch['K1'].get('K1_check', {}).get('verdict')


def passes(rec):
    """every MD-DERIVED clause on a closed record: in the window, long-lived, ORDER holds."""
    return bool(rec and rec.get('in_window') and rec.get('long_lived') and rec.get('ORDER', {}).get('holds'))


P1 = (p1 or {}).get('P1', {})
derived = P1.get('verdict') == 'REALISED' and passes(P1)
ratio = sp['s1_over_s2'] if sp else None
att_runs = [r for r in ((ch['attractor'] or {}).get('runs', [])) if r.get('closed')]
attracted = (not derived) and ratio is not None and ratio >= 3 and any(passes(r) for r in att_runs)
label = 'MD-DERIVED' if derived else ('MD-ATTRACTED' if attracted else 'MD-NONE')
singles = {}
for w in ('u84', 'u85', 'u86', 'u93'):
    runs = (ch[w] or {}).get('runs', [])
    singles[w] = dict(closed=[r['sign'] for r in runs if r.get('closed')],
                      Mh=[(r['sign'], r['Mh_V0']) for r in runs if r.get('closed')],
                      y=[(r['sign'], r['y']) for r in runs if r.get('closed')])
n_noclose = sum(1 for w in singles if not singles[w]['closed'])
print(f'controls {controls}; K1 chain check {K1chk}', flush=True)
print(f"P1 (model P): {P1.get('verdict')}; y {P1.get('y')}; tan b {P1.get('tb')}; M_h V0 {P1.get('Mh_V0')} (own "
      f"{P1.get('Mh_V0_own')}); long-lived {P1.get('long_lived')}; in the window {P1.get('in_window')}; ORDER "
      f"{P1.get('ORDER', {}).get('holds')}", flush=True)
print(f"P2: s1/s2 {ratio}; attractor runs " + '; '.join(f"sign {r['sign']:+.0f}: y {r['y']:.6f} M_h {r['Mh_V0']:.4f} "
                                                        f"window {r['in_window']}" for r in att_runs), flush=True)
print('P3-P6: ' + '; '.join(f"{w} closed {v['closed']} M_h {v['Mh']} y {v['y']}" for w, v in singles.items()), flush=True)
if typ:
    print(f"T: P(all) {typ['P_all']:.4f}, P(fit) {typ['P_fit']:.4f}; usable {typ['usable']}; y quantiles {typ['y_quantiles']}",
          flush=True)
if d2:
    print(f"gauge-Yukawa reading: " + '; '.join(f"{kk} {v['g']:.6f} (y/g {v['y_over_g']:.4f}, in window {v['in_window']})"
                                                for kk, v in d2['reading'].items()), flush=True)
print(f'LABEL (frozen rules): {label}', flush=True)
allpass = all(v == 'PASS' for v in controls.values())
Q = dict(Q1=dict(holds=allpass, controls=controls),
         Q2=dict(note='desk (D1): the D5 vacuum preserves PQ; scored in the NOTE'),
         Q3=dict(fit_exists=(p1 or {}).get('P1a', {}).get('status') == 'CONVERGED', in_window=bool(P1.get('in_window'))),
         Q4=dict(ratio=ratio, holds=(ratio is not None and ratio < 3)),
         Q5=dict(n_without_closed_fit=n_noclose, holds=n_noclose >= 3),
         Q6=dict(P_all=typ and typ['P_all'], holds=bool(typ and typ['P_all'] < 0.05)),
         Q7=dict(label=label),
         Q8=dict(gL_in_window=d2 and d2['reading']['gL']['in_window']),
         Q9=dict(holds=(label != 'MD-DERIVED')))
for kk, v in Q.items():
    print(f'  {kk}: {v}', flush=True)
(OUT / 'md_score.json').write_text(json.dumps(dict(controls=controls, K1_check=K1chk, label=label, P1=P1,
                                                   s1_over_s2=ratio, attractor=att_runs, singles=singles,
                                                   T=typ and {kk: typ[kk] for kk in ('P_all', 'P_fit', 'usable',
                                                                                     'y_quantiles', 'n_fit')},
                                                   gauge_yukawa=d2 and d2['reading'], predictions=Q), indent=1),
                                   encoding='utf-8')
