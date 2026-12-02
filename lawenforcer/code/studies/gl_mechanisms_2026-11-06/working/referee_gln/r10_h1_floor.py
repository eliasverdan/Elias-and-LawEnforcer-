"""Referee GL-N: the lightest admitted (vt > 0) strict pass per history, over every triplet-content set of the record
(Test BAU run 1 T0-P(real) and V3, Test BAU-E e1, Test BAU-S all jobs except V4-S, Test BAU-D). Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, pathlib, sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def num(v):
    return float(v) if isinstance(v, str) and v in ('inf', '-inf', 'nan') else v
def strict(e):
    if not e.get('accepted'): return False
    p = num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
    return bool(p and e.get('hierarchical') and num(e['Delta']) <= 10.0)
best = {'H1': [], 'H2': []}
d = json.loads((RES / 'bau_run_run1.json').read_text(encoding='utf-8'))
for k in ('T0-P(real)|H1', 'T0-P(real)|H2', 'V3 delta,s23 free T0-P|H1', 'V3 delta,s23 free T0-P|H2'):
    best[k[-2:]] += [('BAU1 ' + k, e) for e in d['cards'][k]['exact']]
de = json.loads((RES / 'bau_edge_run_run1.json').read_text(encoding='utf-8'))
for k, j in de['e1'].items():
    best[k[-2:]] += [('BAUE ' + k, e) for e in j['exact']]
d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
for k, j in d2['jobs'].items():
    if k.startswith('V4-S'): continue
    best[k[-2:]] += [('BAUS ' + k, e) for e in j.get('exact', [])]
dd = json.loads((RES / 'bau_delta_run_run1.json').read_text(encoding='utf-8'))
for k, j in dd['jobs'].items():
    best[k[-2:]] += [('BAUD ' + k, e) for e in j.get('exact', [])]
for h in ('H1', 'H2'):
    adm = sorted([(max(e['M']), k) for k, e in best[h] if strict(e) and e['sgn'] > 0])
    say('%s: %d admitted strict passes; lightest M_3: %s' % (h, len(adm), '; '.join('%.4g (%s)' % a for a in adm[:4])))
    pin = sorted([(max(e['M']), k) for k, e in best[h] if strict(e) and e['sgn'] > 0
                  and not ('V3' in k or k.startswith('BAUD'))])
    say('   at the pinned angles only (no V3, V3-S, BAU-D): lightest %s' % ('; '.join('%.4g (%s)' % a for a in pin[:3])))
(pathlib.Path(__file__).with_name('r10_h1_floor_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
