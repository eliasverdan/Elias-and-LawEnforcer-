# Referee scratch: STRUCTURE ONLY (keys, counts, sign counts). No mass value is printed or used.
import json, pathlib
SR = pathlib.Path(__file__).resolve().parents[3]
d = json.loads((SR / 'results/bau_run_run1.json').read_text(encoding='utf-8'))
print('bau_run_run1 top keys:', sorted(d.keys())[:40])
print('cards:', sorted(d['cards'].keys()))
c = d['cards']['T0-P(real)|H2']
print('card keys:', sorted(c.keys()))
print('summary keys:', sorted(c['summary'].keys()))
e = c['exact'][0]
print('exact entry keys:', sorted(e.keys()))
R_THR = 6.00e-10 / 6.12e-10
def vre(x):
    v = x.get("vt")
    return v["re"] if isinstance(v, dict) else float(v)
print("vt field type of first entry:", type(e.get("vt")).__name__, sorted(e["vt"].keys()) if isinstance(e.get("vt"), dict) else "")
def strict(e):
    p = bool(e.get('accepted')) and e['R_lo'] >= R_THR and e['R_core_lo'] >= R_THR / 2 and not e['DL2']
    return bool(p and e.get('hierarchical') and e['Delta'] <= 10.0)
for key in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    ex = d['cards'][key]['exact']
    st = [x for x in ex if strict(x)]
    nneg = sum(1 for x in st if vre(x) < 0)
    print(key, 'n exact', len(ex), 'strict', len(st), 'frozen', d['cards'][key]['summary'].get('n_passing_strict'), 'strict with vt<0:', nneg)
d2 = json.loads((SR / 'results/bau_sign_run_run1.json').read_text(encoding='utf-8'))
print('bau_sign top keys:', sorted(d2.keys())[:40])
jobs = sorted(d2['jobs'].keys())
print('jobs:', jobs)
tot = 0
for k in jobs:
    if not k.startswith(('S|', 'S-profile bin ')):
        continue
    j = d2['jobs'][k]
    st = [x for x in j.get('exact', []) if strict(x)]
    nneg = sum(1 for x in st if vre(x) < 0)
    tot += len(st)
    print('  %-28s strict %3d frozen %s vt<0 %d' % (k, len(st), j['summary'].get('n_passing_strict'), nneg))
print('BAU-S total strict (S + profile):', tot)
# duplicates across jobs (identity of M triples) -- count only
seen = {}
dup = 0
allM = []
for key in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    for x in d['cards'][key]['exact']:
        if strict(x): allM.append(tuple(x['M']))
for k in jobs:
    if k.startswith(('S|', 'S-profile bin ')):
        for x in d2['jobs'][k].get('exact', []):
            if strict(x): allM.append(tuple(x['M']))
print('set (b) entries', len(allM), 'distinct M triples', len(set(allM)))
