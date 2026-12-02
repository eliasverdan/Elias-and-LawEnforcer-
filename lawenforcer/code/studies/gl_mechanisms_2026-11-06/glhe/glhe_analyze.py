"""GL-HE analysis (frozen rules s.4, tuning s.3.5). Usage: python glhe_analyze.py -> glhe_analysis.json"""
import sys, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
WIN = (122.2, 128.2)


def c13(r):
    return bool(r and r.get('S3') and (r.get('ORDER') or {}).get('ok') and r.get('band'))


def mh(r):
    return ((r or {}).get('match') or {}).get('Mh')


A = json.load(open(OUT / 'A.json'))
res = dict(A=dict(C13=c13(A), all=A.get('all'), Mh=mh(A), Enorm=A.get('Enorm'), b=A.get('b_nonzero'), y=A.get('y'),
                  s=A.get('s'), tb=A.get('tb'), MWR=A.get('MWR_over_mR'), lam=A['match']['lam_mR'],
                  iv_CW=(A.get('iv') or {}).get('Delta_iv_CW')))
B = []
for f in sorted(OUT.glob('B_w*.jsonl')):
    for l in open(f):
        d = json.loads(l)
        B.append(dict(j=d['j'], sign=d['sign'], nroots=len(d['roots_screen']),
                      recs=[dict(fail=r.get('fail'), C13=c13(r), Mh=mh(r)) for r in d['recs']]))
res['B'] = B
C = []
for f in sorted(OUT.glob('C_w*.jsonl')):
    for l in open(f):
        d = json.loads(l); r = d['rec']
        C.append(dict(kind=d['kind'], dir=d['dir'], par=d['par'], f=d['f'], C13=c13(r), all=r.get('all'), Mh=mh(r),
                      a=r.get('a'), E=r.get('Enorm'), fail=r.get('fail'), ORDER=r.get('ORDER'), MWR=r.get('MWR_over_mR'),
                      tb=r.get('tb'), lam=(r.get('match') or {}).get('lam_mR')))
res['C'] = C
feas = [('A', res['A']['Mh'])] if res['A']['all'] else []
feas += [(f"C {c['par']} {c['f']}", c['Mh']) for c in C if c['all']]
c13pts = ([res['A']['Mh']] if res['A']['C13'] else []) + [c['Mh'] for c in C if c['C13'] and c['Mh'] is not None] + \
         [r['Mh'] for b in B for r in b['recs'] if r['C13'] and r['Mh'] is not None]
# tuning widths (s.3.5) at the A point
P134 = dict(pF=0.3, q=3.0, sAF=1.0, sAS=1.0, sFS=1.0)
bmax = max(abs(v) for v in A['b_nonzero'].values()) / A['a']
widths = {}
for par in P134:
    pts = {c['f']: c for c in C if c['kind'] == 'nbhd' and c['dir'] == 'R6' and c['par'] == par}
    if 0.9 in pts and 1.1 in pts and pts[0.9]['Mh'] and pts[1.1]['Mh']:
        dM = (pts[1.1]['Mh'] - pts[0.9]['Mh']) / (0.2 * P134[par])
        widths[par] = dict(dMh_dp=dM, rel_width=6.0 / abs(dM) / P134[par], lo=pts[0.9]['Mh'], hi=pts[1.1]['Mh'],
                           lo_all=pts[0.9]['all'], hi_all=pts[1.1]['all'])
    else:
        widths[par] = dict(missing=True, pts={k: (v['Mh'], v['fail']) for k, v in pts.items()})
for c in C:
    pass
pq = {}
for c in C:
    if c['kind'] == 'pq':
        pq.setdefault(c['par'], {})[c['f']] = c
for t, pts in pq.items():
    if -0.1 in pts and 0.1 in pts and pts[-0.1]['Mh'] and pts[0.1]['Mh']:
        dM = (pts[0.1]['Mh'] - pts[-0.1]['Mh']) / (0.2 * bmax)
        widths[f'b{t}'] = dict(dMh_db=dM, rel_width=6.0 / abs(dM) / bmax, lo=pts[-0.1]['Mh'], hi=pts[0.1]['Mh'],
                               lo_all=pts[-0.1]['all'], hi_all=pts[0.1]['all'])
    else:
        widths[f'b{t}'] = dict(missing=True, pts={k: (v['Mh'], v['fail']) for k, v in pts.items()})
# D3 / D4: finer steps for the parameters whose +-10 % points were missing
F = []
for f in sorted(OUT.glob('F_w*.jsonl')):
    for l in open(f):
        F.append(json.loads(l))
res['F'] = [dict(kind=d['kind'], par=d['par'], f=d['f'],
                 rec=(d['rec'] if d['kind'] == 'S4check' else
                      dict(all=d['rec'].get('all'), C13=c13(d['rec']), Mh=mh(d['rec']), fail=d['rec'].get('fail'),
                           first_fail=d['rec'].get('first_fail'), E=d['rec'].get('Enorm'), a=d['rec'].get('a'),
                           ORDER=d['rec'].get('ORDER'), MWR=d['rec'].get('MWR_over_mR'))))
            for d in F]
for name, kind, steps, scale in [(p_, 'fine', ((0.99, 1.01), (0.97, 1.03)), None) for p_ in ('sAF', 'sAS', 'sFS')] + \
        [(f'b{t}', 'pqfine', ((-0.001, 0.001), (-0.01, 0.01)), bmax) for t in (84, 86, 85, 93)]:
    if not widths.get(name, {}).get('missing'):
        continue
    key = name if kind == 'fine' else int(name[1:])
    pts = {d['f']: d['rec'] for d in F if d['kind'] == kind and d['par'] == key}
    if not pts:
        continue
    w = dict(fine=True, pts={k: (mh(v), v.get('all'), v.get('fail')) for k, v in pts.items()})
    s1, s3 = steps
    ok1 = all(pts.get(x, {}).get('all') for x in s1)
    if not ok1:
        w['rel_width_bound'] = abs(s1[1] - (1 if kind == 'fine' else 0)); w['tuned'] = True
    else:
        if kind == 'fine':
            dp = (s1[1] - s1[0]) * P134[name]; dM = (mh(pts[s1[1]]) - mh(pts[s1[0]])) / dp
            rel = 6.0 / abs(dM) / P134[name]
        else:
            dp = (s1[1] - s1[0]) * bmax; dM = (mh(pts[s1[1]]) - mh(pts[s1[0]])) / dp
            rel = 6.0 / abs(dM) / bmax
        w.update(dMh=dM, rel_width_est=rel)
        ok3 = all(pts.get(x, {}).get('all') for x in s3)
        w['rel_width'] = rel if ok3 else min(rel, abs(s3[1] - (1 if kind == 'fine' else 0)))
        w['ok3'] = ok3
    widths[name] = w
res['widths'] = widths
minw = min((w.get('rel_width', w.get('rel_width_bound', 1e9)) for w in widths.values()
            if 'rel_width' in w or 'rel_width_bound' in w), default=None)
if feas:
    undecided = [k_ for k_, w in widths.items() if w.get('missing')]
    res['width_undecided'] = undecided
    verdict = 'SURVIVES' if (minw is not None and minw >= 1e-2 and not undecided) else 'SURVIVES-TUNED'
elif c13pts:
    verdict = 'SHIFTS'
else:
    verdict = 'FAILS'
res['feasible'] = feas; res['C13_Mh_range'] = [min(c13pts), max(c13pts)] if c13pts else None
res['min_rel_width'] = minw; res['verdict'] = verdict
json.dump(res, open(HERE / 'glhe_analysis.json', 'w'), indent=1)
print('A', res['A'])
for b in B:
    print('B', b)
for c in C:
    print('C', {k: c[k] for k in ('kind', 'dir', 'par', 'f', 'C13', 'all', 'Mh', 'a', 'E', 'MWR', 'fail')})
print('widths', json.dumps(widths, indent=1))
print('feasible', feas); print('C1-C3 M_h range', res['C13_Mh_range']); print('min rel width', minw)
print('VERDICT', verdict)
