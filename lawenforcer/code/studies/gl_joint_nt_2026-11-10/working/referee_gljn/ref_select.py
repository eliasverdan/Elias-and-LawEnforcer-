"""Referee check (Q1): the candidate rule of protocol s.3.4 re-applied with own code to out/S1_BF_run1.json and
out/S1_FREE_run1.json (standard library only), compared with out/S1_candidates_run1.json."""
import json, math, pathlib, statistics
HERE = pathlib.Path(__file__).resolve().parent
GOUT = HERE.parents[1] / 'gljn' / 'out'
vA = json.loads((HERE.parent / 'GLJN_FRAME_A.json').read_text())['v']
pool = []
for ang in ('BF', 'FREE'):
    o = json.loads((GOUT / f'S1_{ang}_run1.json').read_text(encoding='utf-8'))
    print(ang, 'K0 exact', o['k0']['n_exact'], 'fits', o['k0']['n_fits'], 'H3 candidates', len(o['h3']['candidates']),
          'frame M_WR %.7e w %.7e M_Delta %s Lambda_beta %s' % (o['frame']['M_WR'], o['frame']['w'], o['frame']['M_DELTA'],
                                                               o['frame']['Lambda_beta']))
    for i, c in enumerate(o['h3']['candidates']):
        h = c['h3']
        if not h.get('prepared'):
            continue
        adm = [r for r in h['rows'] if r.get('admitted')]
        if not adm:
            continue
        b = min(adm, key=lambda r: r['BR_adm'])
        pool.append(dict(ang=ang, idx=i, M=h['M'], BR=b['BR_adm'], f3=math.sqrt(2) * h['M'][2] / vA, p=b['p'],
                         z=b['z_p'], k0fit=c['k0'].get('fit')))
same = lambda a, b: all(abs(x / y - 1) <= 0.01 for x, y in zip(a, b))
pool.sort(key=lambda q: q['BR'])
distinct = []
for q in pool:
    if not any(same(q['M'], d['M']) for d in distinct):
        distinct.append(q)
cands = []


def add(q, why):
    if q is None:
        return
    for c in cands:
        if same(q['M'], c['M']):
            c['why'].append(why); return
    if len(cands) < 4:
        cands.append(dict(q, why=[why]))


add(distinct[0], 'smallest BR')
add(max(distinct, key=lambda q: q['f3']), 'largest f_3')
med = statistics.median([q['f3'] for q in distinct])
add(min(distinct, key=lambda q: abs(q['f3'] - med)), 'nearest the median f_3')
other = 'FREE' if distinct[0]['ang'] == 'BF' else 'BF'
oth = [q for q in distinct if q['ang'] == other]
add(oth[0] if oth else None, 'smallest BR in the other angle setting')
print('admitted', len(pool), 'distinct', len(distinct), 'all K0 fits', all(q['k0fit'] for q in pool), 'producers',
      sorted(set(q['p'] for q in pool)), 'median f_3 %.6f' % med)
st = json.loads((GOUT / 'S1_candidates_run1.json').read_text(encoding='utf-8'))['candidates']
ok = True
for i, c in enumerate(cands):
    s = st[i]
    eq = same(c['M'], s['M']) and c['ang'] == s['ang'] and abs(c['BR'] / s['BR'] - 1) < 1e-12
    ok = ok and eq
    print('C%d %s %s M %s BR %.6e f_3 %.6f | stored C%d %s BR %.6e -> %s' % (i + 1, c['why'], c['ang'], ['%.4e' % m for m in
          c['M']], c['BR'], c['f3'], s['id'], s['why'], s['BR'], 'same' if eq else 'DIFFERENT'))
print('candidate rule reproduced:', ok and len(cands) == len(st))
