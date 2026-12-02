"""GL-SQ analysis (protocol s.3, implemented as frozen). Usage: python glsq_analyze.py -> glsq_analysis.json"""
import sys, json, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glsq_lib as Q
HASH = Q.assert_frozen()
W = (122.2, 128.2)
recs = []
for f in sorted((HERE / 'out').glob('run_w[01].jsonl')):
    recs += [json.loads(l) for l in open(f)]
recs.sort(key=lambda r: r['job'])
P = [r for r in recs if r['stage'].startswith('P')]
C = [r for r in recs if r['stage'] == 'C']
c123 = lambda r: bool(r.get('C123'))
inw = lambda r: r.get('Mh') is not None and W[0] <= r['Mh'] <= W[1]


def stats(S):
    m = [r['Mh'] for r in S if r.get('Mh') is not None]
    d = dict(n=len(S), n_Mh=len(m), missing_Mh=[r['job'] for r in S if r.get('Mh') is None])
    if m:
        d.update(min=min(m), max=max(m), q10=float(np.quantile(m, .1)), q50=float(np.quantile(m, .5)),
                 q90=float(np.quantile(m, .9)), std=float(np.std(m)), span=max(m) - min(m))
    return d


def verdict(S):
    if not S:
        return 'EMPTY'
    if not any(inw(r) for r in S):
        return 'EXCLUDES'
    st = stats(S)
    if st['missing_Mh'] or st['span'] > 10:
        return 'OUTPUT-WIDE-ACCOMMODATES'
    return 'OUTPUT-NARROW'


out = dict(hash=HASH, n_jobs=len(recs), n_P=len(P), n_C=len(C))
Ps = [r for r in P if c123(r)]
out['P_star'] = stats(Ps); out['verdict'] = verdict(Ps)
out['P1_only'] = dict(stats=stats([r for r in Ps if r['stage'] == 'P1']), verdict=verdict([r for r in Ps if r['stage'] == 'P1']))
out['C14_fraction'] = (sum(bool(r.get('all')) for r in Ps), len(Ps))
out['by_stage'] = {s: dict(n=sum(r['stage'] == s for r in recs), c123=sum(c123(r) for r in recs if r['stage'] == s),
                           all=sum(bool(r.get('all')) for r in recs if r['stage'] == s)) for s in ('P1', 'P2', 'P3', 'P4', 'P5', 'C')}
# 3.4 log-derivatives on P1
key = lambda r: (round(math.log10(r['pt']['pF']), 3), round(math.log10(r['pt']['q']), 3))
P1 = {key(r): r for r in P if r['stage'] == 'P1' and c123(r) and r.get('Mh') is not None}
step = 0.25 * math.log(10)
der = {'pF': [], 'q': []}
for (a, b), r in P1.items():
    for nm, nb in (('pF', (round(a + .25, 3), b)), ('q', (a, round(b + .25, 3)))):
        if nb in P1:
            der[nm].append((P1[nb]['Mh'] - r['Mh']) / step)
out['dMh_dlnp'] = {nm: dict(values=v, median_abs=(float(np.median(np.abs(v))) if v else None),
                            width=(6.0 / float(np.median(np.abs(v))) if v and np.median(np.abs(v)) > 0 else None))
                   for nm, v in der.items()}
# t86 and lambda_N at DIAG
base = {(round(r['pt']['pF'], 6), round(r['pt']['q'], 6)): r for r in P if r['stage'] == 'P1'}
ext = []
for r in P:
    if r['stage'] in ('P2', 'P3', 'P4', 'P5'):
        b = base.get((round(r['pt']['pF'], 6), round(r['pt']['q'], 6)))
        ext.append(dict(job=r['job'], stage=r['stage'], t86=r['pt']['t86'], LN=r['pt']['LN'], fm=r['pt']['fm'],
                        sig=r['pt']['sig'], Mh=r.get('Mh'), C123=c123(r), all=r.get('all'), fail=r.get('fail'),
                        base_Mh=b.get('Mh') if b else None, base_C123=c123(b) if b else None))
out['variations'] = ext
# 3.5 control
inner = [r for r in P if r['stage'] == 'P1' and any(abs(r['pt']['pF'] - g) < 1e-9 for g in [0.3 * 10 ** e for e in (-.25, 0, .25)])
         and any(abs(r['pt']['q'] - g) < 1e-9 for g in [3 * 10 ** e for e in (-.25, 0, .25)])]
Pi = [r for r in inner if c123(r) and r.get('Mh') is not None]
Ci = [r for r in C if c123(r) and r.get('Mh') is not None]
ctl = dict(P_inner=stats([r for r in inner if c123(r)]), P_inner_frac=(len([r for r in inner if c123(r)]), len(inner)),
           C=stats([r for r in C if c123(r)]), C_frac=(sum(c123(r) for r in C), len(C)))
if len(Pi) < 3 or len(Ci) < 3:
    ctl['word'] = 'INDETERMINATE'
else:
    sp, sc = max(r['Mh'] for r in Pi) - min(r['Mh'] for r in Pi), max(r['Mh'] for r in Ci) - min(r['Mh'] for r in Ci)
    ctl['word'] = 'NARROWS' if sp <= 0.5 * sc else 'NO-CHANGE'
out['control'] = ctl
out['table'] = [dict(job=r['job'], st=r['stage'], pF=round(r['pt']['pF'], 4), q=round(r['pt']['q'], 4), LN=r['pt']['LN'],
                     fm=r['pt']['fm'], sig=r['pt']['sig'], t=r['pt']['t86'],
                     s=[round(r['pt'][x], 3) for x in ('sAF', 'sAS', 'sFS')], fail=r.get('fail'), S3=r.get('S3'),
                     ORDER=(r.get('ORDER') or {}).get('ok'), band=r.get('band'), MWR=r.get('MWR'), Mh=r.get('Mh'),
                     C123=c123(r), all=r.get('all')) for r in recs]
json.dump(Q.clean(out), open(HERE / 'glsq_analysis.json', 'w'), indent=1)
for t in out['table']:
    print(t)
for k_ in ('P_star', 'verdict', 'P1_only', 'C14_fraction', 'by_stage', 'dMh_dlnp', 'control'):
    print(k_, out[k_])
for e in ext:
    print('var', e)
