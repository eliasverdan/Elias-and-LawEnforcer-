"""GL-H analysis of the frozen run (glh_run_w*.jsonl) and the D1 reading (glh_fp_w*.jsonl). -> glh_analysis.json"""
import sys, json, glob, pathlib, collections
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
recs = [json.loads(l) for f in sorted(glob.glob(str(HERE / 'glh_run_w*.jsonl'))) for l in open(f, encoding='utf-8')]
out = dict(n_records=len(recs))
c = collections.Counter((r.get('model'), r.get('tanb_fixed'), r.get('fail')) for r in recs)
out['fail_counts'] = {str(k): v for k, v in c.items()}
mx = collections.defaultdict(list)
for r in recs:
    it = r.get('iters', [])
    if it:
        last = it[-1]
        mx[(r['model'], r['tanb_fixed'])].append((len(it), last.get('new_y', last.get('y')), last.get('new_s', last.get('s')),
                                                 it[0]['u0'], it[0]['d0']))
out['iteration_summary'] = {str(k): v[:3] + [('n', len(v))] for k, v in mx.items()}
sc = [r for r in recs if r.get('self_consistent')]
adm = [r for r in recs if r.get('admissible')]
out['n_self_consistent'] = len(sc); out['n_admissible'] = len(adm)
Mh = [r['match']['Mh'] for r in adm]
out['frozen_I'] = [min(Mh), max(Mh)] if Mh else None
ivs = [r['iv']['Delta_iv_CW'] for r in sc if r.get('ORDER') and r['ORDER']['ok'] and r['band'] and 'iv' in r]
out['frozen_iv'] = ivs
fp = [json.loads(l) for f in sorted(glob.glob(str(HERE / 'glh_fp_w*.jsonl'))) for l in open(f, encoding='utf-8')]
fps = [r for r in fp if r['kind'] == 'fixed_point']
out['fp_scans'] = len([r for r in fp if r['kind'] == 'scan'])
out['fp_fixed_points'] = [dict(cfg=r['cfg'], tanb=r['tanb'], y=r['y'], s=r['s'], SC=r['self_consistent'], S1=r['S1'],
                               Enorm=r['Enorm'], band=r['band'], MWR=(r.get('GW') or {}).get('MWR'),
                               ORDER=(r.get('ORDER') or {}).get('ok'), lam_mR=r.get('match', {}).get('lam_mR'),
                               two_field=r.get('match', {}).get('two_field'), dl_mf=r.get('match', {}).get('dl_mf'),
                               dl_1loop=r.get('match', {}).get('dl_1loop'), Mh=r.get('match', {}).get('Mh'),
                               stab=r.get('match', {}).get('stability'),
                               Div_tree=r.get('iv', {}).get('Delta_iv_tree'), Div_CW=r.get('iv', {}).get('Delta_iv_CW'),
                               admissible=r['admissible']) for r in fps]
json.dump(out, open(HERE / 'glh_analysis.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str)[:12000])
