"""Referee scratch: explore consistent entries and fixed-point rows (read-only)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(SR, 'results')

tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
for zt in ['z2', 'z1']:
    d = tst['decisive'][zt]['sets']['decisive']
    print('=====', zt, 'labels:', json.dumps(d['labels'], default=str)[:1500])
    for ks, pk in d['per_k'].items():
        cons = [e for e in pk['entries'] if e['link']['cell'] == int(ks)]
        print(zt, 'k', ks, 'entries', len(pk['entries']), 'consistent', len(cons), 'summary keys', list(pk['summary'].keys())[:30])
        if cons:
            e = cons[0]
            print('   consistent entry keys:', list(e.keys()))
            for kk in e:
                if kk.startswith('row'):
                    print('   ', kk, json.dumps(e[kk], default=str)[:600])
    fp = d['fixed_point']
    rows = fp['rows']
    print(zt, 'fp rows', len(rows), 'statuses', sorted(set(r.get('status') for r in rows)))
    conv = [r for r in rows if r.get('status') == 'converged']
    if conv:
        r = conv[0]
        print('   converged row keys', [k for k in r.keys() if k != 'steps'])
        print('   ', json.dumps({k: v for k, v in r.items() if k != 'steps'}, default=str)[:2500])
    print(zt, 'fp_rows', json.dumps(fp.get('fp_rows'), default=str)[:800])
    print(zt, 'fp_rows_par', json.dumps(fp.get('fp_rows_par'), default=str)[:800])
    print(zt, 'parity_union', json.dumps(fp.get('parity_union'), default=str)[:1200])

tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
dd = tsn['decisive']['decisive']
print('===== TSN decisive keys', list(dd.keys()))
print('labels', json.dumps(dd.get('labels'), default=str)[:2500])
fpd = tsn['fixed_point']['decisive']
print('TSN fp keys', list(fpd.keys()))
print('TSN fp parity_union', json.dumps(fpd.get('parity_union'), default=str)[:1500])
rows = fpd['rows']
print('TSN fp rows', len(rows))
conv = [r for r in rows if r.get('status') == 'converged']
print('converged', len(conv), 'strict', sum(1 for r in conv if r.get('strict_star')))
r = conv[0]
print('row keys', [k for k in r.keys() if k != 'steps'])
print(json.dumps({k: v for k, v in r.items() if k != 'steps'}, default=str)[:2000])
print('per_k' in dd, list(dd.keys()))
