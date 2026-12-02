"""Referee scratch: explore the structure of the TSN/TST records (read-only)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(SR, 'results')


def keys(o, depth=0, maxd=3, pre=''):
    if depth > maxd:
        return
    if isinstance(o, dict):
        for k, v in list(o.items())[:60]:
            t = type(v).__name__
            ln = len(v) if isinstance(v, (list, dict)) else ''
            print('  ' * depth + '%s%s: %s %s' % (pre, k, t, ln))
            if isinstance(v, dict):
                keys(v, depth + 1, maxd)
            elif isinstance(v, list) and v and isinstance(v[0], dict) and depth < maxd:
                print('  ' * (depth + 1) + '[0] keys: %s' % list(v[0].keys())[:40])


tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
print('=== tst top keys')
keys(tst, 0, 1)
print('=== tst carriers')
c = tst['carriers']
print(type(c), list(c.keys()) if isinstance(c, dict) else '')
print('list[0]:', json.dumps(c['list'][0], default=str)[:1500])
print('=== tst decisive')
keys(tst['decisive'], 0, 2)
z2 = tst['decisive']['z2']
print('z2 keys', list(z2.keys()))
print('z2 sets keys', list(z2['sets'].keys()))
d = z2['sets']['decisive']
print('decisive keys', list(d.keys()))
print('per_k keys', list(d['per_k'].keys()))
k3 = d['per_k'][list(d['per_k'].keys())[1]]
print('per_k[1] keys', list(k3.keys()))
print('entry0', json.dumps(k3['entries'][0], default=str)[:2500])
print('fixed_point keys', list(d['fixed_point'].keys()))
print('fp row0', json.dumps(d['fixed_point']['rows'][0], default=str)[:2500])
print('z2 parity', json.dumps(z2.get('parity'), default=str)[:1500])
tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
print('=== tsn top keys')
keys(tsn, 0, 1)
print('tsn decisive keys', list(tsn['decisive'].keys()))
print('tsn decisive.decisive keys', list(tsn['decisive']['decisive'].keys()))
print('tsn fixed_point keys', list(tsn['fixed_point'].keys()))
print('tsn fixed_point.decisive keys', list(tsn['fixed_point']['decisive'].keys()))
