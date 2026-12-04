"""TS-N2 exploratory run X1: one line per (m_R, lam_N, pattern, y_nu) from tsn2_explore_run1.jsonl and the grid's f = 0."""
import json
import numpy as np
recs = [json.loads(l) for l in open('tsn2_explore_run1.jsonl') if l.strip()]
grid = {}
for fn in ('tsn2_grid_A_run1.jsonl', 'tsn2_grid_B_run1.jsonl'):
    for l in open(fn):
        r = json.loads(l); grid[(r['mR'], r['lamN'], r['pattern'], r['ynu_mode'], r['f'])] = r
low = lambda r, k='tree': min(np.mean(r['vac'][k]['m2_u']), np.mean(r['vac'][k]['m2_d']))
lines = {}
for r in recs:
    if 'mR' in r:
        lines.setdefault((r['mR'], r['lamN'], r['pattern'], r['ynu_mode']), []).append(r)
print(' m_R        lam_N pat ynu | last f with NEUTRAL first: f, lighter doublet m^2/v^2 tree (1-loop), ratio to f = 0 tree (1-loop), B x1e3 |'
      ' f solved but not NEUTRAL: f, doublet tree, tree m^2(D_L), tree m^2(dR++) | first f not solved: status')
allr = []
for k, rr in lines.items():
    rr.sort(key=lambda r: r['f'])
    okn = [r for r in rr if r['status'] == 'ok' and r.get('first_flat', {}).get('neutral')]
    nn = [r for r in rr if r['status'] == 'ok' and 'vac' in r and 'tree' in r['vac'] and not r.get('first_flat', {}).get('neutral')]
    bad = [r for r in rr if r['status'] != 'ok']
    r0 = grid[k + (0.0,)]
    s = ' %.3e  %.3f %s   %-4s|' % k
    if okn:
        r = okn[-1]
        s += ' f %.1f: %.5f (%.5f), %.3f (%.3f), B %.3f |' % (r['f'], low(r), low(r, 'loop'), low(r) / low(r0), low(r, 'loop') / low(r0, 'loop'),
                                                         1e3 * r['vac']['B'])
    for r in nn:
        s += ' f %.1f: %.5f, %+.5f, %+.5f;' % (r['f'], low(r), np.mean(r['vac']['tree']['m2_L']), max(r['vac']['tree']['m2_R']))
        allr.append(low(r) / low(r0))
    s += ' | ' + '; '.join('f %.1f: %s' % (r['f'], r['status'][:60]) for r in bad)
    print(s)
    allr += [low(r) / low(r0) for r in okn]
print('smallest ratio [lighter doublet m^2, tree] / [its f = 0 value] over all solved X1 points: %.3f' % min(allr))
solved = [r for r in recs if r.get('status') == 'ok' and 'vac' in r and 'tree' in r['vac']]
print('solved X1 points: %d; lighter doublet m^2 > 0 at all of them: tree %s, one-loop %s' %
      (len(solved), all(low(r) > 0 for r in solved), all(low(r, 'loop') > 0 for r in solved if 'loop' in r['vac'])))
