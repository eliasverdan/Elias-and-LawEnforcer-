"""Referee scratch: SYNTHETIC dry run (non-T0 texture, TINY sizes) -- for every cell, the search labels and the
number of accepted exact points in H1 and H2.  Acceptance does not depend on the history, so an EMPTY in one history
is contradicted when the other history accepted points in the same cell.  Also: column-lowest strict passes that sit
on a clipped chart edge (u_delta in {0, 1-1e-12} or log_m1 = 0) next to an EMPTY/FAIL neighbour."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json, math, pathlib
P = pathlib.Path(str(_REPO / "scratch/bau_delta_run_run1_checkpoint.jsonl"))
rows = {}
for line in P.read_text(encoding='utf-8').splitlines():
    r = json.loads(line)
    acc = [e for e in r['res']['exact'] if e.get('accepted')]
    rows[(r['history'], r['j'], r['k'])] = dict(label=r['cell']['search_label'], final=r['cell']['label'],
                                                n_acc=len(acc), res=r['res'], cell=r['cell'])
bad = []
for j in range(8):
    for k in range(7):
        a, b = rows[('H1', j, k)], rows[('H2', j, k)]
        for h, x, y in (('H1', a, b), ('H2', b, a)):
            if x['label'] == 'EMPTY' and y['n_acc'] > 0:
                bad.append((h, j, k, y['label'], y['n_acc']))
print('EMPTY contradicted by the other history (history, D, M, other label, other n_accepted):')
for t in bad:
    print('  %s D%d M%d  other history: %s with %d accepted exact points' % t)
excl = sum(1 for v in rows.values() if v['final'] in ('FAIL', 'EMPTY'))
print('excluded cells (final FAIL/EMPTY): %d ; of them EMPTY contradicted: %d' % (excl, len(bad)))
# edge passes next to an excluded neighbour
print('column-lowest strict passes on a clipped chart edge:')
for (h, j, k), v in sorted(rows.items()):
    low = v['cell'].get('lowest')
    if not low:
        continue
    st = [e for e in v['res']['exact'] if e.get('accepted') and e['ml'] == low['ml']]
    if not st:
        continue
    u = st[0]['u']
    ud, lm = u[6], u[0]
    edges = []
    if ud == 0.0 and j > 0:
        edges.append(('D%d M%d' % (j - 1, k), rows[(h, j - 1, k)]['final']))
    if ud >= 1 - 1.1e-12 and j < 7:
        edges.append(('D%d M%d' % (j + 1, k), rows[(h, j + 1, k)]['final']))
    if lm == 0.0 and k > 0:
        edges.append(('D%d M%d' % (j, k - 1), rows[(h, j, k - 1)]['final']))
    if edges:
        print('  %s D%d M%d pass m1 %.4g meV delta %.6f deg: neighbour(s) %s' % (h, j, k, low['ml'] * 1e3,
              low['delta_deg'], edges))
