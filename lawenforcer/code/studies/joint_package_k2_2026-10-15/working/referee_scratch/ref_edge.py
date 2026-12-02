"""Referee scratch: for the v_t > 0 (L-II+) strict passes of Test S-nu run 1 and Test S-nu-T run 1, which v_t ceiling
binds -- the doublet ceiling vt_ceil_k (TSN sec. 1.3 table) or the existence edge (chart top)?  Read from the decisive
records' per-grid-point entry lists (the deduplicated strict passes), independently of jp_edge_check.py."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(SR, 'results')
VT_CEIL = {0: 2.519469e-10, 1: 3.153022e-10, 2: 3.945898e-10, 3: 4.938163e-10, 4: 6.179962e-10, 5: 7.734050e-10,
           6: 9.678964e-10, 7: 1.211299e-09}
OUT = []


def out(s=''):
    OUT.append(s)
    print(s)


tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
for name, per_k in [('TSN z_tail 3', tsn['decisive']['decisive']['per_k']),
                    ('TST z_tail 2', tst['decisive']['z2']['sets']['decisive']['per_k']),
                    ('TST z_tail 1', tst['decisive']['z1']['sets']['decisive']['per_k'])]:
    rows = []
    for ks, pk in per_k.items():
        k = int(ks)
        for e in pk['entries']:
            if e['sgn'] == 1:
                rows.append((k, abs(e['vt']) / VT_CEIL[k], e['u'][5], e['card'], e['history']))
    if not rows:
        out('%s: no v_t > 0 strict pass' % name)
        continue
    r = [x[1] for x in rows]
    u = [x[2] for x in rows]
    out('%s: %d v_t > 0 strict passes; |vt|/vt_ceil_k %.3f-%.3f; within 10%% of vt_ceil_k: %d; u_vt %.4f-%.4f; cards %s'
        % (name, len(rows), min(r), max(r), sum(1 for x in r if x > 0.9), min(u), max(u),
           sorted(set((x[3], x[4]) for x in rows))))
with open(os.path.join(HERE, 'ref_edge_output.txt'), 'wb') as fh:
    fh.write(('\n'.join(OUT) + '\n').encode('utf-8'))
