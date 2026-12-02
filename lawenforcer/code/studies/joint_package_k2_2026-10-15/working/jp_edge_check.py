"""Joint-package scoping (15 Oct 2026): which v_t ceiling binds for the v_t > 0 strict passes of Test S-nu (L-II+)?

Read-only. Output: working/jp_edge_check_output.txt.

NOTE sec. 4 infers that A2 with its own sign (v_t > 0) is described by the record's P o Z2^L subset (card L-II+), because
for v_t > 0 the existence edge |v_t| <= w sigma_1^2/4 (Test BAU sec. 1.4) binds rather than the doublet electroweak
ceiling vt_ceil_k (BAU-L sec. 1.4; TSN sec. 1.3 table), which A2 does not have. Check on the record: for every strict
pass of L-II+ at every grid point of Test S-nu run 1, compare |v_t| with vt_ceil_k, and read the chart coordinate u_vt
(u[5]); u_vt close to 1 means the point sits at its chart's top, which is min(vt_ceil_k, w sigma_1^2/4).
Strict pass (Test BAU sec. 3 with BAU-L's untuned rule): accepted, R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2,
hierarchical, Delta <= 10.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
R_THR = 6.00 / 6.12
VT_CEIL = {0: 2.519469e-10, 1: 3.153022e-10, 2: 3.945898e-10, 3: 4.938163e-10, 4: 6.179962e-10, 5: 7.734050e-10,
           6: 9.678964e-10, 7: 1.211299e-09}   # TSN sec. 1.3 table (vt_ceil column)
LINES = []


def out(s=''):
    LINES.append(s)
    print(s)


def strict(p):
    return (p.get('accepted') and p.get('R_lo', -1) >= R_THR and p.get('R_core_lo', -1) >= R_THR / 2
            and not p.get('DL2') and p.get('hierarchical') and p.get('Delta', 99) <= 10)


def main():
    rows = []
    with open(os.path.join(RES, 'tsn_run_run1_checkpoint.jsonl')) as f:
        for line in f:
            o = json.loads(line)
            for p in (o.get('res') or {}).get('exact', []):
                if p.get('sgn') == 1 and strict(p):
                    rows.append((o['k'], o['card'], o['history'], p['avt'], p['u'][5], p['ml'], p['Sigma']))
    out('jp_edge_check.py: v_t > 0 strict passes of Test S-nu run 1 (all grid points, all cards)')
    out('n = %d' % len(rows))
    if not rows:
        return
    ratios = [r[3] / VT_CEIL[r[0]] for r in rows]
    out('|v_t| / vt_ceil_k: min %.3f  median %.3f  max %.3f' % (min(ratios), sorted(ratios)[len(ratios) // 2],
                                                                max(ratios)))
    out('|v_t| range: %.3e - %.3e GeV' % (min(r[3] for r in rows), max(r[3] for r in rows)))
    nearceil = sum(1 for x in ratios if x > 0.9)
    out('points within 10 %% of the doublet ceiling vt_ceil_k: %d of %d' % (nearceil, len(rows)))
    u5 = [r[4] for r in rows]
    out('chart coordinate u_vt: min %.4f  median %.4f  max %.4f (u_vt near 1 = at the chart top)'
        % (min(u5), sorted(u5)[len(u5) // 2], max(u5)))
    cards = {}
    for r in rows:
        cards[(r[1], r[2])] = cards.get((r[1], r[2]), 0) + 1
    out('by card|history: %s' % cards)
    out('Sigma m_nu of these passes: %.2f - %.2f meV' % (min(r[6] for r in rows) * 1e3, max(r[6] for r in rows) * 1e3))
    with open(os.path.join(HERE, 'jp_edge_check_output.txt'), 'wb') as f:
        f.write(('\n'.join(LINES) + '\n').encode('utf-8'))


if __name__ == '__main__':
    main()
