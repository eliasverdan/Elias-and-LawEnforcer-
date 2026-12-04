"""refB_rr4_stats.py - referee B. Counts read directly from the RR4 agent's scan records (no new physics).
Usage (from this folder): python refB_rr4_stats.py > refB_rr4_stats_run1_output.txt
Reads ../../rr4/rr4_scan_{G1,G2,YC}_run1.jsonl and ../../rr4/rr4_scan_*_run1_margins.json (read-only)."""
import json, collections, pathlib, statistics as st
RR4 = pathlib.Path(__file__).resolve().parents[2] / 'rr4'
MR = 4.43e13
def load(G):
    rows = [json.loads(l) for l in open(RR4 / f'rr4_scan_{G}_run1.jsonl') if l.strip()]
    return rows[1:]
def isD5(r):
    f = r.get('first')
    return bool(r.get('crossing')) and f is not None and f.get('cartan', 0) >= 1 - 1e-6
for G in ('G1', 'G2', 'YC'):
    rows = load(G)
    d5 = [r for r in rows if isD5(r)]
    print('=====', G, len(rows), 'points; D5-first:', len(d5))
    noc = [r for r in rows if not r.get('crossing')]
    print(' no crossing:', len(noc), dict(collections.Counter((r['p']['Y'], r['p']['yg']) for r in noc)),
          ' t_end range:', (round(min(r['t_end'] for r in noc), 2), round(max(r['t_end'] for r in noc), 2)) if noc else None,
          ' L =', round(rows[0]['L'], 3))
    print(' by x:', sorted(collections.Counter(r['p']['x'] for r in d5).items()))
    print(' by |y|/g:', sorted(collections.Counter(r['p']['yg'] for r in d5).items()))
    print(' by (x, |y|/g):', sorted(collections.Counter((r['p']['x'], r['p']['yg']) for r in d5).items()))
    tc = [r['t_c'] for r in d5]; mu = [r['mu_c_GeV'] for r in d5]
    print(' t_c %.3f - %.3f ; mu_c %.3e - %.3e GeV ; mu_c/m_R %.1f - %.0f ; D5-first with t_c >= L: %d'
          % (min(tc), max(tc), min(mu), max(mu), min(mu) / MR, max(mu) / MR, sum(1 for r in d5 if r['t_c'] >= r['L'] - 1e-9)))
    allc = [r for r in rows if r.get('crossing')]
    print(' points with a crossing:', len(allc), ' largest t_c %.3f' % max(r['t_c'] for r in allc))
    for key in sorted(set((r['p']['fg'], r['p']['w20'], r['p']['Y']) for r in rows)):
        if G == 'G2': break
        s = []
        for x in (0.2, 0.1, 0.05, 0.02):
            ys = sorted(r['p']['yg'] for r in d5 if (r['p']['fg'], r['p']['w20'], r['p']['Y']) == key and abs(r['p']['x'] - x) < 1e-9)
            s.append(f"x{x}:{ys}")
        print('   (f/g, w20, Y) =', key, ' '.join(s))
    m = json.load(open(RR4 / f'rr4_scan_{G}_run1_margins.json'))
    for k in ('m_named', 'm_found', 'm_seeded'):
        v = [e[k] for e in m]
        print('  %-9s n %d median %.1f min %.2f ; > 10 %%: %d ; <= 10 %%: %d ; <= 5 %%: %d'
              % (k, len(v), st.median(v), min(v), sum(a > 10 for a in v), sum(a <= 10 for a in v), sum(a <= 5 for a in v)))
    print('   negative non-D5 local minimum at 1.1 t_c: yes', sum(1 for e in m if e.get('neg')), ' no', sum(1 for e in m if not e.get('neg')))
    print('   m_named <= 5 % by x:', sorted(collections.Counter(e['p']['x'] for e in m if e['m_named'] <= 5).items()))
    if G == 'G1':
        key = lambda r: (r['p']['fg'], r['p']['w20'], r['p']['x'], r['p']['yg'])
        a = {key(r) for r in d5 if r['p']['Y'] == 'a'}; b = {key(r) for r in d5 if r['p']['Y'] == 'b'}
        print(' D5-first: Ya', len(a), ' Yb', len(b), ' both', len(a & b), ' only Ya', len(a - b), ' only Yb', len(b - a))
        print('  only Ya:', sorted(a - b))
        print(' D5-first at x = 0.2:', sorted((key(r), r['p']['Y'], round(r['t_c'], 2)) for r in d5 if r['p']['x'] == 0.2))
        print(' D5-first with |y|/g <= 0.75:', sum(1 for r in d5 if r['p']['yg'] <= 0.75),
              ' ; with x <= 0.1 and |y|/g >= 1.07:', sum(1 for r in d5 if r['p']['yg'] >= 1.07 and r['p']['x'] <= 0.1),
              'of', sum(1 for r in rows if r['p']['yg'] >= 1.07 and r['p']['x'] <= 0.1), 'grid points')
        print(' D5-first at x = 1:', sum(1 for r in d5 if r['p']['x'] == 1.0), 'of', sum(1 for r in rows if r['p']['x'] == 1.0),
              '; at y = 0:', sum(1 for r in d5 if r['p']['yg'] == 0), 'of', sum(1 for r in rows if r['p']['yg'] == 0))
        yn = [r for r in rows if r['p']['yg'] != 0]
        print(' singlet quartic, y != 0:', len(yn), 'points; first negative t: max %.5f ; negative at t_H: %d'
              % (max(r['Y4_first_negative_t'] for r in yn), sum(1 for r in yn if r['Y4_at_tH'] < 0)))
