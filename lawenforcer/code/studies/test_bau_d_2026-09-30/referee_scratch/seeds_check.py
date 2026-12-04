"""Referee scratch: read SR/results/bau_sign_run_run1.json (recorded Test BAU-S run 1; no evaluation) and
(1) independently re-derive the seed table of sec. 1.3 (own strict test, own cell assignment);
(2) count strict passes / accepted points whose chart coordinates sit on a clipped boundary (0 or 1 - 1e-12);
(3) list, per history, every strict pass with m_1 < 6.5 meV (cards S, S-sign, V3-S, profile);
(4) list accepted points (any R) of V3-S with m_1 < 2 meV (acceptance is history-independent)."""
import json, math, pathlib
SR = pathlib.Path(__file__).resolve().parents[3]
rec = json.loads((SR / 'results' / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
R_THR = 6.00e-10 / 6.12e-10
M1B = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, 4.249e-3), (4.249e-3, 5e-3), (5e-3, 6.5e-3))
DB = [(124.0 + 30 * j, 154.0 + 30 * j) for j in range(8)]

def num(x):
    return float(x) if isinstance(x, str) else x

def strict(e):
    if not e.get('accepted'):
        return False
    ok = (num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2'])
    return bool(ok and e.get('hierarchical') and num(e['Delta']) <= 10.0)

def cell(ml, d):
    ks = [k for k, (a, b) in enumerate(M1B) if a <= ml <= b]
    js = [j for j, (a, b) in enumerate(DB) if a <= d <= b]
    return (js[0] if js else None), (ks[0] if ks else None)

print('jobs:', sorted(rec['jobs'].keys()))
sources = ('S', 'S-sign', 'V3-S') + tuple('S-profile bin %d' % k for k in range(10))
best = {}
nb = dict(strict=0, strict_on_edge=0, acc=0, acc_on_edge=0)
low = []
acc_low = []
for key, job in rec['jobs'].items():
    name, h = key.split('|')
    for e in job['exact']:
        u = [num(x) for x in e['u']]
        on = [i for i, x in enumerate(u) if x == 0.0 or x >= 1 - 1.1e-12]
        # periodic coords (rho, sigma, rhoL, sigmaL = 1..4) are wrapped, not clipped; count non-periodic ones only
        on = [i for i in on if i not in (1, 2, 3, 4)]
        if e.get('accepted'):
            nb['acc'] += 1
            nb['acc_on_edge'] += bool(on)
        if strict(e):
            nb['strict'] += 1
            nb['strict_on_edge'] += bool(on)
            if on:
                print('  strict on clipped boundary: %-18s %s coords %s u=%s ml=%.6e' % (name, h, on,
                      [round(u[i], 13) for i in on], num(e['ml'])))
        if name not in sources:
            continue
        ml, d = num(e['ml']), math.degrees(num(e['delta']))
        if name == 'V3-S' and e.get('accepted') and ml < 2e-3:
            acc_low.append((h, round(ml * 1e3, 3), round(d, 1), round(num(e['s23']), 3), round(num(e['R_hi']), 4),
                            int(e['cls']), e['tag']))
        if not strict(e):
            continue
        pf = e.get('pf') or {}
        if not pf.get('pf_consistent'):
            print('  strict but not pf_consistent:', name, h, ml)
            continue
        if ml < 6.5e-3:
            low.append((h, name, round(ml * 1e3, 4), round(d, 2), round(num(e['s23']), 4), round(num(e['R_lo']), 3)))
        j, k = cell(ml, d)
        if j is None or k is None:
            continue
        if (h, j, k) not in best or ml < best[(h, j, k)][0]:
            best[(h, j, k)] = (ml, name, d)
print('boundary counts (non-periodic coords at 0 or 1-1e-12):', nb)
print('seeds (independent):')
for (h, j, k), (ml, name, d) in sorted(best.items()):
    print('  %s D%d M%d  m1 %.6e  %-18s delta %.3f' % (h, j, k, ml, name, d))
print('n seeds', len(best))
print('strict passes below 6.5 meV:')
for r in sorted(low):
    print('  ', r)
print('V3-S accepted points with m1 < 2 meV (h, m1 meV, delta, s23, R_hi, cls, tag):')
for r in sorted(acc_low):
    print('  ', r)
