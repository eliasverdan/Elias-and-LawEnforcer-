"""Referee scratch: recorded Test BAU-S run-1 P_F-accepted points per grid cell (no evaluation).
Per (history, cell): n accepted (P_F-consistent), max R_hi in that history, n strict.  Acceptance (cap, existence,
P_F sign/size) does not depend on the history, so a cell with any recorded accepted point is known non-EMPTY in both
histories; a recorded point with R_hi >= R_thr/3 in history h means the cell cannot be FAIL in h."""
import json, math, pathlib
SR = pathlib.Path(__file__).resolve().parents[3]
rec = json.loads((SR / 'results' / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
R_THR = 6.00e-10 / 6.12e-10
M1B = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, 4.249e-3), (4.249e-3, 5e-3), (5e-3, 6.5e-3))
DB = [(124.0 + 30 * j, 154.0 + 30 * j) for j in range(8)]
num = lambda x: float(x) if isinstance(x, str) else x
def strict(e):
    return bool(e.get('accepted') and num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
                and e.get('hierarchical') and num(e['Delta']) <= 10.0)
def cell(ml, d):
    ks = [k for k, (a, b) in enumerate(M1B) if a <= ml <= b]
    js = [j for j, (a, b) in enumerate(DB) if a <= d <= b]
    return (js[0] if js else None), (ks[0] if ks else None)
sources = ('S', 'S-sign', 'V3-S') + tuple('S-profile bin %d' % k for k in range(10))
tab = {}
for key, job in rec['jobs'].items():
    name, h = key.split('|')
    if name not in sources:
        continue
    for e in job['exact']:
        if not e.get('accepted') or not (e.get('pf') or {}).get('pf_consistent'):
            continue
        j, k = cell(num(e['ml']), math.degrees(num(e['delta'])))
        if j is None or k is None:
            continue
        t = tab.setdefault((j, k), dict(H1=[0, -1.0, 0], H2=[0, -1.0, 0]))
        t[h][0] += 1
        t[h][1] = max(t[h][1], num(e['R_hi']))
        t[h][2] += strict(e)
print('cell      H1: n_acc  maxR_hi  n_strict |  H2: n_acc  maxR_hi  n_strict   (R_thr/3 = %.4f)' % (R_THR / 3))
for (j, k) in sorted(tab):
    t = tab[(j, k)]
    print('D%d M%d   %5d %9.4f %5d     | %5d %9.4f %5d%s' % (j, k, t['H1'][0], t['H1'][1], t['H1'][2], t['H2'][0],
          t['H2'][1], t['H2'][2], '   <- non-EMPTY known; R_hi >= R_thr/3 in %s' % ','.join(
              h for h in ('H1', 'H2') if t[h][1] >= R_THR / 3) if any(t[h][1] >= R_THR / 3 for h in ('H1', 'H2'))
          else '   <- non-EMPTY known'))
