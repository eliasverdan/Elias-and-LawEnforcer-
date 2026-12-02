"""r8_cells_summary.py -- referee: summary of the r3 and r3b search records (no evaluation).
For each job: setting, label, counts, largest R_lo and R_hi over accepted points, and the best point by R_lo with the
condition that fails.  Output: r8_cells_summary_run1_output.txt."""
import sys, json, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
MR = 45179895474961.92
THR = 6.00 / 6.12
out = open(HERE / 'r8_cells_summary_run1_output.txt', 'w', encoding='utf-8', newline='\n')
def p(s):
    print(s); out.write(s + '\n')
def f(v):
    return float(v) if isinstance(v, str) else v
for name in [('rjob_%02d' % i) for i in range(10)] + ['rctl_00', 'rctl_01']:
    d = json.loads((HERE / 'r3_out' / (name + '.json')).read_text(encoding='utf-8'))
    j = d['job']
    ex = [e for e in d['res']['exact'] if e.get('accepted')]
    k = j['k']
    m3 = 0.5681 * k * MR / 0.540755
    pas = [e for e in ex if f(e['R_lo']) >= THR]
    b = max(ex, key=lambda e: f(e['R_lo'])) if ex else None
    why = []
    if b:
        if f(b['R_lo']) < THR: why.append('R_lo')
        if f(b['R_core_lo']) < THR / 2: why.append('core (tail production)')
        if b['DL2']: why.append('DL2')
        if not b['hierarchical']: why.append('not HIERARCHICAL')
        if b['Delta'] > 10: why.append('TUNED')
    cell = j.get('cell')
    p('%s: k %.2f %s band %s %s%s lam %s | label %s | accepted %d, R_lo>=R_thr %d, strict %d | max R_lo %.3f max R_hi %.3f'
      % (name, k, j['hist'], j['band'], j['ang'], (' cell D%d M%d' % tuple(cell)) if cell else '', j['lam'], d['label'],
         len(ex), len(pas), d['n_strict'], max(f(e['R_lo']) for e in ex), max(f(e['R_hi']) for e in ex)))
    if b:
        p('    best by R_lo: R_lo %.3f R_core_lo %.3f DL2_max %.2f hier %s M %s M_3/m3max %.3f m_1 %.2f meV delta %.1f'
          ' -> fails: %s' % (f(b['R_lo']), f(b['R_core_lo']), b['DL2_max'], b['hierarchical'],
                             ['%.2e' % x for x in b['M']], b['M'][2] / m3, 1e3 * b['ml'], math.degrees(b['delta']),
                             ', '.join(why) or 'nothing (strict)'))
out.close()
