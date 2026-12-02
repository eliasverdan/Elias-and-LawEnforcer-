"""Builder scratch: list the carriers of Test S-nu run 1 (sigma >= sigma_hi) from the published record.
Only published fields: spectrum, z_dom, sources, chart point identity, M*, sigma, strictness, R_lo, R_core_lo."""
import json
import sys
import math
from collections import Counter

REC = sys.argv[1]
SIG_HI = 2.0408163265
d = json.load(open(REC))
dec = d['decisive']['decisive']
pk = dec['per_k']
fp = d['fixed_point']['decisive']
G = d['grid']['inputs']

print('grid inputs keys:', list(G['3'].keys())[:30])
cells = []
for k in sorted(pk, key=int):
    for e in pk[k]['entries']:
        if e['link']['consistent'] and 'row' in e and e['row']['sigma'] >= SIG_HI:
            cells.append(e)
print('cell carriers:', len(cells))
for e in cells:
    g = G[str(e['k'])]
    Tc = g['T_G'] if e['history'] == 'H1' else g['T_RH']
    zs = [m / Tc for m in e['M']]
    print('  k%d %-10s %-12s cls %2d sgn %+d M (%.4e %.4e %.4e) z(M_i/T_c) (%.4f %.4f %.6f) z_dom %.6f sigma %.3f R_lo %.3f R_core_lo %.3f Delta %.3f yt %.3f'
          % (e['k'], ','.join(e['sources']), '/'.join(e['parities']), e['cls'], e['sgn'], e['M'][0], e['M'][1], e['M'][2],
             zs[0], zs[1], zs[2], e['z_dom'] if e['z_dom'] is not None else float('nan'), e['row']['sigma'], e['R_lo'],
             e['R_core_lo'], e['Delta'], e['y_t_PS']))

# fixed points
fps = [r for r in fp['rows'] if r['status'] == 'converged' and r.get('strict_star') and r['sigma_star'] >= SIG_HI]
print('fixed-point carriers:', len(fps))
print('  start grid points:', Counter(r['k'] for r in fps))
print('  sources:', Counter(','.join(r['sources']) for r in fps))
for r in fps:
    fin = [s for s in r['steps'] if s.get('M') == r['M_star']][-1]
    print('  from k%d %-24s M* %.6e M_p (%.4e %.4e %.4e) sigma* %.3f r %.6f R_lo %.3f R_core_lo %.3f Delta %.3f yt %.3f n_steps %d cell %s consistent %s'
          % (r['k'], ','.join(r['sources']), r['M_star'], r['M_p'][0], r['M_p'][1], r['M_p'][2], r['sigma_star'],
             fin['r'], fin['R_lo'], fin['R_core_lo'], fin['Delta'], fin['y_t_PS'], len(r['steps']), r['cell'],
             r['consistent']))

# overlap between cell carriers and fixed-point carriers (same chart point)
def ckey_entry(e):
    return (e['card'], e['history'], int(e['cls']), tuple(round(float(x), 12) for x in e['u']))

ent_by_spec = {}
for k in pk:
    for e in pk[k]['entries']:
        ent_by_spec[(int(k), tuple(round(x, 6) for x in e['M']))] = e
fp_keys = set()
miss = 0
for r in fps:
    e = ent_by_spec.get((r['k'], tuple(round(x, 6) for x in r['M'])))
    if e is None:
        miss += 1
        continue
    fp_keys.add(ckey_entry(e))
print('fixed-point carriers matched to entries:', len(fps) - miss, 'missing', miss)
cell_keys = set(ckey_entry(e) for e in cells)
print('chart points: cell carriers %d unique, fixed-point carriers %d unique, both %d'
      % (len(cell_keys), len(fp_keys), len(cell_keys & fp_keys)))
# history split
print('cell carriers by history:', Counter(e['history'] for e in cells), 'by card', Counter(e['card'] for e in cells))
print('fp carriers by source history:', Counter(r['sources'][0].split('|')[1] for r in fps))
