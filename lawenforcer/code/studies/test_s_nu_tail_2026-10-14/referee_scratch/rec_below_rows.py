"""Referee scratch: published rows of the run-1 strict fixed points that converged below their start grid point."""
import json, sys
d = json.load(open(sys.argv[1], encoding='utf-8'))
pk = d['decisive']['decisive']['per_k']
G = d['grid']['inputs']
M_R = 45179895474961.92
for r in d['fixed_point']['decisive']['rows']:
    Mk = G[str(r['k'])]['M']
    if r['status'] == 'converged' and r.get('strict_star') and r['M_star'] < Mk:
        h = r['sources'][0].split('|')[1]
        ent = [e for e in pk[str(r['k'])]['entries'] if [round(x, 3) for x in e['M']] == [round(x, 3) for x in r['M']]][0]
        Tk = (Mk / 13.0) if h == 'H1' else 1e12 * Mk / M_R
        Ts = (r['M_star'] / 13.0) if h == 'H1' else 1e12 * r['M_star'] / M_R
        print('k%d %s M*/M_k %.3f z_dom(M_k) %.4f ; M at M_k %s z %s ; M at M* %s z %s ; sigma* %.3f' % (
            r['k'], r['sources'], r['M_star'] / Mk, ent['z_dom'], ['%.3e' % x for x in r['M']],
            ['%.3f' % (x / Tk) for x in r['M']], ['%.3e' % x for x in r['M_p']], ['%.3f' % (x / Ts) for x in r['M_p']],
            r['sigma_star']))
