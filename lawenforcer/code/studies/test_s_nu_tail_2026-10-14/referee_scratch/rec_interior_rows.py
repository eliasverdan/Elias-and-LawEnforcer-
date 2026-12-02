"""Referee scratch: the published fixed-point rows of run 1's interior-producer entries at k0-k2 (record fields only)."""
import json, sys
d = json.load(open(sys.argv[1], encoding='utf-8'))
pk = d['decisive']['decisive']['per_k']
rows = d['fixed_point']['decisive']['rows']
G = d['grid']['inputs']
for k in ('0', '1', '2'):
    for e in pk[k]['entries']:
        if e.get('z_dom') is not None and e['z_dom'] < 2.9:
            hit = [r for r in rows if r['k'] == int(k) and [round(x, 3) for x in r['M']] == [round(x, 3) for x in e['M']]]
            for r in hit:
                last = r['steps'][-1] if r['steps'] else {}
                print('k%s %s z_dom %.4f r %.4f -> status %s M* %s strict* %s sigma* %s ; last step M %.4e strict %s R_lo %s M_p %s'
                      % (k, ','.join(e['sources']), e['z_dom'], e['link']['r'], r['status'], r.get('M_star'),
                         r.get('strict_star'), r.get('sigma_star'), last.get('M', float('nan')), last.get('strict'),
                         last.get('R_lo'), ['%.3e' % x for x in (last.get('M_p') or [])]))
                for s in r['steps']:
                    Hk = e['sources'][0].split('|')[1]
                    Tc = (s['M'] / 13.0) if Hk == 'H1' else 1e12 * s['M'] / 45179895474961.92
                    zp = [m / Tc for m in (s.get('M_p') or [])]
                    print('     step M %.4e exists %s acc %s strict %s R_lo %s r %s z(M_p/T_c) %s' % (
                        s['M'], s.get('exists'), s.get('accepted'), s.get('strict'),
                        ('%.3f' % s['R_lo']) if isinstance(s.get('R_lo'), (int, float)) else s.get('R_lo'),
                        ('%.4f' % s['r']) if s.get('r') else None, ['%.3f' % z for z in zp]))
