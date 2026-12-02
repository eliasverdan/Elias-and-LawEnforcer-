"""Referee scratch: the X_L share and y_t^PS of the TST carriers (cells at M_k; fixed points at the grid point where
their chart point was found, and the chart position u_vt), plus each carrier's producing state.  Read-only."""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(SR, 'results')
SIG_HI = 1.0 / 0.49
tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
OUT = []


def out(s=''):
    OUT.append(s)
    print(s)


# index checkpoint exact points by u
idx = []
with open(os.path.join(RES, 'tst_run_run1_checkpoint.jsonl')) as f:
    for line in f:
        o = json.loads(line)
        for p in (o.get('res') or {}).get('exact', []) or []:
            idx.append((o.get('jid') or o.get('key') or '', p))


def match(u):
    best, bd = None, 9
    for j, p in idx:
        d = max(abs(a - b) for a, b in zip(p['u'], u))
        if d < bd:
            best, bd = (j, p), d
    return best, bd


for zt in ['z2', 'z1']:
    d = tst['decisive'][zt]['sets']['decisive']
    out('=== %s' % zt)
    for ks, pk in d['per_k'].items():
        for e in pk['entries']:
            if e['link']['cell'] == int(ks) and e['row']['sigma'] >= SIG_HI:
                out('  cell k%s %s|%s sigma %.2f sin2 %.3f y_t_PS %.3f vt %.3e Delta %.2f z_dom %.3f u_vt %.12f M_dom %.3e'
                    % (ks, e['card'], e['history'], e['row']['sigma'], e['sin2'], e['y_t_PS'], e['vt'], e['Delta'],
                       e['z_dom'], e['u'][5], e['M_dom']))
    for r in d['fixed_point']['rows']:
        if r.get('status') == 'converged' and r.get('strict_star') and r['sigma_star'] >= SIG_HI:
            (j, p), dd = match(r['u'])
            dbl = p.get('doublet') or {}
            vt = p.get('vt')
            vt = vt.get('re') if isinstance(vt, dict) else vt
            # the step record at M* (last evaluated step), if present
            st = [s for s in r.get('steps', []) if abs(s['M'] / r['M_star'] - 1) < 1e-12]
            ytM = st[0].get('y_t_PS') if st else None
            out('  fp   k%d %s|%s sigma %.2f M* %.3e | at grid point (job %s, du %.0e): sin2 %s y_t_PS %s vt %s | '
                'u_vt %.12f | y_t_PS at M* (step record) %s'
                % (r['k'], r['card'], r['history'], r['sigma_star'], r['M_star'], j, dd, dbl.get('sin2'),
                   dbl.get('y_t_PS'), vt, r['u'][5], ytM))
with open(os.path.join(HERE, 'ref_shares_output.txt'), 'wb') as fh:
    fh.write(('\n'.join(OUT) + '\n').encode('utf-8'))
