# Referee of Test M-J run 2: read-only tables from the stored curve records. Recomputes no fit.
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
CURVES = ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6',
          'G0', 'V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3']
MT0 = 172.57


def g(d, *ks):
    for k in ks:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def fmt(x, f='%.4f'):
    return f % x if isinstance(x, (int, float)) and not isinstance(x, bool) else str(x)


def row(k, p):
    if not isinstance(p, dict):
        return '%-7s %r' % (k, p)
    c = p.get('consistency') or {}
    mj = p.get('mj') or {}
    fail = ''.join(x for x in 'abcd' if c.get(x) is False)
    i2 = p.get('item2')
    i2s = ''
    if isinstance(i2, dict):
        i2s = ' item2{%s}' % ','.join('%s' % kk for kk in i2.keys())
    return ('%-7s %-22s n %-9s Mh %-9s Mt %-9s dMt %-7s cons %-5s fail %-4s f %-6s lam_s %-9s cPhi_min %-10s '
            'light_min %-10s dipXL %-7s phid %-7s kHpos %-7s lamL %-9s meth %s%s kept %s') % (
        k, p.get('status'), fmt(p.get('n'), '%.6f'), fmt(p.get('Mh'), '%.4f'), fmt(p.get('Mt'), '%.4f'),
        fmt((p.get('Mt') - MT0) if isinstance(p.get('Mt'), float) else None, '%+.3f'),
        p.get('consistent'), fail or '-', fmt(c.get('f_ktr'), '%.3f'), fmt(c.get('lam_s_removal'), '%.5f'),
        fmt(c.get('PS_min_lam_h'), '%.3e'), fmt(mj.get('PS_min_lam_light_tree'), '%.3e'),
        fmt(mj.get('light_dip_over_XL_min'), '%.4f'), fmt(mj.get('phid_m2_over_mR2'), '%.3f'),
        fmt(mj.get('kappa_H_phid_positive'), '%.3f'), fmt(mj.get('lam_light'), '%.5f'),
        g(p, 'fit', 'method'), i2s, p.get('item2_kept'))


names = sys.argv[1:] or CURVES
for name in names:
    d = json.load(open(os.path.join(RES, 'msj_curve_%s_run2.json' % name)))
    print('=' * 100)
    print(name, json.dumps(d['curve']))
    print('counts', d['counts'], 'has_target', d['has_target'], 'code_failures', d['code_failures'],
          'anchor_start_used', d.get('anchor_start_used'), 'seconds', d.get('seconds'))
    print('started_from_inconsistent_fit', d.get('started_from_inconsistent_fit'))
    keys = sorted(d['points'].keys(), key=float)
    for k in keys:
        print(row(k, d['points'][k]))
        if abs(float(k) - 18.25) < 1e-9:
            print(row('anchor', d['anchor']))
