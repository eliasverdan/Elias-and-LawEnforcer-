"""Referee r0: print the C-part result files' contents in a readable form (no computation)."""
import json
import sys
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]


def short(v, n=6):
    if isinstance(v, float):
        return f'{v:.{n}g}'
    if isinstance(v, list) and len(v) > 8:
        return f'[list of {len(v)}]'
    return v


for f in sorted(W.glob('tv_C_*_run1.json')):
    d = json.loads(f.read_text(encoding='utf-8'))
    print('=====', f.name)
    for k, v in d.items():
        if k == 'nodes':
            print('nodes:', [(round(n['t'], 4), short(n['R_D5'])) for n in v])
        elif k == 'own_scale':
            print('own_scale label', v.get('label'), 't', v.get('t'), 'bisections', v.get('bisections'))
            print('  node_scan', [(round(a, 4), (None if b is None else round(b, 5))) for a, b in v.get('node_scan', [])])
            for h in v.get('history', []):
                print('  hist', {kk: short(vv) for kk, vv in h.items() if not isinstance(vv, dict)})
            pt = v.get('point', {})
            print('  point', {kk: short(vv) for kk, vv in pt.items() if not isinstance(vv, dict)})
            if 'one_loop' in pt:
                ol = pt['one_loop']
                print('  point one_loop depth', ol.get('depth'), 'radial', {kk: short(vv) for kk, vv in ol['radial'].items()})
        elif k == 'doublet_one_scale':
            print('doublet_one_scale', {kk: short(vv) for kk, vv in v.items() if not isinstance(vv, dict)})
            if 'one_loop' in v:
                print('   one_loop depth', v['one_loop'].get('depth'), {kk: short(vv) for kk, vv in v['one_loop']['radial'].items()})
        elif k == 'multistart_mustar':
            print('multistart: doublet_radial', {kk: short(vv) for kk, vv in v['doublet_radial'].items()})
            ar = v['arena']
            print('  n', ar['n'], 'n_orbit', ar['n_orbit'], 'n_bad', ar['n_bad'], 'GLOBAL', ar['GLOBAL'])
            print('  best_off_orbit', ar['best_off_orbit'] and {kk: short(ar['best_off_orbit'][kk]) for kk in ('start', 'V', 'dV_rel')})
            print('  worst_bad', ar['worst_bad'] and {kk: short(ar['worst_bad'][kk]) for kk in ('start', 'V', 'dV_rel')})
            c = v['competitor']
            if c:
                print('  competitor dV_rel', c['dV_rel'], 'norm/mu', c['norm_over_mu'])
                cl = c['cls']
                print('   cls', {kk: short(cl.get(kk)) for kk in ('phi_share', 'H_share', 'phi_sv', 'D5_orbit80', 'wall',
                                                                  'fermion_mass_max_Y0', 'phi_in_light_R', 'norm')})
                print('   cls H', cl.get('H'))
            rows = ar['rows']
            nb = sorted(rows, key=lambda r: r['dV_rel'])[:8]
            print('  lowest rows', [(r['start'], round(r['dV_rel'], 4), r['orbit'], round(r['phi_share'], 3), r['wall'])
                                    for r in nb])
        elif k == 'D5':
            print('D5 radial', {kk: short(vv) for kk, vv in v['radial'].items()}, 'V0', v.get('V0'))
        elif k in ('scalars_tstar', 'U', 'D5_with_tuned_masses', 'KT1'):
            print(k, {kk: short(vv) for kk, vv in v.items()})
        else:
            print(k, ':', short(v) if not isinstance(v, dict) else v)
