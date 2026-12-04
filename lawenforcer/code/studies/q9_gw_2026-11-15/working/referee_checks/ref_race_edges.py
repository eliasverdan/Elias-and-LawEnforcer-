"""Referee check: the race's edge states (OTHER-FIRST classes, the 1.0175 competitor, the NO-GW points), read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, pathlib
R = pathlib.Path(str(_REPO / "code/studies/vacuum_su16_gw_race_2026-10/working"))
r2 = json.loads((R/'race_run2.json').read_text(encoding='utf-8'))
for k in ['1.000000', '1.002000', '1.005000', '1.010000', '1.015000', '1.017500', '1.018125', '1.057500', '1.060000']:
    a = r2['T2'][k]['a']
    print('=' * 30, k, r2['T2'][k]['label'], 'reason', a.get('reason'))
    fl = a.get('flat') or {}
    H = (fl.get('cls') or fl).get('H') if isinstance(fl, dict) else None
    print(' flat keys', list(fl.keys())[:20])
    if fl.get('cls'):
        c = fl['cls']
        print(' flat cls H', {kk: c['H'].get(kk) for kk in ('rank_one', 'sigma_ratios', 'colour_marg', 'sextet_frac', 'D5_orbit')} if c.get('H') else None, 'phi_share', c.get('phi_share'))
    v = a.get('vacuum') or {}
    if v:
        c = v.get('cls', {})
        print(' vacuum label', v.get('label'), 'V', v.get('V'), 'H', {kk: c['H'].get(kk) for kk in ('rank_one', 'sigma_ratios', 'colour_marg', 'sextet_frac', 'D5_orbit')} if c.get('H') else None)
    ar = a.get('arena') or {}
    if ar:
        print(' arena n', ar.get('n'), 'orbit', ar.get('n_orbit'), 'bad', ar.get('n_bad'), 'GLOBAL', ar.get('GLOBAL'))
        wb = ar.get('worst_bad')
        if wb:
            c = wb['cls']
            print('  worst_bad V', wb['V'], 'dV_rel', wb.get('dV_rel'), 'H', {kk: c['H'].get(kk) for kk in ('rank_one', 'sigma_ratios', 'colour_marg', 'sextet_frac', 'D5_orbit')} if c.get('H') else None, 'phi_share', c.get('phi_share'), 'wall', c.get('wall'))
    gw = a.get('gw') or a.get('radial') or {}
    for kk in ('gw', 'radial', 'gw_point', 'no_gw_detail', 'gw_analytic'):
        if kk in a:
            vv = a[kk]
            if isinstance(vv, dict):
                print(' ', kk, {x: vv.get(x) for x in ('s', 'interior', 'grid_index', 's_wall', 'GW', 'dV0', 'reason')})
                if 'analytic' in vv:
                    print('   analytic', vv['analytic'])
            else:
                print(' ', kk, vv)
    print(' keys of a:', list(a.keys()))
