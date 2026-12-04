"""Referee check: recompute Part C's key numbers and labels from the stored tvr_C_*_run1.json (read-only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, glob, pathlib, math
H = pathlib.Path(str(_REPO / "code/studies/q9_gw_2026-11-15/working"))
TOL = 1e-9
rows = []
for f in sorted(glob.glob(str(H/'tvr_C_*_run1.json'))):
    d = json.loads(open(f, encoding='utf-8').read())
    k = d['kappa']
    fr = d.get('frame', {})
    can = fr.get('canonical', {})
    out = dict(k=k, mode=d['mode'], label=d.get('label'), deciding=d.get('deciding'),
               u_can=can.get('u_light'), u_raw_json=fr.get('raw_u_light_race_json'),
               u_raw_here=(fr.get('race_vacuum_here') or {}).get('u_light'),
               gap=can.get('gap_rel'), block_mix=can.get('block_mix'), mix_tstar=fr.get('mixing_rel_tstar'),
               tree_light=fr.get('tree_light'), checks={kk: vv.get('ok') for kk, vv in d['checks'].items()},
               ktr={kk: (vv.get('max_rel', vv.get('d', vv.get('dV_rel')))) for kk, vv in d['checks'].items()})
    ktr3 = d['checks'].get('KTR3', {})
    out['ktr3'] = (ktr3.get('dV_rel'), ktr3.get('ds_rel'))
    tu = d.get('tuning')
    if tu:
        out['tune_status'] = tu['status']
        out['m_tree'] = tu['m_tree']
        out['m_tune'] = tu.get('m_tune')
        out['m_over_tree'] = (tu['m_tune']/tu['m_tree']) if tu.get('m_tune') is not None else None
        out['scan'] = [(s['m']/tu['m_tree'], s['GW'], s['light_min'], s['depth']) for s in tu['scan']]
        if tu['status'] == 'GW-LOST':
            out['gw_lost_at'] = [x/tu['m_tree'] for x in tu['gw_lost_at']]
            out['last_gw'] = tu['last_gw_point']
    if d.get('label') in ('DOUBLET-DEEPER', 'OTHER-DEEPER', 'D5-STAYS'):
        depth_t = d['induced']['depth_tuned']
        depth_s = d['induced']['depth_star']
        comps = []
        dt_own = ((d.get('own_scale') or {}).get('point') or {}).get('depth_tree')
        if dt_own is not None and dt_own < depth_t - TOL*abs(depth_t):
            comps.append(('C4 own tree', dt_own, 'PURE-PHI', False))
        for kk in ('ms_tstar', 'ms_own'):
            c = (d.get(kk) or {}).get('competitor')
            if c is not None:
                comps.append((kk, c['depth'], c['label'], c['cls']['wall']))
        worst = min(comps, key=lambda z: z[1]) if comps else None
        lab = ('DOUBLET-DEEPER' if worst[2] == 'PURE-PHI' else 'OTHER-DEEPER') if worst else (
            'OTHER-DEEPER' if not d['D5_tuned_local_minimum'] else 'D5-STAYS')
        out.update(depth_t=depth_t, depth_star=depth_s, tuned_over_untuned=depth_t/depth_s,
                   term_ratio=d['induced']['ratio_term_to_depth'], rho_ratio=d['induced']['rho_tuned_over_rho_star'],
                   comps=[(c[0], c[1], c[2], c[3], abs(c[1])/abs(depth_t)) for c in comps], recomputed_label=lab,
                   recomputed_ratio=(abs(worst[1])/abs(depth_t) if worst else None), stored_ratio=d.get('depth_ratio'),
                   u_t=d['tuned_frame']['u_light'], b1=d['b1'], b2=d['b2'],
                   t_star=d['t_star'], t_phi=d['own_scale'].get('t'), own_label=d['own_scale']['label'],
                   g_tstar=(d['own_scale'].get('clamped_tv') or {}).get('g_at_tstar'),
                   one_scale_tree=d['doublet_one_scale'].get('depth_tree'),
                   one_scale_loop=(d['doublet_one_scale'].get('one_loop') or {}).get('depth'),
                   own_tree=dt_own, own_loop=((d['own_scale'].get('point') or {}).get('one_loop') or {}).get('depth'),
                   ms_tstar_n=(d['ms_tstar']['arena']['n'], d['ms_tstar']['arena']['n_bad'], d['ms_tstar']['arena']['n_orbit']),
                   ms_own_n=((d.get('ms_own') or {}).get('arena') or {}).get('n'),
                   ms_own_bad=((d.get('ms_own') or {}).get('arena') or {}).get('n_bad'),
                   comp_sv=d['ms_tstar']['competitor']['phi_sv'], comp_norm=d['ms_tstar']['competitor']['cls']['norm'],
                   comp_fmax=d['ms_tstar']['competitor']['cls']['fermion_mass_max_Y0'],
                   own_comp_sv=((d.get('ms_own') or {}).get('competitor') or {}).get('phi_sv'),
                   local_min=d['D5_tuned_local_minimum'], H_neg=d['D5_tuned']['H_neg'], phi_neg=d['D5_tuned']['phi_neg'],
                   U_D5=d['U_tstar']['D5'], U_phi=d['U_tstar']['phi'], k_u=d['portals_tstar']['k_u'], k_d=d['portals_tstar']['k_d'],
                   rho_s=d['D5']['radial']['rho_eq'], V0_t=d['D5_tuned']['V0'])
    rows.append(out)
for r in rows:
    print('=' * 100)
    for kk, vv in r.items():
        print(f'  {kk}: {vv}')
