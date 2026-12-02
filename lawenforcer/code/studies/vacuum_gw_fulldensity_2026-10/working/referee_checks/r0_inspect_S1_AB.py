"""Referee r0b: print step 1's F10 classification and the tv_A / tv_B rows in a readable form (no computation)."""
import json
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
s1 = json.loads((W/'fd_step1_run1.json').read_text(encoding='utf-8'))
print('step 1 keys', list(s1.keys()))
print('checks', s1['checks'])
print('portal_spec', {k: v for k, v in s1['portal_spec'].items() if k != 'eig_all'}, 'eig', s1['portal_spec']['eig_all'])
print('portal_exchange_per_kappa', {k: v for k, v in s1['portal_exchange_per_kappa'].items() if k != 'eig_all'},
      'eig', s1['portal_exchange_per_kappa']['eig_all'])
for k, v in s1['portal_spec_pieces'].items():
    print('piece', k, {kk: vv for kk, vv in v.items() if kk != 'eig_all'}, 'eig', v['eig_all'])
for r in s1['F10']:
    print('F10', r['kappa'], 'plane', {k: r['plane'][k] for k in ('Q', 'k', 'k_hi', 'd', 'disc', 'R_plane_min',
                                                                   'phi_share_at_min')})
    print('    R_D5', r['R_D5'], 'sphere_Rmin', r['sphere_Rmin'], 'start', r['sphere_start'], 'cls', r['sphere_cls'],
          'n_below_zero', r['sphere_n_below_zero'], 'second', r['second_orbit'])
for r in s1['phi_quartic']:
    print('phi4', r['kappa'], r['min'], r['descended_min'], r['Phi_sv_at_min'], r['named'], r['g2_over_8'],
          r['g2_16_4mk'])
A = json.loads((W/'tv_A_run1.json').read_text(encoding='utf-8'))
print('A rho_tree', A['rho_tree'], 'KT3', A['KT3'])
for r in A['rows'][:1] + A['rows'][7:8] + A['rows'][16:17] + A['rows'][23:24]:
    print('A row', r['model'], r['kappa'], 'scalars', r['scalars'])
    t = r['tuned']
    print('   tuned', {k: t[k] for k in ('rho', 'mH2', 'mu2', 'ratio', 'label', 'D5_saddle', 'tree_global')})
    print('   plane', t['plane'])
    print('   plane_rot', t['plane_rot'])
B = json.loads((W/'tv_B_run1.json').read_text(encoding='utf-8'))
for r in B['rows']:
    print('B row', r['model'], r['kappa'], r['n_starts'], r['best_V'], r['best_start'], r['label'], 'plane_min',
          r['plane_min'], 'batch', r['batch'])
    c = r['best_cls']
    print('   cls', {k: c.get(k) for k in ('norm', 'H_share', 'phi_share', 'phi_sv', 'phi_in_light_R', 'wall',
                                           'D5_orbit80')})
    print('   cls H', c.get('H'))
    print('   polished', [(p['start'], p['V'], round(p['phi_share'], 4)) for p in r['polished']])
