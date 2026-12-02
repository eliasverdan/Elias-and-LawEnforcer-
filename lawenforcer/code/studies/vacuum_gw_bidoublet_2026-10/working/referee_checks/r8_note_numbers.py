"""Referee check r8 (no engine): trace the NOTE's numbers that are not in note_tables_output.txt to the result files.
Usage: python r8_note_numbers.py > r8_note_numbers_output.txt
"""
import json
import pathlib
import numpy as np

W = pathlib.Path(__file__).resolve().parents[1]
R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
T2 = R['T2']
KS = sorted(T2, key=float)
GW = W.parents[1]/'vacuum_gw_2026-10'/'working'
P1 = json.loads((GW/'gw_run1.json').read_text(encoding='utf-8'))
P2 = json.loads((GW/'gw_run2.json').read_text(encoding='utf-8'))

print('--- t_D5 against the parent T2 crossings')
par = {}
for src in (P1, P2):
    for k, v in src.get('T2', {}).items():
        if 't_D5' in v:
            par[k] = v['t_D5']
n = 0
worst = 0.0
for k in KS:
    if k in par:
        d = abs(T2[k]['b']['t_D5'] - par[k])
        worst = max(worst, d)
        n += 1
        print(f'  {k}: {T2[k]["b"]["t_D5"]:.12f} parent {par[k]:.12f} |d| {d:.1e}')
print(f'  {n} kappa compared, max |dt| {worst:.1e}')

print('--- case (a): the plane at t1 and the flat direction')
for k in KS:
    a = T2[k]['a']
    fl = a['flat']
    h = fl['H'] or {}
    print(f"  {k}: disc {a['plane']['disc']:+.2e}; flat phi share {fl['phi_share']:.4f}; H sv {h.get('sigma_ratios')}; "
          f"colour {h.get('colour_marg')}; D5 orbit {h.get('D5_orbit')}; phi in light R {fl.get('phi_in_light_R')}")
dis = [abs(T2[k]['a']['plane']['disc']) for k in KS if float(k) >= 1.0075]
print(f'  max |disc| for kappa >= 1.0075: {max(dis):.2e}')

print('--- case (a): the arena at 1.000-1.0075 (best off-orbit / worst bad) and the vacuum scales at kappa_ref')
for k in ('1.000000', '1.005000', '1.007500', '1.010000', '1.070000'):
    a = T2[k]['a']
    ar = a['arena']
    bo, wb = ar.get('best_off_orbit'), ar.get('worst_bad')
    def htyp(c):
        h = (c or {}).get('H') or {}
        return f"sv {h.get('sigma_ratios')} colour {h.get('colour_marg')} D5orb {h.get('D5_orbit')} phi share {c.get('phi_share'):.4f}"
    print(f"  {k}: vacuum V {a['vacuum']['V']:+.4e} {htyp(a['vacuum']['cls'])}")
    if bo:
        print(f"     best off-orbit {bo['start']} dV_rel {bo['dV_rel']:+.4f} {htyp(bo['cls'])}")
    if wb:
        print(f"     worst bad {wb['start']} dV_rel {wb['dV_rel']:+.4f} {htyp(wb['cls'])}")
    rows = ar['rows']
    phi0 = [r for r in rows if r['phi_share'] < 1e-12]
    print(f"     {len(phi0)} endpoints with phi share < 1e-12; dV_rel of those: min {min(r['dV_rel'] for r in phi0):+.4f}")
a = T2['1.070000']['a']
sc = a['vacuum']['scales']
vm = np.array(sc['vector_masses'])
print(f"  kappa_ref scales: |q| {sc['q_norm']:.4f} |phi| {sc['phi_norm']:.4f} = {sc['phi_GeV']:.3e} GeV; fermion max "
      f"{sc['fermion_max']:.4f} = {sc['fermion_max_GeV']:.3e} GeV; vector max {vm.max():.4f}; massless vectors "
      f"{int(np.sum(vm < 1e-8))}; mu1 {a['mu1']:.4f} = {a['mu1']*9.766e14:.3e} GeV; moved {a['vacuum']['moved']:.4f}")
print(f"  |x_vac|/mu1 over kappa: " + ', '.join(f"{k}: {T2[k]['a']['vacuum']['cls']['norm']/T2[k]['a']['mu1']:.3f}"
                                         for k in KS if T2[k]['a'].get('vacuum')))
print('--- DIAG scale variation')
D = R['DIAG']
for dt, v in D['scale_a'].items():
    print(f"  (a) {dt}: radial s {v['radial']['s']:.4f} V {v['radial']['V']:+.4e} GW {v['radial']['GW']}; analytic s "
          f"{v['analytic'].get('s'):.4f}")
for dt, v in D['scale_b'].items():
    print(f"  (b) {dt}: ref rho {v['ref']['rho_eq']:.4f} GW {v['ref']['GW']}; at m_sc {v['at_m_sc']['label']} phi min "
          f"{v['at_m_sc'].get('phi_min'):+.3e} rho {v['at_m_sc']['radial']['rho_eq']:.4f}; at 1.05 m_sc {v['at_105_m_sc']['label']} "
          f"phi min {v['at_105_m_sc'].get('phi_min'):+.3e}")

print('--- case (b): H eigenvalues at 1.000 / 1.005, windows, tree and induced ratios')
for k in ('1.000000', '1.005000'):
    for rg in T2[k]['b']['rungs']:
        print(f"  {k} rung {rg['c']}: H_neg {rg['H_neg']} lowest {rg['H_eig_low'][0]:+.3e} 12th {rg['H_eig_low'][11]:+.3e} "
              f"tol {rg['H_tol']:.2e}")
for k in KS:
    b = T2[k]['b']
    if 'm_th' not in b:
        continue
    print(f"  {k}: window {b['window']} m_wall {b.get('m_wall')} | m_th/tree - 1 {b['m_th']/b['m_th_tree'] - 1:+.4f} "
          f"1 - tree/m_th {1 - b['m_th_tree']/b['m_th']:+.4f} | m10/LL {b['induced_at_th']['m10_sq']/b['induced_at_th']['referee_LL_estimate']:.3f}"
          f" u10 {b['u'][0]:+.4f} u6 {b['u'][1]:+.4f} | m_th/mu*^2 {b['m_th']/b['mu_star']**2:.3f} | term/depth "
          f"{b['induced_at_th']['ratio_to_depth']:+.3f} | at_th phi min {b['at_th'].get('phi_min'):+.3e}")
print('--- P2: sqrt(m_glob) against mu1 and mu*')
p2 = {}
for f in sorted(W.glob('p2_glob*.json')):
    p2.update(json.loads(f.read_text(encoding='utf-8')))
for k in sorted(p2, key=float):
    e = p2[k]
    if e.get('m_glob') is None:
        continue
    a, b = T2[k]['a'], T2[k]['b']
    sm = e['m_glob']**0.5
    print(f"  {k}: sqrt(m_glob) {sm:.4f} = {sm/a['mu1']:.3f} mu1 = {sm/b['mu_star']:.2f} mu*; mu1/mu* "
          f"{a['mu1']/b['mu_star']:.2f}; m_glob/mu1^2 {e['m_glob']/a['mu1']**2:.4f}")
