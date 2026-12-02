"""Print the tree-level vacuum check's tables (markdown) from tv_*_run1.json, so that no number is copied by hand.
Usage: PYTHONIOENCODING=utf-8 python tv_tables.py > tv_tables_output.txt
"""
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent


def load(name):
    f = HERE/f'tv_{name}_run1.json'
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


def e(x, n=2):
    return '—' if x is None else f'{x:.{n}e}'.replace('e-0', 'e-').replace('e+0', 'e+')


def f(x, n=3):
    return '—' if x is None else f'{x:.{n}f}'


K = load('K')
if K:
    print('Checks:', {k: v.get('ok') for k, v in K['checks'].items()}, K['checks'])
A = load('A')
if A:
    print(f"\n### A: tree level with a tree H mass (mu0 couplings; rho* = {A['rho_tree']:.6f})\n")
    print('| model | κ | Q | k_u | d_u | k_u²/(16Qd_u) | label | D5 saddle | d_eff | D5 V | doublet V | k_u (rotated) | '
          'rotated global | rotated V |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for r in A['rows']:
        s, t = r['scalars'], r['tuned']
        pl, pr = t['plane'], t['plane_rot']
        print(f"| {r['model']} | {r['kappa']:.4f} | {e(s['Q'], 4)} | {e(s['k_u'], 4)} | {e(s['d_u'], 4)} | {f(t['ratio'], 4)} | "
              f"{t['label']} | {t['D5_saddle']} | {e(pl['d_eff'], 3)} | {e(pl['points'].get('D5', {}).get('V'), 4)} | "
              f"{e(pl['points'].get('doublet', {}).get('V'), 4)} | {e(s['k_u_rot'], 3)} | {pr['global_name']} | "
              f"{e(pr['global_V'], 4)} |")
    print('\nKT3:', A['KT3'])
B = load('B')
if B:
    print('\n### B: the 80-field tree multi-start with the tuned masses (mu0)\n')
    print('| model | κ | starts | deepest V | its start | φ share | H σ ratios | H R-index marginals | D5 V | doublet V | '
          'rotated plane | label |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|')
    for r in B['rows']:
        c = r['best_cls']
        h = (c.get('H') or {}) if c.get('H_share', 1.0) > 1e-12 else {}   # H = 0: its shape columns are noise (m10)
        print(f"| {r['model']} | {r['kappa']:.2f} | {r['n_starts']} | {e(r['best_V'], 5)} | {r['best_start']} | "
              f"{f(c['phi_share'], 4)} | {h.get('sigma_ratios', '—')} | {h.get('weak_marg', '—')} | {e(r['D5_V'], 4)} | "
              f"{e(r['doublet_V'], 4)} | {r['rotated_global'][0]} {e(r['rotated_global'][1], 4)} | {r['label']} |")
print('\n### C: without a tree H mass (GW): D5 at mu* against the doublet-only vacuum at its own scale\n')
print('| model | κ | t* | ρ* | D5 depth V* | k_u(t*) | d_u(t*) | m_u²(μ₀) | own scale | t_φ | d_u(t_φ) | doublet depth (tree) '
      '| ratio | ratio, one-scale | ratio, one loop | label | d_eff(t*) | D5 with the tuned masses |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for model in ('FD', 'Honly'):
    for kap in (1.07, 1.10, 1.00):
        r = load(f'C_{model}_{kap:.4f}')
        if r is None:
            continue
        if r.get('label') in ('NOCROSS', 'NO-REF'):
            print(f"| {model} | {kap:.2f} | {f(r.get('t_star'), 4)} | — | — | — | — | — | — | — | — | — | — | — | — | "
                  f"{r['label']} | — | — |")
            continue
        sc = r['scalars_tstar']
        own = r.get('own_scale') or {}
        pt = own.get('point') or {}
        dm = r.get('D5_with_tuned_masses') or {}
        print(f"| {model} | {kap:.2f} | {f(r['t_star'], 4)} | {e(r['D5']['radial']['rho_eq'], 4)} | {e(r['D5']['radial']['V'], 4)} | "
              f"{f(sc['k_u'], 4)} | {e(sc['d_u'], 3)} | {e(r['m_u2_mu0'], 3)} | {own.get('label')} | {f(own.get('t'), 3)} | "
              f"{e(pt.get('d_u'), 3)} | {e(pt.get('depth_tree'), 3)} | {e(r.get('ratio_tree_own'), 3)} | "
              f"{e(r.get('ratio_tree_one_scale'), 3)} | {e(r.get('ratio_loop_own'), 3)} | {r['label']} | {e(r['d_eff_tstar'], 3)} | "
              f"{'GW' if dm.get('GW') else 'no GW point'} (m_D5² {e(dm.get('induced_m_D5'), 2)}) |")
print('\nC7 (one-scale 80-field multi-start at mu*):\n')
print('| model | κ | doublet V at μ* | starts | on the doublet orbit | bad | deepest dV_rel | its φ share | |x|/μ* |')
print('|---|---|---|---|---|---|---|---|---|')
for model in ('FD', 'Honly'):
    for kap in (1.07, 1.10):
        r = load(f'C_{model}_{kap:.4f}')
        if r is None or 'multistart_mustar' not in r:
            continue
        m = r['multistart_mustar']
        ar, cp = m['arena'], m['competitor'] or {}
        print(f"| {model} | {kap:.2f} | {e(m['doublet_radial'].get('V'), 4)} | {ar['n']} | {ar['n_orbit']} | {ar['n_bad']} | "
              f"{e(cp.get('dV_rel'), 3)} | {f((cp.get('cls') or {}).get('phi_share'), 4)} | {f(cp.get('norm_over_mu'), 1)} |")
kt1 = (load('C_Honly_1.0700') or {}).get('KT1')
print('\nKT1:', kt1)
