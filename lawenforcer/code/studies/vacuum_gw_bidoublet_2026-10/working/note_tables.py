"""Print the NOTE's per-kappa tables (markdown) from bd_run1.json and the P1/P2 files, so that no number is copied by
hand. Usage: python note_tables.py > note_tables_output.txt
"""
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
RUN = json.loads((HERE/'bd_run1.json').read_text(encoding='utf-8'))
P1, P2 = {}, {}
for f in sorted(HERE.glob('p1_valley*.json')):
    P1.update(json.loads(f.read_text(encoding='utf-8')))
for f in sorted(HERE.glob('p2_glob*.json')):
    P2.update(json.loads(f.read_text(encoding='utf-8')))
LAM = 9.766e14
T2 = RUN['T2']
KS = sorted(T2, key=float)


def e(x, n=2):
    return '—' if x is None else f'{x:.{n}e}'.replace('e-0', 'e-').replace('e+0', 'e+')


def f(x, n=3):
    return '—' if x is None else f'{x:.{n}f}'


def kk(k):
    x = f'{float(k):.6f}'.rstrip('0')
    return x + '0'*max(0, 3 - len(x.split('.')[1]))


def htype(c):
    h = c.get('H') or {}
    if h.get('D5_orbit'):
        return 'D5'
    if h and h.get('sigma_ratios', [0])[:4] == [1.0, 1.0, 1.0, 1.0] and h.get('colour_marg') == [0.25, 0.25, 0.25, 0.25]:
        return 'C4'
    return 'other'


print('### Case (a)\n')
print('| κ | reason | t₁ | t_D5 | t₁ − t_D5 | μ₁/μ₀ | vacuum | H part | φ share | \\|x\\|/μ₁ | V_vac | \\|φ\\| (GeV) | arena on orbit |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    a, b = T2[k]['a'], T2[k]['b']
    v = a.get('vacuum') or {}
    c = v.get('cls') or {}
    ar = a.get('arena') or {}
    t1, tD = a.get('t1'), b.get('t_D5')
    print(f"| {kk(k)} | {a['reason']} | {f(t1)} | {f(tD)} | {f(None if t1 is None or tD is None else t1 - tD, 2)} | "
          f"{f(a.get('mu1'))} | {v.get('label', '—')} | {htype(c) if c else '—'} | {f(c.get('phi_share'))} | "
          f"{f(None if not c else c['norm']/a['mu1'], 2)} | {e(v.get('V'))} | {e((v.get('scales') or {}).get('phi_GeV'))} | "
          f"{(str(ar.get('n_orbit')) + '/' + str(ar.get('n'))) if ar else '—'} |")
print('\nNO-GW rows (the GW radius along the flat direction against the wall):\n')
print('| κ | flat φ share | analytic s* | s_wall |')
print('|---|---|---|---|')
for k in KS:
    a = T2[k]['a']
    if a['reason'] == 'NO-GW':
        print(f"| {kk(k)} | {f(a['flat']['phi_share'])} | {f((a.get('analytic') or {}).get('s'))} | "
              f"{f((a.get('radial') or {}).get('s_wall'))} |")
print('\n### Case (b)\n')
print('| κ | μ*/μ₀ | ρ* | V* | m_th | m_th (tree) | m10²(μ*) at m_th | LL estimate | term/depth | at m_th | m_sc/m_th | '
      'frozen reason | P1 at the passing rung | m_glob/m_sc (P2) | m_glob (μ₀²) |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    b = T2[k]['b']
    p1 = P1.get(k, {}).get('points', {})
    p2 = P2.get(k, {})
    if 'm_th' not in b:
        print(f"| {kk(k)} | {f(b.get('mu_star'), 4)} | — | — | — | — | — | — | — | — | — | {b.get('reason')} | — | — | — |")
        continue
    it = b['induced_at_th']
    pas = None
    if b.get('D7b'):
        if b['at_th']['label'] == 'D7b':
            pas = 'm_th'
        else:
            pas = next((f"{rg['c']}m_sc" for rg in b.get('rungs', []) if rg['label'] == 'D7b'), None)
    p1s = '—' if pas is None or pas not in p1 else f"{p1[pas]['p1']} ({p1[pas]['n_bad']} bad)"
    print(f"| {kk(k)} | {f(b['mu_star'], 4)} | {e(b['ref']['rho_eq'], 3)} | {e(b['ref']['V'])} | {e(b['m_th'])} | "
          f"{e(b['m_th_tree'])} | {e(it['m10_sq'])} | {e(it['referee_LL_estimate'])} | {f(-it['ratio_to_depth'], 2)} | "
          f"{b['at_th']['label']} | {f(None if 'm_sc' not in b else b['m_sc']/b['m_th'], 3)} | {b['reason']} | {p1s} | "
          f"{f(p2.get('m_glob_over_m_sc'), 2) if p2 else '—'}{'' if not p2 or p2.get('label') == 'WINDOW' else ' (' + p2.get('label', '') + ')'} | "
          f"{e(p2.get('m_glob')) if p2 else '—'} |")
print('\nRungs (frozen GLOBAL; P1 where run):\n')
print('| κ | rung | mφ² (μ₀²) | D5 ρ | depth | frozen | bad | competitor | φ share | \\|x\\|/μ* | dV/\\|depth\\| | P1 |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    b = T2[k]['b']
    p1 = P1.get(k, {}).get('points', {})
    for rg in b.get('rungs', []):
        if 'radial' not in rg:
            continue
        ar = rg.get('arena') or {}
        cp = rg.get('competitor') or {}
        cc = cp.get('cls') or {}
        nm = f"{rg['c']}m_sc"
        p1s = p1[nm]['p1'] if nm in p1 else '—'
        print(f"| {kk(k)} | {rg['c']} m_sc | {e(rg['mphi2'])} | {e(rg['radial']['rho_eq'], 3)} | {e(rg.get('depth'))} | "
              f"{rg['label']} | {ar.get('n_bad', '—')} | {cp.get('label', '—')} {htype(cc) if cc else ''} | {f(cc.get('phi_share'))} | "
              f"{f(None if not cc else cc['norm']/b['mu_star'], 1)} | {e(None if not ar.get('worst_bad') else ar['worst_bad']['dV_rel'])} | {p1s} |")
print('\n### P1\n')
print('| κ | point | mφ² (μ₀²) | frozen | P1 | bad / starts | deepest | φ share | \\|x\\|/μ* | dV/\\|depth\\| |')
print('|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    pts = P1.get(k, {}).get('points', {})
    for nm, pr in pts.items():
        dp = pr['deepest']
        print(f"| {kk(k)} | {nm} | {e(pr['mphi2'])} | {pr['frozen_label']} | {pr['p1']} | {pr['n_bad']}/{len(pr['rows'])} | "
              f"{dp['label']} | {f(dp['phi_share'])} | {f(dp['norm_over_mu'], 1)} | {e(dp['dV_rel'])} |")
print('\n### P2\n')
print('| κ | m_sc (μ₀²) | P2 | m_glob (μ₀²) | m_glob/m_sc | m_glob/m_th | bracket | √m_glob/μ₁ | D5 ρ at m_glob | depth | induced term/depth |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    p2 = P2.get(k)
    if not p2:
        continue
    a = T2[k]['a']
    mg = p2.get('m_glob')
    at = p2.get('at_m_glob') or {}
    mu1 = a.get('mu1')
    br = p2.get('m_glob_bracket') or [None, None]
    ratio = (None if not at or at.get('depth') in (None, 0) else at['induced_term']/at['depth'])
    print(f"| {kk(k)} | {e(p2['m_sc'])} | {p2['label']} | {e(mg)} | {f(p2.get('m_glob_over_m_sc'), 2)} | "
          f"{f(p2.get('m_glob_over_m_th'), 1)} | [{e(br[0])}, {e(br[1])}] | {f(None if mg is None or not mu1 else mg**0.5/mu1, 2)} | "
          f"{e(at.get('rho'), 3)} | {e(at.get('depth'))} | {f(ratio, 2)} |")
print('\nDIAG:', json.dumps({k: v for k, v in RUN.get('DIAG', {}).items() if k != 'kprime'}, default=str)[:400])
kp = RUN.get('DIAG', {}).get('kprime', [])
if kp:
    print(f"portal slope dk/dt at mu0 on the light doublet, kappa {kp[0]['kappa']}..{kp[-1]['kappa']}: "
          f"min {min(r['dk_dt_min'] for r in kp):.5f}, max {max(r['dk_dt_max'] for r in kp):.5f}")
print('labels:', json.dumps(RUN.get('labels'), default=str))
print('verdict:', RUN.get('verdict'))
