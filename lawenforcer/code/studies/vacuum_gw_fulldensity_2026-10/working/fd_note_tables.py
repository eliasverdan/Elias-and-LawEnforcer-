"""Print the NOTE's tables (markdown) from fd_step1_run1.json and fd23_run1.json, so that no number is copied by hand.
Usage: PYTHONIOENCODING=utf-8 python fd_note_tables.py > fd_note_tables_output.txt
"""
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
S1 = json.loads((HERE/'fd_step1_run1.json').read_text(encoding='utf-8'))
R23F = HERE/'fd23_run1.json'
R23 = json.loads(R23F.read_text(encoding='utf-8')) if R23F.exists() else None
LAM_GEV = 9.766e14


def e(x, n=2):
    return '—' if x is None else f'{x:.{n}e}'.replace('e-0', 'e-').replace('e+0', 'e+')


def f(x, n=3):
    return '—' if x is None else f'{x:.{n}f}'


def kk(k):
    x = f'{float(k):.6f}'.rstrip('0')
    return x + '0'*max(0, 3 - len(x.split('.')[1]))


print('### Step 1: the portals at D5 (unit T, Pot80)\n')
print('| κ | k_u | k_d | 8b k_u | 8b k_d | k_d/k_u | up-down mixing |')
print('|---|---|---|---|---|---|---|')
for r in S1['grid']:
    print(f"| {kk(r['kappa'])} | {f(r['k_u'], 6)} | {f(r['k_d'], 6)} | {f(r['k_u_8b'], 6)} | {f(r['k_d_8b'], 6)} | "
          f"{f(r['ratio_d_over_u'], 6)} | {e(r['mixing_rel'], 1)} |")
print('\nThe spectral cross term by piece (8b k at unit T):\n')
print('| piece | 8b k_u | 8b k_d |')
print('|---|---|---|')
for k, v in S1['c_cross_pieces'].items():
    print(f"| {k} | {f(v, 12)} | {f(S1['c_cross_d_pieces'][k], 12)} |")
print(f"| total (lam_spec) | {f(S1['c_cross'], 12)} | {f(8*S1['b']*S1['portal_spec']['k_d'], 12)} |")
print(f"| exchange per unit κ (lam_XF) | {f(S1['exchange_8b']['k_u'], 12)} | {f(S1['exchange_8b']['k_d'], 12)} |")
print('\nThe bidoublet\'s own quartic (V_4 on the unit φ sphere):\n')
print('| κ | minimum | Φ singular values at the minimum | along φ_u | along φ_d | Φ ∝ identity |')
print('|---|---|---|---|---|---|')
for r in S1['phi_quartic']:
    sv = ', '.join(f'{v:.6f}' for v in r['Phi_sv_at_min'])
    print(f"| {kk(r['kappa'])} | {f(r['min'], 10)} | {sv} | {f(r['named']['phi_u'], 10)} | {f(r['named']['phi_d'], 10)} | "
          f"{f(r['named']['unitary'], 10)} |")
print('\nAt μ₀ (F10): the (D5, light doublet) plane and the 80-sphere tree minimum:\n')
print('| κ | Q | k | d | k² − 16Qd | R(D5) | 80-sphere min R | its φ share |')
print('|---|---|---|---|---|---|---|---|')
for r in S1['F10']:
    p = r['plane']
    print(f"| {kk(r['kappa'])} | {e(p['Q'], 4)} | {e(p['k'], 4)} | {e(p['d'], 4)} | {e(p['disc'], 3)} | {e(r['R_D5'], 4)} | "
          f"{e(r['sphere_Rmin'], 4)} | {f(r['sphere_cls']['phi_share'], 4)} |")
print('\nChecks:', ', '.join(f"{k} {e(v, 1)}" for k, v in S1['checks'].items()), '| all pass:',
      all(S1['checks_pass'].values()), '| kappa_flip', S1['kappa_flip'], S1['label'])

if R23 is None:
    raise SystemExit
T2 = R23['T2']
KS = sorted(T2, key=float)
print('\n### Step 2 (case a)\n')
print('| κ | reason | t₁ | t_D5 | t₁ − t_D5 | first is D5 | flat φ share | vacuum | φ share | V_vac | \\|φ\\| (GeV) | '
      'arena bad | PHISTABLE | φ_u at D5 | φ_d at D5 |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    r = T2[k]
    a, b = r['a'], r['b']
    v = a.get('vacuum') or {}
    c = v.get('cls') or {}
    ref = b.get('ref') or {}
    print(f"| {kk(k)} | {a.get('reason')} | {f(a.get('t1'))} | {f(b.get('t_D5'))} | {f(r.get('t1_minus_tD5'), 3)} | "
          f"{r['FIRSTD5']} | {f((a.get('flat') or {}).get('phi_share'))} | {v.get('label', '—')} | {f(c.get('phi_share'))} | "
          f"{e(v.get('V'))} | {e((v.get('scales') or {}).get('phi_GeV'))} | "
          f"{(str(a['arena']['n_bad']) + '/' + str(a['arena']['n'])) if a.get('arena') else '—'} | {r['PHISTABLE']} | "
          f"{e((ref.get('phi_u_eig') or [None])[0], 3)} | {e((ref.get('phi_d_eig') or [None])[0], 3)} |")
print('\nThe portals along the flow (unit T): at μ₀, the slopes there, and at t_D5:\n')
print('| κ | k_u(μ₀) | k_d(μ₀) | dk_u/dt | dk_d/dt | k_u(t_D5) | k_d(t_D5) | U_uu(t_D5) | U_D5(t_D5) |')
print('|---|---|---|---|---|---|---|---|---|')
for k in KS:
    r = T2[k]
    b = r['b']
    pm, sl = r.get('portal_mu0') or {}, r.get('portal_slope_mu0') or {}
    pt, U = b.get('portal') or {}, b.get('U') or {}
    print(f"| {kk(k)} | {f(pm.get('k_u'), 5)} | {f(pm.get('k_d'), 5)} | {f(sl.get('dk_u_dt'), 5)} | {f(sl.get('dk_d_dt'), 5)} | "
          f"{f(pt.get('k_u'), 5)} | {f(pt.get('k_d'), 5)} | {f(U.get('uu'), 5)} | {f(U.get('D5'), 5)} |")
print('\n### Step 3 (the tuned up-type doublet)\n')
print('| κ | reason | all failures | ρ* | m_tree | m_tune | m_tune/m_tree | D5 ρ (tuned) | depth | φ_d | H neg | '
      'm_D5² (sign) | term/depth | vs 5e-4 | GLOBAL bad | competitor | \\|x\\|/μ* |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for k in KS:
    b = T2[k]['b']
    tu = b.get('tuned') or {}
    ind = b.get('induced') or {}
    lg = b.get('last_gw_point') or {}
    cp = b.get('competitor') or {}
    tol = ind.get('vs_record_tolerance') or lg.get('vs_record_tolerance')
    mD5 = ind.get('m_D5', lg.get('induced_D5'))
    ratio = ind.get('ratio_to_depth', lg.get('ratio_to_depth'))
    print(f"| {kk(k)} | {b.get('reason')} | {'/'.join(b.get('all_failures', [])) or '—'} | "
          f"{e(((b.get('ref') or {}).get('radial') or {}).get('rho_eq'), 4)} | {e(b.get('m_tree'), 3)} | "
          f"{e(b.get('m_tune'), 4)} | {f(b.get('m_tune_over_tree'), 3)} | {e((tu.get('radial') or {}).get('rho_eq'), 4)} | "
          f"{e(tu.get('depth'), 3)} | {e((tu.get('phi_d_eig') or [None])[0], 3)} | {tu.get('H_neg', '—')} | "
          f"{e(mD5, 3)} | {f(ratio, 2)} | {('—' if not tol else f(tol['ratio'], 2))} | "
          f"{(str(b['arena']['n_bad']) + '/' + str(b['arena']['n'])) if b.get('arena') else '—'} | {cp.get('label', '—')} | "
          f"{f(cp.get('norm_over_mu'), 1)} |")
print('\nlabels:', json.dumps(R23.get('labels'), default=str))
print('verdict:', R23.get('verdict'))
print('checks:', {k: v['ok'] for k, v in R23.get('checks', {}).items()})
