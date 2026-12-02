"""Test GL-W, the verdicts under the frozen rules (protocol s.3-10) from glw_windows.json, glw_points_out/*.jsonl,
glw_thr_out/*.json and glw_higher.json. Usage: python glw_analyze.py > glw_analyze_run<N>_output.txt ;
writes glw_verdicts.json."""
import sys, math, json, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H)
WIN = json.load(open(L.HERE / 'glw_windows.json'))
R3 = [[0.5681, 'D'], [0.5681, 'S'], [1e-5, 'H']]
merged = {}
for f in sorted(glob.glob(str(L.HERE / 'glw_points_out' / '*worker*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        try:
            q = json.loads(l)
        except json.JSONDecodeError:
            continue
        key = (tuple(q['case']), q['fit'], q['label'])
        if key in merged:
            for k, v in q.items():
                if k not in merged[key] or k in ('WB', 'WE_tree'):
                    merged[key][k] = v
        else:
            merged[key] = q
pts = list(merged.values())
for p in pts:
    if 'WE_tree' in p and 'WE' in p:
        p['WE']['tree_check'] = p['WE_tree']
thr = []
for f in sorted(glob.glob(str(L.HERE / 'glw_thr_out' / 'worker*.json'))):
    d = json.load(open(f)); assert d['protocol_sha256'] == H; thr += d['combos']
try:
    HG = json.load(open(L.HERE / 'glw_higher.json'))
except FileNotFoundError:
    HG = None
V = {}
nwin = sum(1 for r in WIN['rows'] if r['window'].get('L_c'))
print(f"window points read: {len(pts)} (expected {3 * nwin}); threshold combos read: {len(thr)} (expected {nwin})")

# ---------------- W-A ----------------
V['A1'] = WIN['A1']; V['A2'] = WIN['A2']
print('=' * 110)
print(f"W-A: A1 {V['A1']} (max |M(1e4)/M(1e3) - 1| = {WIN['A1_max'][0]:.3e}); A2 {V['A2']}")

# ---------------- W-B ----------------
wb = [(p['case'], p['fit'], p['label'], p['WB']['flat_first'], p['WB']['minV'], p['WB'].get('D5_up_to_doublets'))
      for p in pts if 'WB' in p]
if V['A2'] != 'WINDOW-EXISTS':
    V['WB'] = 'NOT-EVALUATED'
elif wb and all(x[3] for x in wb):
    V['WB'] = 'D5-FIRST'
elif wb and not any(x[3] for x in wb):
    V['WB'] = 'LOST'
else:
    V['WB'] = 'MIXED' if wb else 'NOT-EVALUATED'
print('=' * 110)
if wb:
    print(f"W-B: {len(wb)} checked points; flat first at {sum(1 for x in wb if x[3])}; minV range "
          f"{min(x[4] for x in wb):+.2e} to {max(x[4] for x in wb):+.2e}; minimiser D5 up to doublets at {sum(1 for x in wb if x[5])}")
else:
    print('W-B: no multistart records yet')
for x in wb:
    if not x[3]:
        print(f'   NOT flat first: {x}')
print(f"W-B VERDICT (frozen rule s.4): {V['WB']}")

# ---------------- W-C ----------------
print('=' * 110)
wc = []
for p in pts:
    if 'WC' not in p:
        continue
    a = p['WC']['mustar']
    up = a['Delta_ii'] < -1e-9
    above = (a['Delta_iv'] > 1e-9 and p['GW']['B'] > 0 and a['sph_min_nondoublet'] >= -1e-9 and
             (p['WB']['flat_first'] if 'WB' in p else True))
    rob = {nm: (p['WC'][nm]['Delta_ii'], p['WC'][nm]['Delta_iv']) for nm in ('mR', 'mustar', '2mustar', 'v')}
    wc.append(dict(case=p['case'], fit=p['fit'], label=p['label'], up=up, above=above, Dii=a['Delta_ii'], Div=a['Delta_iv'],
                   sector=a['lam_col_sector'], lam_light=a['lam_light'], lam_up=a['lam_up'], lam_dn=a['lam_dn'],
                   sfu=a['sigma_frac_up'], sfd=a['sigma_frac_dn'], rob=rob, flat_checked='WB' in p))


def word(xs):
    if xs and all(xs):
        return 'FLIPPED'
    if not any(xs):
        return 'UNCHANGED'
    return 'MIXED'


V['WC_ii'] = word([x['up'] for x in wc]); V['WC_iv'] = word([x['above'] for x in wc])
V['WC_by_fit'] = {}
for fl in ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5"):
    xs = [x for x in wc if x['fit'] == fl]
    if not xs:
        continue
    V['WC_by_fit'][fl] = dict(ii=word([x['up'] for x in xs]), iv=word([x['above'] for x in xs]),
                              Dii=[min(x['Dii'] for x in xs), max(x['Dii'] for x in xs)],
                              Div=[min(x['Div'] for x in xs), max(x['Div'] for x in xs)],
                              sectors=sorted(set(x['sector'] for x in xs)),
                              lam_light=[min(x['lam_light'] for x in xs), max(x['lam_light'] for x in xs)],
                              sfd=[min(x['sfd'] for x in xs), max(x['sfd'] for x in xs)],
                              sfu=[min(x['sfu'] for x in xs), max(x['sfu'] for x in xs)])
    b = V['WC_by_fit'][fl]
    rob = {nm: [min(x['rob'][nm][1] for x in xs), max(x['rob'][nm][1] for x in xs)] for nm in ('mR', 'mustar', '2mustar', 'v')}
    robii = {nm: [min(x['rob'][nm][0] for x in xs), max(x['rob'][nm][0] for x in xs)] for nm in ('mR', 'mustar', '2mustar', 'v')}
    b['Div_scales'] = rob; b['Dii_scales'] = robii
    print(f"W-C {fl}: {len(xs)} points; Delta_ii {b['Dii'][0]:+.2e} to {b['Dii'][1]:+.2e} ({b['ii']}); Delta_iv {b['Div'][0]:+.2e} "
          f"to {b['Div'][1]:+.2e} ({b['iv']}); lowest coloured {b['sectors']}; light doublet {b['lam_light'][0]:.4f}-"
          f"{b['lam_light'][1]:.4f}; Sigma fraction lightest up {b['sfu'][0]:.3f}-{b['sfu'][1]:.3f}, down {b['sfd'][0]:.3f}-"
          f"{b['sfd'][1]:.3f}")
    print('      Delta_iv by scale: ' + ', '.join(f'{nm} [{v[0]:+.4f}, {v[1]:+.4f}]' for nm, v in rob.items()) +
          ' | Delta_ii by scale: ' + ', '.join(f'{nm} [{v[0]:+.1e}, {v[1]:+.1e}]' for nm, v in robii.items()))
print(f"W-C readings (GL-S s.5 at the window points; not verdicts): (ii) {V['WC_ii']}; (iv) {V['WC_iv']}")

# ---------------- W-D ----------------
print('=' * 110)
ok_pts = []; sc_ok = []; sc_in = []
for c in thr:
    w = c['window']
    for p in c['points']:
        if 'error' in p or p.get('rho_re') is None:
            continue
        if w['L_lo_ext'] * (1 - 1e-9) <= p['Lb'] <= w['L_hi'] * (1 + 1e-9) and abs(math.log(p['rho_re'])) <= p['u']:
            ok_pts.append((c['case'], c['fit'], p['name'], p['Lb']))
    s = c.get('sc')
    if s and s.get('Lb'):
        if s['K_ok']:
            sc_ok.append(s)
            if s['in_ext_window']:
                sc_in.append(s)
V['WD'] = 'CONSISTENT' if (sc_in or (ok_pts and sc_ok)) else 'INCONSISTENT'
mro = [p['mR_own_ratio'] for c in thr for p in c['points'] if 'mR_own_ratio' in p]
us = [p['u'] for c in thr for p in c['points'] if 'u' in p]
print(f"W-D: m_R(own)/m_R over all evaluated window points {min(mro):.4f}-{max(mro):.4f}; u {min(us):.4f}-{max(us):.4f}; "
      f"window points with |ln rho'| <= u: {len(ok_pts)}")
for c in thr:
    s = c.get('sc'); e = c.get('edge')
    if s is None:
        continue
    if s.get('Lb'):
        print(f"   ({c['case'][0]:g}, {c['case'][1]}) {c['fit']}: Lambda_b^sc {s['Lb']:.4e} (ext window {s['in_ext_window']}, M1 "
              f"{s['in_M1_window']}), M_WR' = m_R(own) {s['mR_own']:.4e} ({s['mR_own_ratio']:.4f} m_R), crossing' {s['crossing_re']}, "
              f"B' {s['B_re']:.5f}, sph {s['sph_min']:+.4f}, flat first {s['flat']['flat_first']}, K-checks {s['K_ok']}")
    else:
        print(f"   ({c['case'][0]:g}, {c['case'][1]}) {c['fit']}: no Lambda_b^sc")
    if e and e.get('L_edge'):
        print(f"      rematched crossing edge {e['L_edge']:.4e} (below C1's M1 edge {e['below_M1']}): rho' {e['rho_re']:.4f}, u "
              f"{e['u']:.4f}; W1's convention meets the own band: {e['W1_convention_meets_band']}")
    if c.get('variants'):
        print('      variants: ' + ', '.join(f'{k} {v:.5f}' for k, v in c['variants'].items() if k != 'base'))
print(f"W-D VERDICT (frozen rule s.6.6): {V['WD']}  (Lambda_b^sc in the extended window with the K-checks: "
      f"{[(s['case'], s['fit'], round(s['Lb'], -12)) for s in sc_in]})")

# ---------------- W-E ----------------
print('=' * 110)
we = [(p['case'], p['fit'], p['label'], p['WE']) for p in pts if 'WE' in p]
st = [x[3]['two_field']['D5_global'] for x in we]
if V['A2'] != 'WINDOW-EXISTS':
    V['WE'] = 'NOT-EVALUATED'
elif st and all(st):
    V['WE'] = 'STABLE'
elif st and not any(st):
    V['WE'] = 'UNSTABLE'
else:
    V['WE'] = 'MIXED' if st else 'NOT-EVALUATED'
for x in we:
    e = x[3]; tf = e['two_field']; ef = None
    print(f"   ({x[0][0]:g}, {x[0][1]}) {x[1]} {x[2]}: light {e['light']} (phi, sigma) {e['phi_sigma']}; lam {e['lam_light_hessian']:.4f} "
          f"K {e['K']:.4f} Lam_h {e['Lam_h']:+.4f} B {e['B']:.5f} | local {e['lam_local']:+.4f} | two-field min a {tf['a_min']:.3f} "
          f"b {tf['b_min']:.3f} V/V_D5 {tf['ratio_depth']:.2f} stable {tf['D5_global']} | m_R: lambda_match "
          f"{e['match_mR']['lam_match']:+.4f} SM {e['match_mR']['SM'].get('status')} M_h {e['match_mR']['SM'].get('Mh')}"
          + (f" | tree check F_min {e['tree_check']['F_min']:+.5f} vs -B/2 {e['tree_check']['GW_depth_D5']:+.5f} doublet fraction "
             f"{e['tree_check']['doublet_fraction']:.3f}" if 'tree_check' in e else ''))
wf = [(p['case'], p['fit'], p['label'], p['WE_fit']) for p in pts if 'WE_fit' in p]
stf = [x[3]['two_field']['D5_global'] for x in wf]
print(f"W-E: {len(st)} checked points; stable at {sum(st)}; fit's h variant stable at {sum(stf)} of {len(stf)}; "
      f"local quartic range {min(x[3]['lam_local'] for x in we):+.4f} to {max(x[3]['lam_local'] for x in we):+.4f}; "
      f"Lam_h {min(x[3]['Lam_h'] for x in we):+.4f} to {max(x[3]['Lam_h'] for x in we):+.4f}; K {min(x[3]['K'] for x in we):.4f} to "
      f"{max(x[3]['K'] for x in we):.4f}; K^2/(2B) {min(x[3]['K'] ** 2 / (2 * x[3]['B']) for x in we):.4f} to "
      f"{max(x[3]['K'] ** 2 / (2 * x[3]['B']) for x in we):.4f}")
print(f"W-E VERDICT (frozen rule s.7): {V['WE']}")
V['WE_by_fit'] = {}
for fl in ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5"):
    xs = [x for x in we if x[1] == fl]
    xf = [x for x in wf if x[1] == fl]
    if not xs:
        continue
    rng = lambda key, arr: [min(a[3][key] for a in arr), max(a[3][key] for a in arr)]
    lm = [a[3]['match_mR']['lam_match'] for a in xs]
    sm = sorted(set(str(a[3]['match_mR']['SM'].get('status')) for a in xs))
    mh = [a[3]['match_mR']['SM'].get('Mh') for a in xs if a[3]['match_mR']['SM'].get('Mh') is not None]
    d = dict(n=len(xs), stable=sum(a[3]['two_field']['D5_global'] for a in xs), light=sorted(set(a[3]['light'] for a in xs)),
             K=rng('K', xs), Lam_h=rng('Lam_h', xs), local=rng('lam_local', xs),
             bmin=[min(a[3]['two_field']['b_min'] for a in xs), max(a[3]['two_field']['b_min'] for a in xs)],
             depth_ratio=[min(a[3]['two_field']['ratio_depth'] for a in xs), max(a[3]['two_field']['ratio_depth'] for a in xs)],
             fit_stable=sum(a[3]['two_field']['D5_global'] for a in xf), fit_n=len(xf),
             fit_K=rng('K', xf) if xf else None, fit_Lam_h=rng('Lam_h', xf) if xf else None,
             fit_local=rng('lam_local', xf) if xf else None, lam_match_mR=[min(lm), max(lm)], SM=sm,
             Mh=[min(mh), max(mh)] if mh else None)
    V['WE_by_fit'][fl] = d
    print(f"   W-E {fl}: stable {d['stable']}/{d['n']}; light {d['light']}; K {d['K'][0]:.4f}-{d['K'][1]:.4f}; Lam_h "
          f"{d['Lam_h'][0]:+.4f}-{d['Lam_h'][1]:+.4f}; local {d['local'][0]:+.4f}-{d['local'][1]:+.4f}; global minimum b "
          f"{d['bmin'][0]:.3f}-{d['bmin'][1]:.3f} v (V_min/V_D5 {d['depth_ratio'][0]:.2f}-{d['depth_ratio'][1]:.2f}) | fit's h: "
          f"stable {d['fit_stable']}/{d['fit_n']}, K {d['fit_K'][0]:.4f}-{d['fit_K'][1]:.4f}, Lam_h {d['fit_Lam_h'][0]:+.4f}-"
          f"{d['fit_Lam_h'][1]:+.4f}, local {d['fit_local'][0]:+.4f}-{d['fit_local'][1]:+.4f} | m_R matching: lambda_match "
          f"{d['lam_match_mR'][0]:+.4f}-{d['lam_match_mR'][1]:+.4f}, SM {d['SM']}, M_h {d['Mh']}")

# ---------------- W-F ----------------
print('=' * 110)
wfp = [p for p in pts if 'WF' in p]
V['WF'] = 'WELL-SURVIVES' if wfp and all(p['WF']['global_ok'] for p in wfp) else 'WELL-LIFTED-SOMEWHERE'
print(f"W-F: {len(wfp)} points; global condition at {sum(p['WF']['global_ok'] for p in wfp)}; ratio 6xiH^2/(e^-1/2 B v^2) "
      f"{min(p['WF']['ratio_global'] for p in wfp):.2e}-{max(p['WF']['ratio_global'] for p in wfp):.2e}; xi_max "
      f"{min(p['WF']['xi_max'] for p in wfp):.3g}-{max(p['WF']['xi_max'] for p in wfp):.3g}; r {min(p['WF']['r'] for p in wfp):.2e}-"
      f"{max(p['WF']['r'] for p in wfp):.2e}; H {min(p['WF']['H'] for p in wfp):.2e}-{max(p['WF']['H'] for p in wfp):.2e} GeV")
for k in ('highT', 'free_energy', 'ref_014v'):
    print(f"   T_c ({k}) {min(p['WF']['Tc'][k] for p in wfp):.2e}-{max(p['WF']['Tc'][k] for p in wfp):.2e} GeV; T_RH bound "
          f"{min(p['WF']['TRH_max'][k] for p in wfp):.2e}-{max(p['WF']['TRH_max'][k] for p in wfp):.2e} GeV")
print(f"W-F reading word: {V['WF']}")

# ---------------- overall ----------------
print('=' * 110)
joint = []
for p in pts:
    if p['label'] == 'Lc' and 'WB' in p and 'WE' in p:
        if p['WB']['flat_first'] and p['WE']['two_field']['D5_global']:
            joint.append((p['case'], p['fit']))
fails = []
if V['A1'] != 'ASYMPTOTE': fails.append('A1 ' + V['A1'])
if V['A2'] != 'WINDOW-EXISTS': fails.append('A2 ' + V['A2'])
if V['WB'] in ('LOST', 'NOT-EVALUATED'): fails.append('W-B ' + V['WB'])
if V['WD'] != 'CONSISTENT': fails.append('W-D ' + V['WD'])
if V['WE'] in ('UNSTABLE', 'NOT-EVALUATED'): fails.append('W-E ' + V['WE'])
if not joint: fails.append('no centre both flat first and stable')
V['overall'] = 'SURVIVES' if not fails else 'DOES-NOT-SURVIVE (' + '; '.join(fails) + ')'
print(f"OVERALL (frozen rule s.10): {V['overall']}")
print('R5 (frozen s.10): NOT MET (no count falls; generic to LR-symmetric Pati-Salam with this content).')
if HG:
    print('=' * 110)
    print(f"W-G: boundary reading {HG['boundary']['BR']}; fixed points {[r['fixed_points'] for r in HG['boundary']['truncations']]}")
    for s in HG['scale']:
        print(f"   scale variation ({s['case'][0]:g}, {s['case'][1]}) {s['fit']}: u_d {s['u_d']:.4f} (W1 range {s['u_d_W1']:.4f})")
    for s in HG['twoloop']:
        print(f"   two-loop gauge ({s['case'][0]:g}, {s['case'][1]}) {s['fit']}: M_WR ratio {s['ratio']}")
json.dump(L.jclean(dict(protocol_sha256=H, verdicts=V, WC=wc, ok_pts=ok_pts)), open(L.HERE / 'glw_verdicts.json', 'w'), indent=1)
