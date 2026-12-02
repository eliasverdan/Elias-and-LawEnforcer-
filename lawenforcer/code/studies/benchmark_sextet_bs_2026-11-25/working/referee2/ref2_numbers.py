"""Referee BS2: read the stored stage-2/3 products, recompute the rule's linear solve, and print every number the
report quotes (no engine). Usage: py -3.11 -I ref2_numbers.py"""
import json, pathlib, math
import numpy as np
W = pathlib.Path(__file__).resolve().parents[1]
O = W / 'out'
J4 = W.parents[1] / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
ld = lambda p: json.loads(p.read_text(encoding='utf-8'))

print('=== rule: own lstsq from stored J, E_R6')
for t in ('CTRL', 'H_a', 'H_b'):
    r = ld(O / f'S2H_{t}.json')['rule']
    J = np.array(r['J']); E = np.array(r['E_R6'], float).reshape(-1)
    sv = np.linalg.svd(J, compute_uv=False)
    b = np.linalg.solve(J, E)
    bl, *_ = np.linalg.lstsq(J, E, rcond=None)
    res = np.linalg.norm(J @ bl - E) / np.linalg.norm(E)
    print(t, 'sv', sv, 'cond', sv[0] / sv[-1], 'rank', int((sv > 1e-8 * sv[0]).sum()), 'res', res,
          '| solve vs stored b max rel', np.max(np.abs(b / np.array(r['b']) - 1)), '| stored res', r['residual'],
          'lin', r['lin'])
    print('   b rel to record', np.round(r['rel_to_record'], 4), 'cos', r['cos_to_record'])
    print('   E_R6', E)
rc = ld(O / 'S2H_CTRL.json')['rule']; ra = ld(O / 'S2H_H_a.json')['rule']
print('   E_R6 (u1,d2) ratio BS1/record', ra['E_R6'][0][1] / rc['E_R6'][0][1] if isinstance(ra['E_R6'][0], list) else
      np.array(ra['E_R6']).reshape(-1)[1] / np.array(rc['E_R6']).reshape(-1)[1])

print('\n=== per point (final record + margin)')
K1E = None
rows = {}
for t in ('CTRL', 'H_a', 'H_b', 'H_a2'):
    d = ld(O / f'S2H_{t}.json'); f = d['s2']['final']; fb = d['s2']['final_boundary']; le = f['lowE']
    m = ld(O / f'M2H_{t}.json'); s3 = ld(O / f'S3H_{t}.json')
    E = np.array(le['E']); Eud = E[0][1] if E.ndim == 2 else E.reshape(-1)[1]
    if t == 'CTRL':
        K1E = Eud
    V = {k: v['Mh'] for k, v in m['V'].items()}
    sc_B = [q['Mh_B_mu'] for q in m['scale']]; sc_H = [q['Mh_B_held'] for q in m['scale']]
    rows[t] = dict(V=V, sc_B=sc_B, sc_H=sc_H)
    print(f"{t}: Lb {d['Lb']:.6e} a {fb['a']:.7f} y {fb['y']:.7f} s {fb['s']:.7f} retuned {d['s2']['retuned']} t84 {fb['t84']} "
          f"sAF {fb['p']['sAF']} | k {f['MWR_over_mR']:.6f} tb {le['tb']:.6f} |E| {le['Enorm']:.6f} E_ud {Eud:.6f} "
          f"({(Eud / K1E - 1) * 100:+.2f} % vs CTRL) lam_h {le['lam_h']:.6f}")
    print(f"   Mh {f['Mh']:.4f} Mh_dK1 {f['Mh_dK1']:.4f} (dK1 shift {f['Mh_dK1'] - f['Mh']:+.3f}) iv {f['iv_full'].get('iv_full_cw', f['iv_full'])}")
    print(f"   N flags", {k: f.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4', 'parity_ok', 'N3_longlived')},
          'f_in', d['f_in'], '| S3: N5', s3['N5'], 'N6', s3['N6'], 'rel', [round(x * 100, 3) for x in s3['rel']])
    print('   V', {k: round(v, 3) for k, v in V.items()}, 'N3R', m['N3R'], m['N3R_inner'], m['N3R_outer'])
    print('   scale B(mu)', [round(x, 2) for x in sc_B], ' B held', [round(x, 2) for x in sc_H])
    print(f"   scale margins B(mu): low {min(sc_B) - 122.2:+.2f} high {128.2 - max(sc_B):+.2f}; B held low "
          f"{min(sc_H) - 122.2:+.2f} high {128.2 - max(sc_H):+.2f}; V0-V3 inner(123.2-127.2) min margin "
          f"{min(min(V[k] - 123.2, 127.2 - V[k]) for k in ('V0', 'V1', 'V2', 'V3')):+.3f}; V4-V7 outer min margin "
          f"{min(min(V[k] - 122.2, 128.2 - V[k]) for k in ('V4', 'V5', 'V6', 'V7')):+.3f}")
    sd = f.get('second_doublet') or {}
    print('   second doublet', sd.get('gap'), sd.get('M_over_mR'), 'Lh_min', f['base'].get('Lh_min'),
          'hess lowest', (f.get('hess') or {}).get('lowest_nonzero'))

print('\n=== CTRL margin vs record M_c1_it1.json')
mr = ld(J4 / 'M_c1_it1.json'); mc = ld(O / 'M2H_CTRL.json')
for k in mc['V']:
    print(k, mc['V'][k]['Mh'], mr['V'][k]['Mh'], mc['V'][k]['Mh'] - mr['V'][k]['Mh'])
print('scale', max(abs(a['Mh_B_mu'] - b['Mh_B_mu']) for a, b in zip(mc['scale'], mr['scale'])),
      max(abs(a['Mh_B_held'] - b['Mh_B_held']) for a, b in zip(mc['scale'], mr['scale'])))
s2r = ld(J4 / 'S2_c1_it1.json'); fr = s2r['final_boundary']
print('record K1 boundary a y s', fr['a'], fr['y'], fr['s'], 'f_in', s2r['f_in'])
