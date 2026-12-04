"""Referee of Check ST-E: analysis of stored numbers (no engine). Post hoc.
 1. my margin runs against the window 122.2-128.2 and GL-JN4's "with room" interval 123.2-127.2;
 2. the pS map at fixed mixing against K1's own scale row (GL-JN4's M_c1_it1.json) at the same M_WR / mu;
 3. M_h at a matching scale tied to M_WR (the same M_WR / mu as K1 has at m_R), from my scale rows;
 4. the other entries of E(m_R) across the map.
Usage: py -3.11 ref_analysis_ste.py"""
import json, math, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'; STOUT = HERE.parent / 'out'; NOTES = HERE.parents[2]
WIN = (122.2, 128.2); ROOM = (123.2, 127.2)
K1M = json.loads((NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out' / 'M_c1_it1.json').read_text(encoding='utf-8'))
K1 = json.loads((NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))['final']
inw = lambda x, w=WIN: w[0] <= x <= w[1]

print('=== 1. margins (my runs; gljn4_eng.margin3)')
print('K1 (GL-JN4, stored): ' + ' '.join(f"{k} {v['Mh']:.3f}" for k, v in K1M['V'].items()))
print('   scale B(mu\'): ' + ' '.join(f"{q['x']:.2f}:{q['Mh_B_mu']:.3f}" for q in K1M['scale']))
M = {}
for f in sorted(OUT.glob('REFMARGIN_*.json')):
    d = json.loads(f.read_text(encoding='utf-8')); m = d['margin']; M[d['tag']] = d
    V = m['V']
    print(f"{d['tag']} {d['spec']} k {m['k']:.4f} conv {m['conv']}; other convention "
          f"{(m.get('other_convention') or {}).get('conv')} (k {(m.get('other_convention') or {}).get('k')}, mu "
          f"{((m.get('other_convention') or {}).get('mu') or 0) / 4.518e13:.4f} m_R)")
    print('   ' + ' '.join(f"{k} {v['Mh']:.3f}{'' if v.get('usable', True) else '(unusable)'}"
                           f"{'' if inw(v['Mh']) else ' OUT'}{'' if k[1] in '4567' or inw(v['Mh'], ROOM) else ' (no room)'}"
                           for k, v in V.items() if v.get('Mh') is not None))
    for key, lab in (('Mh_B_held', 'B held  '), ('Mh_B_mu', "B(mu')  "), ('Mh_noK1', 'no dK1  ')):
        print(f'   scale {lab}: ' + ' '.join(f"{q['x']:.2f}:{q[key]:.3f}{'' if inw(q[key]) or key == 'Mh_noK1' else '*OUT*'}"
                                             for q in m['scale']))
    print('   scale dK1/K   : ' + ' '.join(f"{q['x']:.2f}:{q['dK1'] / q['K']:+.3f}" for q in m['scale']))
    out = [(q['x'], round(min(q['Mh_B_mu'] - WIN[0], WIN[1] - q['Mh_B_mu']), 3)) for q in m['scale'] if not inw(q['Mh_B_mu'])]
    print(f"   B(mu') row: min {min(q['Mh_B_mu'] for q in m['scale']):.3f} max {max(q['Mh_B_mu'] for q in m['scale']):.3f}; "
          f"outside the window at {out}; N3R inner {m['N3R_inner']} outer {m['N3R_outer']} defined {m['N3R_defined']}")

print('\n=== 2. the pS map at fixed mixing against K1\'s own scale row at the same M_WR / mu')
xs = np.array([q['x'] for q in K1M['scale']]); lx = np.log(xs)
col = lambda key: np.array([q[key] for q in K1M['scale']])
k1 = K1M['k']
itp = lambda key, x: float(np.interp(math.log(x), lx, col(key)))
dkk = np.array([q['dK1'] / q['K'] for q in K1M['scale']])
print('point   k       x_eq = k_K1/k | M_h no dK1: point, K1 row at x_eq, diff | dK1/K: point, K1 row | M_h with dK1: '
      'point, K1 row B held, diff | K1 row B(mu\')')
rows = []
for n in ('E070', 'E080', 'E100', 'E110', 'E125', 'E140', 'KE03', 'KE3', 'FE020', 'FE045'):
    r = json.loads((STOUT / f'STE_{n}.json').read_text(encoding='utf-8'))['record']
    k = r['MWR_over_mR']; xe = k1 / k
    a = (r['Mh'], itp('Mh_noK1', xe)); b = (r['dk1']['dK1_over_K'], float(np.interp(math.log(xe), lx, dkk)))
    c = (r['Mh_dK1'], itp('Mh_B_held', xe)); e = itp('Mh_B_mu', xe)
    rows.append((n, a[0] - a[1], c[0] - c[1]))
    print(f'{n:6s} {k:.4f}  {xe:.4f} | {a[0]:.3f} {a[1]:.3f} {a[0] - a[1]:+.3f} | {b[0]:+.4f} {b[1]:+.4f} | {c[0]:.3f} '
          f'{c[1]:.3f} {c[0] - c[1]:+.3f} | {e:.3f}')
mp = [q for q in rows if q[0].startswith('E')]
print(f"map points: |no-dK1 minus K1's row| <= {max(abs(q[1]) for q in mp):.2f} GeV; |with-dK1 minus K1's B-held row| <= "
      f"{max(abs(q[2]) for q in mp):.2f} GeV")
print(f"K1's own row between x = {k1 / 1.6699:.3f} and {k1 / 0.9578:.3f} (the map's range of M_WR / mu): no dK1 "
      f"{itp('Mh_noK1', k1 / 1.6699):.2f} -> {itp('Mh_noK1', k1 / 0.9578):.2f}; B held {itp('Mh_B_held', k1 / 1.6699):.2f} -> "
      f"{itp('Mh_B_held', k1 / 0.9578):.2f}; B(mu') {itp('Mh_B_mu', k1 / 1.6699):.2f} -> {itp('Mh_B_mu', k1 / 0.9578):.2f}")

print('\n=== 3. M_h at a matching scale tied to M_WR (mu = M_WR / 1.1445, K1\'s own ratio at m_R), from my scale rows')
for tag, d in M.items():
    m = d['margin']; x = m['k'] / k1
    sx = np.log([q['x'] for q in m['scale']])
    f = lambda key: float(np.interp(math.log(x), sx, [q[key] for q in m['scale']]))
    ok = 0.5 <= x <= 2.0
    print(f"{tag}: k {m['k']:.4f} -> mu = {x:.3f} m_R{'' if ok else ' (outside the row)'}: B held {f('Mh_B_held'):.3f}, "
          f"B(mu') {f('Mh_B_mu'):.3f}, no dK1 {f('Mh_noK1'):.3f} (K1 at m_R: 124.754, 124.692, 126.233)")

print('\n=== 4. the other entries of E(m_R) across the map (K1: %s)' % K1['lowE']['E'])
for n in ('E070', 'E080', 'E100', 'E110', 'E125', 'E140', 'KE03', 'KE3', 'FE020', 'FE045'):
    r = json.loads((STOUT / f'STE_{n}.json').read_text(encoding='utf-8'))['record']; E = np.array(r['lowE']['E'])
    Ek = np.array(K1['lowE']['E'])
    print(f"{n:6s} E00 {E[0, 0]:+.4e} ({E[0, 0] / Ek[0, 0] - 1:+.1%}) E10 {E[1, 0]:+.3e} E11 {E[1, 1]:+.3e} |E| - E_ud "
          f"{r['lowE']['Enorm'] - E[0, 1]:.3e} (K1 {K1['lowE']['Enorm'] - Ek[0, 1]:.3e}); |E|/|E|_K1 - 1 "
          f"{r['lowE']['Enorm'] / K1['lowE']['Enorm'] - 1:+.2e}; c84(m_R) {r['lowE']['c_mR']['84']:+.4e} c86(m_R) "
          f"{r['lowE']['c_mR']['86']:+.5f}")
