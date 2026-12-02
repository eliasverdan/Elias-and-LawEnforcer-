"""Main-session checks of Test GL-JN2 (11 Nov 2026). Standard library only; stored numbers, no engine.
1. The candidate rule re-applied to GL-JN's stored pool and the four new S1 outputs.
2. The matching formula and the doublet point at K1 and K2 from the stored records.
3. N6 at K1 and K2 from the stored masses and vev.
4. N3R from the stored V0-V7.
Run: python -I check_gljn2.py   (from this folder)
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
J2 = HERE.parent.parent
J1 = J2.parent / 'gl_joint_nt_2026-11-10'
OUT = J2 / 'gljn2' / 'out'
T = 0.40


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


print('1. THE CANDIDATE RULE')
cand = load(OUT / 'S1_candidates_run1.json')
vA = cand['frame_engine']['v']
print('  v_A = %.7e GeV' % vA)
stored = load(J1 / 'gljn' / 'out' / 'S1_candidates_run2.json')['distinct']
adm = cand['admitted']
pool = [dict(M=r['M'], BR=r['BR'], origin=r['origin'] + ' ' + r['ang']) for r in adm]
n_new = len([r for r in adm if r['origin'].startswith('new')])
# the raw search outputs: every admitted row of the pool must be a K0 fit with an H3 row in its raw file
for ang in ('BF', 'FREE'):
    for s in ('P', 'Q'):
        d = load(OUT / ('S1_%s_%s_run1.json' % (ang, s)))
        raw = d['h3']['candidates']
        mine = [r for r in adm if r['origin'] == 'new %s %s' % (ang, s)]
        hit = 0
        for r in mine:
            for c in raw:
                Mc = c['k0'].get('M') if isinstance(c.get('k0'), dict) else None
                if Mc and all(abs(x / y - 1.0) < 1e-9 for x, y in zip(Mc, r['M'])):
                    hit += 1
                    break
        print('  S1_%s_%s: raw H3 candidates %d, pool rows %d, of which found in the raw file by mass %d'
              % (ang, s, len(raw), len(mine), hit))
print('  stored %d, new %d, pooled %d' % (len(stored), n_new, len(pool)))


def same(a, b):
    return all(abs(x / y - 1.0) < 0.01 for x, y in zip(a['M'], b['M']))


pool.sort(key=lambda r: r['BR'])
distinct = []
for r in pool:
    if not any(same(r, q) for q in distinct):
        distinct.append(r)
for r in distinct:
    r['f3'] = math.sqrt(2.0) * r['M'][2] / vA
    r['dist'] = abs(r['f3'] - T)
distinct.sort(key=lambda r: r['dist'])
inr = [r for r in distinct if 0.20 <= r['f3'] <= 0.5682]
print('  distinct %d, with f_3 in [0.20, 0.5682] %d' % (len(distinct), len(inr)))
for i, r in enumerate(distinct[:8]):
    print('   %d  f3 %.6f  M3 %.4e  M2 %.4e  M1 %.4e  BR %.4e  %s'
          % (i + 1, r['f3'], r['M'][2], r['M'][1], r['M'][0], r['BR'], r['origin']))
K1, K2 = distinct[0], distinct[1]
new = [r for r in distinct if r['origin'].startswith('new')]

k3 = new[0]
print('  nearest new-seed fit: f3 %.6f (%s) -> K3 %s' % (k3['f3'], k3['origin'],
      'none (it is K1 or K2)' if k3 in (K1, K2) else 'candidate if in range'))
low = [r for r in distinct if r['BR'] < 1e-2]
k4 = low[0]
print('  nearest fit with BR < 1e-2: f3 %.6f BR %.3e (%s) -> K4 %s' % (k4['f3'], k4['BR'], k4['origin'],
      'in range' if 0.20 <= k4['f3'] <= 0.5682 and k4 not in (K1, K2) else 'none (outside [0.20, 0.5682])'))
for i, c in enumerate(cand['candidates']):
    f3 = math.sqrt(2.0) * c['M'][2] / vA
    print('  stored candidate %d: f3 %.6f  M3 %.6e ; mine: f3 %.6f  M3 %.6e'
          % (i + 1, f3, c['M'][2], distinct[i]['f3'], distinct[i]['M'][2]))

for c in (1, 2):
    print('\n2-4. CANDIDATE K%d, iteration 1' % c)
    m = load(OUT / ('M_c%d_it1.json' % c))
    s2 = load(OUT / ('S2_c%d_it1.json' % c))
    s3 = load(OUT / ('S3_c%d_it1.json' % c))
    dp = m['doublet_point']
    K, Lh, B = dp['K'], dp['Lam_h'], dp['B']
    print('  K %.10f  Lam_h %.10f  B %.10e' % (K, Lh, B))
    tq = 4.0 * (Lh - K * K / (4.0 * B))
    print('  tree matching quartic 4 (Lam_h - K^2/4B) = %.6f (stored %s)' % (tq, dp.get('tree_quartic')))
    dd, d5 = K * K / (4.0 * Lh), B / 2.0
    print('  doublet depth K^2/(4 Lam_h) = %.5f v^4 ; D5 B/2 = %.5f v^4 ; ratio %.3f (stored %.3f) ; h^2/v^2 = %.4f'
          % (dd, d5, dd / d5, dp['ratio'], K / (2.0 * Lh)))
    lam = dp['lam_mR']
    print('  lambda(m_R) with dK1 %.6f ; Fubini 8 pi^2/(3 |lambda|) = %.0f (stored %.0f)'
          % (lam, 8.0 * math.pi ** 2 / (3.0 * abs(lam)), dp['fubini']))
    print('  tree quartic < 0 and doublet deeper: %s and %s (the one-line lemma)' % (tq < 0, dd > d5))
    V = dict((k, m['V'][k]['Mh']) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7'))
    ll = all(m['V'][k].get('long_lived') or m['V'][k].get('stability', {}).get('long_lived') for k in V)
    inner = all(123.2 <= V[k] <= 127.2 for k in ('V0', 'V1', 'V2', 'V3'))
    outer = all(122.2 <= V[k] <= 128.2 for k in ('V4', 'V5', 'V6', 'V7'))
    print('  V: ' + '  '.join('%s %.3f' % (k, V[k]) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7')))
    print('  N3R inner %s outer %s long-lived at each %s (stored N3R %s)' % (inner, outer, ll, m['N3R']))
    print('  smallest distance to an edge: inner %.3f, outer %.3f'
          % (min(min(V[k] - 123.2, 127.2 - V[k]) for k in ('V0', 'V1', 'V2', 'V3')),
             min(min(V[k] - 122.2, 128.2 - V[k]) for k in ('V4', 'V5', 'V6', 'V7'))))
    # the matching formula with the stored pieces of the own projected matching
    o = m['V']['V0_own']
    lam = 4.0 * (Lh - (K + o['dK1']) ** 2 / (4.0 * B))
    print('  4 (Lam_h - (K + dK1)^2/4B) = %.6f ; stored lambda %.6f ; difference (tree exchange + thresholds) %.6f ;'
          ' stored one-loop part %.6f' % (lam, o['lam'], o['lam'] - lam, o['dl_1loop']))
    print('  d lambda/d ln B = (K + dK1)^2/B = %.4f ; dM_h/d lambda from V0, V1: %.0f GeV'
          % ((K + o['dK1']) ** 2 / B, (m['V']['V0']['Mh'] - m['V']['V1']['Mh']) / (m['V']['V0']['lam'] - m['V']['V1']['lam'])))
    rows = m['scale']
    for key in ('Mh_B_held', 'Mh_B_mu'):
        print('  scale %-10s ' % key + '  '.join('%.3f' % r[key] for r in rows))
    xs = [r['x'] for r in rows]
    print('  B recomputed: %.2f GeV per e-fold over x = %.2f..%.2f'
          % ((rows[-1]['Mh_B_mu'] - rows[0]['Mh_B_mu']) / math.log(xs[-1] / xs[0]), xs[0], xs[-1]))
    v = m['v']
    Mfit = s3['M_fit']
    fneed = [math.sqrt(2.0) * x / v for x in Mfit]
    fused = s2['final']['majorana']['f_mu_e']
    print('  f_need = sqrt2 M_i/v: ' + ', '.join('%.6e' % x for x in fneed))
    print('  f_used (engine, mu_e): ' + ', '.join('%.6e' % x for x in fused))
    print('  N6 residuals: ' + ', '.join('%+.3f %%' % (100.0 * (a / b - 1.0)) for a, b in zip(fused, fneed))
          + ' ; stored N6 %s, N5 %s' % (s3['N6'], s3['N5']))
    print('  stored best row: %s' % str(s3['best'])[:260])
