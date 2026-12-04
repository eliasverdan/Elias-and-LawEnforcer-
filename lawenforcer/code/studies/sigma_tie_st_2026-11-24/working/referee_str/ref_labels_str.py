"""Referee of Check ST-R: labels, predictions and the M_h(E) comparison re-derived from out/STR_*.json and
out/ST_*.json by PROTOCOL_STR s.3, s.4 (own code)."""
import json, pathlib, math
import numpy as np
O = pathlib.Path(__file__).resolve().parent.parent / 'out'
D = {f.stem[4:]: json.loads(f.read_text(encoding='utf-8')) for f in O.glob('STR_*.json')}
H = {f.stem[3:]: json.loads(f.read_text(encoding='utf-8')) for f in O.glob('ST_*.json') if 'record' in f.read_text(encoding='utf-8')[:200000]}
SIX = ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok')
MK1, EK1, AK1 = 124.75413983823896, 0.02826137620170884, 0.9666759353037537
six = lambda n: all(D[n]['flags'].get(k) is True for k in SIX)
def seven(n):
    if not six(n): return False
    rows = (D[n].get('order') or {}).get('rows') or []
    return bool(rows) and bool(min(rows, key=lambda z: z['value'])['isD5'])
R = ['R070', 'R080', 'R100', 'R110', 'R125', 'R140']; PS = [0.7, 0.8, 1.0, 1.1, 1.25, 1.4]
W = ['W070', 'W080', 'T1', 'W110', 'W125', 'W140']
for n in R + ['K03', 'K3']:
    d = D[n]; r = d['rule']
    print(n, d['spec'], 'rule ok', r['ok'], 'rank', r['J_rank'], 'six', six(n), 'fail', [k for k in SIX if not d['flags'].get(k)],
          'Mh %.4f' % d['Mh_dK1'], 'a %.5f' % d['boundary']['a'], 'order rows', len((d.get('order') or {}).get('rows') or []))
print('TIE:', 'TIE-R-HOLDS' if seven('R100') else 'TIE-R-FAILS')
mr = [D[n]['Mh_dK1'] for n in R]; mh = [H[n]['Mh_dK1'] for n in W]
ok = [D[n]['rule']['ok'] and D[n]['flags']['F'] for n in R]
print('points with the rule and the fit:', sum(ok), 'below 0.9:', sum(o for o, p in zip(ok, PS) if p < 0.9), 'above:', sum(o for o, p in zip(ok, PS) if p > 0.9))
absorbs = all(abs(m - 124.754) <= 0.5 for m in mr)
spanR = max(mr + [MK1]) - min(mr + [MK1]); spanH = max(mh + [MK1]) - min(mh + [MK1])
lab = 'RULE-ABSORBS' if absorbs else ('RULE-REDUCES' if spanR <= 0.5 * spanH else 'RULE-KEEPS')
print('spans', spanR, spanH, spanR / spanH, lab, '| max |M - 124.754|', max(abs(m - 124.754) for m in mr))
inert = seven('R070') and seven('R100') and seven('R140') and six('R080') and six('R110') and six('R125')
print('INERT-UNDER-RULE', inert)
Q = {}
Q['Q1'] = all(D[n]['rule']['ok'] for n in R + ['K03', 'K3'])
Q['Q2'] = lab == 'RULE-REDUCES'; Q['Q3'] = lab == 'RULE-ABSORBS'; Q['Q4'] = lab == 'RULE-KEEPS'; Q['Q5'] = seven('R100')
Q['Q6'] = abs(D['R100']['Mh_dK1'] - 124.754) < 2.647
seq = sorted(list(zip(PS, mr)) + [(0.9, MK1)]); Q['Q7'] = all(b[1] > a[1] for a, b in zip(seq, seq[1:]))
Q['Q8'] = inert; Q['Q9'] = all(0.85 <= D[n]['boundary']['a'] <= 1.10 for n in R)
print(Q)
# sizes
print('per 1 %: 0.9->1.0', (mr[2] - MK1) / math.log(1 / 0.9) * 0.01, ' 1.0->1.1', (mr[3] - mr[2]) / math.log(1.1) * 0.01,
      ' 0.8->0.9', (MK1 - mr[1]) / math.log(0.9 / 0.8) * 0.01)
ps = np.array([s[0] for s in seq]); m = np.array([s[1] for s in seq])
for tgt in (122.2, 128.2):
    print('window end', tgt, 'linear in pS', float(np.interp(tgt, m, ps)), 'linear in ln pS', float(np.exp(np.interp(tgt, m, np.log(ps)))))
c = np.polyfit(np.log(ps), m, 3)
for tgt in (122.2, 128.2):
    rr = np.roots(c - np.array([0, 0, 0, tgt])); print('   cubic in ln pS', tgt, [float(np.exp(x.real)) for x in rr if abs(x.imag) < 1e-9 and -0.6 < x.real < 0.6])
# M_h against |E(m_R)| on the two slicings
eh = np.array([H[n]['Enorm'] for n in W[:2]] + [EK1] + [H[n]['Enorm'] for n in W[2:]])
mhh = np.array(mh[:2] + [MK1] + mh[2:])
print('held-direction curve (|E|, M_h):', [(round(float(a), 5), round(float(b), 3)) for a, b in zip(eh, mhh)])
ch = np.polyfit(eh, mhh, 3)
for n, p in zip(R + ['K03', 'K3'], PS + ['K03', 'K3']):
    d = D[n]; e = d['Enorm']
    print(f"  {n}: |E| {e:.5f} tb {d['tb']:.4f} y {d['boundary']['y']:.5f} M_h rule {d['Mh_dK1']:.3f}  held-direction curve at the same |E| "
          f"{np.polyval(ch, e):.3f} (linear interp {np.interp(e, eh, mhh):.3f})  diff {d['Mh_dK1'] - np.polyval(ch, e):+.3f}  "
          f"b84/b86 {d['rule']['b84_over_b86']:.6f} factor {d['rule']['b84_over_b86'] / 0.014544:.4f}  |E_R6| {d['rule']['E_R6_norm']:.5f} a|E_R6| {d['boundary']['a'] * d['rule']['E_R6_norm']:.5f}")
for n in ('L03', 'L3', 'L05', 'L2', 'L03r'):
    if n in H: print('  held', n, '|E| %.5f' % H[n]['Enorm'], 'M_h %.3f' % H[n]['Mh_dK1'], 'curve %.3f' % np.polyval(ch, H[n]['Enorm']))
# prediction of the rule's M_h from the held-direction value plus 30 GeV per unit of the b84 factor
for n, w in zip(R, W):
    fct = D[n]['rule']['b84_over_b86'] / 0.014544350
    print(f"  {n}: held {H[w]['Mh_dK1']:.3f} + 30 x ({fct:.4f} - 1) = {H[w]['Mh_dK1'] + 30 * (fct - 1):.3f}   rule {D[n]['Mh_dK1']:.3f}")
o = D['R100']['order']; rows = o['rows']
nd = sorted(r['value'] for r in rows if not r['isD5']); dd = [r['value'] for r in rows if r['isD5']]
print('R100 order: D5 ends', len(dd), min(dd), max(dd), 'non-D5', len(nd), nd[:3], 'tightened', sum('first_stop' in r for r in rows), 'sec', sum(r['sec'] for r in rows))
