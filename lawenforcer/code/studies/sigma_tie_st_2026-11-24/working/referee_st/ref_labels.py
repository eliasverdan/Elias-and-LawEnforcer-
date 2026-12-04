"""Referee of Check ST: labels and predictions re-derived from out/ST_*.json by PROTOCOL_ST s.3, s.4 (own code)."""
import json, pathlib, hashlib, math
O = pathlib.Path(__file__).resolve().parent.parent / 'out'
D = {f.stem[3:]: json.loads(f.read_text(encoding='utf-8')) for f in O.glob('ST_*.json')}
SIX = ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok')
def six(n): return all(D[n]['flags'].get(k) is True for k in SIX)
def passes(n):
    d = D[n]
    if 'flags' not in d or d.get('flags') is None: return None
    if not six(n): return False
    o = d.get('order') or {}
    rows = o.get('rows') or []
    if not rows: return None
    low = min(rows, key=lambda z: z['value'])
    return bool(low['isD5'])
for n in sorted(D):
    d = D[n]
    if n.startswith('C') or n.startswith('DIAG'): continue
    fl = d.get('flags'); o = d.get('order') or {}
    rows = o.get('rows') or []
    print(n, d.get('spec'), 'entered' if d.get('entered') else ('' if 'entered' not in d else 'NOT ENTERED'),
          'six', (six(n) if fl else None), 'failing', ([k for k in SIX if not fl.get(k)] if fl else None),
          'Mh', d.get('Mh_dK1'), 'k', d.get('k'), 'order', len(rows), 'of', o.get('n_starts'),
          'idx', (sorted(set(r['i'] % 4 for r in rows)) if rows else None), 'PASS(mine)', passes(n), 'stored', d.get('PASS'), d.get('FLAGS_HOLD'))
    if rows:
        nd = sorted(r['value'] for r in rows if not r['isD5']); dd = [r['value'] for r in rows if r['isD5']]
        print('    D5 ends', len(dd), 'range', min(dd), max(dd), '| non-D5 ends', len(nd), 'lowest three', nd[:3])
T1 = passes('T1'); print('TIE:', 'TIE-HOLDS' if T1 else '?')
L = {n: passes(n) for n in ('L03', 'L05', 'L2', 'L3')}; print(L)
lab = 'INERT' if all(L.values()) else ('INERT-PARTIAL' if L['L05'] and L['L2'] else 'NOT-INERT')
ends = [e for e in ('L03', 'L3') if not L[e]]
print('LAMBDA_N', lab, 'failing ends', ends, 'COMPENSATED', all(passes(e + 'r') for e in ends) if ends else None)
t = D['T1']
print('Q1', t['flags']['F'] and t['flags']['N1'] and 1.18 <= t['k'] <= 1.34, t['k'])
print('Q2', 124.9 <= t['Mh_dK1'] <= 126.8, t['Mh_dK1'])
fh = {n: six(n) for n in ('W070', 'W080', 'W110', 'W125', 'W140')}; print('FLAGS-HOLD', fh)
print('Q5', fh['W080'] and fh['W110'] and (not fh['W070'] or not fh['W140']))
seq = [(0.7, D['W070']['Mh_dK1']), (0.8, D['W080']['Mh_dK1']), (0.9, 124.75413983823896), (1.0, t['Mh_dK1']),
       (1.1, D['W110']['Mh_dK1']), (1.25, D['W125']['Mh_dK1']), (1.4, D['W140']['Mh_dK1'])]
print('Q6', all(b[1] > a[1] for a, b in zip(seq, seq[1:])), seq)
print('Q7', L['L3'], 'Q8', L['L03'], 'Q9', lab == 'INERT')
# interpolations
import numpy as np
ps = np.array([s[0] for s in seq]); mh = np.array([s[1] for s in seq])
for tgt in (122.2, 128.2):
    print('window end', tgt, 'linear in pS', float(np.interp(tgt, mh, ps)), 'linear in ln pS', float(np.exp(np.interp(tgt, mh, np.log(ps)))))
c = np.polyfit(np.log(ps), mh, 3)
from numpy.polynomial import polynomial as P
for tgt in (122.2, 128.2):
    r = np.roots(c - np.array([0, 0, 0, tgt])); r = [float(np.exp(x.real)) for x in r if abs(x.imag) < 1e-9 and -0.5 < x.real < 0.5]
    print('  cubic in ln pS', tgt, r)
print('slope per 1% pS at 0.9..1.0:', (mh[3] - mh[2]) / (math.log(1.0 / 0.9)) * 0.01, 'GeV;  K1->T1 per e-fold', (mh[3] - mh[2]) / math.log(1 / 0.9))
ks = np.array([D['W070']['k'], D['W080']['k'], 1.1444790739863542, t['k'], D['W110']['k'], D['W125']['k'], D['W140']['k']])
print('k exponent', np.polyfit(np.log(ps), np.log(ks), 1)[0], 'band exit pS (k=1.7):', float(np.exp(np.interp(math.log(1.7), np.log(ks), np.log(ps)))) if ks.max() > 1.7 else 'beyond 1.4; extrap ' + str(1.4 * (1.7 / ks[-1]) ** (1 / 0.81)))
lam = np.array([0.3, 0.5, 1, 2, 3]); ml = np.array([D['L03']['Mh_dK1'], D['L05']['Mh_dK1'], t['Mh_dK1'], D['L2']['Mh_dK1'], D['L3']['Mh_dK1']])
print('lambda_N row', ml, 'per decade', (ml[0] - ml[-1]), ' lower end (128.2):', float(np.exp(np.interp(128.2, ml[::-1], np.log(lam)[::-1]))))
tr = D['L03r']['trials']
for a, b in zip(tr, tr[1:]):
    print('  retune slope', a['pF'], b['pF'], (b['Mh_dK1'] - a['Mh_dK1']) / math.log10(b['pF'] / a['pF']), 'GeV/decade')
print('  L03 -> L03r slope', (D['L03r']['Mh_dK1'] - D['L03']['Mh_dK1']) / math.log10(D['L03r']['spec']['pF'] / 0.09), 'pF/lA', D['L03r']['spec']['pF'] / 0.3)
