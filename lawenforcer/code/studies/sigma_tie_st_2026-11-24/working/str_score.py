"""Check ST-R: labels and predictions from working/out/STR_*.json, by PROTOCOL_STR s.3 and s.4 (scored as written).
Usage: py -3.11 str_score.py     Writes out/SCORE_STR.json (with the sha256 of every input)."""
import hashlib, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
MARK = b'----- marker: everything above this line is frozen -----'
_b = (HERE.parent / 'PROTOCOL_STR.txt').read_bytes()
PREFIX = hashlib.sha256(_b[:_b.index(MARK)]).hexdigest()
assert PREFIX in (HERE.parent / 'FREEZE_WITNESS_STR.txt').read_text(encoding='utf-8')
D = {}; SHA = {}
for f in sorted(OUT.glob('STR_*.json')):
    D[f.stem[4:]] = json.loads(f.read_text(encoding='utf-8')); SHA[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    assert D[f.stem[4:]]['prefix'] == PREFIX, f.name
MAP = [('R070', 0.7), ('R080', 0.8), ('R100', 1.0), ('R110', 1.1), ('R125', 1.25), ('R140', 1.4)]
MH_K1 = 124.75413983006513
MH_H = {0.7: 118.95741041523024, 0.8: 121.9663698118783, 0.9: MH_K1, 1.0: 127.40122690795872,
        1.1: 129.72622676271104, 1.25: 132.67055065092637, 1.4: 135.0386097986484}       # Check ST, out/ST_*.json
# the held-direction values are re-read from Check ST's outputs and asserted
for n, ps in (('W070', 0.7), ('W080', 0.8), ('T1', 1.0), ('W110', 1.1), ('W125', 1.25), ('W140', 1.4)):
    assert abs(json.loads((OUT / f'ST_{n}.json').read_text(encoding='utf-8'))['Mh_dK1'] - MH_H[ps]) < 1e-9


def P(n):
    return bool(D.get(n, {}).get('PASS'))


def six(n):
    return bool(D.get(n, {}).get('FLAGS_HOLD'))


row = lambda n: dict(spec=D[n].get('spec'), rule_ok=(D[n].get('rule') or {}).get('ok'),
                     b84_over_b86=(D[n].get('rule') or {}).get('b84_over_b86'),
                     cos_to_K1=(D[n].get('rule') or {}).get('cos_to_K1'),
                     norm_ratio_to_K1=(D[n].get('rule') or {}).get('norm_ratio_to_K1'),
                     E_R6_norm=(D[n].get('rule') or {}).get('E_R6_norm'), a=(D[n].get('boundary') or {}).get('a'),
                     **{k: D[n].get(k) for k in ('flags', 'PASS', 'FLAGS_HOLD', 'Mh_dK1', 'k', 'iv', 'tb', 'Enorm',
                                                 'conv', 'reason', 'error')})
S = dict(prefix=PREFIX, inputs=SHA, controls={n: D[n].get('PASS') for n in ('C1', 'C2', 'C3') if n in D},
         rows={n: row(n) for n in D if not n.startswith('C')})
S['TIE_R'] = 'TIE-R-HOLDS' if P('R100') else ('TIE-R-FAILS' if 'R100' in D else 'INCOMPLETE')
pts = [(ps, D[n]['Mh_dK1']) for n, ps in MAP if n in D and D[n].get('Mh_dK1') is not None
       and (D[n].get('rule') or {}).get('ok')]
S['Mh_R'] = pts
if len(pts) >= 4 and any(ps < 0.9 for ps, _ in pts) and any(ps > 0.9 for ps, _ in pts):
    allp = sorted(pts + [(0.9, MH_K1)])
    dev = max(abs(m - MH_K1) for _, m in pts)
    spanR = max(m for _, m in allp) - min(m for _, m in allp)
    hh = [MH_H[ps] for ps, _ in allp]
    spanH = max(hh) - min(hh)
    S.update(max_dev_from_K1=dev, span_R=spanR, span_H=spanH)
    S['LEVER'] = 'RULE-ABSORBS' if dev <= 0.5 else ('RULE-REDUCES' if spanR <= 0.5 * spanH else 'RULE-KEEPS')
else:
    S['LEVER'] = 'INCOMPLETE'
S['INERT_UNDER_RULE'] = bool(P('R070') and P('R100') and P('R140') and six('R080') and six('R110') and six('R125'))
Q = {}
alln = [n for n, _ in MAP] + ['K03', 'K3']
Q['Q1'] = bool(all(n in D and (D[n].get('rule') or {}).get('ok') for n in alln))
Q['Q2'] = S['LEVER'] == 'RULE-REDUCES'; Q['Q3'] = S['LEVER'] == 'RULE-ABSORBS'; Q['Q4'] = S['LEVER'] == 'RULE-KEEPS'
Q['Q5'] = S['TIE_R'] == 'TIE-R-HOLDS'
m1 = D.get('R100', {}).get('Mh_dK1')
Q['Q6'] = bool(m1 is not None and abs(m1 - MH_K1) < 2.647)
allp = sorted(pts + [(0.9, MH_K1)])
Q['Q7'] = bool(len(allp) >= 3 and all(b[1] > a[1] for a, b in zip(allp[:-1], allp[1:])))
Q['Q8'] = S['INERT_UNDER_RULE']
aa = [(D[n].get('boundary') or {}).get('a') for n, _ in MAP]
Q['Q9'] = bool(all(a is not None and 0.85 <= a <= 1.10 for a in aa))
S['predictions'] = Q
(OUT / 'SCORE_STR.json').write_text(json.dumps(S, indent=1), encoding='utf-8', newline='\n')
print(json.dumps({k: v for k, v in S.items() if k != 'inputs'}, indent=1))
