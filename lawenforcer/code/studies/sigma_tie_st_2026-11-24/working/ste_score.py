"""Check ST-E: labels and predictions from working/out/STE_*.json, by PROTOCOL_STE s.3 and s.4 (scored as written).
Usage: py -3.11 ste_score.py     Writes out/SCORE_STE.json (with the sha256 of every input)."""
import hashlib, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
MARK = b'----- marker: everything above this line is frozen -----'
_b = (HERE.parent / 'PROTOCOL_STE.txt').read_bytes()
PREFIX = hashlib.sha256(_b[:_b.index(MARK)]).hexdigest()
assert PREFIX in (HERE.parent / 'FREEZE_WITNESS_STE.txt').read_text(encoding='utf-8')
D = {}; SHA = {}
for f in sorted(OUT.glob('STE_*.json')):
    n = f.stem[4:]
    D[n] = json.loads(f.read_text(encoding='utf-8')); SHA[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    assert n.startswith('C') or D[n]['prefix'] == PREFIX, f.name          # the controls preceded the freeze
MAP = [('E070', 0.7), ('E080', 0.8), ('E100', 1.0), ('E110', 1.1), ('E125', 1.25), ('E140', 1.4)]
MH_K1 = 124.75413983006513
MH_H = {0.7: 118.95741041523024, 0.8: 121.9663698118783, 0.9: MH_K1, 1.0: 127.40122690795872,
        1.1: 129.72622676271104, 1.25: 132.67055065092637, 1.4: 135.0386097986484}       # Check ST, out/ST_*.json


def P(n):
    return bool(D.get(n, {}).get('PASS'))


def row(n):
    d = D[n]; o = d.get('order') or {}
    nd = sorted(r['value'] for r in (o.get('rows') or []) if not r['isD5'])
    return dict(spec=d.get('spec'), t84=(d.get('boundary') or {}).get('t84'), a=(d.get('boundary') or {}).get('a'),
                y=(d.get('boundary') or {}).get('y'), b84_over_b86=d.get('b84_over_b86'), order_n=o.get('n_run'),
                lowest_nonD5=(nd[0] if nd else None),
                tightened=[r['i'] for r in (o.get('rows') or []) if 'first_stop' in r],
                **{k: d.get(k) for k in ('flags', 'PASS', 'FLAGS_HOLD', 'Mh_dK1', 'k', 'iv', 'tb', 'Enorm', 'E_ud',
                                         'conv', 'reason', 'error')})


S = dict(prefix=PREFIX, inputs=SHA, controls={n: D[n].get('PASS') for n in ('C1', 'C2', 'C3') if n in D},
         rows={n: row(n) for n in D if not n.startswith('C')})
pts = [(ps, D[n]['Mh_dK1']) for n, ps in MAP if n in D and D[n].get('Mh_dK1') is not None]
S['Mh_E'] = pts
if len(pts) >= 4 and any(ps < 0.9 for ps, _ in pts) and any(ps > 0.9 for ps, _ in pts):
    allp = sorted(pts + [(0.9, MH_K1)])
    dev = max(abs(m - MH_K1) for _, m in pts)
    span = max(m for _, m in allp) - min(m for _, m in allp)
    hh = [MH_H[ps] for ps, _ in allp]; spanH = max(hh) - min(hh)
    S.update(max_dev_from_K1=dev, span=span, span_H=spanH)
    S['LEVER'] = 'MIXING-ABSORBS' if dev <= 0.5 else ('MIXING-REDUCES' if span <= 0.5 * spanH else 'MIXING-KEEPS')
else:
    S['LEVER'] = 'INCOMPLETE'
S['PS_INERT_AT_FIXED_MIXING'] = bool(all(P(n) for n, _ in MAP))
S['LAMBDA_N_INERT_AT_FIXED_MIXING'] = bool(P('KE03') and P('KE3'))
Q = {}
Q['Q1'] = S['LEVER'] == 'MIXING-REDUCES'; Q['Q2'] = S['LEVER'] == 'MIXING-ABSORBS'
mi = [D.get(n, {}).get('Mh_dK1') for n in ('E080', 'E110', 'E125')]
Q['Q3'] = bool(all(m is not None and 124.4 <= m <= 125.9 for m in mi))
Q['Q4'] = S['PS_INERT_AT_FIXED_MIXING']
a, b = D.get('KE03', {}).get('Mh_dK1'), D.get('KE3', {}).get('Mh_dK1')
Q['Q5'] = bool(a is not None and b is not None and 126.3 <= a <= 127.6 and 123.2 <= b <= 124.2)
Q['Q6'] = S['LAMBDA_N_INERT_AT_FIXED_MIXING']
ff = [D.get(n, {}) for n in ('FE020', 'FE045')]
Q['Q7'] = bool(all(d.get('FLAGS_HOLD') and d.get('Mh_dK1') is not None and abs(d['Mh_dK1'] - MH_K1) <= 1.5
                   for d in ff))
S['predictions'] = Q
(OUT / 'SCORE_STE.json').write_text(json.dumps(S, indent=1), encoding='utf-8', newline='\n')
print(json.dumps({k: v for k, v in S.items() if k != 'inputs'}, indent=1))
