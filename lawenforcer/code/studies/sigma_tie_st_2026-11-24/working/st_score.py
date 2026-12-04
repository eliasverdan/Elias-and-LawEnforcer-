"""Check ST: labels and predictions from working/out/ST_*.json, by PROTOCOL_ST s.3 and s.4 (scored as written).
Usage: py -3.11 st_score.py     Writes out/SCORE_ST.json (with the sha256 of every input)."""
import hashlib, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
MARK = b'----- marker: everything above this line is frozen -----'
_b = (HERE.parent / 'PROTOCOL_ST.txt').read_bytes()
PREFIX = hashlib.sha256(_b[:_b.index(MARK)]).hexdigest()
assert PREFIX in (HERE.parent / 'FREEZE_WITNESS_ST.txt').read_text(encoding='utf-8')
D = {}; SHA = {}
for f in sorted(OUT.glob('ST_*.json')):
    if f.stem.startswith('ST_DIAG'):                # the post-hoc diagnostic of DEVIATIONS_ST D1: not a variant
        continue
    D[f.stem[3:]] = json.loads(f.read_text(encoding='utf-8')); SHA[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    assert D[f.stem[3:]]['prefix'] == PREFIX, f.name


def P(n):
    return bool(D.get(n, {}).get('PASS'))


def have(n):
    return n in D and 'error' not in D[n]


row = lambda n: {k: D[n].get(k) for k in ('spec', 'flags', 'PASS', 'FLAGS_HOLD', 'Mh_dK1', 'k', 'iv', 'tb', 'Enorm',
                                          'reason', 'entered', 'error')} if n in D else None
S = dict(prefix=PREFIX, inputs=SHA, controls={n: D[n].get('PASS') for n in ('C1', 'C2', 'C3', 'C4') if n in D},
         rows={n: row(n) for n in D if not n.startswith('C')})

# labels
if P('T1'):
    S['TIE'] = 'TIE-HOLDS'
elif P('T2'):
    S['TIE'] = 'TIE-HOLDS-RETUNED'
elif have('T1') and (have('T2') or 'T2' in D):
    S['TIE'] = 'TIE-FAILS'
else:
    S['TIE'] = 'INCOMPLETE'
Ls = ('L03', 'L05', 'L2', 'L3')
if all(n in D for n in Ls) and not any('error' in D[n] for n in Ls):
    if all(P(n) for n in Ls):
        S['LAMBDA_N'] = 'INERT'
    elif P('L05') and P('L2'):
        S['LAMBDA_N'] = 'INERT-PARTIAL'
    else:
        S['LAMBDA_N'] = 'NOT-INERT'
    if S['LAMBDA_N'] != 'INERT':
        ends = [e for e in ('L03', 'L3') if not P(e)]
        S['COMPENSATED'] = bool(ends and all(P(e + 'r') for e in ends))
else:
    S['LAMBDA_N'] = 'INCOMPLETE'

# predictions
Q = {}
t1 = D.get('T1', {})
f1 = t1.get('flags') or {}
Q['Q1'] = bool(f1.get('F') and f1.get('N1') and t1.get('k') is not None and 1.18 <= t1['k'] <= 1.34)
Q['Q2'] = bool(t1.get('Mh_dK1') is not None and 124.9 <= t1['Mh_dK1'] <= 126.8)
Q['Q3'] = S['TIE'] == 'TIE-HOLDS'
Q['Q4'] = S['TIE'] in ('TIE-HOLDS', 'TIE-HOLDS-RETUNED')
fh = lambda n: bool(D.get(n, {}).get('FLAGS_HOLD'))
Q['Q5'] = bool(fh('W080') and fh('W110') and (not fh('W070') or not fh('W140')))
MH_K1 = 124.75413983006513
seq = [('W070', 0.7), ('W080', 0.8), ('K1', 0.9), ('T1', 1.0), ('W110', 1.1), ('W125', 1.25), ('W140', 1.4)]
mh = [(ps, MH_K1 if n == 'K1' else D.get(n, {}).get('Mh_dK1')) for n, ps in seq]
mh = [(ps, m) for ps, m in mh if m is not None]
Q['Q6'] = bool(len(mh) >= 3 and all(b[1] > a[1] for a, b in zip(mh[:-1], mh[1:])))
S['Mh_vs_pS'] = mh
Q['Q7'] = P('L3'); Q['Q8'] = P('L03'); Q['Q9'] = S['LAMBDA_N'] == 'INERT'
S['predictions'] = Q
(OUT / 'SCORE_ST.json').write_text(json.dumps(S, indent=1), encoding='utf-8', newline='\n')
print(json.dumps({k: v for k, v in S.items() if k != 'inputs'}, indent=1))
