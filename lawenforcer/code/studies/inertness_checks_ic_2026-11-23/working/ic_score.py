"""Check IC scoring (PROTOCOL_IC s.3-4, as frozen). Reads out/IC_*.json; writes out/SCORE_IC.json and prints a table."""
import json, pathlib
OUT = pathlib.Path(__file__).resolve().parent / 'out'
ITEMS = {'D2': ['O1'], 'D3': ['T1', 'T1b', 'T2', 'T2b', 'T2c', 'T3', 'T4', 'T4b'], 'b85': ['Z85'], 'b93': ['Z93']}
rows = {}
for n in sum(ITEMS.values(), []):
    f = OUT / f'IC_{n}.json'
    if not f.exists():
        rows[n] = None; continue
    d = json.loads(f.read_text(encoding='utf-8'))
    o = d.get('order', {})
    rows[n] = dict(PASS=d.get('PASS'), flags=d.get('flags'), Mh=d.get('Mh_dK1'), k=d.get('k'), iv=d.get('iv'),
                   n_run=o.get('n_run'), V_D5=o.get('V_D5'), low=(o.get('lowest') or {}).get('value'),
                   low_nonD5=o.get('lowest_nonD5'), err=d.get('error'))
    r = rows[n]
    print(f"{n:4s} PASS {r['PASS']} Mh {r['Mh']:.3f} k {r['k']:.5f} iv {r['iv']} starts {r['n_run']} "
          f"V_D5 {r['V_D5']:+.4e} lowest {r['low']:+.4e} nonD5 {r['low_nonD5']:+.4e}")
lab = {}
for it, vs in ITEMS.items():
    if any(rows[v] is None for v in vs):
        lab[it] = 'INCOMPLETE'
    else:
        lab[it] = 'INERT' if all(rows[v]['PASS'] for v in vs) else 'NOT-INERT'
mh = [rows[v]['Mh'] for v in rows if rows[v]]
Q = dict(Q1=lab['D2'] == 'INERT', Q2=lab['D3'] == 'INERT', Q3=lab['b85'] == 'INERT', Q4=lab['b93'] == 'INERT')
Q['Q5'] = all(Q[k] for k in ('Q1', 'Q2', 'Q3', 'Q4'))
Q['Q6'] = all(123.5 <= m <= 125.5 for m in mh)
T_hard = 9 - sum(lab[i] == 'INERT' for i in ('D2', 'D3'))
Q['Q7'] = T_hard >= 7  # baseline floor: nothing lowers the count below the stated consequence
print('labels', lab); print('T_hard', T_hard, 'Mh range', min(mh), max(mh)); print('predictions', Q)
(OUT / 'SCORE_IC.json').write_text(json.dumps(dict(rows=rows, labels=lab, T_hard=T_hard, predictions=Q), indent=1),
                                   encoding='utf-8')
