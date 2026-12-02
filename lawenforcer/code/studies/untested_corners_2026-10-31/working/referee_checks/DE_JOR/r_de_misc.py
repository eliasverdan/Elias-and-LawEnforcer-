"""r_de_misc.py -- small traceability checks of DE/REPORT.txt numbers against the test's saved outputs (31 Oct 2026).
 (1) the local slopes quoted in REPORT l.12-13 ('n = 2: 0.87 -> 0.94; n = 3: 2.17 -> 2.55'), from the registered counts
     in de_output.txt l.81-82 (no saved output prints them);
 (2) the number of DE-2 grid points with beta >= 1 (REPORT l.20 and l.143 say 40);
 (3) whether p_vand > p_indep at all 56 points (de_results.json).
Writes r_de_misc_output.txt.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RES = str(_REPO / "code/studies/untested_corners_2026-10-31/DE/de_results.json")
out = []
d = json.load(open(RES))
for r in d['DE3']['rows']:
    P = [c / {2: 400000, 3: 1000000, 4: 2000000}[r['n']] for c in r['counts']]
    e = r['eps']
    sl = [math.log(P[i + 1] / P[i]) / math.log(e[i + 1] / e[i]) for i in range(2)]
    out.append(f"n = {r['n']}: local slopes from the registered counts {r['counts']}: small-eps pair {sl[0]:.4f}, "
               f"large-eps pair {sl[1]:.4f}  (REPORT: n = 2 '0.87 -> 0.94', n = 3 '2.17 -> 2.55')")
rows = d['DE2']['rows']
out.append(f"DE-2 grid: {len(rows)} points; with beta >= 1: {sum(1 for r in rows if r['beta'] >= 1)} (REPORT says 40)")
out.append(f"p_vand > p_indep at {sum(1 for r in rows if r['p_vand'] > r['p_indep'])} of {len(rows)} points; "
           f"smallest (p_vand - p_indep)/se_vand over beta >= 1: "
           f"{min((r['p_vand'] - r['p_indep']) / r['se_vand'] for r in rows if r['beta'] >= 1):.0f}")
with open(os.path.join(HERE, 'r_de_misc_output.txt'), 'w', encoding='utf-8') as f:
    f.write('\n'.join(out) + '\n')
print('\n'.join(out))
