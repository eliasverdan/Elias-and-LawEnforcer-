"""Test PT-A3: tables and the frozen words (protocol ../PROTOCOL_PTA3.txt).
Usage (engine's interpreter, thread pins set): python pta3_analyse.py > pta3_analyse_output.txt"""
import sys, json, math, pathlib, io, contextlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta3_run as P
import pta2_analyse_lib as L
import numpy as np
R, T = P.R, P.T
data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
mir = lambda d: min(d % 360, (360 - d) % 360)
A_ = P.jl(HERE / 'pta3_stageA.jsonl'); B_ = P.jl(HERE / 'pta3_stageB.jsonl'); C_ = P.jl(HERE / 'pta3_stageC.jsonl')
print('STAGE A')
for q in A_:
    if q.get('summary'):
        print('  ', q)
known = np.asarray(json.loads(open(HERE / 'pta2_posthoc.jsonl').readline())['x'], float)
ks = [q for q in A_ if q['sig'] == 1 and not q.get('summary')]
dist = [np.abs(np.concatenate([np.asarray(q['x'])[P.KEYC] - known[P.KEYC], [abs(q['x'][P.ITE]) - abs(known[P.ITE])]])).max() for q in ks]
i = int(np.argmin(dist))
print(f"  known point's charged solution: nearest kept stage-A solution at max coordinate distance {dist[i]:.3f} "
      f"(charged chi2 {ks[i]['chi2c']:.2e}); within 0.3: {sum(d < 0.3 for d in dist)}")
print('\nSTAGE B summaries')
for q in B_:
    if q.get('summary'):
        print('  ', R.cname(q['cls']), q)
print('\nSTAGE B distinct end points with chi2 <= 9 (by lightest mass 5 %, delta up to mirror 5 deg)')
for ci in range(4):
    for ordr in ('NO', 'IO'):
        model = R.mk(ci); seen = []
        for q in [q for q in B_ if not q.get('summary') and q['cls'] == ci and q['ordering'] == ordr and q['chi2'] <= 9]:
            sm = T.summary(model, np.asarray(q['x']), data[ordr])
            key = (sm['m_lightest_low_eV'], mir(sm['delta_pmns_deg']))
            if not any(abs(key[0] / k[0] - 1) < 0.05 and abs(key[1] - k[1]) < 5 for k, _ in seen):
                seen.append((key, sm['chi2']))
        print(f"  {R.cname(ci)} {ordr}: {len(seen)} distinct: " + '; '.join(f'chi2 {c:.3f} m {k[0]:.3e} delta {k[1]:.1f}' for k, c in seen))
print('\nSTAGE C AND WORDS')
cal = False
for q in C_:
    if q['chi2'] is None:
        print(f"  {q['cname']} {q['ordering']}: no admissible point -> PT-A3 NOT FOUND"); continue
    print(f"  {q['cname']} {q['ordering']}: {q['label']} chi2 {q['chi2']:.4f} max pull {q['max_pull']:.2f}; m_light "
          f"{q['m_lightest_eV']:.3e}; delta {q['delta_pmns_deg']:.1f} / {360 - q['delta_pmns_deg']:.1f}; polished "
          f"{[round(r['chi2'], 3) for r in q['polished'][:8]]}; hop history {[round(v, 3) for v in q['history']]}")
    pert = True
    if q['label'] != 'POOR':
        pert = L.detail(q, data[q['ordering']])
    print(f"    -> PT-A3 {'FITS' if q['label'] != 'POOR' and pert else 'NOT FOUND'}")
    if q['cls'] == 1 and q['ordering'] == 'NO':
        pts = [q['chi2']] + [r['chi2'] for r in q['polished']]
        cal = q['chi2'] <= 6.5 and abs(q['m_lightest_eV'] / P.KNOWN_M - 1) < 0.10
print('\nCALIBRATION:', 'CALIBRATED' if cal else 'UNCALIBRATED')
