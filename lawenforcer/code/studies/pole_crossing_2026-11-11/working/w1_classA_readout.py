"""Read-out of W1's stored Class A records (all 37 quartics zero at Lambda_b), 11 Nov 2026.
Reads N/gauge_loop_so77_2026-11-05/w1/w1_scan_out/*.jsonl only; computes nothing with the engine.
Purpose: disclosure for the Test PX protocol (what the record already holds about flat starts).
"""
import json, glob, math, pathlib

HERE = pathlib.Path(__file__).resolve().parent
W1 = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1' / 'w1_scan_out'
MR = 4.518e13

recs = []
for fn in sorted(glob.glob(str(W1 / '*.jsonl'))):
    for line in open(fn):
        line = line.strip()
        if line:
            recs.append(json.loads(line))
A = [r for r in recs if r['lambdaN'] == 0]
print(f'{len(recs)} records, {len(A)} of Class A (lambda_N = 0)')
print('V4(D5) at m_R per unit field, by boundary scale (min, max over the 27 Majorana cases):')
rows = []
for Lb in sorted(set(r['Lb'] for r in A)):
    v = [r['VD5_mR'] for r in A if r['Lb'] == Lb]
    lo = [r['VD5_mR'] for r in A if r['Lb'] == Lb and r['fmax'] == 1e-5]
    print(f'  Lambda_b = {Lb:.3e} GeV: min {min(v):10.4f}  max {max(v):10.4f}   at f_max = 1e-5: {lo[0]:.4f}')
    rows.append((Lb, lo[0]))
print('At 1e18 and 2.435e18 GeV the values are irregular in f (see the list below): the stored number is not a value')
print('of a smooth flow at m_R. W1 did not store the solver status.')
for r in sorted([x for x in A if x['Lb'] > 2e18], key=lambda z: (z['fmax'], z['pattern'])):
    print(f"    2.435e18  f_max {r['fmax']:<8g} {r['pattern']}  V4(D5) {r['VD5_mR']:10.3f}   Phi_diag {r['special_mR']['Phi_diag']:8.3f}")
print('Extrapolation from the four regular scales (f_max = 1e-5): x = -1/(4 V4(D5)) against ln Lambda_b')
reg = [(math.log(Lb), -1.0 / (4 * v)) for Lb, v in rows if Lb < 5e17]
for (l1, x1), (l2, x2) in zip(reg[:-1], reg[1:]):
    print(f'  ln Lb {l1:.3f} -> {l2:.3f}: x {x1:.4f} -> {x2:.4f}, slope {-(x2 - x1) / (l2 - l1):.4f} per e-fold')
(l1, x1), (l2, x2) = reg[-2], reg[-1]
slope = (x2 - x1) / (l2 - l1)
l0 = l2 - x2 / slope
print(f'  linear extrapolation of the last two: x = 0 at Lambda_b = {math.exp(l0):.3e} GeV,')
print(f'  i.e. the D5 quartic would reach its pole at m_R for a flat start {l0 - math.log(MR):.2f} e-folds above m_R.')
for k in (2.435e18, 1.2209e19):
    print(f'  same distance below {k:.4e} GeV: {k * math.exp(-(l0 - math.log(MR))):.3e} GeV (inference, not a computed pole)')
