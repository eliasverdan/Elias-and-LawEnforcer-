"""Referee A, check 4b: an independent read-out of W1's stored Class A records (no engine call).
Reads N/gauge_loop_so77_2026-11-05/w1/w1_scan_out/*.jsonl. Tests the draft's s.0.2(b):
 - is the stored 'VD5_mR' at 1e18 and 2.435e18 GeV a value at a stopped integration (w1_scan.py takes sd.y[:, -1], the
   last stored grid point, so a failed integration gives the last grid point before the failure)?
 - the extrapolation to the pole;
 - 'read as a perfect square, the block weights are about (1, 1, 0.12)': tested with the stored special directions
   D5_R, D5_L, D5_R+D5_L, Phi_diag, Phi_up, D5_R+Phi_up (the portal), not only with the two diagonal entries.
"""
import json, glob, math, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W1 = HERE.parents[2] / 'gauge_loop_so77_2026-11-05' / 'w1' / 'w1_scan_out'
MR = 4.518e13
recs = []
for fn in sorted(glob.glob(str(W1 / '*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        line = line.strip()
        if line:
            recs.append(json.loads(line))
A = [r for r in recs if r['lambdaN'] == 0]
print(f'{len(recs)} records, {len(A)} Class A')
LBS = sorted(set(r['Lb'] for r in A))
keys = ['D5_R', 'D5_L', 'D5_R+D5_L', 'Sinv_R', 'rank2colour_R', 'S8_R', 'Phi_diag', 'Phi_up', 'Phi_dn', 'D5_R+Phi_up']

print('\n1. V_4 on the stored special directions at the last stored step (per unit field), f_max = 1e-5 (pattern H)')
print('   Lambda_b     ' + ' '.join(f'{k:>13s}' for k in keys))
for Lb in LBS:
    r = [x for x in A if x['Lb'] == Lb and x['fmax'] == 1e-5 and x['pattern'] == 'H'][0]
    print(f'   {Lb:9.3e}  ' + ' '.join(f'{r["special_mR"][k]:13.6f}' for k in keys))
print('   and f_max = 0.5681 (pattern D)')
for Lb in LBS:
    r = [x for x in A if x['Lb'] == Lb and x['fmax'] == 0.5681 and x['pattern'] == 'D'][0]
    print(f'   {Lb:9.3e}  ' + ' '.join(f'{r["special_mR"][k]:13.6f}' for k in keys))

print('\n2. ratios to V(D5_R), and the perfect-square test')
print('   a perfect square (L/4)(rho_R + rho_L + w rho_Phi)^2 with no shape part would give:')
print('     V(D5_R+D5_L)/V(D5_R) = 1;  V(Phi)/V(D5_R) = w^2 for EVERY Phi direction;  portal K = 2 w V(D5_R),')
print('     i.e. K^2/(4 V(D5_R) V(Phi_up)) = 1, where V(a D5_R + b Phi_up) = a^4 V_D5 + a^2 b^2 K + b^4 V_Phi_up.')
print('   Lambda_b    f      RL/D5    Sinv/D5   S8/D5   Phi_diag/D5  Phi_up/D5   sqrt(Phi_diag/D5)  K/(2 V_D5)   K^2/(4 V_D5 V_Phi_up)  K^2/(4 V_D5 V_Phi_diag)')
a2 = 1 / 1.09; b2 = 0.09 / 1.09
for Lb in LBS:
    for fm, pat in ((1e-5, 'H'), (0.5681, 'D')):
        r = [x for x in A if x['Lb'] == Lb and x['fmax'] == fm and x['pattern'] == pat][0]
        s = r['special_mR']; d5 = s['D5_R']
        K = (s['D5_R+Phi_up'] - a2 * a2 * d5 - b2 * b2 * s['Phi_up']) / (a2 * b2)
        print(f'   {Lb:9.3e} {fm:7.4f} {s["D5_R+D5_L"] / d5:8.4f} {s["Sinv_R"] / d5:8.4f} {s["S8_R"] / d5:8.4f} {s["Phi_diag"] / d5:11.5f} '
              f'{s["Phi_up"] / d5:11.6f} {math.sqrt(max(s["Phi_diag"] / d5, 0)):12.4f} {K / (2 * d5):14.5f} '
              f'{K * K / (4 * d5 * s["Phi_up"]) if s["Phi_up"] * d5 > 0 else float("nan"):16.3f} {K * K / (4 * d5 * s["Phi_diag"]) if s["Phi_diag"] * d5 > 0 else float("nan"):20.3f}')

print('\n3. the irregular values at 1e18 and 2.435e18 GeV: is 1/|V(D5)| spread like a distance to a pole inside one grid cell?')
for Lb in LBS[-2:]:
    grid = math.log(Lb / MR) / 199
    v = sorted(-1 / (4 * r['VD5_mR']) for r in A if r['Lb'] == Lb)       # = 1/|lambda_D5|
    print(f'   Lambda_b = {Lb:.3e}: grid spacing of the stored steps {grid:.4f} e-folds; 1/|4 V(D5)| over the 27 cases: '
          f'min {v[0]:.4f}, median {v[13]:.4f}, max {v[-1]:.4f}')
    print('     sorted: ' + ' '.join(f'{x:.3f}' for x in v))
    print(f'     with d(1/|lam_D5|)/dt = c near the pole, the last stored step lies 0 to {grid:.4f} e-folds above the pole; '
          f'max(1/|lam|)/spacing = {v[-1] / grid:.3f} is a lower bound on c')
print('   one-loop value of c for an O(n) blow-up: (n+8)/(8 pi^2) = '
      + ', '.join(f'{(n + 8) / (8 * math.pi ** 2):.3f} (n = {n})' for n in (60, 120, 128)))

print('\n4. the extrapolation of 1/|lam_D5| in ln Lambda_b (f_max = 1e-5): the slope is not constant')
rows = []
for Lb in LBS[:4]:
    r = [x for x in A if x['Lb'] == Lb and x['fmax'] == 1e-5 and x['pattern'] == 'H'][0]
    rows.append((math.log(Lb / MR), -1 / (4 * r['VD5_mR'])))
for (l1, x1), (l2, x2) in zip(rows[:-1], rows[1:]):
    print(f'   e-folds above m_R {l1:.3f} -> {l2:.3f}: 1/|lam_D5| {x1:.4f} -> {x2:.4f}, slope {(x1 - x2) / (l2 - l1):.4f} per e-fold')
(l1, x1), (l2, x2), (l3, x3) = rows[-3], rows[-2], rows[-1]
lin = l3 + x3 / ((x2 - x3) / (l3 - l2))
# quadratic through the last three points
co = np.polyfit([l1, l2, l3], [x1, x2, x3], 2)
rt = np.roots(co); rt = [z.real for z in rt if abs(z.imag) < 1e-9 and z.real > l3]
print(f'   linear through the last two: zero at {lin:.2f} e-folds above m_R (the draft: 9.80)')
print(f'   quadratic through the last three: zero at {min(rt) if rt else float("nan"):.2f} e-folds above m_R')
print('   a constant final slope (n+8)/(8 pi^2) = 1.62 (n = 120) to 1.72 (n = 128) from the last point: zero at '
      f'{l3 + x3 / 1.62:.2f} to {l3 + x3 / 1.72:.2f} e-folds above m_R')
print('   [the measured slope 0.68 is far below the pole value 1.6-1.7: at 3e17 GeV the flow is still source-driven, so the')
print('    linear extrapolation overestimates the distance; the truth lies between the two estimates.]')
for fm, pat in ((0.5681, 'D'), (0.5681, 'S')):
    rw = []
    for Lb in LBS[:4]:
        r = [x for x in A if x['Lb'] == Lb and x['fmax'] == fm and x['pattern'] == pat][0]
        rw.append((math.log(Lb / MR), -1 / (4 * r['VD5_mR'])))
    (l2, x2), (l3, x3) = rw[-2], rw[-1]
    print(f'   f = {fm} {pat}: linear zero at {l3 + x3 / ((x2 - x3) / (l3 - l2)):.2f} e-folds above m_R; 1/|lam_D5| at 3e17: {x3:.4f}')
