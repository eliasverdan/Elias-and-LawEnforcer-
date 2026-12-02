"""Test IRU, the main session's own checks of the referee's findings (working/referee_iru.txt), 10 Nov.
C1 (item 1) the screen's D5-first count on the 24 accepted starts of each verdict ensemble.
C2 (item 3) x_exit(R = 1) / x_exit(R = 1e4) over the 48 verdict starts.
C3 (item 7) V(D5) against the recorded minimum on the stable runaway rays of E0.
Usage: python iru_postreferee_checks.py"""
import sys, json, glob
import numpy as np
from iru_lib import IRU, HERE
sys.stdout.reconfigure(encoding='utf-8')
print('C1: screen (full flow), D5 first among library directions, on the accepted starts')
for R in ('1', '10000'):
    sc = json.load(open(HERE / f'screen_full_R{R}_Lc1e+16_0.5D_E0_1+E0_2+E_2_n100.json'))
    for ens in ('E0_1', 'E0_2'):
        st = json.load(open(HERE / f'starts_{ens}.json')); acc = [s['draw'] for s in st['starts'][:24]]
        rows = {r['draw']: r for r in sc[ens]['rows']}
        inside = [d for d in acc if d in rows]; d5 = [acc.index(d) for d in inside if rows[d]['first'] == 'D5']
        alld5 = [r['draw'] for r in sc[ens]['rows'] if r['first'] == 'D5']
        print(f"  R = {R}, {ens}: accepted starts inside the screened draws {len(inside)} of 24; D5 first in {len(d5)} (start numbers {d5}); "
              f"all D5-first draws {alld5}; draws examined for acceptance {st['draws']}")
print('C2: scaling of the exit')
rows = []
for f in sorted(glob.glob(str(HERE / 'partC_w*.jsonl'))):
    rows += [json.loads(l) for l in open(f, encoding='utf-8')]
d = {(r['W'], r['isig'], r['i'], r['R']): r for r in rows}
rat = [d[(W, s, i, 1.0)]['x_exit'] / d[(W, s, i, 1e4)]['x_exit'] for (W, s, i, R) in d if R == 1.0]
print(f'  x_exit(R=1)/x_exit(R=1e4): min {min(rat):.0f}, median {np.median(rat):.0f}, max {max(rat):.0f} over {len(rat)} starts')
print('C3: the stable runaway rays of E0')
u = IRU(); names = list(u.sp); A = json.load(open(HERE / 'partA_E0.json'))
for r in A['rays']:
    if not r.get('stable_neg'):
        continue
    c = -np.array(r['c']); v = u.LibI @ c; sc = np.abs(v).mean()
    line = f"  |c*|/|cN| {r['norm_over_cN']:.4f}: recorded minimum {r['neg']['minV']:.6f} at {r['neg']['label']} {r['neg']['sig']} (scale {r['neg']['scale']:.4f})"
    line += '; V on special directions: ' + ', '.join(f"{n} {v[names.index(n)]:.6f}" for n in ('D5_R', 'Sinv_R', 'rank2colour_R', 'S8_R', 'Phi_diag', 'Phi_up'))
    print(line)
