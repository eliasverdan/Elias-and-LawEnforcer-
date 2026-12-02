"""Referee LD: post-processing of out_ref/ref_ld_A.json (no engine import). Chord distances between the referee's own
r1 and LD's (more precise than acos near 1), the tree directions' running between the points, and the direction
transfer of treatment (b) (r(0.5) vs r(2) for BV, r1(0.5) vs r1(2) for LD)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
A = json.loads((HERE / 'out_ref' / 'ref_ld_A.json').read_text(encoding='utf-8'))
D = json.loads((W / 'out' / 'ld_dir.json').read_text(encoding='utf-8'))


def chord_angle(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a / np.linalg.norm(a); b = b / np.linalg.norm(b)
    if a @ b < 0:
        b = -b
    return 2 * math.asin(min(1.0, np.linalg.norm(a - b) / 2))


print('== own r1 against LD r1 (chord angle)')
for x in ('1', '2', '0.5'):
    e = A.get(f'bv{x}', {}).get('dir')
    if e:
        print(f'  x = {x}: {chord_angle(e["r1"], D["bv"][x]["r1"]):.3e} rad; rounds {len(e["rounds"])}; changes '
              + ', '.join(f'{r["change"]:.2e}' for r in e['rounds']))
tr = {k: np.asarray(v['r'], float) for k, v in A.get('trees', {}).items()}
keys = ['ri0.5', 'bv0.5', 'ri1', 'bv1', 'ri2', 'bv2']
if tr:
    print('== tree directions r(x): angles between the points (rad)')
    for i, a in enumerate(keys):
        print(f'  {a:6s} ' + ' '.join(f'{b}:{chord_angle(tr[a], tr[b]):.4f}' for b in keys[i + 1:]))
    r1 = {k: np.asarray(D['bv' if k.startswith('bv') else 'ri'][k[2:]]['r1'], float) for k in keys}
    print('== one-loop directions r1(x): angles between the points (rad)')
    for i, a in enumerate(keys):
        print(f'  {a:6s} ' + ' '.join(f'{b}:{chord_angle(r1[a], r1[b]):.4f}' for b in keys[i + 1:]))
    print(f'== treatment (b) transfer: BV r(0.5) vs r(2) {chord_angle(tr["bv0.5"], tr["bv2"]):.4f} rad; LD r1(0.5) vs r1(2) '
          f'{chord_angle(r1["bv0.5"], r1["bv2"]):.4f} rad; r(2) vs r1(2) {chord_angle(tr["bv2"], r1["bv2"]):.4f} rad')
    # the (b) coefficients' direction dependence measured at x_ext = 2: per radian between r(2) and r1(2)
    db = (2.065874e-03 - 1.8467e-03); dc = (5.889623e-04 - 4.6511e-04); th = chord_angle(tr['bv2'], r1['bv2'])
    phi = chord_angle(r1['bv0.5'], r1['bv2'])
    print(f'   (b) coefficients along r1(2) minus along r(2): db {db:+.3e}, dc {dc:+.3e} over {th:.4f} rad; linear transfer '
          f'estimate over {phi:.4f} rad: db {db / th * phi:.2e}, dc {dc / th * phi:.2e}')
if 'sign' in A:
    print('== signed rotation (from ref_ld_A)')
    for ln in A['sign']['lines']:
        print('  ', ln)
if 'ri' in A:
    print('== RG-improved extra term (from ref_ld_A)')
    for k, e in A['ri'].items():
        print(f'  k = {k}: kappa {e["kappa"]:+.4f}, x* {e["x_star"]:.4f}; own r1 vs LD {e.get("angle_own_r1_to_LD")}; '
              f'extra rotation tau* {e["tau_star"]["angle_extra"]:.3e} (along LD rotation {e["tau_star"]["along_LD_rotation"]:+.3e}; '
              f'dM_h estimate {e["tau_star"]["dMh_linear_estimate"]:+.3f} GeV); tau_c {e["tau_c"]["angle_extra"]:.3e} '
              f'({e["tau_c"]["along_LD_rotation"]:+.3e}; {e["tau_c"]["dMh_linear_estimate"]:+.3f} GeV)')
for x in ('1', '2'):
    fb = A.get(f'bv{x}', {}).get('fb')
    if fb:
        ex = fb['exchange']
        print(f'== x = {x}: own one-loop lambda along r1 {fb["lambda_own"]:+.9f}; two_field_b {fb["r1"]["two_field_b"]:+.9f}; '
              f'dl_mf {ex["lam_h_record"]["dl_mf"]:+.4e}; nL exchange {ex["nL_exchange"]:+.4e}; |J_doublet| {ex["J_doublet_norm"]:.1e}')
