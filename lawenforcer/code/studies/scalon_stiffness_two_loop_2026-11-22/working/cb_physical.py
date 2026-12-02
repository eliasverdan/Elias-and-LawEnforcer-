"""Computation CB: the physical scale stability between mu_m and 2 mu_m (REFEREE_CB F6, checked independently of the
referee's R6). From out/cb_<k>.json (one loop; two loops (a)) and out/cb_btreat_<k>.json (two loops (b) in full):
 - the vacuum in GeV, v = s0 mu;
 - the scalon mass m_s = sqrt(8 B_eff) v (B_eff = (1/2) d^2V/dx^2, x = s^2; at the minimum d^2V/ds^2 = 8 B_eff x).
Bookkeeping only. Writes cb_physical_output.txt.
"""
import json
import math
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
lines = []


def log(s):
    print(s, flush=True); lines.append(s)


log('ratio 2 mu_m / mu_m of the vacuum v (GeV) and the scalon mass sqrt(8 B_eff) v: one loop | two loops (a) | (b) in full')
for k in (0, 1, 3, 5):
    a = json.loads((OUT / f'cb_{k}.json').read_text(encoding='utf-8'))
    bt = json.loads((OUT / f'cb_btreat_{k}.json').read_text(encoding='utf-8'))
    r1, r2 = a['scales'][0], a['scales'][1]
    v1 = (r1['one']['v_GeV'], r2['one']['v_GeV']); m1 = tuple(math.sqrt(8 * r['one']['B_eff']) * r['one']['v_GeV'] for r in (r1, r2))
    v2 = (r1['two']['v_GeV'], r2['two']['v_GeV']); m2 = tuple(math.sqrt(8 * r['two']['B_eff']) * r['two']['v_GeV'] for r in (r1, r2))
    b2 = bt['rows'][1]
    vb = (r1['two']['v_GeV'], b2['s0'] * r2['mu']); mb = (m2[0], math.sqrt(8 * b2['B']) * b2['s0'] * r2['mu'])
    log(f' point {k}: v {v1[1] / v1[0]:.3f} | {v2[1] / v2[0]:.3f} | {vb[1] / vb[0]:.3f};'
        f'  m_s {m1[1] / m1[0]:.3f} | {m2[1] / m2[0]:.3f} | {mb[1] / mb[0]:.3f};'
        f'  v at mu_m: {v1[0]:.4e} (one loop), {v2[0]:.4e} (two loops) GeV')
(HERE / 'cb_physical_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
