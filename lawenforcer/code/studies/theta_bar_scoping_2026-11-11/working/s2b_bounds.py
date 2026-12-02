"""Scoping TB, step S2 (bounds table; arithmetic on stored outputs only): how small each CP-odd quantity must be for
|theta-bar| < 1e-10, at K1 and A, from s2_tree_output.json (sensitivities), s3_project_output.json (leading-log
couplings at K1) and GL-HE's stored linear response J = dE(m_R)/db(Lambda_b) at A (glhe/out/A.json; rows E00, E01,
E10, E11; columns JSET). The imaginary parts are taken to run with the same matrix as the real parts (PQ covariance
of the one-loop flow while the neutral couplings are CP-even: an inference, not computed here).
Usage: python s2b_bounds.py > s2b_bounds_run1_output.txt"""
import sys, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
GL = HERE.parents[1] / 'gl_mechanisms_2026-11-06'
s2 = json.load(open(HERE / 's2_tree_output.json')); s3 = json.load(open(HERE / 's3_project_output.json'))
A = json.load(open(GL / 'glhe' / 'out' / 'A.json'))
J = np.array(A['J']); JSET = A['JSET']; b = {int(k): v for k, v in A['b_nonzero'].items()}
print('A: J shape', J.shape, 'JSET', JSET)
print('   E(m_R) from J b :', np.round(J @ np.array([b.get(k, 0.0) for k in JSET]), 8).tolist(), ' stored E', A['E'])
ENT = ['ImE00', 'ImE01', 'ImE10', 'ImE11']
for pt in ('A', 'K1'):
    print(f'== {pt}')
    for cn in ('N1', 'C2', 'C4'):
        d = s2['points'][pt]['sens'][cn]; g = np.array([d['dtheta'][e] for e in ENT])
        print(f'  [{cn}] bounds on Im(entry) at m_R: ' + '  '.join(f'{k} {v:.2e}' for k, v in d['bound'].items()))
        dth_db = g @ J                                   # d theta / d Im b_k(Lambda_b), k in JSET
        print(f'  [{cn}] d theta / d Im b_k(Lambda_b): ' + '  '.join(f'b{k} {v:+.4g}' for k, v in zip(JSET, dth_db)))
        print(f'  [{cn}] |Im b_k(Lambda_b)| allowed: ' + '  '.join(
            f'b{k} {1e-10 / abs(v):.2e}' + (f' (|Re| {abs(b[k]):.2e}, ratio {1e-10 / abs(v) / abs(b[k]):.1e})' if k in b else '')
            for k, v in zip(JSET, dth_db)))
        print(f'  [{cn}] common phase chi of all PQ-charged couplings: d theta / d chi = {d["dchi"]:+.4f} -> |chi| < {1e-10 / abs(d["dchi"]):.1e}')
        if cn != 'N1':
            per = d['dtheta_per_element']
            print(f'  [{cn}] |c_k(m_R)| allowed, element alone: ' + '  '.join(f'{k}: {1e-10 / abs(v):.1e}' for k, v in per.items()))
print('== K1, leading-log regeneration (s3_project): theta-bar with the three-family response and with the '
      'third-family-only response (N1) applied to the same couplings')
EK = {10: (-0.216506, -0.216506, 0, 0, 0, 0), 12: (-0.216506, 0, 0, 0, 0, 0), 87: (0, 0, 0.5, 0, 0, 0),
      88: (0, 0, 0, -0.216506, -0.216506, 0), 89: (0, 0, 0, 0, 0.216506, 0)}      # (ImMu01, ImMd01, ImE00, 01, 10, 11)
N1 = s2['points']['K1']['sens']['N1']['dtheta']
gN1 = np.array([N1[k] for k in ('ImMu01', 'ImMd01', 'ImE00', 'ImE01', 'ImE10', 'ImE11')])
for cn in ('C2', 'C4'):
    c = s3['K1']['comps'][cn]
    thN1 = sum(float(c['cm'][str(k)]) * (np.array(EK[k]) @ gN1) for k in EK)
    print(f'  [{cn}] theta-bar {c["theta"]:+.3e} (three-family response); {thN1:+.3e} (third-family-only response); '
          f'scan min/median/max {c["scan"]["min"]:.2e} / {c["scan"]["median"]:.2e} / {c["scan"]["max"]:.2e}')
