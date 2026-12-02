"""Check RI, controls RI-C1 and RI-C2 (PROTOCOL_RI s.3).
 - RI-C1: the fast plane at tau = 0 equals computation CB's PlanePotential V0 and V1 (heavy-only, after set_vacuum) at
   K1's couplings at m_R, at (s, h) = (3, 0), (3, 0.09), (2.5, 0.05), m_t^2 = -0.25, to 1e-12 relative.
 - RI-C2: with tau frozen at 0, the vacuum, tuning and formula (b) (Check BV's bv_lib) reproduce BV's direct one-loop at
   x = 1 (lambda -0.010601, from out/bv_run_K1.json: -0.0106006...) to 1e-6, and its two-loop (a) (lambda -0.009458) to
   1e-5.

EXPECTED OUTCOME (written before the first run): both pass.
RUN 1 RESULT (ri_controls_run1_output.txt, out/ri_controls.json): RI-C1 worst 7.4e-14 PASS; RI-C2 one loop s0 2.98189930,
 lambda -0.010600873 (BV -0.010600867, diff -5.9e-9), two loops s0 3.04729062, lambda -0.009457836 (BV -0.009457850,
 diff +1.4e-8): PASS.

Usage: py -3.11 ri_controls.py    Output: ri_controls_run<N>_output.txt (stdout), out/ri_controls.json.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ri_common as RC   # noqa: E402

t0 = time.time()
BL = RC.BL
out = dict(setup_sec=RC.SETUP_SEC)
bv = json.loads((RC.BVW / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))
row1 = [r for r in bv['scales'] if abs(r['x'] - 1.0) < 1e-9][0]
lam1_bv, lam2_bv = row1['one']['lam'], row1['two']['lam']
print(f'BV at x = 1: one loop lambda {lam1_bv:+.9f} (s0 {row1["one"]["s0"]:.8f}); two loops (a) {lam2_bv:+.9f}', flush=True)
fp = RC.FastPlane()
print(f'fast plane built ({time.time() - t0:.0f} s)', flush=True)
# ---------------------------------------------------------------- RI-C1
c0, g0, fam0 = RC.couplings(0.0)
mt2 = -0.25
P = RC.CBL.PlanePotential(RC.cp, c0, g0, fam0, RC.RDIR, np.zeros((2, 2), complex), mt2, two_loop=False)
P.set_vacuum(3.0)
snap = fp.at(0.0)
worst = 0.0; rows = []
for s, h in ((3.0, 0.0), (3.0, 0.09), (2.5, 0.05)):
    a0, b0 = P.V0(s, h), RC.FastPlane.V0(snap, s, h, mt2)
    a1, b1 = P.V1(s, h), fp.V1(s, h, mt2, 0.0)
    r0 = abs(a0 - b0) / abs(a0); r1 = abs(a1 - b1) / abs(a1)
    worst = max(worst, r0, r1)
    rows.append(dict(s=s, h=h, V0_cb=a0, V0_fast=b0, V1_cb=a1, V1_fast=b1, rel0=r0, rel1=r1))
    print(f'RI-C1 (s, h) = ({s}, {h}): V0 {a0:+.12e} vs {b0:+.12e} ({r0:.1e}); V1 {a1:+.12e} vs {b1:+.12e} ({r1:.1e})',
          flush=True)
out['C1'] = dict(rows=rows, worst=worst, verdict='PASS' if worst < 1e-12 else 'FAIL')
print(f'RI-C1: worst {worst:.1e} -> {out["C1"]["verdict"]}  ({time.time() - t0:.0f} s)', flush=True)
# ---------------------------------------------------------------- RI-C2
V = RC.RGIPotential(fp, mode='fixed', tau_fixed=0.0)
sg = 2.99214
BL.set_vacuum(V, sg)
s1, d2, nit = BL.vacuum_and_tuning_1(V, sg)
BL.set_vacuum(V, s1)
s1, d2, nit2 = BL.vacuum_and_tuning_1(V, s1)
fb1 = BL.formula_b(V, s1, False)
lam1, Mh1, dl1 = RC.higgs_at(fb1['two_field_b'], 0.0)
print(f'RI-C2 one loop (tau = 0): s0 {s1:.8f} lambda {lam1:+.9f} (BV {lam1_bv:+.9f}; diff {lam1 - lam1_bv:+.1e}); M_h '
      f'{Mh1}  ({time.time() - t0:.0f} s)', flush=True)
mt2_1 = V.mt2
V.attach_two_loop(0.0, s1)
s2, d2b, hist = BL.vacuum_and_tuning_2(V, s1)
fb2 = BL.formula_b(V, s2, True)
lam2, Mh2, dl2 = RC.higgs_at(fb2['two_field_b'], 0.0)
print(f'RI-C2 two loops (tau = 0): s0 {s2:.8f} lambda {lam2:+.9f} (BV {lam2_bv:+.9f}; diff {lam2 - lam2_bv:+.1e}); M_h '
      f'{Mh2}  ({time.time() - t0:.0f} s)', flush=True)
ok = abs(lam1 - lam1_bv) < 1e-6 and abs(lam2 - lam2_bv) < 1e-5
out['C2'] = dict(one=dict(s0=s1, lam=lam1, Mh=Mh1, bv=lam1_bv, diff=lam1 - lam1_bv, fb=fb1),
                 two=dict(s0=s2, lam=lam2, Mh=Mh2, bv=lam2_bv, diff=lam2 - lam2_bv, fb=fb2),
                 verdict='PASS' if ok else 'FAIL')
print(f'RI-C2 -> {out["C2"]["verdict"]}', flush=True)
RC.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
(RC.OUT / 'ri_controls.json').write_text(json.dumps(RC.clean(out), indent=1), encoding='utf-8')
print(f'done ({out["sec"]} s)', flush=True)
