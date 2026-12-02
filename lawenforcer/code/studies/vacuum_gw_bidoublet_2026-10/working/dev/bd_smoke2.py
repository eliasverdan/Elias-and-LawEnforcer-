"""Pre-freeze code test of arena80 (GLOBAL) on the t = 0 potential at kappa 1.07, mu = mu0 (fixed order; not a quantity
of the test): (i) around the D5 radial point with the D5 reference orbit, (ii) around the mixed minimum with the
invariant orbit test. Usage: python bd_smoke2.py
"""
import os, sys, time, pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC
import numpy as np
T0 = time.time()
E = BC.setup()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
Y0, ker = E['Y0'], E['ker']
L = BC.Lsparse(lam0)
pot = BC.Pot80(L, Y0, E['g0'], 0.0, Y0)
r = BC.radial80(pot, BC.ND5, 1.0)
xr = r['s']*BC.ND5
print(f"D5 radial: rho {r['rho_eq']:.6f} V {r['V']:+.6e} GW {r['GW']} [{round(time.time() - T0)} s]", flush=True)
t = time.time()
ar = BC.arena80(pot, BC.arena_starts(xr, ker), r['V'], lambda x_, c_: c_['D5_orbit80'], abs(r['V']), Y0)
print(f"(i) arena around D5 ({time.time() - t:.0f} s): n {ar['n']} on orbit {ar['n_orbit']} bad {ar['n_bad']} GLOBAL {ar['GLOBAL']} "
      f"batch {ar['batch']} polished {sum(x['polished'] for x in ar['rows'])}; worst bad "
      f"{ar['worst_bad']['dV_rel'] if ar['worst_bad'] else None} phi share {ar['worst_bad']['cls']['phi_share'] if ar['worst_bad'] else None}", flush=True)
xm = ar['_worst_bad_x']
Vm = pot(xm)[0]
cm = BC.classify80(xm, Y0)
print(f"mixed point: V {Vm:+.6e} label {BC.vacuum_label(cm)} phi share {cm['phi_share']:.4f} H {cm['H']} light-R {cm.get('phi_in_light_R')}", flush=True)
t = time.time()
ar2 = BC.arena80(pot, BC.arena_starts(xm, ker), Vm, lambda x_, c_: BC.same_orbit80(x_, xm), abs(Vm), Y0)
print(f"(ii) arena around the mixed point ({time.time() - t:.0f} s): n {ar2['n']} on orbit {ar2['n_orbit']} bad {ar2['n_bad']} "
      f"GLOBAL {ar2['GLOBAL']} batch {ar2['batch']} polished {sum(x['polished'] for x in ar2['rows'])}; best off-orbit "
      f"{ar2['best_off_orbit']['dV_rel'] if ar2['best_off_orbit'] else None}", flush=True)
from collections import Counter
print('(ii) endpoint classes:', Counter((round(x['dV_rel'], 3), x['orbit'], round(x['phi_share'], 3)) for x in ar2['rows']).most_common(8), flush=True)
print('done', round(time.time() - T0), 's')
