"""Main-session check of the GL-Z referee's MUST-FIX 1 (working/referee_glz.txt, item 1), with GL-Z's own code.

Claim: glz_lib.gw_point looks for the first zero of lambda_D5 only on the down-run's 200 saved points. When the runaway
event stops the run after the zero but before the next saved point, the zero is missed and the point is booked
RUNAWAY, although protocol P4 says "A zero found before the stop is used as usual".

Method (independent of the referee's code): GL-Z's own trajectory (solve_traj) and GL-Z's own down-run and gw_point at
three points where the referee reports a W1 value that GL-Z booked RUNAWAY. Then, on the same down-run, lambda_D5 is
evaluated at the event's stop; if it is negative while the last saved point is positive, the zero is located with brentq
on the run's own dense output, and W1's GW point is formed there with GL-Z's own pieces (cw_AB, MWR_at), exactly as
gw_point does for a zero between saved points. Nothing is written outside this script's stdout.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import math
import time
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
FOLDER = HERE.parent.parent
sys.path.insert(0, str(FOLDER / 'glz'))
import numpy as np
from scipy.optimize import brentq
import glz_lib as Z

_h = Z.assert_frozen()
print('GL-Z frozen prefix asserted:', _h if _h else 'ok', flush=True)
E = Z.Engine()
S = E.S
gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
MR = Z.MR
BAND = (0.6 * MR, 1.7 * MR)

POINTS = [
    # (label, variant, pattern, fit, F_UV, lambda_N, Lambda_b) -- the referee's windows: D F(0.5) at 400
    # [1.4956e15, 4.0189e15]; S F(0.5) at the reference, second window [5.2006e15, 1.2733e16]
    ('Z-A D F(0.5), F_UV 400', 'ZA', 'D', 'F:0.5', 400.0, 1e4, 2.0609e15),
    ('Z-A S F(0.5), reference', 'ZA', 'S', 'F:0.5', 100.0, 1e4, 7.27e15),
    ('Z-A S F(0.5), reference', 'ZA', 'S', 'F:0.5', 100.0, 1e4, 9.36e15),
]
t0 = time.time()
for label, var, pat, fitlab, FUV, lN, Lb in POINTS:
    fit = Z.fit_by_label(fitlab)
    traj, info = Z.solve_traj(E, gauge, Lb, var, pat, FUV, fit)
    if traj is None:
        print(f"\n{label}, Lambda_b {Lb:.4e}: no trajectory ({info})", flush=True)
        continue
    p = Z.gw_point(E, traj, Lb, lN, want=True)
    sd = p['_sd']
    print(f"\n{label}, Lambda_b {Lb:.4e}: GL-Z's gw_point: w1 {p['w1']}, runaway {p['runaway']} ({p['runaway_by']}), "
          f"cross {p['cross']}, mu_stop/Lambda_b {p['mu_stop'] / Lb:.6f}, lam_end (last saved) {p['lam_end']:.4g}, "
          f"saved points {len(sd.t)}, last saved mu/Lambda_b {math.exp(sd.t[-1]) / Lb:.6f}", flush=True)
    if p['w1']:
        print(f"   GL-Z already has a W1 value here: M_WR/m_R {p['MWR'] / MR:.4f}", flush=True)
        continue
    if not (sd.status == 1 and len(sd.t_events[0])):
        print('   no event stop; nothing to check', flush=True)
        continue
    t_stop = float(sd.t_events[0][0]); c_stop = sd.y_events[0][0]
    lam_stop = float(c_stop @ S.vD5); t_last = float(sd.t[-1]); lam_last = float(sd.y[:, -1] @ S.vD5)
    print(f"   lambda_D5 at the last saved point {lam_last:+.4e}, at the stop {lam_stop:+.4e} "
          f"(stop {math.exp(t_stop) / Lb:.8f} Lambda_b)", flush=True)
    if not (lam_last > 0 > lam_stop):
        print('   no sign change between the last saved point and the stop', flush=True)
        continue
    tstar = brentq(lambda t: float(sd.sol(t) @ S.vD5), t_stop, t_last, xtol=1e-13)
    cs = sd.sol(tstar); g, fam = E.unpack(traj.sol(tstar))
    A, B, _ = S.cw_AB(cs, g, fam)
    pv = E.probe_I @ cs
    nd = [j for j, nm in enumerate(E.probe_names) if nm not in ('D5_R', 'D5_L')]
    jmin = min(nd, key=lambda j: pv[j])
    line = (f"   missed zero: mu*/Lambda_b {math.exp(tstar) / Lb:.8f} ({(tstar - t_stop):.2e} e-fold above the stop), "
            f"B {B:.4g}, A {A:.4g}; most negative probe {E.probe_names[jmin]} {pv[jmin]:.4g}")
    if B > 0:
        v = math.exp(tstar - A / (2 * B) - 0.25)
        MWR = S.MWR_at(v, g)
        line += f"; W1: M_WR/m_R {MWR / MR:.4f}, in band {BAND[0] <= MWR <= BAND[1]}"
    print(line, flush=True)
    print(f"   ({time.time() - t0:.0f} s)", flush=True)
print(f"\ndone in {time.time() - t0:.0f} s", flush=True)
