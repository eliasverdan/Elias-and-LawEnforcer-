"""Referee SO: is D5 still the vacuum direction at t0 > 0? (read-only engine import; py -3.11 -B)

MP-SC's K-checks (D5 the minimiser up to doublets, no negative spherical-Hessian direction) were made at lambda_N = 1e4
(t0 = 0) only; the scan does not repeat them at t0 > 0. For the tasks given (case:fit:t0) this evaluates the rematched
GW point as the scan did and records GLW.sph_mins (spherical Hessian minimum, all and outside the doublets) and, with
--ff, GL-S's multistart flat_first (36 starts).
EXPECTED OUTCOME (written before the first run): the spherical Hessian outside the doublets stays positive at t0 = 0.8,
and the multistart finds D5 (up to doublets) at the points run.
Usage: py -3.11 -B ref_so_d5check.py [--ff] 0:F:0.5:0.8 ...
"""
import glob
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import glw_lib as L  # noqa: E402

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
args = sys.argv[1:]
ff = '--ff' in args
tasks = [a for a in args if a != '--ff']
W = L.GLW('sigma'); TS = L.Thresholds(W)
for t in tasks:
    ci, fam, fx, t0 = t.split(':'); ci = int(ci); t0 = float(t0); flab = fam + ':' + fx
    fm, pat = R3[ci]
    q = None
    for fn in sorted(glob.glob(str(NOTES / 'meeting_point_sc_2026-11-21' / 'working' / 'mpsc_points_w*.jsonl'))):
        for line in open(fn, encoding='utf-8'):
            z = json.loads(line)
            if z['which'] == '1L' and abs(float(z['case'][0]) - fm) < 1e-12 and z['case'][1] == pat and z['fit'] == flab:
                q = z
    lam0 = 1e4 if t0 == 0 else 1.0 / (3.2423 * t0)
    su, _ = W.up(fm, pat, L.fit_by_label(flab), 3e16)
    rec, _ = TS.evaluate(fm, pat, flab, q['Lstar'], su, lN=lam0, full=True, need_u=False)
    gw2 = rec.pop('_gw2')
    smin, smin_nd = W.sph_mins(gw2['c'])
    msg = (f"({fm:g}, {pat}) {flab} t0 {t0}: crossing {gw2['crossing']}; spherical Hessian min {smin:+.5f}, outside doublets "
           f"{smin_nd:+.5f} (MP-SC at t0 = 0: sph_min {q.get('sph_min')}, flat first {q.get('ff_flat_first')})")
    if ff:
        t1 = time.time()
        r = L.flat_first(W, gw2['c'])
        msg += (f"; multistart: minV {r['minV']:+.3e}, D5 up to doublets {r.get('D5_up_to_doublets')}, flat_first "
                f"{r['flat_first']} ({time.time() - t1:.0f} s)")
    print(msg, flush=True)
