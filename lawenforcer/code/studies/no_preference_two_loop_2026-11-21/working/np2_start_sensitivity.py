"""Scoping NP2: sensitivity of rho' to the scalar start (read-only engine run).
Brief ../BRIEF_NP2.txt (frozen 2026-11-21T12:50:15Z). Engine: GL-W's glw_lib, imported read-only as in Test MP-SC.

What it does: at Test MP-SC's one-loop fixed points (start Lambda* from ../../meeting_point_sc_2026-11-21/working/
mpsc_points_w*.jsonl), for the three R3 cases with fit F:0.5, re-evaluates rho' = M_WR'/m_R(own) with the start
coupling lambda_N(Lambda*) lowered from the strong limit 1e4 to 100, 30, 10, 3, 1. At one loop a finite start
lambda_0 at Lambda* is the pole trajectory with its pole t0 = 1/(b1_eng lambda_0) e-folds above Lambda*. The slope
d ln rho'/d t0 converts the two-loop shift of the effective start (np2_estimates: 0.075 e-fold for a handover at
R = 0.1, 0.12 at R = 0.3) into rho' and alpha_s. Lambda* is held fixed: a first-order sensitivity, not a new fixed
point. A diagnostic for the scoping; it does not re-decide Test MP-SC.

EXPECTED OUTCOME (written before the first run):
  - control: lambda_0 = 1e4 reproduces the recorded rho' at each point to relative 1e-8;
  - rho' rises monotonically as lambda_0 falls (the pole moves above the start, lambda_N is smaller at every scale,
    D5's quartic crosses zero higher);
  - once t0 is computed from the engine's normalisation of lambda_N, d ln rho'/d t0 lies between 0.3 and 1.0 at all
    three points, so the two-loop start shift (0.075 e-fold, pole effectively lower) moves ln rho' by -0.02 to -0.08,
    down, away from 1.

Usage (from this folder): py -3.11 np2_start_sensitivity.py <i>   (i = 0, 1, 2: the R3 case)
Writes np2_start_sens_<i>.json.
"""
import glob
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLW_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
MPSC_DIR = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
sys.path.insert(0, str(GLW_DIR))
import glw_lib as L

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FLAB = 'F:0.5'
LTOP0 = 3e16
LAMS = [1e4, 100.0, 30.0, 10.0, 3.0, 1.0]

i = int(sys.argv[1])
fm, pat = R3[i]

recs = []
for fn in sorted(glob.glob(str(MPSC_DIR / 'mpsc_points_w*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        q = json.loads(line)
        if (q['which'] == '1L' and q['fit'] == FLAB and round(float(q['case'][0]), 10) == round(fm, 10)
                and q['case'][1] == pat):
            recs.append(q)
assert len(recs) == 1, f'expected one MP-SC record, found {len(recs)}'
R0 = recs[0]
Lstar = R0['Lstar']
print(f"case ({fm:g}, {pat}) {FLAB} 1L: Lambda* {Lstar:.6e}; recorded rho' {R0['rho_re']:.10f}", flush=True)

T0 = time.time()
W = L.GLW('sigma')
TS = L.Thresholds(W)
fit = L.fit_by_label(FLAB)
su, info = W.up(fm, pat, fit, LTOP0)
print(f'engine built in {time.time() - T0:.0f} s', flush=True)

out = dict(case=[fm, pat], fit=FLAB, which='1L', Lstar=Lstar, rho_recorded=R0['rho_re'], rows=[])
for lam0 in LAMS:
    t1 = time.time()
    try:
        rec, _ = TS.evaluate(fm, pat, FLAB, Lstar, su, lN=lam0, full=True, need_u=False)
        rec.pop('_gw2', None)
        row = dict(lam0=lam0, rho_re=rec.get('rho_re'), MWR_re=rec.get('MWR_re'), mR_own=rec.get('mR_own'),
                   crossing_re=rec.get('crossing_re'), B_re=rec.get('B_re'), sec=round(time.time() - t1, 1))
    except Exception as e:  # recorded, not hidden
        row = dict(lam0=lam0, error=repr(e), sec=round(time.time() - t1, 1))
    out['rows'].append(row)
    rho = row.get('rho_re')
    lnr = f'{math.log(rho):+.5f}' if rho else 'n/a'
    print(f"  lambda_0 {lam0:>8g}: rho' {rho} (ln {lnr}); M_WR' {row.get('MWR_re')}; m_R(own) {row.get('mR_own')}; "
          f"error {row.get('error')} ({row['sec']} s)", flush=True)
r0 = out['rows'][0].get('rho_re')
c = (r0 / R0['rho_re'] - 1) if r0 else None
out['control_rel'] = c
print(f'control (lambda_0 = 1e4 vs recorded): rel {c}', '->', 'PASS' if (c is not None and abs(c) < 1e-8) else 'FAIL',
      flush=True)
(HERE / f'np2_start_sens_{i}.json').write_text(json.dumps(L.jclean(out), indent=1), encoding='utf-8', newline='\n')
print(f'done in {time.time() - T0:.0f} s', flush=True)
