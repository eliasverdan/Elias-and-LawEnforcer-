"""Referee NP2: how much does the definition of "the pole" move rho'? (read-only engine run, GL-W's glw_lib)

At leading order in 1/N the MS-bar pole of the norm coupling sits at Lambda exp(c_reg/2 - 1) relative to a scale
Lambda at which the coupling is infinite in another scheme or regulator (Check LN s.3.4): c_reg = 0 (momentum
subtraction at p = mu) gives delta = -1; a sharp cutoff (c_reg = 1) -0.5; a hypercubic lattice +0.75 (pi/a) or +1.90
(1/a). GL-C's BR gives a factor 1.4-1.5 either way (delta = +-0.34 to +-0.41). If the premise puts "the pole" at the
gauge meeting point Lambda* in one of these definitions, the engine's MS-bar start sits at Lambda* e^delta.

What it does: at Test MP-SC's one-loop fixed points, fit F:0.5, the three R3 cases (as np2_start_sensitivity.py),
evaluates rho' = M_WR'/m_R(own) with the quartic start lambda_N = 1e4 at Lambda_b = Lambda* e^delta, everything else
as in MP-SC (gauge and Yukawa couplings from the same up-runs; Lambda* not re-solved: first order, as in NP2). Also
lambda_0 = 1/b1 = 0.3084 at Lambda* (one-loop pole 1 e-fold above), to compare with delta = +1.

EXPECTED (written before the first run): control delta = 0 reproduces the recorded rho' exactly; ln rho' increases
monotonically with delta; |d ln rho'| = 0.3-0.6 per e-fold for delta < 0 and 0.3-0.45 for delta > 0; so delta = -1
moves alpha_s^SC by about +0.008 to +0.015 and delta = +0.75 by about -0.006 to -0.009 (slope 40), i.e. several times
the projected band; the finite-start lambda_0 = 0.3084 agrees with delta = +1 to within 0.03 in ln rho'.

Usage: py -3.11 ref_pole_scheme.py <i>   (i = 0, 1, 2 the R3 case). Writes ref_pole_scheme_<i>.json and
ref_pole_scheme_<i>_run1_output.txt in this folder only.
"""
import glob
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ref_common import Out  # noqa: E402

NOTES = HERE.parents[2]
GLW_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
MPSC_DIR = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
sys.path.insert(0, str(GLW_DIR))
import glw_lib as L  # noqa: E402

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FLAB = 'F:0.5'
LTOP0 = 3e16
DELTAS = [0.0, -1.0, -0.5, -0.35, 0.35, 0.75, 1.0, 1.9]
b1 = L.on_b(248)[0]

i = int(sys.argv[1])
fm, pat = R3[i]
o = Out(f'ref_pole_scheme_{i}')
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
o(f"case ({fm:g}, {pat}) {FLAB} 1L: Lambda* {Lstar:.6e}; recorded rho' {R0['rho_re']:.10f}; b1 {b1:.6f}")

T0 = time.time()
W = L.GLW('sigma')
TS = L.Thresholds(W)
fit = L.fit_by_label(FLAB)
su, info = W.up(fm, pat, fit, LTOP0)
o(f'engine built in {time.time() - T0:.0f} s; up-run t_ok = {info["t_ok"]:.4f} (ln GeV), Lambda_max = '
  f'{math.exp(info["t_ok"]):.3e}')

out = dict(case=[fm, pat], fit=FLAB, which='1L', Lstar=Lstar, rho_recorded=R0['rho_re'], rows=[])
jobs = [('delta', d, Lstar * math.exp(d), 1e4) for d in DELTAS] + [('lam0', 1.0, Lstar, 1.0 / b1)]
for kind, d, Lb, lam0 in jobs:
    t1 = time.time()
    try:
        rec, _ = TS.evaluate(fm, pat, FLAB, Lb, su, lN=lam0, full=True, need_u=False)
        rec.pop('_gw2', None)
        row = dict(kind=kind, delta=d, Lb=Lb, lam0=lam0, rho_re=rec.get('rho_re'), MWR_re=rec.get('MWR_re'),
                   mR_own=rec.get('mR_own'), crossing_re=rec.get('crossing_re'), B_re=rec.get('B_re'),
                   admissible_re=rec.get('admissible_re'), admissible_first=W.admissible(info, Lb),
                   sec=round(time.time() - t1, 1))
    except Exception as e:  # recorded, not hidden
        row = dict(kind=kind, delta=d, Lb=Lb, lam0=lam0, error=repr(e), sec=round(time.time() - t1, 1))
    out['rows'].append(row)
    rho = row.get('rho_re')
    lnr = math.log(rho) if rho else None
    o(f"  {kind} {d:+.2f} (Lambda_b {Lb:.4e}, lambda_0 {lam0:g}): rho' {rho} ln {lnr}; m_R(own) {row.get('mR_own')}; "
      f"crossing {row.get('crossing_re')}; admissible {row.get('admissible_first')}/{row.get('admissible_re')}; "
      f"error {row.get('error')} ({row['sec']} s)")
r0 = out['rows'][0].get('rho_re')
out['control_rel'] = (r0 / R0['rho_re'] - 1) if r0 else None
o(f"control (delta = 0 vs recorded): rel {out['control_rel']}")
ln0 = math.log(r0)
for row in out['rows'][1:]:
    if row.get('rho_re'):
        dl = math.log(row['rho_re']) - ln0
        per = dl / row['delta'] if row['kind'] == 'delta' else dl / 1.0
        o(f"  {row['kind']} {row['delta']:+.2f}: d ln rho' = {dl:+.4f} ({per:+.3f} per e-fold); "
          f"d alpha_s^SC ~ {-dl / 40:+.4f} (slope 40)")
(HERE / f'ref_pole_scheme_{i}.json').write_text(json.dumps(L.jclean(out), indent=1), encoding='utf-8', newline='\n')
o(f'done in {time.time() - T0:.0f} s')
o.save()
