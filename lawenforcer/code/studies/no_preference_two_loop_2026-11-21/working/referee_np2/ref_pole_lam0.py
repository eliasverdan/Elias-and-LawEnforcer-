"""Referee NP2: the pole's definition modelled correctly for the direction the engine can run (read-only engine).

If the premise's "strong-coupling limit at the meeting point" is taken in a scheme or regulator X whose pole lies
t0 e-folds BELOW the MS-bar pole (lattice-type, Check LN s.3.4: t0 = 0.75 for pi/a, 1.90 for 1/a), then at Lambda*
the start is shape-blind with a FINITE MS-bar norm coupling lambda_0 = 1/(b1 t0) (leading order in 1/N, one-loop b1
of the engine). That is NP2's own finite-start construction, extended here to t0 = 0.5, 0.75, 1.5 and 1.9.
(The opposite direction, X's pole above the MS-bar one, e.g. momentum subtraction (t0 = -1) or a sharp cutoff
(t0 = -0.5), needs a start beyond the MS-bar pole and cannot be run with the engine as it is.)
Contrast: ref_pole_scheme.py moved the whole boundary (shape-blind start and pole together) relative to Lambda*.

EXPECTED (written before the first run): ln rho' rises monotonically and concavely with t0: about +0.17 at 0.5, +0.27
at 0.75, +0.5 at 1.5, +0.6 at 1.9 (from NP2's 0.114-0.122 at 0.31 and +0.38-0.40 at 1.0 in ref_pole_scheme).

Usage: py -3.11 ref_pole_lam0.py <i>   (i = 0, 1, 2 the R3 case). Writes ref_pole_lam0_<i>.json and its output file
in this folder only.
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
b1 = L.on_b(248)[0]
T0S = [0.0, 0.5, 0.75, 1.5, 1.9]

i = int(sys.argv[1])
fm, pat = R3[i]
o = Out(f'ref_pole_lam0_{i}')
recs = []
for fn in sorted(glob.glob(str(MPSC_DIR / 'mpsc_points_w*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        q = json.loads(line)
        if (q['which'] == '1L' and q['fit'] == FLAB and round(float(q['case'][0]), 10) == round(fm, 10)
                and q['case'][1] == pat):
            recs.append(q)
assert len(recs) == 1
R0 = recs[0]
Lstar = R0['Lstar']
o(f"case ({fm:g}, {pat}) {FLAB} 1L: Lambda* {Lstar:.6e}; recorded rho' {R0['rho_re']:.10f}")
T0 = time.time()
W = L.GLW('sigma')
TS = L.Thresholds(W)
su, info = W.up(fm, pat, L.fit_by_label(FLAB), LTOP0)
out = dict(case=[fm, pat], fit=FLAB, Lstar=Lstar, rows=[])
for t0 in T0S:
    lam0 = 1e4 if t0 == 0.0 else 1.0 / (b1 * t0)
    t1 = time.time()
    try:
        rec, _ = TS.evaluate(fm, pat, FLAB, Lstar, su, lN=lam0, full=True, need_u=False)
        rec.pop('_gw2', None)
        row = dict(t0=t0, lam0=lam0, a0_start=250 * lam0 / (16 * math.pi), rho_re=rec.get('rho_re'),
                   mR_own=rec.get('mR_own'), crossing_re=rec.get('crossing_re'), sec=round(time.time() - t1, 1))
    except Exception as e:
        row = dict(t0=t0, lam0=lam0, error=repr(e), sec=round(time.time() - t1, 1))
    out['rows'].append(row)
    o(f"  t0 {t0:4.2f} (lambda_0 {lam0:.4g}, a0 at start {row.get('a0_start', float('nan')):.3g}): rho' "
      f"{row.get('rho_re')}; crossing {row.get('crossing_re')}; error {row.get('error')} ({row['sec']} s)")
r0 = out['rows'][0]['rho_re']
o(f"control rel {r0 / R0['rho_re'] - 1}")
for row in out['rows'][1:]:
    if row.get('rho_re'):
        dl = math.log(row['rho_re'] / r0)
        o(f"  t0 {row['t0']:4.2f}: d ln rho' {dl:+.4f} (chord {dl / row['t0']:.3f}/e-fold); d alpha_s^SC ~ {-dl / 40:+.4f}")
(HERE / f'ref_pole_lam0_{i}.json').write_text(json.dumps(L.jclean(out), indent=1), encoding='utf-8', newline='\n')
o(f'done in {time.time() - T0:.0f} s')
o.save()
