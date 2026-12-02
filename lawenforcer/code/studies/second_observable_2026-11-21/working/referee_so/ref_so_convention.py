"""Referee SO: the GW convention at every scan row (read-only engine import; run with py -3.11 -B).

The NOTE says all rows are extended-convention points (GW point at mu_m). For one R3 case (argument 0, 1, 2) and the
four fits at t0 = 0, 0.2, 0.4, 0.6, 0.8 this re-runs Thresholds.evaluate exactly as so_higgs_scan.py did and records
the rematched point's convention (crossing_re), mu*/mu_m, lambda_D5 at the evaluation point, B and rho' (checked
against ../so_higgs_<i>.json). At crossing rows doublet_eval's two-field test uses the couplings at mu*, and its
lam_match at mu_m mixes D3, Lam_h at mu_m with the heavy matrix at mu*.
EXPECTED OUTCOME (written after ref_so_repro.py found one crossing row, (0.5681, S) F:0.7 at t0 = 0.8, before this
script's first run): crossing rows only at t0 = 0.8 in cases S and H (rho' above about 1.1); every other row extended.
Usage: py -3.11 -B ref_so_convention.py <i>  ->  ref_so_convention_<i>.json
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
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import glw_lib as L  # noqa: E402  (read-only)

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
B1 = 3.2423
i = int(sys.argv[1])
fm, pat = R3[i]
recs = {}
for fn in sorted(glob.glob(str(NOTES / 'meeting_point_sc_2026-11-21' / 'working' / 'mpsc_points_w*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        q = json.loads(line)
        if q['which'] == '1L' and abs(float(q['case'][0]) - fm) < 1e-12 and q['case'][1] == pat:
            recs[q['fit']] = q
scan = json.loads((HERE.parent / f'so_higgs_{i}.json').read_text(encoding='utf-8'))
W = L.GLW('sigma'); TS = L.Thresholds(W)
out = []
T0 = time.time()
for flab in FITS:
    su, info = W.up(fm, pat, L.fit_by_label(flab), 3e16)
    for t0 in [0.0, 0.2, 0.4, 0.6, 0.8]:
        lam0 = 1e4 if t0 == 0 else 1.0 / (B1 * t0)
        rec, _ = TS.evaluate(fm, pat, flab, recs[flab]['Lstar'], su, lN=lam0, full=True, need_u=False)
        gw2 = rec.pop('_gw2')
        srow = next(r for r in scan['rows'] if r['fit_label'] == flab and abs(r['t0'] - t0) < 1e-12)
        lamD5 = float(gw2['c'] @ W.vD5)
        o = dict(case=[fm, pat], fit=flab, t0=t0, crossing_re=bool(gw2['crossing']), mustar_over_mu_m=(gw2['mustar'] / rec['mu_m'])
                 if gw2.get('mustar') else None, lam_D5_eval=lamD5, twelve_lam_over_8B=12 * lamD5 / (8 * gw2['B']), B=gw2['B'],
                 rho_re=rec['rho_re'], rho_vs_scan=rec['rho_re'] / srow['rho_re'] - 1, v_over_mu_m=gw2['v'] / rec['mu_m'])
        out.append(o)
        print(f"({fm:g}, {pat}) {flab:7s} t0 {t0:.1f}: crossing {o['crossing_re']!s:5s} mu*/mu_m {o['mustar_over_mu_m']} "
              f"lambda_D5(eval) {lamD5:+.6f} 12 lam/8B {o['twelve_lam_over_8B']:.3f} B {gw2['B']:.6f} rho' {rec['rho_re']:.6f} "
              f"(vs scan {o['rho_vs_scan']:.1e}) v/mu_m {o['v_over_mu_m']:.3f}", flush=True)
(HERE / f'ref_so_convention_{i}.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
print(f'done in {time.time() - T0:.0f} s; crossing rows: {sum(o["crossing_re"] for o in out)} of {len(out)}', flush=True)
