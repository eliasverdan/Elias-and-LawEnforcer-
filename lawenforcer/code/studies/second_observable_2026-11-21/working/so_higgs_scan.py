"""Check SO (brief ../BRIEF_SO.txt, frozen 2026-11-21T14:36:54Z): the light doublet under the strict no-preference
start at Test MP-SC's one-loop fixed points, as a function of t0. A read-only engine run.

What it does
 - Takes one R3 case (argument i = 0, 1, 2) and the four fits, at the MP-SC 1L fixed point Lambda* (from
   ../../meeting_point_sc_2026-11-21/working/mpsc_points_w*.jsonl).
 - Re-evaluates the rematched GW point with the start coupling lambda_0 = 1/(b1 t0), for t0 = 0, 0.2, 0.4, 0.6 and
   0.8 e-fold. Lambda* is held fixed, as in NP2.
 - Evaluates the light colour-singlet doublet with GL-W's doublet_eval (the W-E machinery: GL-O-style tree matching at
   mu_m, scalon included), for the fit's doublet and for the lowest.
 - Records lambda_match at mu_m; the SM status and M_h (glo_sm.Mh_from_lambda_match, alpha_s 0.1180, M_t 172.57); the
   local quartic Lh - K^2/4B; and whether D5 is the global minimum of the two-field potential.
 - Window: lambda_SM(m_R) in [-0.0179, +0.0015], i.e. M_h 122.2-128.2 GeV.

EXPECTED OUTCOME (written before the first run):
 - t0 = 0 reproduces the rho' recorded by MP-SC (a same-code control);
 - lambda_match for the fit's doublet is -0.20 to -0.10 at t0 = 0 for all four fits (as GL-HS found on GL-W's
   windows), with status 'no-ew-vacuum';
 - over t0 = 0-0.8 it moves by less than 0.08, so no combination enters the window at any t0;
 - the lowest doublet is no better;
 - D5 is not the global two-field minimum wherever lambda_local < 0.

Usage (from this folder): py -3.11 so_higgs_scan.py <i>   ->  so_higgs_<i>.json
"""
import glob
import json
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
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
LTOP0 = 3e16
B1 = 3.2423
T0S = [0.0, 0.2, 0.4, 0.6, 0.8]
WIN = (-0.0179, 0.0015)


def short(d):
    if not isinstance(d, dict):
        return 'n/a'
    sm = d['SM']
    mh = sm.get('Mh')
    mh_s = f"{mh:.1f}" if isinstance(mh, (int, float)) else 'none'
    return (f"lam_match {d['lam_match']:+.4f} lam_local {d['lam_local']:+.4f} SM {sm.get('status')} M_h {mh_s} "
            f"D5glob {d['D5_global']}")


i = int(sys.argv[1])
fm, pat = R3[i]
recs = {}
for fn in sorted(glob.glob(str(MPSC_DIR / 'mpsc_points_w*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        q = json.loads(line)
        if q['which'] == '1L' and round(float(q['case'][0]), 10) == round(fm, 10) and q['case'][1] == pat:
            recs[q['fit']] = q
assert set(recs) == set(FITS), f'missing MP-SC records: {sorted(recs)}'

T0 = time.time()
W = L.GLW('sigma')
TS = L.Thresholds(W)
print(f'case ({fm:g}, {pat}); engine built in {time.time() - T0:.0f} s', flush=True)

out = dict(case=[fm, pat], which='1L', t0s=T0S, window=WIN, rows=[])
for flab in FITS:
    R0 = recs[flab]
    Lstar = R0['Lstar']
    su, info = W.up(fm, pat, L.fit_by_label(flab), LTOP0)
    for t0 in T0S:
        lam0 = 1e4 if t0 == 0 else 1.0 / (B1 * t0)
        t1 = time.time()
        row = dict(fit_label=flab, t0=t0, lam0=lam0, Lstar=Lstar)
        try:
            rec, _ = TS.evaluate(fm, pat, flab, Lstar, su, lN=lam0, full=True, need_u=False)
            gw2 = rec.pop('_gw2')
            row.update(rho_re=rec.get('rho_re'), mu_m=rec['mu_m'], B_re=rec.get('B_re'))
            if t0 == 0:
                row['control_rel'] = rec['rho_re'] / R0['rho_re'] - 1
            fit_m = L.fit_by_label(flab, yt=rec['yt_match'])
            for light in ('fit', 'lowest'):
                de = L.doublet_eval(W, gw2, None, light=light, fit=fit_m, mlist=[('mu_m', rec['mu_m'])])
                mm = de['match_mu_m']
                row['light_' + light] = dict(lam_match=mm['lam_match'], SM=mm['SM'], lam_local=de['lam_local'],
                                             K=de['K'], Lam_h=de['Lam_h'], B=de['B'],
                                             D5_global=de['two_field']['D5_global'],
                                             in_window=bool(WIN[0] <= mm['lam_match'] <= WIN[1]))
        except Exception as e:  # recorded, not hidden
            row['error'] = repr(e)
        row['sec'] = round(time.time() - t1, 1)
        out['rows'].append(row)
        print(f"  {flab:7s} t0 {t0:.1f} (lambda_0 {lam0:.4g}): rho' {row.get('rho_re')}; "
              f"fit: {short(row.get('light_fit'))}; lowest: {short(row.get('light_lowest'))}; "
              f"control {row.get('control_rel')}; error {row.get('error')} ({row['sec']} s)", flush=True)
(HERE / f'so_higgs_{i}.json').write_text(json.dumps(L.jclean(out), indent=1), encoding='utf-8', newline='\n')
print(f'done in {time.time() - T0:.0f} s', flush=True)
