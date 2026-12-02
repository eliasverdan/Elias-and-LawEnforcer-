"""Referee SO: the scan's 120 doublet rows (../so_higgs_{0,1,2}.json, read-only) read in the record's two-field form.

GL-HS's lambda(m_R) is 4 [Lam_h - K^2/(4B)] + thresholds (GLHS_REPORT l.164-165; GLH_PROTOCOL l.41-50); at these
extended-convention points the scan's lam_match instead carries the scalon at 12 lambda_D5(mu_m) + 8B (ref_so_repro.py).
For every row this script computes:
 - the record form lam_rec = 4 lam_local (T_t neglected: |4 T_t| <= 3e-4 at the reproduced points) and its formal M_h
   (glo_sm.Mh_from_lambda_match at mu_m, alpha_s 0.1180, M_t 172.57, as the scan);
 - the offset lam_match - lam_rec;
 - per combo: t0* (linear in rho' and in ln rho'), the slope of lam_rec and of lam_match over t0 = 0-0.8, the formal M_h
   at t0* in both forms, and for the lowest doublet the t0 at which the scan's formal M_h crosses 125.2 GeV;
 - the Fubini estimate S = 8 pi^2/(3 |lambda|) at mu_m (GL-JN dispositions l.66-68 and its 11 Nov correction: 511
   needed at m_R) for the rows whose formal M_h is in 122.2-128.2 GeV, in both forms.
EXPECTED OUTCOME (written after ref_so_repro.py's first point, before this script's first run): lam_rec <= -0.13 for
every fit's-doublet row (no electroweak vacuum); lam_rec rises with t0 at every combo; lam_match falls; the offset is
0.09-0.18.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
SO = HERE.parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'scope'))
import glo_sm as GS  # noqa: E402  (read-only)

WIN_MH = (122.2, 128.2)
WIN_L = (-0.0179, 0.0015)


def mh(mu, lam):
    r = GS.Mh_from_lambda_match(mu, lam)
    return r['Mh'] if r['status'] == 'ok' else None


def interp(x0, x1, y0, y1, x):
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def fm(x, n=1):
    return f'{x:.{n}f}' if isinstance(x, (int, float)) else ' none'


allrows = []
summary = []
for i in range(3):
    d = json.loads((SO / f'so_higgs_{i}.json').read_text(encoding='utf-8'))
    case = tuple(d['case'])
    by = {}
    for r in d['rows']:
        by.setdefault(r['fit_label'], []).append(r)
    for flab, rows in by.items():
        rows.sort(key=lambda r: r['t0'])
        ts = [r['t0'] for r in rows]
        for r in rows:
            for light in ('fit', 'lowest'):
                x = r['light_' + light]
                lr = 4 * x['lam_local']
                x['_lam_rec'] = lr
                x['_Mh_rec'] = mh(r['mu_m'], lr)
                x['_offset'] = x['lam_match'] - lr
                allrows.append((case, flab, r['t0'], light, x['lam_match'], lr, x['_offset'], x['SM'].get('Mh'), x['_Mh_rec'],
                                x['D5_global'], x['lam_local']))
        rh = [r['rho_re'] for r in rows]
        k = next(k for k in range(len(rows) - 1) if (rh[k] - 1) * (rh[k + 1] - 1) <= 0)
        ts_lin = interp(rh[k], rh[k + 1], ts[k], ts[k + 1], 1.0)
        ts_log = interp(math.log(rh[k]), math.log(rh[k + 1]), ts[k], ts[k + 1], 0.0)
        a, b = rows[k], rows[k + 1]
        line = dict(case=case, fit_label=flab, t0s_lin=ts_lin, t0s_log=ts_log)   # run 1 used key 'fit' (overwritten below)
        for light in ('fit', 'lowest'):
            xa, xb = a['light_' + light], b['light_' + light]
            lrec = interp(a['t0'], b['t0'], xa['_lam_rec'], xb['_lam_rec'], ts_lin)
            lmat = interp(a['t0'], b['t0'], xa['lam_match'], xb['lam_match'], ts_lin)
            line[light] = dict(
                lam_rec_t0s=lrec, Mh_rec_t0s=mh(a['mu_m'] + (b['mu_m'] - a['mu_m']) * (ts_lin - a['t0']) / (b['t0'] - a['t0']), lrec),
                lam_match_t0s=lmat,
                Mh_match_t0s_from_lam=mh(a['mu_m'] + (b['mu_m'] - a['mu_m']) * (ts_lin - a['t0']) / (b['t0'] - a['t0']), lmat),
                slope_rec=(rows[-1]['light_' + light]['_lam_rec'] - rows[0]['light_' + light]['_lam_rec']) / (ts[-1] - ts[0]),
                slope_match=(rows[-1]['light_' + light]['lam_match'] - rows[0]['light_' + light]['lam_match']) / (ts[-1] - ts[0]),
                rec_all=[round(r['light_' + light]['_lam_rec'], 4) for r in rows],
                match_all=[round(r['light_' + light]['lam_match'], 4) for r in rows],
                Mh_rec_all=[(round(r['light_' + light]['_Mh_rec'], 1) if r['light_' + light]['_Mh_rec'] else None) for r in rows])
            # where the scan's formal M_h crosses 125.2 (lowest doublet), by linear interpolation on the grid
            mhs = [r['light_' + light]['SM'].get('Mh') for r in rows]
            cross = None
            for j in range(len(rows) - 1):
                m0, m1 = mhs[j], mhs[j + 1]
                if isinstance(m0, float) and isinstance(m1, float) and (m0 - 125.2) * (m1 - 125.2) <= 0:
                    cross = interp(m0, m1, ts[j], ts[j + 1], 125.2); break
            line[light]['t0_formal_Mh_125'] = cross
            mhr = [r['light_' + light]['_Mh_rec'] for r in rows]
            crossr = None
            for j in range(len(rows) - 1):
                m0, m1 = mhr[j], mhr[j + 1]
                if isinstance(m0, float) and isinstance(m1, float) and (m0 - 125.2) * (m1 - 125.2) <= 0:
                    crossr = interp(m0, m1, ts[j], ts[j + 1], 125.2); break
            line[light]['t0_record_Mh_125'] = crossr
        summary.append(line)

print('PER COMBO: t0* (linear in rho\' / in ln rho\'); then for each doublet: record form 4 lam_local over t0 = 0..0.8,')
print('its slope per e-fold, the formal M_h in the record form at t0*, lam_match over t0, its slope, and the t0 where the')
print('formal M_h (scan) or the record-form M_h crosses 125.2 GeV')
for s in summary:
    print(f"\n{s['case']} {s['fit_label']}: t0* {s['t0s_lin']:.4f} (ln-interp {s['t0s_log']:.4f})")
    for light in ('fit', 'lowest'):
        x = s[light]
        mr = x['Mh_rec_all']
        sl = (mr[-1] - mr[0]) / 0.8 if (mr[0] is not None and mr[-1] is not None) else None
        print(f"  [{light:6s}] rec {x['rec_all']} slope {x['slope_rec']:+.4f}/e-fold; M_h rec {mr} (chord {fm(sl)} GeV/e-fold); "
              f"at t0*: lam_rec {x['lam_rec_t0s']:+.4f} M_h_rec {fm(x['Mh_rec_t0s'])}")
        print(f"           match {x['match_all']} slope {x['slope_match']:+.4f}/e-fold; at t0*: lam_match {x['lam_match_t0s']:+.4f} "
              f"(M_h from interpolated lam {fm(x['Mh_match_t0s_from_lam'])}); t0 at formal M_h 125.2: "
              f"{fm(x['t0_formal_Mh_125'], 3)}; record form: {fm(x['t0_record_Mh_125'], 3)}")

offs = [r[6] for r in allrows]
print(f"\noffset lam_match - 4 lam_local over all 120 rows: {min(offs):+.4f} .. {max(offs):+.4f}")
fit_rec = [r[5] for r in allrows if r[3] == 'fit']
print(f"record form, fit's doublet, all 60 rows: {min(fit_rec):+.4f} .. {max(fit_rec):+.4f}; with an EW vacuum: "
      f"{sum(1 for r in allrows if r[3] == 'fit' and r[8] is not None)}")
low_rec = [r for r in allrows if r[3] == 'lowest']
print(f"record form, lowest doublet: {sum(1 for r in low_rec if r[8] is not None)} of 60 rows with an EW vacuum")
print('\nrows whose record-form lambda is in the window [-0.0179, +0.0015] (case, fit, t0, doublet, lam_rec, M_h rec, '
      'D5 global, lam_local):')
for r in allrows:
    if WIN_L[0] <= r[5] <= WIN_L[1]:
        print('   ', r[0], r[1], r[2], r[3], round(r[5], 4), fm(r[8]), r[9], round(r[10], 4))
print('\nrows whose formal M_h (scan) is in 122.2-128.2 GeV, with the Fubini estimate S = 8 pi^2/(3|lam|) at mu_m '
      '(scan form; record form); 511 needed at m_R:')
for r in allrows:
    if isinstance(r[7], float) and WIN_MH[0] <= r[7] <= WIN_MH[1]:
        S1 = 8 * math.pi ** 2 / (3 * abs(r[4])) if r[4] < 0 else math.inf
        S2 = 8 * math.pi ** 2 / (3 * abs(r[5])) if r[5] < 0 else math.inf
        print(f'    {r[0]} {r[1]} t0 {r[2]} {r[3]}: lam_match {r[4]:+.4f} M_h {r[7]:.1f}, S {S1:.0f}; record form '
              f'{r[5]:+.4f} M_h {fm(r[8])}, S {S2:.0f}; D5 global {r[9]}')
print('\nrows with lam_local > 0 (case, fit, t0, doublet, lam_match, M_h scan, M_h record form, D5 global, lam_local):')
for r in allrows:
    if r[10] > 0:
        print('   ', r[0], r[1], r[2], r[3], round(r[4], 4), fm(r[7]), fm(r[8]), r[9], round(r[10], 4))
(HERE / 'ref_so_forms.json').write_text(json.dumps(dict(summary=summary), indent=1, default=str), encoding='utf-8',
                                        newline='\n')
