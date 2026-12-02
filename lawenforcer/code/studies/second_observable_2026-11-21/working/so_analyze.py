"""Check SO: analysis of so_higgs_{0,1,2}.json. Written AFTER the scan's printed output had been read, so its expected
outcome is not a prediction.

For each of the 12 combos (R3 case x fit) it reads, from the t0 grid 0, 0.2, 0.4, 0.6, 0.8:
 - t0*, where rho' = 1, by linear interpolation between grid points;
 - the formal M_h (GL-O tree matching at mu_m) of the fit's doublet and of the lowest doublet at t0*, by linear
   interpolation; None if either neighbour has no electroweak vacuum;
 - the two-field test along the grid: the local quartic and whether D5 is the global minimum (the record's primary
   criterion, GL-W W-E);
 - the formal slope dM_h/dt0 over t0 = 0-0.4 (fit's doublet).
Then it counts:
 (i) points with a self-consistent light Higgs (lam_local > 0 and D5 global) whose formal M_h is in 122.2-128.2 GeV;
 (ii) formal M_h values in the window at any grid point, with their D5 status.

EXPECTED OUTCOME (not a prediction; the printed output was read first):
 - t0* = 0.42-0.75 at all 12 combos;
 - (i) is zero;
 - (ii) lists a few lowest-doublet points (F:0.5 at t0 = 0; F:0.7 at t0 = 0.6-0.8), all with D5 not global;
 - formal M_h at t0*: about 88-96 GeV (F:0.5 lowest), about 131-134 (F:0.7 lowest), about 160 (F:0.8 lowest), and
   below 100 or none for the fits' own doublets;
 - the fit's-doublet slope is about -50 GeV per e-fold.
"""
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WIN = (122.2, 128.2)


def interp(x0, x1, y0, y1, x):
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def mh(row, light):
    d = row.get('light_' + light)
    if not isinstance(d, dict):
        return None
    v = d['SM'].get('Mh')
    return v if (d['SM'].get('status') == 'ok' and isinstance(v, (int, float))) else None


n_selfcons_in = 0
formal_in = []
print('combo                 t0*     Mh_fit(t0*)  Mh_low(t0*)  slope_fit(0-0.4)  lam_local<0 & D5 not global (fit / low)  D5 global & lam_local>0 (low)')
for i in range(3):
    d = json.loads((HERE / f'so_higgs_{i}.json').read_text(encoding='utf-8'))
    case = tuple(d['case'])
    by_fit = {}
    for r in d['rows']:
        by_fit.setdefault(r['fit_label'], []).append(r)
    for flab, rows in by_fit.items():
        rows.sort(key=lambda r: r['t0'])
        ts = [r['t0'] for r in rows]; rh = [r['rho_re'] for r in rows]
        tstar = None
        for k in range(len(rows) - 1):
            if (rh[k] - 1) * (rh[k + 1] - 1) <= 0:
                tstar = interp(rh[k], rh[k + 1], ts[k], ts[k + 1], 1.0); kk = k; break
        mf = ml = None
        if tstar is not None:
            a, b = rows[kk], rows[kk + 1]
            fa, fb = mh(a, 'fit'), mh(b, 'fit')
            la, lb = mh(a, 'lowest'), mh(b, 'lowest')
            mf = interp(a['t0'], b['t0'], fa, fb, tstar) if (fa is not None and fb is not None) else None
            ml = interp(a['t0'], b['t0'], la, lb, tstar) if (la is not None and lb is not None) else None
        f0, f2 = mh(rows[0], 'fit'), mh(rows[2], 'fit')
        slope = (f2 - f0) / (rows[2]['t0'] - rows[0]['t0']) if (f0 is not None and f2 is not None) else None
        neg_fit = sum(1 for r in rows if r['light_fit']['lam_local'] < 0 and not r['light_fit']['D5_global'])
        neg_low = sum(1 for r in rows if r['light_lowest']['lam_local'] < 0 and not r['light_lowest']['D5_global'])
        stab_low = [r['t0'] for r in rows if r['light_lowest']['lam_local'] > 0 and r['light_lowest']['D5_global']]
        for r in rows:
            for light in ('fit', 'lowest'):
                m = mh(r, light)
                dd = r['light_' + light]
                if m is not None and WIN[0] <= m <= WIN[1]:
                    formal_in.append((case, flab, r['t0'], light, round(m, 1), dd['D5_global'], round(dd['lam_local'], 4)))
                    if dd['lam_local'] > 0 and dd['D5_global']:
                        n_selfcons_in += 1
        fmt = lambda x: f'{x:7.1f}' if isinstance(x, (int, float)) else '   none'
        print(f"{str(case):14s} {flab:7s} {tstar if tstar is None else round(tstar, 3)!s:6s}  {fmt(mf)}      {fmt(ml)}      "
              f"{fmt(slope)}            {neg_fit}/5 , {neg_low}/5                               t0 {stab_low}")
print(f'\n(i) self-consistent light Higgs (lam_local > 0, D5 global) with formal M_h in {WIN}: {n_selfcons_in}')
print('(ii) formal M_h in the window at grid points (case, fit, t0, doublet, M_h, D5 global, lam_local):')
for x in formal_in:
    print('    ', x)
