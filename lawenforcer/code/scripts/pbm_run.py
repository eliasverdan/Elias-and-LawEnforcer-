"""pbm_run.py -- the (k_tr, n) map of the frozen protocol RESULTS_2026-09-27_planck_boundary_map.md.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):
  python pbm_run.py controls            # K2-K5                          -> results/pbm_controls.json
  python pbm_run.py curve LRT           # C1 (primary)                   -> results/pbm_curve_LRT.json
  python pbm_run.py curve composite     # C5 (recorded secondary)        -> results/pbm_curve_composite.json
  python pbm_run.py plane I0 I1         # C2 rows LOGK[I0:I1] (needs C1) -> results/pbm_plane_I0_I1.json
  python pbm_run.py crossing            # C3 and C4 (needs C1)           -> results/pbm_crossing.json
  python pbm_run.py collect             # windows, regions, tolerances, located scales, label -> results/pbm_collect.json
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pbm_common as P
P.startup(__file__)
import math, json, time
import numpy as np

say = P.say
T0 = time.time()
LMPLR = math.log10(P.MPLR)


def job_controls():
    out = {}
    say('\n================ K2: Test M central fit at k_tr = Mbar_Pl (start n0 = 1.50 from content_guess) ========')
    g0 = P.guess_state('LRT')
    r2, s2 = P.fit_nstar('LRT', P.MPLR, g0, g0, 1.50)
    say('  ' + P.fmt(r2))
    ok2 = ('error' not in r2 and abs(r2['n'] - P.TM['n']) < 1e-5 and abs(r2['Mt'] - P.TM['Mt']) < 1e-3)
    say('  K2 %s: n* %.7f vs %.7f (tol 1e-5), M_t %.6f vs %.6f (tol 1e-3)'
        % ('PASS' if ok2 else 'FAIL', r2.get('n', float('nan')), P.TM['n'], r2.get('Mt', float('nan')), P.TM['Mt']))
    out['K2'] = dict(rec=r2, ok=ok2)
    if s2 is None:
        s2 = g0
        r2 = dict(r2, n=P.TM['n'])
    say('\n================ K3: W1a (Mbar_Pl/10) and W1b (10 Mbar_Pl) ================')
    ok3 = True
    for lab, k in (('W1a', P.MPLR / 10), ('W1b', P.MPLR * 10)):
        r, _ = P.fit_nstar('LRT', k, s2, g0, r2['n'])
        say('  ' + P.fmt(r))
        tn, tm = P.TM[lab]
        ok = 'error' not in r and abs(r['n'] - tn) < 1e-3 and abs(r['Mt'] - tm) < 1e-2
        say('  K3 %s %s: n* %.5f vs %.4f (tol 1e-3), M_t %.4f vs %.3f (tol 1e-2)'
            % (lab, 'PASS' if ok else 'FAIL', r.get('n', float('nan')), tn, r.get('Mt', float('nan')), tm))
        out['K3_' + lab] = dict(rec=r, ok=ok)
        ok3 = ok3 and ok
    say('\n================ K4: T4.C at k_tr = M_Pl ================')
    r4, _ = P.fit_nstar('LRT', P.MPL, s2, g0, r2['n'])
    say('  ' + P.fmt(r4))
    tn, tm = P.TM['T4C']
    ok4 = 'error' not in r4 and abs(r4['n'] - tn) < 1e-3 and abs(r4['Mt'] - tm) < 1e-2
    say('  K4 %s: n* %.6f vs %.6f (tol 1e-3), M_t %.4f vs %.4f (tol 1e-2)'
        % ('PASS' if ok4 else 'FAIL', r4.get('n', float('nan')), tn, r4.get('Mt', float('nan')), tm))
    out['K4'] = dict(rec=r4, ok=ok4)
    say('\n================ K5: Test M S1 scan at Mbar_Pl ================')
    ok5 = True
    rows = []
    st = s2
    for n, mh in sorted(P.TM['S1'].items()):
        r, s = P.solve_fixed('LRT', P.MPLR, n, st, g0)
        if s is not None:
            st = s
        ok = 'error' not in r and abs(r['Mh'] - mh) < 1e-2
        say('  n = %.2f  M_h = %s vs %.3f  M_t = %s  %s'
            % (n, ('%.4f' % r['Mh']) if 'Mh' in r else r.get('error'), mh,
               ('%.4f' % r['Mt']) if 'Mt' in r else '-', 'PASS' if ok else 'FAIL'))
        rows.append(dict(n=n, rec=r, ok=ok))
        ok5 = ok5 and ok
    out['K5'] = dict(rows=rows, ok=ok5)
    out['all_ok'] = bool(ok2 and ok3 and ok4 and ok5)
    say('\nCONTROLS: K2 %s, K3 %s, K4 %s, K5 %s -> all %s'
        % tuple('PASS' if v else 'FAIL' for v in (ok2, ok3, ok4, ok5, out['all_ok'])))
    out['seconds'] = round(time.time() - T0, 1)
    P.save_json('pbm_controls.json', out)


def job_curve(content):
    say('\n================ C1/C5: fitted curve, content %s ================' % content)
    g0 = P.guess_state(content)
    anchor, sa = P.fit_nstar(content, P.MPLR, g0, g0, 1.50)
    say('  anchor (Mbar_Pl): ' + P.fmt(anchor))
    if sa is None:
        say('  anchor failed; starting every point from content_guess')
        sa = g0
        n_a = 1.50
    else:
        n_a = anchor['n']
    pts = {}
    for direction, ks in (('down', sorted([l for l in P.LOGK if l < LMPLR], reverse=True)),
                          ('up', sorted([l for l in P.LOGK if l > LMPLR]))):
        st, n0 = sa, n_a
        for lk in ks:
            r, s = P.fit_nstar(content, 10.0 ** lk, st, g0, n0)
            r['logk'] = lk
            say('  ' + P.fmt(r))
            if s is not None:
                r['snap'] = s
                st, n0 = s, r['n']
            pts['%.2f' % lk] = r
    anchor['snap'] = sa
    out = dict(content=content, anchor=anchor, points=pts, seconds=round(time.time() - T0, 1))
    P.save_json('pbm_curve_%s.json' % content, out)
    nfail = sum(1 for r in pts.values() if 'error' in r)
    say('curve %s: %d points, %d unsolved, %d inconsistent; %.0f s'
        % (content, len(pts), nfail, sum(1 for r in pts.values() if 'error' not in r and not r['consistent']),
           time.time() - T0))


def nearest_snap(curve, lk):
    """C1's solution at that k if it is consistent; otherwise the nearest consistent C1 solution (rows below the
    fold then start on the fitted branch, not on an inconsistent root such as the n = 3.2 one at 10^15.25)."""
    pts = curve['points']
    best = None
    for key, r in pts.items():
        if 'snap' in r and r.get('consistent'):
            d = abs(float(key) - lk)
            if best is None or d < best[0]:
                best = (d, r)
    return best[1] if best else curve['anchor']


def job_plane(i0, i1):
    cur = P.load_json('pbm_curve_LRT.json')
    g0 = P.guess_state('LRT')
    rows = {}
    for lk in P.LOGK[i0:i1]:
        say('\n---- C2 row log10 k = %.2f ----' % lk)
        c1 = nearest_snap(cur, lk)
        nst = c1.get('n', 1.5)
        row = {}
        up = [n for n in P.NGRID if n >= nst]
        dn = sorted([n for n in P.NGRID if n < nst], reverse=True)
        for seq in (up, dn):
            st = c1['snap']
            for n in seq:
                r, s = P.solve_fixed('LRT', 10.0 ** lk, n, st, g0)
                if s is not None:
                    st = s
                    say('  n = %.2f  M_h = %.4f  M_t = %.4f  consistent %s' % (n, r['Mh'], r['Mt'], r['consistent']))
                else:
                    say('  n = %.2f  no solution (%s)' % (n, r['error']))
                row['%.2f' % n] = r
        rows['%.2f' % lk] = row
    P.save_json('pbm_plane_%d_%d.json' % (i0, i1), dict(rows=rows, seconds=round(time.time() - T0, 1)))
    say('plane rows %d:%d done in %.0f s' % (i0, i1, time.time() - T0))


def consistent_curve(cur):
    pts = [r for r in cur['points'].values() if 'error' not in r and r['consistent']]
    if 'error' not in cur['anchor'] and cur['anchor']['consistent']:
        pts.append(dict(cur['anchor'], logk=LMPLR))
    return sorted(pts, key=lambda r: r['logk'])


def job_crossing():
    cur = P.load_json('pbm_curve_LRT.json')
    g0 = P.guess_state('LRT')
    grid = [r for r in cur['points'].values() if 'error' not in r and r['consistent']]
    grid = sorted(grid, key=lambda r: r['logk'])
    brackets = [(a, b) for a, b in zip(grid[:-1], grid[1:]) if (a['Mt'] - P.MT_EXP) * (b['Mt'] - P.MT_EXP) <= 0]
    out = dict(brackets=[(a['logk'], b['logk']) for a, b in brackets], crossings=[])
    if not brackets:
        say('C3: no consistent bracket of M_t = 172.57 on C1 -> C3 and C4 not run')
        P.save_json('pbm_crossing.json', out)
        return
    for (a, b) in brackets:
        say('\n================ C3: crossing in [%.2f, %.2f] ================' % (a['logk'], b['logk']))
        lk0 = a['logk'] + (P.MT_EXP - a['Mt']) * (b['logk'] - a['logk']) / (b['Mt'] - a['Mt'])
        near = a if abs(a['logk'] - lk0) <= abs(b['logk'] - lk0) else b
        # secant on log10 k: first two points are the interpolated lk0 and the nearer grid point
        xa, fa, sa_, ra = near['logk'], near['Mt'] - P.MT_EXP, near['snap'], near
        r0, s0 = P.fit_nstar('LRT', 10.0 ** lk0, near['snap'], g0, near['n'])
        say('  ' + P.fmt(r0))
        if 'error' in r0:
            say('  C3: the fit at the interpolated crossing failed; this crossing is recorded and skipped')
            out['crossings'].append(dict(bracket=(a['logk'], b['logk']), lk0=lk0, error=r0['error'], J=None, C4={}))
            continue
        xb, fb, sb_, rb = lk0, r0['Mt'] - P.MT_EXP, s0, r0
        steps = [dict(logk=lk0, n=r0['n'], Mt=r0['Mt'])]
        it = 0
        while abs(fb) >= 0.005 and it < 8:
            xc = xb - fb * (xb - xa) / (fb - fa)
            rc, sc = P.fit_nstar('LRT', 10.0 ** xc, sb_, g0, rb['n'])
            say('  ' + P.fmt(rc))
            if 'error' in rc:
                say('  C3: secant step failed; the last solved point is used')
                break
            steps.append(dict(logk=xc, n=rc['n'], Mt=rc['Mt']))
            xa, fa, sa_, ra = xb, fb, sb_, rb
            xb, fb, sb_, rb = xc, rc['Mt'] - P.MT_EXP, sc, rc
            it += 1
        conv = abs(fb) < 0.005
        lkc, nc = xb, rb['n']
        say('  crossing: log10 k_c = %.5f (k_c = %.4e GeV), n_c = %.6f, M_t = %.4f, converged %s, consistent %s'
            % (lkc, 10 ** lkc, nc, rb['Mt'], conv, rb['consistent']))
        # Jacobian by central differences
        Jd = {}
        for lab, dk, dn in (('k+', 0.05, 0), ('k-', -0.05, 0), ('n+', 0, 0.01), ('n-', 0, -0.01)):
            r, _ = P.solve_fixed('LRT', 10.0 ** (lkc + dk), nc + dn, sb_, g0)
            Jd[lab] = r
            say('  J point %s: %s' % (lab, ('M_h %.5f M_t %.5f consistent %s' % (r['Mh'], r['Mt'], r['consistent']))
                                        if 'error' not in r else r['error']))
        Jm = None
        if all('error' not in Jd[x] for x in Jd):
            Jm = [[(Jd['k+']['Mh'] - Jd['k-']['Mh']) / 0.1, (Jd['n+']['Mh'] - Jd['n-']['Mh']) / 0.02],
                  [(Jd['k+']['Mt'] - Jd['k-']['Mt']) / 0.1, (Jd['n+']['Mt'] - Jd['n-']['Mt']) / 0.02]]
            say('  J = d(M_h, M_t)/d(log10 k, n) = [[%+.4f, %+.4f], [%+.4f, %+.4f]]' % (Jm[0][0], Jm[0][1], Jm[1][0],
                                                                                       Jm[1][1]))
        # C4: the engine's own spread at the crossing
        say('\n================ C4: Test M variants at k_c ================')
        c4 = {}
        for lab, content, extra in P.C4_VARS:
            if content == 'LRT':
                start, fbk = sb_, g0
            else:
                start = P.guess_state(content)
                fbk = start
            rfix, sfix = P.solve_fixed(content, 10.0 ** lkc, nc, start, fbk, extra=extra)
            st2 = sfix if sfix is not None else start
            rfit, _ = P.fit_nstar(content, 10.0 ** lkc, st2, fbk, nc, extra=extra)
            e = dict(fixed=rfix, refit=rfit)
            if 'error' not in rfix:
                e['dMh_fix'], e['dMt_fix'] = rfix['Mh'] - P.MH_T, rfix['Mt'] - rb['Mt']
            if 'error' not in rfit:
                e['dMt_refit'] = rfit['Mt'] - rb['Mt']
            c4[lab] = e
            say('  %-4s fixed: %s | refit: %s' % (
                lab, ('dM_h %+.4f dM_t %+.4f cons %s' % (e['dMh_fix'], e['dMt_fix'], rfix['consistent']))
                if 'error' not in rfix else rfix['error'],
                ('n* %.5f M_t %.4f dM_t %+.4f cons %s' % (rfit['n'], rfit['Mt'], e['dMt_refit'], rfit['consistent']))
                if 'error' not in rfit else rfit['error']))
        out['crossings'].append(dict(bracket=(a['logk'], b['logk']), lk0=lk0, steps=steps, converged=conv, logk_c=lkc,
                                     n_c=nc, rec=rb, J_points=Jd, J=Jm, C4=c4))
    out['seconds'] = round(time.time() - T0, 1)
    P.save_json('pbm_crossing.json', out)


def jacobian_at(content, lkc, nc, snap, g0, log=say):
    Jd = {}
    for lab, dk, dn in (('k+', 0.05, 0), ('k-', -0.05, 0), ('n+', 0, 0.01), ('n-', 0, -0.01)):
        r, _ = P.solve_fixed(content, 10.0 ** (lkc + dk), nc + dn, snap, g0)
        Jd[lab] = r
        log('  J point %s: %s' % (lab, ('M_h %.5f M_t %.5f consistent %s' % (r['Mh'], r['Mt'], r['consistent']))
                                  if 'error' not in r else r['error']))
    if not all('error' not in Jd[x] for x in Jd):
        return Jd, None
    Jm = [[(Jd['k+']['Mh'] - Jd['k-']['Mh']) / 0.1, (Jd['n+']['Mh'] - Jd['n-']['Mh']) / 0.02],
          [(Jd['k+']['Mt'] - Jd['k-']['Mt']) / 0.1, (Jd['n+']['Mt'] - Jd['n-']['Mt']) / 0.02]]
    log('  J = d(M_h, M_t)/d(log10 k, n) = [[%+.4f, %+.4f], [%+.4f, %+.4f]]' % (Jm[0][0], Jm[0][1], Jm[1][0], Jm[1][1]))
    return Jd, Jm


def max_Mh(content, k, lo, hi, start, fb, log=say, iters=18):
    """Golden-section maximum of M_h(n) at fixed k on [lo, hi] (continuation from start). Returns (n, rec)."""
    gr = (math.sqrt(5) - 1) / 2
    st = start
    cache = {}

    def f(n):
        nonlocal st
        if n not in cache:
            r, s = P.solve_fixed(content, k, n, st, fb)
            if s is not None:
                st = s
            cache[n] = r
        r = cache[n]
        return (r['Mh'] if 'error' not in r and r['consistent'] else -1e9), r
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, _ = f(c); fd, _ = f(d)
    for _ in range(iters):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a); fc, _ = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a); fd, _ = f(d)
    nbest = c if fc > fd else d
    return nbest, f(nbest)[1]


def job_edge():
    """RECORDED EXTRA (outside section 1): the lower end of the fitted curve. For LRT, bisection on log10 k in
    (16.00, 16.25) for the fold where the largest consistent M_h(n) equals 125.20 GeV; for the composite content, the
    largest consistent M_h at 15.50 (the grid scan's maximum was 125.108 GeV, i.e. just below the target)."""
    out = {}
    cur = P.load_json('pbm_curve_LRT.json')
    g0 = P.guess_state('LRT')
    p1625 = cur['points']['16.25']
    lo, hi = 16.0, 16.25
    steps = []
    for it in range(5):
        mid = 0.5 * (lo + hi)
        n_m, r_m = max_Mh('LRT', 10.0 ** mid, 0.9, 1.35, p1625['snap'], g0)
        mh = r_m.get('Mh', float('nan'))
        steps.append(dict(logk=mid, n_max=n_m, Mh_max=mh, Mt_at_max=r_m.get('Mt'), consistent=r_m.get('consistent')))
        say('  LRT fold bisection: log10 k = %.4f: max consistent M_h = %.4f at n = %.4f (M_t there %.4f)'
            % (mid, mh, n_m, r_m.get('Mt', float('nan'))))
        if mh >= P.MH_T:
            hi = mid
        else:
            lo = mid
    out['LRT_fold'] = dict(bracket=(lo, hi), steps=steps)
    say('  LRT fold (end of the fitted curve) in log10 k (%.4f, %.4f)' % (lo, hi))
    # the fit just above the fold, for M_t at the end of the curve
    r, _ = P.fit_nstar('LRT', 10.0 ** hi, p1625['snap'], g0, p1625['n'])
    say('  fit at log10 k = %.4f: %s' % (hi, P.fmt(r)))
    out['LRT_fold']['fit_above'] = r
    try:
        cc = P.load_json('pbm_curve_composite.json')
        gc = P.guess_state('composite')
        p1575 = cc['points']['15.75']
        n_m, r_m = max_Mh('composite', 10.0 ** 15.5, 0.8, 1.2, p1575['snap'], gc)
        say('  composite at log10 k = 15.50: max consistent M_h = %.4f at n = %.4f'
            % (r_m.get('Mh', float('nan')), n_m))
        out['composite_1550'] = dict(n_max=n_m, rec=r_m)
    except (FileNotFoundError, KeyError) as ex:
        say('  composite edge check skipped (%s)' % ex)
    out['seconds'] = round(time.time() - T0, 1)
    P.save_json('pbm_edge.json', out)


def job_edgefit():
    """RECORDED EXTRA (outside section 1): the fitted (upper-branch) curve between the fold and 16.25, descending from
    the 16.25 solution in steps of 0.025, to locate where M_t crosses 172.57 + 0.58 (the lower edge of W_exp at finer
    resolution than the grid)."""
    cur = P.load_json('pbm_curve_LRT.json')
    g0 = P.guess_state('LRT')
    p = cur['points']['16.25']
    st, n0 = p['snap'], p['n']
    rows = []
    for lk in (16.225, 16.2, 16.175, 16.15, 16.125, 16.1, 16.075, 16.05):
        r, s = P.fit_nstar('LRT', 10.0 ** lk, st, g0, n0)
        r['logk'] = lk
        say('  ' + P.fmt(r))
        rows.append({k: v for k, v in r.items() if k != 'fit'} | dict(method=r.get('fit', {}).get('method')))
        if s is None:
            break
        st, n0 = s, r['n']
    P.save_json('pbm_edgefit.json', dict(rows=rows, seconds=round(time.time() - T0, 1)))


def job_extra():
    """RECORDED EXTRA (outside the protocol's section 1; changes no label). C3 has no LRT crossing (M_t stays above
    172.57 on the consistent curve), so the Jacobian and the engine's spread C4 are taken at the point of closest
    approach, the consistent C1 grid point of least M_t; and C3's procedure is applied to the composite curve (C5)."""
    out = {}
    g0 = P.guess_state('LRT')
    cur = P.load_json('pbm_curve_LRT.json')
    pts = [r for r in cur['points'].values() if 'error' not in r and r['consistent']]
    pm = min(pts, key=lambda r: r['Mt'])
    say('\n================ EXTRA (recorded): LRT closest approach log10 k = %.2f, n* = %.6f, M_t = %.4f ========'
        % (pm['logk'], pm['n'], pm['Mt']))
    Jd, Jm = jacobian_at('LRT', pm['logk'], pm['n'], pm['snap'], g0)
    c4 = {}
    for lab, content, extra in P.C4_VARS:
        if content == 'LRT':
            start, fbk = pm['snap'], g0
        else:
            start = P.guess_state(content)
            fbk = start
        rfix, sfix = P.solve_fixed(content, 10.0 ** pm['logk'], pm['n'], start, fbk, extra=extra)
        st2 = sfix if sfix is not None else start
        rfit, _ = P.fit_nstar(content, 10.0 ** pm['logk'], st2, fbk, pm['n'], extra=extra)
        e = dict(fixed=rfix, refit=rfit)
        if 'error' not in rfix:
            e['dMh_fix'], e['dMt_fix'] = rfix['Mh'] - P.MH_T, rfix['Mt'] - pm['Mt']
        if 'error' not in rfit:
            e['dMt_refit'] = rfit['Mt'] - pm['Mt']
        c4[lab] = e
        say('  %-4s fixed: %s | refit: %s' % (
            lab, ('dM_h %+.4f dM_t %+.4f cons %s' % (e['dMh_fix'], e['dMt_fix'], rfix['consistent']))
            if 'error' not in rfix else rfix['error'],
            ('n* %.5f M_t %.4f dM_t %+.4f cons %s' % (rfit['n'], rfit['Mt'], e['dMt_refit'], rfit['consistent']))
            if 'error' not in rfit else rfit['error']))
    out['LRT_closest'] = dict(logk=pm['logk'], n=pm['n'], Mt=pm['Mt'], J_points=Jd, J=Jm, C4=c4)
    # composite: C3's procedure
    try:
        cc = P.load_json('pbm_curve_composite.json')
        gc = P.guess_state('composite')
        grid = sorted([r for r in cc['points'].values() if 'error' not in r and r['consistent']],
                      key=lambda r: r['logk'])
        br = [(a, b) for a, b in zip(grid[:-1], grid[1:]) if (a['Mt'] - P.MT_EXP) * (b['Mt'] - P.MT_EXP) <= 0]
        out['composite'] = []
        for (a, b) in br:
            say('\n================ EXTRA (recorded): composite crossing in [%.2f, %.2f] ================'
                % (a['logk'], b['logk']))
            lk0 = a['logk'] + (P.MT_EXP - a['Mt']) * (b['logk'] - a['logk']) / (b['Mt'] - a['Mt'])
            near = a if abs(a['logk'] - lk0) <= abs(b['logk'] - lk0) else b
            xa, fa, sa_, ra = near['logk'], near['Mt'] - P.MT_EXP, near['snap'], near
            r0, s0 = P.fit_nstar('composite', 10.0 ** lk0, near['snap'], gc, near['n'])
            say('  ' + P.fmt(r0))
            if 'error' in r0:
                continue
            xb, fb, sb_, rb = lk0, r0['Mt'] - P.MT_EXP, s0, r0
            it = 0
            while abs(fb) >= 0.005 and it < 8:
                xc = xb - fb * (xb - xa) / (fb - fa)
                rc, sc = P.fit_nstar('composite', 10.0 ** xc, sb_, gc, rb['n'])
                say('  ' + P.fmt(rc))
                if 'error' in rc:
                    break
                xa, fa, sa_, ra = xb, fb, sb_, rb
                xb, fb, sb_, rb = xc, rc['Mt'] - P.MT_EXP, sc, rc
                it += 1
            say('  composite crossing: log10 k_c = %.5f (k_c = %.4e GeV), n_c = %.6f, M_t = %.4f'
                % (xb, 10 ** xb, rb['n'], rb['Mt']))
            Jd2, Jm2 = jacobian_at('composite', xb, rb['n'], sb_, gc)
            out['composite'].append(dict(logk_c=xb, n_c=rb['n'], Mt=rb['Mt'], J_points=Jd2, J=Jm2))
    except FileNotFoundError:
        say('composite curve not found')
    out['seconds'] = round(time.time() - T0, 1)
    P.save_json('pbm_extra.json', out)


# ----------------------------------------------------------------------------------------------------------------
# collect
# ----------------------------------------------------------------------------------------------------------------
def windows(pts, bound):
    """Intervals of consecutive consistent points (list sorted by logk; None entries mark breaks) where
    |M_t - 172.57| <= bound, with linearly interpolated edges and the reason for each edge."""
    ivs = []
    cur = None
    prev = None
    for p in pts:
        if p is None or not p.get('ok'):
            if cur is not None:
                cur['hi'], cur['hi_reason'] = prev['logk'], ('unsolved/inconsistent point above' if p is not None
                                                              else 'break')
                ivs.append(cur); cur = None
            prev = None
            continue
        inside = abs(p['Mt'] - P.MT_EXP) <= bound
        if inside and cur is None:
            if prev is None:
                reason = 'domain boundary' if p is pts_first(pts) else 'unsolved/inconsistent point below'
                cur = dict(lo=p['logk'], lo_reason=reason)
            else:
                cur = dict(lo=edge(prev, p, bound), lo_reason='M_t condition')
        elif not inside and cur is not None:
            cur['hi'], cur['hi_reason'] = edge(prev, p, bound), 'M_t condition'
            ivs.append(cur); cur = None
        prev = p
    if cur is not None:
        cur['hi'], cur['hi_reason'] = prev['logk'], 'domain boundary'
        ivs.append(cur)
    for iv in ivs:
        iv['width_decades'] = iv['hi'] - iv['lo']
        iv['width_efolds'] = iv['width_decades'] * math.log(10)
    return ivs


def pts_first(pts):
    for p in pts:
        if p is not None:
            return p
    return None


def edge(p, q, bound):
    """log10 k where |M_t - 172.57| = bound between p and q (linear in log10 k)."""
    for tgt in (P.MT_EXP + bound, P.MT_EXP - bound):
        if (p['Mt'] - tgt) * (q['Mt'] - tgt) <= 0 and p['Mt'] != q['Mt']:
            return p['logk'] + (tgt - p['Mt']) * (q['logk'] - p['logk']) / (q['Mt'] - p['Mt'])
    return 0.5 * (p['logk'] + q['logk'])


def interp(pts, lk, key):
    xs = [p['logk'] for p in pts]; ys = [p[key] for p in pts]
    return float(np.interp(lk, xs, ys))


def job_collect():
    ctrl = P.load_json('pbm_controls.json')
    cur = P.load_json('pbm_curve_LRT.json')
    res = dict(controls_ok=ctrl['all_ok'])
    say('controls: all pass = %s' % ctrl['all_ok'])
    # C1 table on the grid (the anchor at Mbar_Pl is inserted in order; it is not a grid point)
    grid = []
    say('\nC1 (LRT), fitted curve:')
    for lk in P.LOGK:
        r = cur['points']['%.2f' % lk]
        say('  ' + P.fmt(r))
        grid.append(dict(logk=lk, ok=('error' not in r and r['consistent']), Mt=r.get('Mt'), n=r.get('n'),
                         Lambda=r.get('Lambda'), solved='error' not in r))
    an = cur['anchor']
    full = sorted(grid + [dict(logk=LMPLR, ok=('error' not in an and an['consistent']), Mt=an.get('Mt'),
                               n=an.get('n'), Lambda=an.get('Lambda'), solved='error' not in an)],
                  key=lambda p: p['logk'])
    nuns = sum(1 for p in grid if not p['solved'])
    ninc = sum(1 for p in grid if p['solved'] and not p['ok'])
    say('  unsolved %d of 19, inconsistent %d' % (nuns, ninc))
    Wexp = windows(full, P.BOUND_EXP)
    Wth = windows(full, P.BOUND_TH)
    say('\nW_exp (|M_t - 172.57| <= 0.58): %s' % Wexp)
    say('W_th  (|M_t - 172.57| <= 0.961): %s' % Wth)
    res.update(unsolved=nuns, inconsistent=ninc, W_exp=Wexp, W_th=Wth, curve=full)
    okp = [p for p in full if p['ok']]
    # T-n: n*(W_exp)
    Tn = [dict(lo=interp(okp, iv['lo'], 'n'), hi=interp(okp, iv['hi'], 'n')) for iv in Wexp]
    Tn_th = [dict(lo=interp(okp, iv['lo'], 'n'), hi=interp(okp, iv['hi'], 'n')) for iv in Wth]
    say('T-n: n*(W_exp) = %s ; n*(W_th) = %s' % (Tn, Tn_th))
    res.update(T_n=Tn, T_n_th=Tn_th)
    # located scales
    lowest = okp[0] if okp else None
    loc = {}
    def where(lk, extrap=False):
        mt = interp(okp, lk, 'Mt') if not extrap else None
        return mt
    if lowest is not None and len(okp) >= 2:
        p0, p1 = okp[0], okp[1]
        lkL = math.log10(lowest['Lambda'])
        mtL = p0['Mt'] + (lkL - p0['logk']) * (p1['Mt'] - p0['Mt']) / (p1['logk'] - p0['logk'])
        gap = [p['logk'] for p in full if lkL < p['logk'] < p0['logk'] and not p['ok']]
        loc['Lambda_fit'] = dict(logk=lkL, Mt=mtL, extrapolated=True, extrapolated_across_no_fit_points=gap)
        if gap:
            say('  NOTE: the extrapolation to Lambda_fit crosses %d grid points without a consistent fit (%s)'
                % (len(gap), gap))
    for lab, k in (('Mbar_Pl', P.MPLR), ('M_Pl', P.MPL), ('sqrt(0.3) M_Pl', math.sqrt(0.3) * P.MPL),
                   ('sqrt(1.5) M_Pl', math.sqrt(1.5) * P.MPL)):
        lk = math.log10(k)
        loc[lab] = dict(logk=lk, Mt=interp(okp, lk, 'Mt'), extrapolated=False)
    for lab, d in loc.items():
        d['in_W_exp'] = abs(d['Mt'] - P.MT_EXP) <= P.BOUND_EXP
        d['in_W_th'] = abs(d['Mt'] - P.MT_EXP) <= P.BOUND_TH
        say('located %-16s log10 k = %.4f  M_t = %.4f  in W_exp %s  in W_th %s%s'
            % (lab, d['logk'], d['Mt'], d['in_W_exp'], d['in_W_th'], '  (extrapolated)' if d['extrapolated'] else ''))
    res['located'] = loc
    # T-kn from the crossing
    try:
        cx = P.load_json('pbm_crossing.json')
    except Exception:
        cx = dict(crossings=[])
    res['T_kn'] = []
    for c in cx['crossings']:
        if c['J'] is None:
            continue
        Jm = np.array(c['J'])
        Ji = np.linalg.inv(Jm)
        a, b = P.BOUND_H, P.BOUND_EXP
        ext_k = abs(Ji[0, 0]) * a + abs(Ji[0, 1]) * b
        ext_n = abs(Ji[1, 0]) * a + abs(Ji[1, 1]) * b
        # combination fixed by M_h: dn + (J11/J12) dlogk within +-a/|J12|; by M_t: dn + (J21/J22) dlogk within +-b/|J22|
        comb_h = dict(coef_logk=Jm[0, 0] / Jm[0, 1], tol_n_units=a / abs(Jm[0, 1]))
        comb_t = dict(coef_logk=Jm[1, 0] / Jm[1, 1], tol_n_units=b / abs(Jm[1, 1]))
        nwidth_fixed_k = a / abs(Jm[0, 1])
        kwidth_fixed_n = a / abs(Jm[0, 0])
        d = dict(logk_c=c['logk_c'], n_c=c['n_c'], J=c['J'], extent_logk=ext_k, extent_n=ext_n, comb_h=comb_h,
                 comb_t=comb_t, n_halfwidth_at_fixed_k=nwidth_fixed_k, logk_halfwidth_at_fixed_n=kwidth_fixed_n)
        say('\nT-kn at the crossing log10 k_c = %.4f, n_c = %.5f:' % (c['logk_c'], c['n_c']))
        say('  R_exp (linearised) extents: log10 k +- %.3f, n +- %.4f' % (ext_k, ext_n))
        say('  M_h fixes  n + (%.4f) log10 k  to +- %.5f;  M_t fixes  n + (%.4f) log10 k  to +- %.5f'
            % (comb_h['coef_logk'], comb_h['tol_n_units'], comb_t['coef_logk'], comb_t['tol_n_units']))
        say('  at fixed k: n +- %.5f ; at fixed n: log10 k +- %.4f' % (nwidth_fixed_k, kwidth_fixed_n))
        # C4 summary
        c4 = c['C4']
        dt = [abs(e['dMt_refit']) for e in c4.values() if 'dMt_refit' in e and e['refit'].get('consistent')]
        dhf = [abs(e['dMh_fix']) for e in c4.values() if 'dMh_fix' in e and e['fixed'].get('consistent')]
        dtf = [abs(e['dMt_fix']) for e in c4.values() if 'dMt_fix' in e and e['fixed'].get('consistent')]
        d['C4'] = dict(Dprime_t_refit=max(dt) if dt else None, Dprime_h_fix=max(dhf) if dhf else None,
                       Dprime_t_fix=max(dtf) if dtf else None)
        say('  C4 (recorded): Delta\'_t(k_c) refit = %s, Delta\'_h fixed = %s, Delta\'_t fixed = %s'
            % tuple(('%.3f' % v) if v is not None else '-' for v in (d['C4']['Dprime_t_refit'],
                                                                      d['C4']['Dprime_h_fix'],
                                                                      d['C4']['Dprime_t_fix'])))
        res['T_kn'].append(d)
    # RECORDED EXTRA: the same tolerance quantities from the Jacobian at the LRT closest approach and at the
    # composite crossing (outside section 1; no label depends on them)
    try:
        ex = P.load_json('pbm_extra.json')
    except FileNotFoundError:
        ex = None
    res['extra'] = []
    if ex is not None:
        items = [('LRT closest approach', ex.get('LRT_closest'))] + [('composite crossing', c) for c in
                                                                     ex.get('composite', [])]
        for lab, c in items:
            if not c or c.get('J') is None:
                continue
            Jm = np.array(c['J'])
            Ji = np.linalg.inv(Jm)
            a, b = P.BOUND_H, P.BOUND_EXP
            d = dict(where=lab, logk=c.get('logk', c.get('logk_c')), n=c.get('n', c.get('n_c')), Mt=c['Mt'],
                     J=c['J'], extent_logk=abs(Ji[0, 0]) * a + abs(Ji[0, 1]) * b,
                     extent_n=abs(Ji[1, 0]) * a + abs(Ji[1, 1]) * b,
                     comb_h=dict(coef_logk=Jm[0, 0] / Jm[0, 1], tol_n_units=a / abs(Jm[0, 1])),
                     comb_t=dict(coef_logk=Jm[1, 0] / Jm[1, 1], tol_n_units=b / abs(Jm[1, 1])),
                     n_halfwidth_at_fixed_k=a / abs(Jm[0, 1]), logk_halfwidth_at_fixed_n=a / abs(Jm[0, 0]))
            say('\nRECORDED EXTRA, %s (log10 k = %.4f, n = %.5f, M_t = %.4f):' % (lab, d['logk'], d['n'], d['Mt']))
            say('  J = [[%+.4f, %+.4f], [%+.4f, %+.4f]]' % (Jm[0, 0], Jm[0, 1], Jm[1, 0], Jm[1, 1]))
            say('  M_h fixes  n + (%.4f) log10 k  to +- %.5f;  M_t fixes  n + (%.4f) log10 k  to +- %.5f'
                % (d['comb_h']['coef_logk'], d['comb_h']['tol_n_units'], d['comb_t']['coef_logk'],
                   d['comb_t']['tol_n_units']))
            say('  at fixed k: n +- %.5f ; at fixed n: log10 k +- %.4f ; linearised R_exp extents: log10 k +- %.3f, '
                'n +- %.4f' % (d['n_halfwidth_at_fixed_k'], d['logk_halfwidth_at_fixed_n'], d['extent_logk'],
                               d['extent_n']))
            if 'C4' in c:
                c4 = c['C4']
                dt = [abs(e['dMt_refit']) for e in c4.values() if 'dMt_refit' in e and e['refit'].get('consistent')]
                dhf = [abs(e['dMh_fix']) for e in c4.values() if 'dMh_fix' in e and e['fixed'].get('consistent')]
                dtf = [abs(e['dMt_fix']) for e in c4.values() if 'dMt_fix' in e and e['fixed'].get('consistent')]
                d['C4'] = dict(Dprime_t_refit=max(dt) if dt else None, Dprime_h_fix=max(dhf) if dhf else None,
                               Dprime_t_fix=max(dtf) if dtf else None,
                               shifts={k: e.get('dMt_refit') for k, e in c4.items()})
                say('  C4 at this point: Delta\'_t refit = %s, Delta\'_h fixed = %s, Delta\'_t fixed = %s; shifts %s'
                    % (('%.3f' % d['C4']['Dprime_t_refit']) if dt else '-', ('%.3f' % d['C4']['Dprime_h_fix'])
                       if dhf else '-', ('%.3f' % d['C4']['Dprime_t_fix']) if dtf else '-',
                       {k: (round(v, 3) if v is not None else None) for k, v in d['C4']['shifts'].items()}))
            res['extra'].append(d)
    # C2 check of the linearised region (bilinear interpolation on the grid)
    rows = {}
    for f in sorted(P.RESULTS.glob('pbm_plane_*.json')):
        rows.update(P.load_json(f.name)['rows'])
    if rows:
        lks = P.LOGK; ns = P.NGRID
        MH = np.full((len(lks), len(ns)), np.nan); MT = np.full_like(MH, np.nan)
        for i, lk in enumerate(lks):
            row = rows.get('%.2f' % lk, {})
            for j, n in enumerate(ns):
                r = row.get('%.2f' % n)
                if r is not None and 'error' not in r and r['consistent']:
                    MH[i, j], MT[i, j] = r['Mh'], r['Mt']
        say('\nC2 plane: %d of %d points solved and consistent' % (np.isfinite(MH).sum(), MH.size))
        say('  M_h grid (rows log10 k, columns n = %s):' % ns)
        for i, lk in enumerate(lks):
            say('   %5.2f  ' % lk + ' '.join('%7.2f' % v if np.isfinite(v) else '    nan' for v in MH[i]))
        say('  M_t grid:')
        for i, lk in enumerate(lks):
            say('   %5.2f  ' % lk + ' '.join('%7.2f' % v if np.isfinite(v) else '    nan' for v in MT[i]))
        inside = []
        for i in range(len(lks) - 1):
            for j in range(len(ns) - 1):
                cell_h = MH[i:i + 2, j:j + 2]; cell_t = MT[i:i + 2, j:j + 2]
                if not (np.all(np.isfinite(cell_h)) and np.all(np.isfinite(cell_t))):
                    continue
                s = np.linspace(0, 1, 26)[:, None]; t = np.linspace(0, 1, 201)[None, :]
                bh = (cell_h[0, 0] * (1 - s) * (1 - t) + cell_h[1, 0] * s * (1 - t) + cell_h[0, 1] * (1 - s) * t
                      + cell_h[1, 1] * s * t)
                bt = (cell_t[0, 0] * (1 - s) * (1 - t) + cell_t[1, 0] * s * (1 - t) + cell_t[0, 1] * (1 - s) * t
                      + cell_t[1, 1] * s * t)
                m = (np.abs(bh - P.MH_T) <= P.BOUND_H) & (np.abs(bt - P.MT_EXP) <= P.BOUND_EXP)
                if m.any():
                    ii, jj = np.nonzero(m)
                    for a_, b_ in zip(ii, jj):
                        inside.append((lks[i] + 0.25 * s[a_, 0], ns[j] + 0.1 * t[0, b_]))
        if inside:
            arr = np.array(inside)
            reg = dict(logk_min=float(arr[:, 0].min()), logk_max=float(arr[:, 0].max()),
                       n_min=float(arr[:, 1].min()), n_max=float(arr[:, 1].max()), npts=len(arr))
        else:
            reg = dict(npts=0)
        say('  R_exp from C2 (bilinear): %s' % reg)
        res['R_exp_C2'] = reg
        res['plane'] = dict(MH=MH.tolist(), MT=MT.tolist(), logk=lks, n=ns)
    # composite (recorded)
    try:
        cc = P.load_json('pbm_curve_composite.json')
        cg = [dict(logk=float(k), ok=('error' not in r and r['consistent']), Mt=r.get('Mt'), n=r.get('n'))
              for k, r in cc['points'].items()]
        a2 = cc['anchor']
        cg.append(dict(logk=LMPLR, ok=('error' not in a2 and a2['consistent']), Mt=a2.get('Mt'), n=a2.get('n')))
        cg = sorted(cg, key=lambda p: p['logk'])
        say('\nC5 (composite, recorded):')
        for p in cg:
            say('  log10 k = %.4f  n* = %s  M_t = %s  consistent %s' % (
                p['logk'], ('%.5f' % p['n']) if p['n'] is not None else '-',
                ('%.4f' % p['Mt']) if p['Mt'] is not None else '-', p['ok']))
        res['C5'] = dict(curve=cg, W_exp=windows(cg, P.BOUND_EXP), W_th=windows(cg, P.BOUND_TH))
        say('  composite W_exp: %s' % res['C5']['W_exp'])
    except FileNotFoundError:
        say('\nC5: not run')
    # label
    if not ctrl['all_ok'] or nuns > 4:
        label = 'INCONCLUSIVE'
    elif not Wexp:
        label = 'NO TARGET'
    elif any(iv['lo_reason'] == 'M_t condition' and iv['hi_reason'] == 'M_t condition' for iv in Wexp):
        label = 'TARGET'
    else:
        label = 'TARGET (edge-limited)'
    res['label'] = label
    say('\nLABEL (frozen rules): %s' % label)
    # recorded reading: unsolved points treated as the consistency boundary (no label depends on it)
    if not ctrl['all_ok']:
        alt = 'INCONCLUSIVE'
    elif not Wexp:
        alt = 'NO TARGET'
    elif any(iv['lo_reason'] == 'M_t condition' and iv['hi_reason'] == 'M_t condition' for iv in Wexp):
        alt = 'TARGET'
    else:
        alt = 'TARGET (edge-limited)'
    res['label_if_unsolved_read_as_boundary'] = alt
    say('recorded: label with the unsolved points read as the consistency boundary: %s' % alt)
    res['seconds'] = round(time.time() - T0, 1)
    P.save_json('pbm_collect.json', res)


if __name__ == '__main__':
    job = sys.argv[1]
    if job == 'controls':
        job_controls()
    elif job == 'curve':
        job_curve(sys.argv[2])
    elif job == 'plane':
        job_plane(int(sys.argv[2]), int(sys.argv[3]))
    elif job == 'crossing':
        job_crossing()
    elif job == 'extra':
        job_extra()
    elif job == 'edge':
        job_edge()
    elif job == 'edgefit':
        job_edgefit()
    elif job == 'collect':
        job_collect()
    else:
        raise SystemExit('unknown job %s' % job)
    say('done in %.0f s' % (time.time() - T0))
