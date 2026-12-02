"""Check PP: diagnostics and this check's own amplitude solve. Written 13:25 UTC, after the engine's own amplitude
solve (gljn_eng.solve = GL-HE's bracketing solve) had shown no bracket end for more than ten minutes at point A with
the completed boundary, and the 'as is' records had shown that the third-family fit does not close as is.
Uses pp_lib (unchanged) and the same read-only engine functions.

  scan_job   the light state and the fit along the amplitude a at the STORED (y, s), for the stored b_hat (where the
             three residuals must vanish at a / a_c = 1: a control of the residual) and for the completed b_hat'
  s2n_job    S2 with an own Newton solve on (a, y, s) in place of the bracketing solve; then the engine's own fixed
             point (tol 1e-11) at the solved a, as gljn_eng.solve does at its end, and the record (record2), whose
             flag S3 (|RG| < 1e-4, |dy| + |ds| < 1e-6) is the engine's own closure test."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import pp_lib as PL

C2 = PL.C2; E2 = PL.E2; EN = PL.EN; HE = PL.HE; OUT = PL.OUT


def lf_at(R, p, bhat, a, y, s, sig):
    r = HE.evaluate(R, HE.c0_L1(R, p, a * np.asarray(bhat, float)), y, s, want_gw=False)
    if not r['adm']:
        return None, r
    return HE.light_fit(r['Mu'], r['Md'], r['E'], sig), r


def resid3(lf, y, s):
    """the three third-family equations with the INPUT (y, s) on the computed light state (smooth in (a, y, s)):
    the y_b and y_tau combinations sin(beta) d_Phi (y - y_fit) and sin(beta) d_Sigma (s - s_fit), and y_t: RG with
    the input (y, s). All three vanish exactly where the engine's conditions hold (y_fit = y, s_fit = s, RG = 0)."""
    tb = lf['tb']; cb = 1.0 / math.sqrt(1.0 + tb * tb); sb = tb * cb
    d = lf['d']; u = lf['u']
    return np.array([sb * d[0] * (y - lf['y']), sb * d[1] * (s - lf['s']),
                     cb * (y * u[0] + HE.KQ * s * u[1]) - HE.YT])


def lfrow(x, lf, y, s):
    r3 = resid3(lf, y, s)
    return dict(x=x, y_fit=lf['y'], s_fit=lf['s'], RG_fit=lf['RG'], tb=lf['tb'], u=[float(q) for q in lf['u']],
                d=[float(q) for q in lf['d']], Enorm=lf['Enorm'], lam_h=lf['lam_h'], gap=lf['gap'],
                M4=np.asarray(lf['M4']).tolist(), resid=r3.tolist())


def scan_job(R, CTX, log, run, name):
    pt = PL.point(R, name); PL.setting(pt); t0 = time.time()
    out = dict(point=name, utc=C2.utc(), a_c=pt['a'], y=pt['y'], s=pt['s'], rows={})
    try:
        for tag, bh, grid in (('stored', pt['bhat'], (0.7, 1.0, 1.3)),
                              ('completed', PL.complete(pt['bhat']),
                               (0.4, 0.55, 0.7, 0.85, 0.95, 1.0, 1.05, 1.15, 1.3, 1.5, 1.8, 2.2, 2.6, 3.0))):
            out['rows'][tag] = []
            for x in grid:
                lf, r = lf_at(R, pt['p'], bh, x * pt['a'], pt['y'], pt['s'], pt['sig'])
                if lf is None:
                    out['rows'][tag].append(dict(x=x, adm=False)); log(f'  {tag} a/a_c {x}: inadmissible'); continue
                row = lfrow(x, lf, pt['y'], pt['s']); out['rows'][tag].append(row)
                log(f"  {tag} a/a_c {x:5.2f}: y_fit {lf['y']:+.6f} s_fit {lf['s']:+.7f} RG_fit {lf['RG']:+.4e} tb "
                    f"{lf['tb']:.5f} d {row['d'][0]:+.6f} {row['d'][1]:+.6f} u {row['u'][0]:+.6f} {row['u'][1]:+.6f} "
                    f"|E| {lf['Enorm']:.5f} resid {row['resid'][0]:+.3e} {row['resid'][1]:+.3e} {row['resid'][2]:+.3e} "
                    f"[{time.time() - t0:.0f} s]")
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'SCAN_{name}_run{run}.json', out)
    return out


def newton3(R, pt, bh, x0, log, itmax=14, tol=2e-11):
    """Newton on (a, y, s) for resid3 = 0 (finite-difference Jacobian at the first two steps, Broyden updates after);
    steps limited to 15 % of a, 0.08 in y, 0.002 in s; halved if the residual grows."""
    sig = pt['sig']; p = pt['p']

    def f(x):
        lf, _ = lf_at(R, p, bh, x[0], x[1], x[2], sig)
        return None if lf is None else resid3(lf, x[1], x[2])
    x = np.array(x0, float); r = f(x); hist = []
    if r is None:
        return x, hist, False
    lim = np.array([0.15 * x[0], 0.08, 0.002]); J = None
    for it in range(itmax):
        hist.append(dict(it=it, a=float(x[0]), y=float(x[1]), s=float(x[2]), r=r.tolist()))
        log(f'   newton {it}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} resid {r[0]:+.3e} {r[1]:+.3e} {r[2]:+.3e}')
        if np.abs(r).max() < tol:
            return x, hist, True
        if J is None or it < 2:
            h = np.array([2e-4 * x[0], 2e-5, 2e-6]); J = np.zeros((3, 3))
            for j in range(3):
                xp = x.copy(); xp[j] += h[j]; rp = f(xp)
                if rp is None:
                    return x, hist, False
                J[:, j] = (rp - r) / h[j]
        dx = np.linalg.solve(J, -r)
        sc = max(1.0, float(np.abs(dx / lim).max())); dx = dx / sc
        lam = 1.0; xn = None; rn = None
        for _ in range(6):
            xn = x + lam * dx; rn = f(xn)
            if rn is not None and (sc > 1 or np.abs(rn).max() < np.abs(r).max()):
                break
            lam *= 0.5
        else:
            return x, hist, False
        s_ = xn - x; yv = rn - r
        if it >= 1:
            J = J + np.outer(yv - J @ s_, s_) / (s_ @ s_)
        x, r = xn, rn
    hist.append(dict(it=itmax, a=float(x[0]), y=float(x[1]), s=float(x[2]), r=r.tolist()))
    return x, hist, bool(np.abs(r).max() < 1e-8)


def robust_job(R, CTX, log, run, name):
    """diagnostics of the solve (added 13:35 UTC; no record): (1) why the engine's bracketing solve fails: its (y, s)
    fixed-point iteration (HE.fixed_point, tol 1e-9, 40 iterations, as solve_amp calls it) at the bracket ends 0.7 and
    1.3 a_c with the completed b_hat', logged step by step; (2) the Newton solve validated on the STORED b_hat from a
    displaced start (must return to the stored (a, y, s)); (3) the Newton solve with the completed b_hat' from two other
    starts (0.45 a_c and 1.5 a_c): the same solution or another one?"""
    pt = PL.point(R, name); PL.setting(pt); t0 = time.time()
    bp = PL.complete(pt['bhat'])
    out = dict(point=name, utc=C2.utc(), a_c=pt['a'])
    try:
        out['fixed_point'] = {}
        for x in (0.7, 1.3):
            steps = []
            lf, r = HE.fixed_point(R, HE.c0_L1(R, pt['p'], x * pt['a'] * bp), pt['sig'], pt['y'], pt['s'],
                                   log=lambda s_: (steps.append(s_), log(s_)))
            out['fixed_point'][str(x)] = dict(converged=lf is not None, reason=None if lf is not None else r,
                                              y=None if lf is None else lf['y'], s=None if lf is None else lf['s'],
                                              RG=None if lf is None else lf['RG'], steps=steps)
            log(f"  engine fixed point, completed b_hat', a/a_c {x}: {'converged' if lf is not None else r} "
                f"[{time.time() - t0:.0f} s]")
        log('  Newton on the STORED b_hat from (0.8 a_c, y + 0.03, 1.2 s):')
        x, hist, ok = newton3(R, pt, pt['bhat'], [0.8 * pt['a'], pt['y'] + 0.03, 1.2 * pt['s']], log)
        out['newton_stored'] = dict(ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]), hist=hist,
                                    dev=[float(x[0] / pt['a'] - 1), float(x[1] / pt['y'] - 1), float(x[2] / pt['s'] - 1)])
        log(f"  -> ok {ok}; relative deviation from the stored (a, y, s) {out['newton_stored']['dev']}")
        out['newton_completed'] = []
        for xs in (0.45, 1.5):
            log(f"  Newton on the completed b_hat' from ({xs} a_c, stored y, stored s):")
            x, hist, ok = newton3(R, pt, bp, [xs * pt['a'], pt['y'], pt['s']], log, itmax=20)
            out['newton_completed'].append(dict(start=xs, ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]),
                                                a_over_ac=float(x[0] / pt['a']), hist=hist))
            log(f"  -> ok {ok}; a {x[0]:.10f} ({x[0] / pt['a']:.6f} a_c) y {x[1]:.10f} s {x[2]:.10f}")
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'ROBUST_{name}_run{run}.json', out)
    return out


def s2b_job(R, CTX, log, run, name, s2run=1, target=125.0, tol_gev=1.0, bounds=(0.90, 1.10), max_trials=6):
    """POST-HOC, INDICATIVE, outside the brief's thresholds (added 13:40 UTC, after S2 at K1 left the Higgs window):
    GL-JN2's own next step when N1 and the Hessian hold and N3 fails (its S2b, gljn_s2.retune_sAF): sAF alone moved
    until |M_h (with dK1) - 125| <= 1 GeV with the third-family fit closed, a and (y, s) re-solved at every trial.
    Here with the completed b_hat' and with this check's Newton solve in place of the bracketing solve (which fails);
    secant from sAF = 1 with GL-HE's slope -400 GeV per unit, as retune_sAF starts. The quick record of each trial is
    gljn_s2._quick's (gljn_eng.record without ORDER, (iv), type II); the full record (record2) at the last trial.
    Output out/S2B_<name>_run<run>.json."""
    pt = PL.point(R, name); PL.setting(pt); t0 = time.time()
    d = C2.load(OUT / f'S2_{name}_run{s2run}.json'); fb = d['final_boundary']
    bp = np.array(fb['bhat'], float)
    out = dict(point=name, utc=C2.utc(), base=f'S2_{name}_run{s2run}.json', target=target, tol=tol_gev, trials=[],
               label='POST-HOC INDICATIVE: not part of the outcome word')
    trials = out['trials']
    try:
        def trial(x, start):
            p = dict(fb['p']); p['sAF'] = float(x)
            pt2 = dict(pt); pt2['p'] = p
            xs, hist, ok = newton3(R, pt2, bp, start, lambda *a_: None)
            if not ok:
                trials.append(dict(sAF=float(x), fail='newton')); log(f'    sAF {x:.6f}: Newton did not converge')
                return None
            c0 = HE.c0_L1(R, p, float(xs[0]) * bp)
            q = EN.record(R, c0, pt['sig'], float(xs[1]), float(xs[2]), do_order=False, do_iv=False, do_t2=False)
            t = dict(sAF=float(x), a=float(xs[0]), y=float(xs[1]), s=float(xs[2]), Mh=q.get('Mh'),
                     Mh_dK1=q.get('Mh_dK1'), N1=q.get('N1'), S3=q.get('N3_selfcons'), long_lived=q.get('N3_longlived'),
                     k=q.get('MWR_over_mR'), tb=(q.get('yuk') or {}).get('tb'), RG=(q.get('yuk') or {}).get('RG'),
                     newton_steps=len(hist))
            trials.append(t)
            log(f"    sAF {x:.6f}: a {t['a']:.8f} y {t['y']:.8f} s {t['s']:.8f} tb {t['tb']} k {t['k']} M_h {t['Mh']} "
                f"with dK1 {t['Mh_dK1']} N1 {t['N1']} S3 {t['S3']} long-lived {t['long_lived']} "
                f"[{time.time() - t0:.0f} s]")
            return t
        good = lambda t: bool(t is not None and t['Mh_dK1'] is not None and abs(t['Mh_dK1'] - target) <= tol_gev
                              and t['S3'])
        base = dict(sAF=float(fb['p']['sAF']), a=fb['a'], y=fb['y'], s=fb['s'], Mh_dK1=d['brief']['Mh_dK1'])
        pts = [base]; found = None
        x1 = min(max(base['sAF'] + (base['Mh_dK1'] - target) / 400.0, bounds[0]), bounds[1])
        for _ in range(max_trials):
            if abs(x1 - pts[-1]['sAF']) < 1e-9:
                break
            t1 = trial(x1, [pts[-1]['a'], pts[-1]['y'], pts[-1]['s']])
            if t1 is None or t1['Mh_dK1'] is None:
                break
            pts.append(t1)
            if good(t1):
                found = t1; break
            a_, b_ = pts[-2], pts[-1]
            if abs(b_['Mh_dK1'] - a_['Mh_dK1']) < 1e-9:
                break
            x1 = b_['sAF'] + (target - b_['Mh_dK1']) * (b_['sAF'] - a_['sAF']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
            x1 = min(max(x1, bounds[0]), bounds[1])
        out['found'] = found
        if found is not None:
            p = dict(fb['p']); p['sAF'] = found['sAF']
            c0 = HE.c0_L1(R, p, found['a'] * bp)
            lf, r = HE.fixed_point(R, c0, pt['sig'], found['y'], found['s'], tol=1e-11)
            y, s = (found['y'], found['s']) if lf is None else (float(lf['y']), float(lf['s']))
            out['engine_fixed_point'] = bool(lf is not None)
            rec = E2.record2(R, c0, pt['sig'], y, s, log=log)
            br = PL.brief(rec, found['a'])
            out.update(final=rec, brief=br, shift=PL.shifts(br, PL.brief(pt['stored'], pt['a'])),
                       final_boundary=dict(p=p, bhat=bp.tolist(), a=found['a'], y=y, s=s, Lb=float(HE.LB)))
            PL.show(log, f'S2B {name} (sAF {found["sAF"]:.6f})', br)
            r = HE.evaluate(R, c0, y, s, want_gw=True)
            out['parity'] = PL.run_parity(R, CTX, r, log, 'sAF point')
        else:
            log(f'S2B {name}: no sAF point within {tol_gev} GeV of {target} in {len(trials)} trials')
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'S2B_{name}_run{run}.json', out)
    return out


def s2n_job(R, CTX, log, run, name, x_start=None):
    """Output out/S2_<name>_run<N>.json, N the first free number (the keys of pp_lib.s2_job)."""
    pt = PL.point(R, name); t0 = time.time()
    PL.setting(pt)
    bp = PL.complete(pt['bhat'])
    n = 1
    while (OUT / f'S2_{name}_run{n}.json').exists():
        n += 1
    out = dict(point=name, utc=C2.utc(), f_in=pt['f_in'], stored_brief=PL.brief(pt['stored'], pt['a']),
               method='own Newton on (a, y, s) (pp_diag.newton3), then HE.fixed_point tol 1e-11 at the solved a')
    try:
        x0 = [pt['a'], pt['y'], pt['s']] if x_start is None else [x_start[0] * pt['a'], x_start[1], x_start[2]]
        log(f"S2N {name}: Newton with b_hat' from a {x0[0]:.10f} y {x0[1]:.10f} s {x0[2]:.10f}")
        x, hist, ok = newton3(R, pt, bp, x0, log)
        out['newton'] = dict(hist=hist, ok=ok, start=x0)
        if not ok:
            log(f'S2N {name}: Newton did NOT converge')
            out['final'] = dict(adm=False); out['solve'] = dict(fail='newton')
            C2.dump(OUT / f'S2_{name}_run{n}.json', out); return out
        a = float(x[0]); c0 = HE.c0_L1(R, pt['p'], a * bp)
        lf, r = HE.fixed_point(R, c0, pt['sig'], float(x[1]), float(x[2]), tol=1e-11, log=log)
        if lf is None:
            log(f'S2N {name}: the engine fixed point at the Newton point failed: {r}; the Newton (y, s) is kept')
            lf2, _ = lf_at(R, pt['p'], bp, a, float(x[1]), float(x[2]), pt['sig'])
            sol = dict(a=a, y=float(x[1]), s=float(x[2]), RG=float(lf2['RG']), fixed_point_failed=str(r))
        else:
            sol = dict(a=a, y=float(lf['y']), s=float(lf['s']), RG=float(lf['RG']))
        out['solve'] = sol
        log(f"   a {sol['a']:.10f} (stored {pt['a']:.10f}, {sol['a'] / pt['a'] - 1:+.3e}) y {sol['y']:.10f} "
            f"({sol['y'] / pt['y'] - 1:+.3e}) s {sol['s']:.10f} ({sol['s'] / pt['s'] - 1:+.3e}) RG {sol['RG']:+.2e} "
            f"[{time.time() - t0:.0f} s]")
        rec = E2.record2(R, c0, pt['sig'], sol['y'], sol['s'], log=log)
        br = PL.brief(rec, sol['a'])
        out.update(final=rec, brief=br,
                   final_boundary=dict(p=pt['p'], bhat=bp.tolist(), a=sol['a'], y=sol['y'], s=sol['s'],
                                       Lb=float(HE.LB), b_nonzero=PL.nonzero(sol['a'] * bp)))
        if rec.get('adm'):
            PL.show(log, f'S2N {name}', br)
            sh = PL.shifts(br, out['stored_brief']); out['shift'] = sh
            r = HE.evaluate(R, c0, sol['y'], sol['s'], want_gw=True)
            out['parity'] = PL.run_parity(R, CTX, r, log, 're-solved completed boundary')
            ce = r['gw']['c_e']; nL = R.S.sp['D5_L']
            out['hess_mirror'] = PL.hess_at(R, ce, nL); out['hess_D5_own'] = PL.hess_at(R, ce, R.S.nD5)
            hm = out['hess_mirror']
            log(f"   mirror image of D5 (Delta_L): V {hm['V']:+.3e} (D5 {out['hess_D5_own']['V']:+.3e}); zero modes "
                f"{hm['nzero']} (rank {hm['rankT']} + 1), negative {hm['n_neg']}, lowest non-zero "
                f"{hm['lowest_nonzero']:+.7f} (D5 {out['hess_D5_own']['lowest_nonzero']:+.7f})")
            C = R.S.C
            Vpp = np.tensordot(np.asarray(ce), R.S.H_D5, axes=1)
            out['levels'] = {}
            for nm in ('R', 'L'):
                sl = slice(C.off[nm], C.off[nm] + 2 * C.nc[nm])
                w = np.linalg.eigvalsh(0.5 * (Vpp[sl, sl] + Vpp[sl, sl].T))
                out['levels'][nm] = EN.clusters(w)
            lfe = HE.light_fit(r['Mu'], r['Md'], r['E'], pt['sig'])
            out['light'] = lfrow(sol['a'] / pt['a'], lfe, sol['y'], sol['s'])
            g = PL._g
            log(f"S2N {name} minus stored: a {g(sh, 'a', 'rel', '+.3e')} (rel) k {g(sh, 'k', 'rel', '+.3e')} v "
                f"{g(sh, 'v', 'rel', '+.3e')} M_h {g(sh, 'Mh', 'abs', '+.6f')} with dK1 "
                f"{g(sh, 'Mh_dK1', 'abs', '+.6f')} GeV (iv) {g(sh, 'iv_CW', 'abs', '+.3e')} six-fold Delta_L level "
                f"{g(sh, 'six', 'rel', '+.3e')} M_Delta/M_WR {g(sh, 'six_M_over_MWR', 'rel', '+.3e')} Hessian "
                f"{g(sh, 'hess_lowest', 'abs', '+.3e')} type II c {g(sh, 't2_c_eng', 'rel', '+.3e')}")
            out['flags'] = {k: rec.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4')}
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'S2_{name}_run{n}.json', out)
    log(f'S2N {name}: written S2_{name}_run{n}.json')
    return out
