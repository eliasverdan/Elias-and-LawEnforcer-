"""pq_run_QLambda.py -- Test Q-Lambda (protocol section 2; RESULTS_2026-10-09_testsPprime_QLambda.md).

Re-runs the Q-Lambda controls under the same prefix and aborts if one fails; then the curve over the distinct BAU-S
pass values f_3 (start at f_ref = 1.2, natural continuation both ways, direct attempts beyond a branch end), the
variation set at f_best, the decision and the secondary reports. Records: results/pq_QLambda_runN.json.
"""
import sys, pathlib, math, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pq_common as Q
np, E, C, M, J, L = Q.np, Q.E, Q.C, Q.M, Q.J, Q.L
say, hdr = Q.say, Q.hdr

ctx = Q.startup('QLambda', __file__)
rec = dict(dev_switches=dict(PQ_DEV_QL=Q.DEV_QL), content=Q.QL_SCALARS)
rec['controls'] = Q.q_controls()
if not rec['controls']['ok']:
    Q.save(ctx, 'QLambda', rec)
    Q.abort('a Q-Lambda control failed: no verdict', 4)

ps = Q.load_passes()
fvals = Q.distinct_f3(ps['kept'])
say('passes kept %d ; distinct f_3 %d in [%.6f, %.6f]' % (len(ps['kept']), len(fvals), fvals[0], fvals[-1]))
rec['passes'] = dict(counts=ps['counts'], kept=len(ps['kept']), excluded=ps['excluded'], distinct=fvals)

# ---------------------------------------------------------------------------------------------------- the curve
hdr('the curve: f_ref = %.3f, natural continuation in f_3 (protocol 2.4)' % Q.F_REF)
t0 = time.time()
x0 = Q.ql_initial_guess()
say('  initial guess: m_R %.4e, Lambda %.4e, g %.5f, y_t = y_nu = %.5f (gauge_fit at eps = 0)'
    % (math.exp(x0[0]), math.exp(x0[0] + x0[1]), math.sqrt(4 * math.pi / x0[2]), x0[3]))
points, ends, unsolved, start_rec = {}, {}, [], None
with Q.ql_mode(1.0):
    start = None
    for fL in Q.F_LAMBDA_TRY:
        g = np.array(x0, float); g[5] = fL
        s = Q.ql_solve(Q.F_REF, g, Q.MT_IN)
        say('  start attempt f(Lambda) = %.2f: %s (%s)' % (fL, 'solved' if s['ok'] else 'failed', s['message']))
        if s['ok']:
            start = s
            break
    if start is not None:
        start_rec = Q.ql_point_record(start, Q.F_REF)
        say('  start: M_t %.4f M_h %.4f lam_s %+.5f f(Lambda) %.4f abd %s K-Q7 %s' % (
            start_rec['Mt'], start_rec['Mh'], start_rec['yps_m'][8], start_rec['f_Lambda'], start_rec['abd'],
            start_rec['K_Q7']['ok']))
        up = [f for f in fvals if f > Q.F_REF]
        dn = [f for f in reversed(fvals) if f < Q.F_REF]
        say('  upward branch: %d targets' % len(up))
        r_up, e_up, rem_up, h_up = Q.ql_branch(start, Q.F_REF, up)
        say('  downward branch: %d targets' % len(dn))
        r_dn, e_dn, rem_dn, h_dn = Q.ql_branch(start, Q.F_REF, dn)
        points.update(r_up); points.update(r_dn)
        ends = dict(up=e_up, down=e_dn, remaining_up=len(rem_up), remaining_down=len(rem_dn))
        for f in rem_up + rem_dn:
            last = h_up[-1] if f > Q.F_REF else h_dn[-1]
            g = np.array(x0, float); g[5] = last['f_Lambda'] * f / last['f3']
            s = Q.ql_solve(f, g, Q.MT_IN)
            if s['ok']:
                r = Q.ql_point_record(s, f, checks=True)
                r['direct'] = True
                points[f] = r
                say('    direct f_3 = %.6f: M_t %.3f M_h %.3f lam_s %+.5f abd %s' % (f, r['Mt'], r['Mh'], r['yps_m'][8], r['abd']))
            else:
                unsolved.append(f)
                say('    direct f_3 = %.6f: UNSOLVED (%s; %s)' % (f, s['message'], s.get('last_error')))
    else:
        unsolved = list(fvals)
        ends = dict(up='NO START', down='NO START')
rec['start'] = start_rec
rec['ends'] = ends
rec['unsolved'] = unsolved
rec['points'] = {('%.6f' % f): r for f, r in sorted(points.items())}
n_solved = sum(1 for f in fvals if f in points)
frac = n_solved / len(fvals)
k7_bad = [f for f, r in points.items() if not r['K_Q7']['ok']]
say('  curve: %d of %d distinct pass values solved (%.1f %%); ends %s ; K-Q7 flags %d ; %.0f s'
    % (n_solved, len(fvals), 100 * frac, ends, len(k7_bad), time.time() - t0))

# ---------------------------------------------------------------------------------------------------- f_best and variants
hdr('f_best and the variation set (protocol 2.6)')
solved = {f: r for f, r in points.items()}
cons = {f: r for f, r in solved.items() if r['abd']}


def chi2(r):
    return ((r['Mt'] - Q.MT_IN) / Q.SMT) ** 2 + ((r['Mh'] - Q.MH_T) / Q.SMH) ** 2


if cons:
    f_best = min(cons, key=lambda f: chi2(cons[f]))
    best_how = 'min chi^2 over consistent pass points'
elif solved:
    f_best = min(solved, key=lambda f: abs(solved[f]['Mt'] - Q.MT_IN))
    best_how = 'no consistent pass point: min |M_t - 172.57| over solved points'
else:
    f_best, best_how = None, 'no solved pass point'
rec['f_best'] = dict(f3=f_best, how=best_how)
variants = {}
if f_best is not None:
    rb = solved[f_best]
    say('  f_best = %.6f (%s): M_t %.4f M_h %.4f lam_s %+.5f abd %s chi2 %.2f'
        % (f_best, best_how, rb['Mt'], rb['Mh'], rb['yps_m'][8], rb['abd'], chi2(rb)))
    f2max = max(p['f2'] for p in ps['kept'] if round(p['f3'], 6) == f_best)
    QV = [('W1', dict(ktr='Lambda_x', ktr_factor=3.0)),
          ('W2', dict(ps_gl=1)), ('W3a', dict(match_c=1.0 / 3.0)), ('W3b', dict(match_c=3.0)), ('W4', dict(v3=True)),
          ('W5', dict(sm_loops=3)), ('W6a', dict(alphas=0.1171)), ('W6b', dict(alphas=0.1189)),
          ('W7a', dict(dlam=+0.00030, dyt=+0.00050)), ('W7b', dict(dlam=-0.00030, dyt=-0.00050)),
          ('W8', None)]
    with Q.ql_mode(1.0):
        for (lab, kw) in QV:
            t1 = time.time()
            try:
                if lab == 'W8':
                    fv = (f_best ** 4 + f2max ** 4) ** 0.25
                    s = Q.ql_solve(fv, rb['u'], rb['Mt'])
                else:
                    fv = f_best
                    s = Q.ql_solve(f_best, rb['u'], rb['Mt'], **kw)
                variants[lab] = Q.ql_point_record(s, fv) if s['ok'] else None
            except Exception as ex:
                variants[lab] = None
                say('  %-5s error %s: %s' % (lab, type(ex).__name__, ex))
            v = variants[lab]
            if v is None:
                say('  %-5s no solution (%.0f s)' % (lab, time.time() - t1))
            else:
                say('  %-5s M_t %.4f (%+.4f)  M_h %.4f (%+.4f)  lam_s %+.5f  abd %s  (%.0f s)'
                    % (lab, v['Mt'], v['Mt'] - rb['Mt'], v['Mh'], v['Mh'] - rb['Mh'], v['yps_m'][8], v['abd'], time.time() - t1))
    rec['variant_f2max'] = f2max
rec['variants'] = variants

# ---------------------------------------------------------------------------------------------------- decision
hdr('decision (protocol 2.7)')
if f_best is not None:
    rb = solved[f_best]
    excluded = [k for k, v in variants.items() if v is None or not v['abd']]
    sh_t = {k: v['Mt'] - rb['Mt'] for k, v in variants.items() if k not in excluded}
    sh_h = {k: v['Mh'] - rb['Mh'] for k, v in variants.items() if k not in excluded}
    dth_t = max((abs(x) for x in sh_t.values()), default=float('nan'))
    dth_h = max((abs(x) for x in sh_h.values()), default=float('nan'))
    bt, bh = 2 * Q.SMT + dth_t, 2 * Q.SMH + dth_h
    tok = {f: abs(r['Mt'] - Q.MT_IN) <= bt for f, r in solved.items()}
    hok = {f: abs(r['Mh'] - Q.MH_T) <= bh for f, r in solved.items()}
    passes = [f for f in fvals if f in solved and solved[f]['abd'] and tok[f] and hok[f]]
    cap_bad = len(excluded) > Q.CAP_Q
    dth_bad = (not np.isfinite(dth_t)) or (not np.isfinite(dth_h)) or dth_t > 5.0 or dth_h > 5.0
    tok_pts = [f for f in solved if tok[f]]
    if passes and not cap_bad and not dth_bad:
        label = 'PASS-' + ('SHARP' if (dth_t <= 1.0 and dth_h <= 1.0) else 'WEAK')
        reason = '%d consistent pass point(s) inside both bounds' % len(passes)
    elif cap_bad or frac < 0.8 or (passes and dth_bad):
        label = 'INCONCLUSIVE'
        reason = 'cap %s (%d excluded), Delta_th (%.3f, %.3f), solved fraction %.3f, points inside both bounds %d' % (
            cap_bad, len(excluded), dth_t, dth_h, frac, len(passes))
    elif tok_pts and all(not solved[f]['consistency']['d'] for f in tok_pts):
        label = 'INCONSISTENT'
        reason = 'every pass point with M_t inside its bound (%d) fails (d)' % len(tok_pts)
    else:
        label = 'FAIL'
        reason = 'no consistent pass point inside both bounds (T-ok points %d)' % len(tok_pts)
    dec = dict(label=label, reason=reason, excluded=excluded, shifts_Mt=sh_t, shifts_Mh=sh_h, Delta_th_Mt=dth_t,
               Delta_th_Mh=dth_h, bound_Mt=bt, bound_Mh=bh, passes=passes, T_ok=sorted(tok_pts),
               H_ok=sorted(f for f in solved if hok[f]), solved_fraction=frac)
else:
    dec = dict(label='INCONCLUSIVE', reason='no solved pass point', solved_fraction=frac)
rec['decision'] = dec
say('  Q-Lambda verdict: %s -- %s' % (dec['label'], dec['reason']))
for k in ('excluded', 'Delta_th_Mt', 'Delta_th_Mh', 'bound_Mt', 'bound_Mh', 'passes', 'T_ok', 'H_ok'):
    if k in dec:
        say('  %s: %s' % (k, dec[k]))

# ---------------------------------------------------------------------------------------------------- secondaries
hdr('secondary reports (protocol 2.8; not decisive)')
sec = {}
try:
    lam_b = solved[f_best]['Lambda'] if f_best is not None else Q.LAMBDA_MENU
    sec['S-SM'] = dict(at_Lambda_best=dict(mu=lam_b, MtMh=Q.sm_mpp(lam_b, 2)[:2]),
                       at_Lambda_MENU=dict(mu=Q.LAMBDA_MENU, MtMh=Q.sm_mpp(Q.LAMBDA_MENU, 2)[:2]))
    say('  S-SM: %s' % sec['S-SM'])
except Exception as ex:
    sec['S-SM'] = dict(error=str(ex))
sec['S-legs-off'] = {}
if solved:
    with Q.ql_mode(0.0):
        for f in (0.8, 1.2, 1.5):
            near = min(solved, key=lambda q: abs(q - f))
            try:
                s = Q.ql_solve(f, solved[near]['u'], solved[near]['Mt'])
                sec['S-legs-off'][str(f)] = Q.ql_point_record(s, f, checks=False) if s['ok'] else None
                r = sec['S-legs-off'][str(f)]
                say('  S-legs-off f_3 = %.2f: %s' % (f, 'no solution' if r is None else 'M_t %.3f M_h %.3f lam_s %+.5f abd %s'
                                                     % (r['Mt'], r['Mh'], r['yps_m'][8], r['abd'])))
            except Exception as ex:
                sec['S-legs-off'][str(f)] = dict(error=str(ex))


def runs(flags):
    out, cur = [], None
    for f in fvals:
        v = flags.get(f)
        if v:
            cur = [f, f] if cur is None else [cur[0], f]
        else:
            if cur is not None:
                out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return out


if f_best is not None:
    sec['S-intervals'] = dict(T_ok=runs({f: tok[f] for f in solved}), H_ok=runs({f: hok[f] for f in solved}),
                              lam_s_pos=runs({f: solved[f]['yps_m'][8] > 0 for f in solved}),
                              consistent=runs({f: solved[f]['abd'] for f in solved}))
    say('  S-intervals: %s' % sec['S-intervals'])
rec['secondary'] = sec
hdr('Q-Lambda done: %s (%.0f s)' % (dec['label'], time.time() - ctx['t0']))
Q.save(ctx, 'QLambda', rec)
