"""pq_run_Pprime.py -- Test P' (protocol section 1; RESULTS_2026-10-09_testsPprime_QLambda.md).

Re-runs the P' controls under the same prefix and aborts if one fails; then the central, the variation set, the
decision P'-H and the secondary reports (S-delta last, after dt4_match.install()). Records: results/pq_Pprime_runN.json.
"""
import sys, pathlib, math, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pq_common as Q
np, E, C, M, J = Q.np, Q.E, Q.C, Q.M, Q.J
say, hdr = Q.say, Q.hdr

ctx = Q.startup('Pprime', __file__)
rec = dict(dev_switches=dict(PQ_DEV_P=Q.DEV_P))
rec['controls'] = Q.p_controls()
if not rec['controls']['ok']:
    Q.save(ctx, 'Pprime', rec)
    Q.abort("a P' control failed: no verdict", 4)

CONTENT = Q.p_content('LRT')
KC = Q.p_ktr(Q.KTR_C)


def show(lab, r):
    if r is None:
        say('  %-8s no solution' % lab)
        return
    c = r['consistency']
    say('  %-8s M_h = %9.4f  M_t_in %.2f  m_R %.4e  Lambda %.4e  g %.5f  f(k_tr) %.4f  lam_s(rm) %+.5f  lam(mu_m) %+.5f'
        '  (a %s b %s c %s d %s)' % (lab, r['Mh'], r['Mt_in'], r['mR'], r['Lambda'], r['g'], r['y_ktr'][5],
                                     c['lam_s_removal'], r['lam_match'], c['a'], c['b'], c['c'], c['d']))


# ---------------------------------------------------------------------------------------------------- central
hdr("P' central: content %s, k_tr = %.4e GeV, M_t = %.2f, n(m_R) = 1, m_nu3 = %.3f eV; quartics zero at k_tr"
    % (CONTENT, KC, Q.MT_IN, Q.MNU))
t0 = time.time()
cfg0 = Q.p_cfg(k_tr=KC)
cen = Q.p_solve(CONTENT, cfg0, Q.p_guesses(CONTENT))
say('  %d distinct solved root(s); %d unsolved guess(es); %.0f s' % (len(cen['roots']), len(cen['fails']), time.time() - t0))
roots = []
for r in cen['roots']:
    pr = Q.point_record(r['s'], dict(guess=r['guess']))
    roots.append(pr)
    show('root G%d' % (r['guess'] + 1), pr)
for f in cen['fails']:
    say('  unsolved guess G%d: %s (max res %s; last error %s)' % (f['guess'] + 1, f['message'], f['max_res'], f['last_error']))
sel = cen['selected']
central = Q.point_record(sel['s'], dict(guess=sel['guess'])) if sel else None
rec['central'] = central
rec['central_roots'] = roots
ambiguous = False
if central is not None:
    others = [r for r in roots if r['abd'] and r['guess'] != central['guess'] and abs(r['Mh'] - central['Mh']) > 0.5]
    ambiguous = bool(central['abd'] and others)
    show('CENTRAL', central)
    cont = Q.p_continuity(CONTENT, cfg0, sel['s'])
    rec['continuity_e'] = cont
    say('  (e) continuity: %s ; probes %s' % (cont['e'], [(round(p['fac'], 4), p.get('ok'), round(p.get('dMh', float('nan')), 5),
                                                          p.get('same_sign')) for p in cont['probes']]))
else:
    cont = dict(e=False)
rec['ambiguous'] = ambiguous

# ---------------------------------------------------------------------------------------------------- variants
hdr('variation set (protocol 1.4): each re-solves the six conditions')
variants, var_meta = {}, {}
for (lab, content, kw) in Q.P_VARIANTS:
    t1 = time.time()
    cont_v = Q.p_content(content)
    kw2 = dict(kw)
    kw2['k_tr'] = Q.p_ktr(kw2['k_tr']) if 'k_tr' in kw2 else KC
    cfg_v = Q.p_cfg(**kw2)
    gs = ([np.array(sel['s']['u'], float)] if sel else []) + Q.p_guesses(cont_v)
    try:
        r = Q.p_solve(cont_v, cfg_v, gs)
        variants[lab] = Q.point_record(r['selected']['s'], dict(guess=r['selected']['guess'])) if r['selected'] else None
        var_meta[lab] = dict(content=cont_v, kw={k: (list(v) if isinstance(v, tuple) else v) for k, v in kw2.items()},
                             n_roots=len(r['roots']), n_unsolved=len(r['fails']),
                             fails=[(f['guess'], f['message'], f['last_error']) for f in r['fails']][:3])
    except Exception as ex:
        variants[lab] = None
        var_meta[lab] = dict(content=cont_v, error='%s: %s' % (type(ex).__name__, ex))
    show(lab, variants[lab])
    if variants[lab] is not None and central is not None:
        say('           dM_h = %+.4f  (%d roots, %.0f s)' % (variants[lab]['Mh'] - central['Mh'], var_meta[lab]['n_roots'],
                                                            time.time() - t1))
rec['variants'], rec['variant_meta'] = variants, var_meta

# ---------------------------------------------------------------------------------------------------- decision
hdr("decision P'-H (protocol 1.5)")
label, reason, info = Q.p_decide(central, cont['e'], ambiguous, variants)
rec['decision'] = dict(label=label, reason=reason, **info)
say("  P' verdict: %s -- %s" % (label, reason))
if info:
    say('  excluded: %s' % info.get('excluded'))
    say('  shifts: %s' % '  '.join('%s %+.3f' % (k, v) for k, v in info.get('shifts', {}).items()))
    say('  Delta_th(M_h) = %.4f' % info.get('Delta_th', float('nan')))

# ---------------------------------------------------------------------------------------------------- secondaries
hdr('secondary reports (protocol 1.6; not decisive)')
sec = {}
try:
    ks = dict(A=Q.p_ktr(Q.KTR_A), C=KC, B=Q.p_ktr(Q.KTR_B))
    sm = {k: Q.sm_lambda_zero(v) for k, v in ks.items()}
    sec['S-SM'] = dict(k_tr=ks, Mh_SM=sm, Delta_PS=(central['Mh'] - sm['C']) if central else None)
    say('  S-SM: M_h^SM (lambda(k_tr) = 0, M_t 172.57): %s ; Delta_PS\' = %s' % (
        {k: round(v, 4) for k, v in sm.items()}, None if central is None else round(central['Mh'] - sm['C'], 4)))
except Exception as ex:
    sec['S-SM'] = dict(error=str(ex))
if not (Q.DRY and Q.DEV_P):
    pj = Q.load_json('results/pl_P_run.json')
    for lab, cont_s, k in (('S-sib', 'composite', KC), ('S-bridge', 'LRT', E.MPL_RED)):
        try:
            gs = ([np.array(pj['central']['u'], float)] if cont_s == 'composite' else
                  ([np.array(sel['s']['u'], float)] if sel else [])) + Q.p_guesses(cont_s)
            r = Q.p_solve(cont_s, Q.p_cfg(k_tr=k), gs)
            sec[lab] = Q.point_record(r['selected']['s']) if r['selected'] else None
            show(lab, sec[lab])
        except Exception as ex:
            sec[lab] = dict(error=str(ex))
sec['S-n'] = {}
for n in (0.5, 1.5, 2.0):
    try:
        gs = ([np.array(sel['s']['u'], float)] if sel else []) + Q.p_guesses(CONTENT)
        r = Q.p_solve(CONTENT, Q.p_cfg(k_tr=KC, n_target=n), gs)
        sec['S-n'][str(n)] = Q.point_record(r['selected']['s']) if r['selected'] else None
        show('S-n %.1f' % n, sec['S-n'][str(n)])
    except Exception as ex:
        sec['S-n'][str(n)] = dict(error=str(ex))
if central is not None:
    lam_s = central['yps_m'][8]
    gR = central['y_mR'][2]
    sec['S-pole'] = dict(lam_s_mu_m=lam_s, lam_hs_mu_m=central['yps_m'][7], lam_match=central['lam_match'],
                         schur_ratio=central['schur_ratio'],
                         Ms_over_mR=(2.0 * math.sqrt(2.0 * lam_s) / gR) if lam_s > 0 else None, probes=cont.get('probes'))
    sec['S-stab'] = dict(c=central['consistency']['c'], PS_min_lam_h=central['PS_min_lam_h'],
                         PS_bounded=central['PS_bounded'], SM_zero_crossings_GeV=central['SM_zero_crossings_GeV'],
                         betacond=central['betacond'])
    say('  S-pole: %s' % {k: v for k, v in sec['S-pole'].items() if k != 'probes'})
    say('  S-stab: %s' % sec['S-stab'])
# S-delta, last (dt4_match.install() rebinds E.down_run for the rest of the process)
sec['S-delta'] = dict(evaluated=False)
if central is not None and sel is not None:
    try:
        import dt4_match as DM
        DM.install()
        cfg_d = dict(cfg0)
        s_d = sel['s']
        hist = []
        with J.swap_content(M.CONTENTS[CONTENT]):
            delta = float(DM.delta_at(s_d['point']['tr'], s_d['point']['cfg'], model='M1')['delta'])
            for it in range(8):
                cfg_d = dict(cfg0); cfg_d['t4_delta'] = delta
                s_d = C.solve(cfg_d, 'P', s_d['u'])
                if not s_d['ok']:
                    raise RuntimeError('P-mode re-solve with delta failed: %s' % s_d['message'])
                det = DM.delta_at(s_d['point']['tr'], s_d['point']['cfg'], model='M1')
                d_new = float(det['delta'])
                hist.append(dict(it=it, delta_in=delta, delta_out=d_new, Mh=float(s_d['point']['Mh'])))
                if abs(d_new - delta) < 1e-6:
                    delta = d_new
                    break
                delta = d_new
        sec['S-delta'] = dict(evaluated=True, delta=delta, Mh_shifted=float(s_d['point']['Mh']),
                              dMh=float(s_d['point']['Mh'] - central['Mh']), heavy_positive=bool(det['heavy_positive']),
                              curv_s=float(det['curv_s']), history=hist, converged=bool(abs(hist[-1]['delta_out'] - hist[-1]['delta_in']) < 1e-6))
        say('  S-delta: delta = %+.3e, M_h shifted %.4f (dM_h %+.4f), heavy scalars positive %s, converged %s'
            % (delta, sec['S-delta']['Mh_shifted'], sec['S-delta']['dMh'], sec['S-delta']['heavy_positive'],
               sec['S-delta']['converged']))
    except Exception as ex:
        sec['S-delta'] = dict(evaluated=False, error='%s: %s' % (type(ex).__name__, ex))
        say('  S-delta: not evaluated (%s)' % sec['S-delta']['error'])
rec['secondary'] = sec
if label.startswith('PASS') and sec['S-delta'].get('evaluated'):
    sens = abs(sec['S-delta']['Mh_shifted'] - Q.MH_T) > info['bound']
    rec['decision']['threshold_sensitive'] = bool(sens)
    say('  threshold-sensitive: %s' % sens)
hdr("P' done: %s (%.0f s)" % (label, time.time() - ctx['t0']))
Q.save(ctx, 'Pprime', rec)
