"""dt4_run.py -- test T4 of the frozen protocol RESULTS_2026-09-25_T4_testM_robustness.md (prefix sha256 0f06fc2b...74be1).

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):
  python dt4_run.py controls                 # K-T4-0..3; builds/caches the beta tables
  python dt4_run.py JOB [JOB ...]            # fits; JOB in T4.A:central, T4.B:<v>, T4.C:<v>, T4.P:<v>, T4.T:<v>
  python dt4_run.py collect                  # decision rules over results/dt4_job_*.json
Each fit job writes results/dt4_job_<JOB>.json (':' -> '_').

Imported unchanged: pt_engine, pl_common (upper_start rebinding in force), jl_common (swap_content), mp_common,
dt2_quartics. Declared run-time rebinding: pt_engine.down_run -> dt4_match.down_run_t4 (protocol 0.3).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T4', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py', 'dt2_quartics.py',
                                   'dt4_match.py'])
import math, json, time
import numpy as np
import mp_common as M
import dt4_match as DM

E, C, J = M.E, M.C, M.J
say = D.say
T0 = time.time()
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
NSTAR, MT_REC = MP['central']['n'], MP['central']['Mt']
MPL = 1.2209e19
KTR_A, KTR_B = math.sqrt(0.3) * MPL, math.sqrt(1.5) * MPL
BETA_T2, TWO_LAM0_T2 = 0.186835, 0.298030
CT = dict(mid=0.5 * (BETA_T2 + TWO_LAM0_T2), thr=BETA_T2, edge=0.95 * TWO_LAM0_T2)
MH_T, MT_EXP, SMT = 125.20, 172.57, 0.29

# variant name -> (content, cfg overrides, heavy-mass factor)
VAR = {
    'central': ('LRT', {}, 1.0), 'W1a': ('LRT', dict(k_tr=KTR_A), 1.0), 'W1b': ('LRT', dict(k_tr=KTR_B), 1.0),
    'W2': ('LRT', dict(ps_gl=1), 1.0), 'W3a': ('LRT', dict(match_c=1.0 / 3.0), 1.0), 'W3b': ('LRT', dict(match_c=3.0), 1.0),
    'W4': ('LRT', dict(v3=True), 1.0), 'W5': ('LRT', dict(sm_loops=3), 1.0), 'W6a': ('LRT', dict(alphas=0.1171), 1.0),
    'W6b': ('LRT', dict(alphas=0.1189), 1.0), 'W7a': ('LRT', dict(dlam=+0.00030, dyt=+0.00050), 1.0),
    'W7b': ('LRT', dict(dlam=-0.00030, dyt=-0.00050), 1.0), 'W8': ('LRT', dict(mnu_target=C.MNU_TARGET_W8), 1.0),
    'W10': ('LR0', {}, 1.0), 'W11': ('LR', {}, 1.0), 'W12a': ('LRT', {}, 3.0), 'W12b': ('LRT', {}, 1.0 / 3.0),
}
# Test M's recorded variant n* (starting points only)
N0 = {k: v['n'] for k, v in MP['variants'].items() if 'n' in v}


def job_setup(job):
    """job 'T4.X:variant' -> dict(model, loop, delta_on, cT, heavy, content, kw)."""
    grp, var = job.split(':')
    content, over, heavy = VAR['central'] if grp == 'T4.T' else VAR[var]
    kw = {}
    if grp in ('T4.C', 'T4.P', 'T4.T'):
        kw['k_tr'] = MPL
    kw.update(over)
    d = dict(content=content, kw=kw, heavy=heavy, cT=0.0, model='M1', loop=True, delta_on=True)
    if grp == 'T4.A':
        d.update(loop=False)
    elif grp == 'T4.C':
        d.update(delta_on=False)
    elif grp == 'T4.T':
        d.update(model='M3', cT=CT[var])
    elif grp == 'T4.0':
        d.update(delta_on=False)
    return d


def secant_fit(content, kw, state, fallback, n0, log):
    def h(n):
        s = M.q_at(n, kw, state, fallback)
        return s['point']['Mh'] - MH_T, s
    try:
        na = n0; fa, sa = h(na)
        nb = n0 - 0.02; fb, sb = h(nb)
        for it in range(30):
            if fb == fa:
                break
            nc = nb - fb * (nb - na) / (fb - fa)
            nc = min(max(nc, 0.25), 4.0)
            fc, sc = h(nc)
            if abs(fc) < 1e-4:
                return nc, sc, dict(method='secant', iterations=it + 1)
            na, fa, nb, fb = nb, fb, nc, fc
    except Exception as ex:
        log('    secant failed (%s); Test M bracket/grid fallback' % ex)
    return fit_fallback(kw, state, fallback, log)


def fit_fallback(kw, state, fallback, log):
    """mp_common.fit's rule (bracket (1.30, 1.65) widened by 0.15 up to six times, then the grid 0.25, 0.50, ..., 4.0
    and brentq on the first sign change), with the caller's continuation state, so that the solution at n* is the one
    the search reached. Run 1 called mp_common.fit, whose internal state is not returned, and then re-solved at n* from
    the failed secant's state, which could fail (T4.P:W3a, T4.B:W3a)."""
    from scipy.optimize import brentq
    cache = {}

    def hh(n):
        n = float(n)
        if n not in cache:
            cache[n] = M.q_at(n, kw, state, fallback)['point']['Mh'] - MH_T
        return cache[n]
    br = None
    a, b = 1.30, 1.65
    try:
        ha, hb = hh(a), hh(b)
        k = 0
        while ha * hb > 0 and k < 6:
            a, b = a - 0.15, b + 0.15
            ha, hb = hh(a), hh(b)
            k += 1
        if ha * hb <= 0:
            br = (a, b)
    except Exception as ex:
        log('  fallback: bracket search failed (%s); trying the grid' % ex)
    if br is None:
        vals = []
        for n in [0.25 * k for k in range(1, 17)]:
            try:
                vals.append((n, hh(n)))
            except Exception:
                vals.append((n, float('nan')))
        fin = [(n, v) for (n, v) in vals if np.isfinite(v)]
        for (n1, v1), (n2, v2) in zip(fin[:-1], fin[1:]):
            if v1 * v2 <= 0:
                br = (n1, n2)
                break
        if br is None:
            log('  fallback NO FIT: M_h - 125.20 has no sign change on the grid; values %s'
                % [(n, round(v, 3)) for (n, v) in vals])
            return None, None, dict(method='fallback', error='no n* in [0.25, 4.0]', grid=vals)
    nstar = brentq(hh, br[0], br[1], xtol=1e-6)
    s = M.q_at(nstar, kw, state, fallback)
    return nstar, s, dict(method='fallback', bracket=list(br))


def run_job(job):
    st = job_setup(job)
    say('\n================ %s: %s ================' % (job, {k: v for k, v in st.items()}))
    DM.install()
    t1 = time.time()
    out = dict(job=job, setup=st)
    grp, var = job.split(':')
    n0 = NSTAR
    with J.swap_content(M.CONTENTS[st['content']]):
        u0, Mt0 = M.content_guess(st['content'], log=say)
        state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
        fallback = (np.array(u0, float), Mt0)
        delta = 0.0
        hist = []
        s = None
        for it in range(6):
            kw = dict(st['kw']); kw['t4_cT'] = st['cT']; kw['t4_delta'] = delta
            nstar, s, finfo = secant_fit(st['content'], kw, state, fallback, n0, say)
            if nstar is None:
                out.update(error='no n* in [0.25, 4.0]', fit=finfo, history=hist)
                say('  NO FIT (%s)' % finfo)
                D.save_json('dt4_job_%s.json' % job.replace(':', '_').replace('.', ''), out)
                return out
            pt = s['point']
            say('  iteration %d: delta = %+.6e -> n* = %.6f, M_h = %.5f, M_t = %.5f GeV (%s)'
                % (it, delta, nstar, pt['Mh'], pt['Mt'], finfo['method']))
            if not st['delta_on']:
                det = None
                break
            det = DM.delta_at(pt['tr'], pt['cfg'], model=st['model'], cT=st['cT'], heavy_over_mR=st['heavy'],
                              loop=st['loop'])
            hist.append(dict(delta_in=delta, delta_out=det['delta'], n=nstar, Mt=pt['Mt'], Mh=pt['Mh']))
            say('    delta at the solution: lambda_eff = %+.6e, engine tree = %+.6e, delta = %+.6e (curv_s %.4f, '
                'heavy scalars positive %s, min m^2 %.2e, kappa %.4f, mu_T %.4f)'
                % (det['lam_1loop'], det['lam_engine_tree'], det['delta'], det['curv_s'], det['heavy_positive'],
                   det['min_scalar_m2'], det['kappa'], det['muT']))
            if abs(det['delta'] - delta) < 1e-6:
                break
            delta = det['delta']
            n0 = nstar
        cons = M.consistency(s, kw)
    pt = s['point']
    dprime = None if det is None else bool(det['heavy_positive'] and det['curv_s'] > 0)
    consistent = bool(cons['a'] and cons['b'] and cons['c'] and (cons['d'] if dprime is None else dprime))
    out.update(n=nstar, Mt=pt['Mt'], Mh=pt['Mh'], mR=pt['mR'], delta=delta, detail=det, history=hist,
               consistency=dict(a=cons['a'], b=cons['b'], c=cons['c'], d=cons['d'], d_prime=dprime,
                                consistent=consistent, PS_min_lam_h=cons['PS_min_lam_h'],
                                lam_s_removal=cons['lam_s_removal']),
               fit=finfo, time=time.time() - t1)
    if det is not None:
        out['detail'] = {k: v for k, v in det.items() if k != 'matcher'}
    say('  RESULT %s: n* = %.6f, M_t = %.4f GeV, M_h = %.4f GeV, delta = %+.3e, consistent %s (a %s b %s c %s d %s d\' %s), '
        '%.0f s' % (job, nstar, pt['Mt'], pt['Mh'], delta, consistent, cons['a'], cons['b'], cons['c'], cons['d'], dprime,
                    time.time() - t1))
    D.save_json('dt4_job_%s.json' % job.replace(':', '_').replace('.', ''), out)
    return out


def controls():
    rec = {}
    say('\n================ machinery ================')
    DM.machinery(log=say)
    # K-T4-0 (a): the rebound down_run with c_T = delta = 0 equals the engine's at Test M's central point
    with J.swap_content(M.CONTENTS['LRT']):
        u0, Mt0 = M.content_guess('LRT', log=say)
        state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
        s = M.q_at(NSTAR, {}, state, (np.array(u0, float), Mt0))
        pt = s['point']
        u = np.array(s['u'])
        cfg = dict(pt['cfg'])
        tr1 = DM._ORIG_DOWN_RUN(np.array(u[:3]), 0.0, cfg, t_end=math.log(E.INPUTS['MZ']), dense=True)
        tr2 = DM.down_run_t4(np.array(u[:3]), 0.0, cfg, t_end=math.log(E.INPUTS['MZ']), dense=True)
        dd = float(np.max(np.abs(tr1.y_end - tr2.y_end)))
        say('K-T4-0 (a): engine down_run against the rebound one at Test M\'s central point: max |dy| = %.1e' % dd)
        rec['K0a'] = dict(dy=dd, ok=bool(dd < 1e-12))
        # K-T4-1: the matcher's tree check on Test M's central trajectory
        tr = pt['tr']
        y, c, w = DM.point_couplings(tr, cfg)
        full_schur = c[DM.IDX['Phi1']] - ((c[DM.IDX['pi1R']] + c[DM.IDX['pi2R']]) / 2) ** 2 / (c[DM.IDX['tR']] + c[DM.IDX['qR']])
        mt = DM.Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), math.exp(tr.tm) / w, model='M1')
        lt, _ = mt.lambda_eff(loop=False)
        say('K-T4-1 (M1): tree lambda_eff = %.10f against the full-running Schur complement %.10f (diff %.1e); kappa = %.5f'
            % (lt, full_schur, abs(lt - full_schur), mt.kappa))
        lam_s_full = c[DM.IDX['tR']] + c[DM.IDX['qR']]
        m3 = DM.Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), math.exp(tr.tm) / w, model='M3', cT=CT['mid'],
                        mT_over_mX=30.0)
        l3, _ = m3.lambda_eff(loop=False)
        ref3 = c[DM.IDX['Phi1']] - ((c[DM.IDX['pi1R']] + c[DM.IDX['pi2R']]) / 2) ** 2 / (lam_s_full - CT['mid'] / 2)
        say('K-T4-1 (M3, m_T = 30|m_X|): tree lambda_eff = %.8f against lam_h - lam_hs^2/(lam_s - c_T/2) = %.8f (rel %.1e)'
            % (l3, ref3, abs(l3 - ref3) / abs(ref3)))
        rec['K1'] = dict(M1_diff=abs(lt - full_schur), M3_rel=abs(l3 - ref3) / abs(ref3),
                         ok=bool(abs(lt - full_schur) < 1e-8 and abs(l3 - ref3) / abs(ref3) < 1e-3))
        # K-T4-2: vector and Goldstone counts
        ev0 = mt.vector_m2(mt.config(0.0, 1.0, 0.0))
        ev1 = mt.vector_m2(mt.config(0.05, 1.0, 0.0))
        nz0, nz1 = int(np.sum(ev0 < 1e-12)), int(np.sum(ev1 < 1e-12))
        wr = float(np.min(np.abs(ev0 - (y[2] / 2) ** 2)))
        V, g, H = mt.potential(mt.config(0.0, 1.0, 0.0))
        es = np.linalg.eigvalsh(H)
        nzs = int(np.sum(np.abs(es) < 1e-9))
        say('K-T4-2: massless vectors at h = 0: %d (12), at h = 0.05 w: %d (9); W_R mass^2 = (g_R/2)^2 matched to %.1e; '
            'scalar zero eigenvalues at h = 0: %d (9 Goldstones + 4 of the massless up doublet = 13)' % (nz0, nz1, wr, nzs))
        rec['K2'] = dict(nz0=nz0, nz1=nz1, wr=wr, zero_scalars=nzs, ok=bool(nz0 == 12 and nz1 == 9 and wr < 1e-10 and nzs == 13))
        # K-T4-0 (b): the fit with c_T = delta = 0 reproduces Test M's central fit
    r0 = run_job('T4.0:central')
    rec['K0b'] = dict(n=r0.get('n'), Mt=r0.get('Mt'),
                      ok=bool('n' in r0 and abs(r0['n'] - NSTAR) < 1e-5 and abs(r0['Mt'] - MT_REC) < 1e-3))
    say('K-T4-0 (b): n* = %s (Test M %.6f), M_t = %s (Test M %.5f) -> %s'
        % (r0.get('n'), NSTAR, r0.get('Mt'), MT_REC, 'PASS' if rec['K0b']['ok'] else 'FAIL'))
    # K-T4-3: mu_m-dependence at Test M's central unknowns (recorded)
    with J.swap_content(M.CONTENTS['LRT']):
        k3 = {}
        for mc in (1.0 / 3.0, 1.0, 3.0):
            cf = dict(cfg); cf['match_c'] = mc; cf['t4_cT'] = 0.0; cf['t4_delta'] = 0.0
            p_tree = C.run_point(u, cf)
            det = DM.delta_at(p_tree['tr'], cf, model='M1')
            cf2 = dict(cf); cf2['t4_delta'] = det['delta']
            p_1l = C.run_point(u, cf2)
            k3['%.3f' % mc] = dict(Mh_tree=p_tree['Mh'], Mh_1loop=p_1l['Mh'], delta=det['delta'])
            say('K-T4-3: match at %.3f m_R: M_h (engine tree) = %.4f, M_h (full running + one loop) = %.4f GeV (delta %+.3e)'
                % (mc, p_tree['Mh'], p_1l['Mh'], det['delta']))
        spr_t = max(v['Mh_tree'] for v in k3.values()) - min(v['Mh_tree'] for v in k3.values())
        spr_1 = max(v['Mh_1loop'] for v in k3.values()) - min(v['Mh_1loop'] for v in k3.values())
        say('K-T4-3: spread over the matching scale: tree %.3f GeV, one loop %.3f GeV' % (spr_t, spr_1))
        rec['K3'] = dict(rows=k3, spread_tree=spr_t, spread_1loop=spr_1, smaller=bool(spr_1 < spr_t))
    rec['ok'] = all(v.get('ok', True) for k, v in rec.items() if isinstance(v, dict) and k != 'K3')
    D.save_json('dt4_controls.json', rec)
    say('\nSUMMARY T4 controls: %s ; %.0f s' % ({k: v.get('ok') for k, v in rec.items() if isinstance(v, dict)},
                                               time.time() - T0))


def label_of(central, variants, nvar):
    """Test M's section 5 rules."""
    if 'error' in central:
        return 'FAIL', 'no n* for the central content', None, None, []
    if not central['consistency']['consistent']:
        return 'INCONCLUSIVE', 'central fit inconsistent', None, None, []
    bad = [k for k, v in variants.items() if 'error' in v or not v['consistency']['consistent']]
    good = {k: v['Mt'] - central['Mt'] for k, v in variants.items() if k not in bad}
    Dth = max((abs(x) for x in good.values()), default=float('nan'))
    if len(bad) > 3:
        return 'INCONCLUSIVE', 'cap exceeded (%d of %d)' % (len(bad), nvar), Dth, None, bad
    if not np.isfinite(Dth) or Dth > 5.0:
        return 'INCONCLUSIVE', 'Delta_th > 5 GeV', Dth, None, bad
    dev = abs(central['Mt'] - MT_EXP)
    bound = 2 * SMT + Dth
    if dev <= bound:
        return ('PASS-SHARP' if Dth <= 1.0 else 'PASS-WEAK'), 'dev %.3f <= bound %.3f' % (dev, bound), Dth, bound, bad
    return 'FAIL', 'dev %.3f > bound %.3f' % (dev, bound), Dth, bound, bad


def collect():
    res = {}
    for p in sorted(D.RESULTS.glob('dt4_job_*.json')):
        d = json.loads(p.read_text(encoding='utf-8'))
        res[d['job']] = d
    say('jobs found: %d' % len(res))
    for job, d in sorted(res.items()):
        if 'error' in d:
            say('  %-14s NO FIT: %s' % (job, d['error']))
        else:
            c = d['consistency']
            say('  %-14s n* %.5f  M_t %.4f  M_h %.4f  delta %+.3e  consistent %s (a %s b %s c %s d %s d\' %s)'
                % (job, d['n'], d['Mt'], d['Mh'], d['delta'], c['consistent'], c['a'], c['b'], c['c'], c['d'], c['d_prime']))
    out = {}
    for grp, varlist in (('T4.P', [k for k in VAR if k != 'central']), ('T4.B', ['W3a', 'W3b']), ('T4.C', ['W1a', 'W1b']),
                         ('T4.T', ['thr', 'edge'])):
        cen_key = '%s:%s' % (grp, 'mid' if grp == 'T4.T' else 'central')
        if cen_key not in res:
            continue
        variants = {v: res['%s:%s' % (grp, v)] for v in varlist if '%s:%s' % (grp, v) in res}
        lab, why, Dth, bound, bad = label_of(res[cen_key], variants, len(varlist))
        shifts = {k: (v['Mt'] - res[cen_key]['Mt']) for k, v in variants.items() if 'error' not in v}
        out[grp] = dict(label=lab, why=why, Delta_th=Dth, bound=bound, excluded=bad, central_Mt=res[cen_key].get('Mt'),
                        central_n=res[cen_key].get('n'), shifts=shifts, n_variants_found=len(variants),
                        n_variants_planned=len(varlist))
        say('\n%s: %s (%s) ; central M_t = %s ; Delta_th = %s ; excluded %s ; variants found %d of %d'
            % (grp, lab, why, res[cen_key].get('Mt'), Dth, bad, len(variants), len(varlist)))
        say('   shifts: %s' % {k: round(v, 3) for k, v in shifts.items()})
    if 'T4.A:central' in res:
        out['T4.A'] = dict(Mt=res['T4.A:central'].get('Mt'), n=res['T4.A:central'].get('n'))
    D.save_json('dt4_collect.json', dict(labels=out, jobs={k: {kk: vv for kk, vv in v.items() if kk != 'history'}
                                                            for k, v in res.items()}))
    say('\nSUMMARY T4: %s' % {k: v.get('label') for k, v in out.items()})


def m3limit():
    """recorded diagnostic (not a control): the M3 tree check of K-T4-1 against the heavy-triplet formula as m_T grows."""
    DM.install()
    with J.swap_content(M.CONTENTS['LRT']):
        u0, Mt0 = M.content_guess('LRT', log=say)
        state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
        s = M.q_at(NSTAR, {}, state, (np.array(u0, float), Mt0))
        pt = s['point']; tr = pt['tr']; cfg = dict(pt['cfg'])
        y, c, w = DM.point_couplings(tr, cfg)
        lam_s_full = c[DM.IDX['tR']] + c[DM.IDX['qR']]
        ref3 = c[DM.IDX['Phi1']] - ((c[DM.IDX['pi1R']] + c[DM.IDX['pi2R']]) / 2) ** 2 / (lam_s_full - CT['mid'] / 2)
        rows = {}
        for r in (8.0, 15.0, 30.0, 60.0, 120.0, 240.0):
            m3 = DM.Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), math.exp(tr.tm) / w, model='M3', cT=CT['mid'],
                            mT_over_mX=r)
            l3, _ = m3.lambda_eff(loop=False)
            rows[r] = dict(lam=l3, rel=(l3 - ref3) / abs(ref3))
            say('  m_T = %6.1f |m_X|: tree lambda_eff = %.9f ; heavy-limit formula %.9f ; rel diff %+.3e ; x (m_T/30|m_X|)^2 = %+.3e'
                % (r, l3, ref3, rows[r]['rel'], rows[r]['rel'] * (r / 30.0) ** 2))
    D.save_json('dt4_m3limit.json', rows)


if __name__ == '__main__':
    args = sys.argv[1:]
    if not args:
        say('no job given'); sys.exit(1)
    for a in args:
        if a == 'controls':
            controls()
        elif a == 'collect':
            collect()
        elif a == 'm3limit':
            m3limit()
        else:
            DM.machinery(log=say)
            try:
                run_job(a)
            except Exception as ex:                  # run 2: a failed job is recorded and the process goes on
                import traceback
                traceback.print_exc()
                say('  JOB FAILED %s: %s' % (a, ex))
                D.save_json('dt4_job_%s.json' % a.replace(':', '_').replace('.', ''),
                            dict(job=a, setup=job_setup(a), error='job failed: %s' % ex))
    say('done, %.0f s' % (time.time() - T0))
