"""bau_delta_run.py -- the (delta, m_1) grid of Test BAU-D (frozen protocol SR/RESULTS_2026-09-30_testBAU-D_delta_floor.md,
sec. 1-2).  Run after bau_delta_controls.py: python bau_delta_run.py --run N.

Phase A: stage 1, 112 jobs (56 cells x H1, H2), each evaluating the seeds of both histories that lie in its cell.
Phase A2: every known point, evaluated in the other history.
Phase B: cross-history points, then boundary points; the leading candidates.
Phase C: stage 2 on every leading candidate (independent seeds, one size step more).
Phase D: cross-history points, then boundary points, of everything new.
Then the final cell statuses, the reliability gate, the decisive, primary and strict readings, the rule-variant floors
(reported) and the verdict line."""
import os
import sys
import json
import math
import time
import multiprocessing

import bau_delta_common as D
from bau_delta_common import B, np, say, hdr

H = D.HISTS
ABBR = {'PASS': 'P', 'FINE-TUNED-ONLY': 'FT', 'FAIL': 'F', 'EMPTY': 'E', 'SEARCH-LIMITED': 'SL',
        'THEORY-LIMITED': 'TL', 'NOT-CERTIFIED': 'NC', None: '-'}
RV = dict(HIER10=dict(hier_key='hierarchical_alt'), TUNE100=dict(tune=B.TUNE_ALT), SEQ=dict(seq=True))


def cost(task):
    idx, stage, j, k, hist, sizes, synth, points = task
    return (k + 1) * (1.4 if hist == 'H1' else 1.0) + (4.0 if k == 0 else 0.0)


def meV(x):
    if x is None:
        return '-'
    if math.isinf(x):
        return '>6.5' if x > 0 else '-inf'
    return '%.3g' % (x * 1e3)


def run_searches(ctx, pool, tasks, ckpt, phase):
    results, failed = {}, []
    t0 = time.time()
    for idx, res, summary, extra, evals, lines, secs in pool.imap_unordered(D.run_search_job,
                                                                           sorted(tasks, key=lambda t: -cost(t))):
        t = tasks[idx]
        hdr('%s: stage %d D%d M%d -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
            % (phase, t[1], t[2], t[3], t[4], idx, secs, len(results) + len(failed) + 1, len(tasks), time.time() - t0))
        for ln in lines:
            say(ln)
        if res is None:
            failed.append(idx)
        else:
            results[idx] = dict(res=res, summary=summary, extra=extra, evals=evals)
        with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
            fh.write(json.dumps(B._jsonable(dict(phase=phase, idx=idx, stage=t[1], j=t[2], k=t[3], history=t[4],
                                                 seconds=secs, failed=res is None, lines=lines, summary=summary,
                                                 extra=extra, evals=evals, res=res))) + '\n')
    if failed:
        line = 'Test BAU-D: INCOMPLETE (%s: %d job(s) failed: %s)' % (phase, len(failed), ', '.join(
            'stage %d D%d M%d %s' % (tasks[i][1], tasks[i][2], tasks[i][3], tasks[i][4]) for i in sorted(failed)))
        hdr(line)
        D.save(ctx, dict(verdict_line=line, failed=sorted(failed), phase=phase), compact=True)
        B.abort(line, code=4)
    return results


def run_points(pool, tasks, ev, label, ckpt, store):
    if not tasks:
        say('%s: no point to evaluate' % label)
        return
    t0 = time.time()
    n_acc = n_str = n_err = 0
    for idx, e in pool.imap_unordered(D.run_point_job, tasks):
        t = tasks[idx]
        ev[(t[3], t[1], t[2])]['points'].append(e)
        rec = dict(label=label, history=t[3], j=t[1], k=t[2], tag=t[6], rec=D.compact(e))
        store.append(rec)
        n_acc += int(bool(e.get('accepted')))
        n_str += int(D.is_strict(e))
        n_err += int(bool(e.get('eval_error')))
        if D.reaching(e) or e.get('eval_error'):
            say('%s: D%d M%d %s (%s): accepted %s, strict %s, R_hi %s%s'
                % (label, t[1], t[2], t[3], t[6], e.get('accepted'), D.is_strict(e), e.get('R_hi'),
                   ' ; ERROR ' + e['eval_error'] if e.get('eval_error') else ''))
    with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
        fh.write(json.dumps(B._jsonable(dict(phase=label, points=[r for r in store if r['label'] == label]))) + '\n')
    say('%s: %d points evaluated in %.0f s: accepted %d, strict %d, errors %d'
        % (label, len(tasks), time.time() - t0, n_acc, n_str, n_err))


def strict_records(key, ev, **kw):
    return [e for e in ev[key]['points'] if D.is_strict(e, **kw)]


def lowest_detail(recs, T_c):
    """recs: [(record, k)]."""
    if not recs:
        return None
    e, k = min(recs, key=lambda x: D.clamp_m1(x[0]['ml'], x[1]))
    zd = D.z_dom(e, T_c)
    src = ('stage %d' % e['stage']) if e.get('stage') is not None else e.get('tag')
    u = e.get('u') or [0.5] * 8
    return dict(ml=D.clamp_m1(e['ml'], k), ml_raw=e['ml'], Sigma=e['Sigma'], mbb=e['mbb'],
                delta_deg=math.degrees(e['delta']), s23=e['s23'], cls=int(e['cls']), vt=e['sgn'] * e['avt'],
                z_dom=zd, R_lo=e['R_lo'], source=src, origin=e.get('origin'),
                u_edge=bool(min(u[D.I_LM], u[D.I_DELTA]) <= D.EDGE_TOL or max(u[D.I_LM], u[D.I_DELTA]) >= 1 - D.EDGE_TOL))


def main():
    if D.DRY != D.SYNTH:
        print('ABORT: BAU_D_DRY and BAU_D_SYNTH must be set together (development) or both unset (the run)', flush=True)
        sys.exit(6)
    ctx = D.startup('run')
    D.require_controls(ctx)
    recpts = D.recorded_points()
    if D.SYNTH and os.environ.get('BAU_D_SYNTH_NOREC') == '1':
        recpts = []
        say('SYNTHETIC development run without the recorded T0 points (BAU_D_SYNTH_NOREC=1)')
    nopts = D.SYNTH and os.environ.get('BAU_D_SYNTH_NOPOINTS') == '1'
    if nopts:
        say('SYNTHETIC development run without cross-history and boundary points (BAU_D_SYNTH_NOPOINTS=1)')
    seeds = D.load_seeds(recpts)
    known = D.load_known(recpts)
    spts = D.seed_points(seeds)
    kcross = D.known_cross_points(recpts)
    say('seeds (sec. 1.3): %d%s' % (len(seeds), ' -- evaluated on the SYNTHETIC card (not T0 quantities)'
                                    if D.SYNTH else ''))
    for (h, j, k), s in sorted(seeds.items()):
        say('  %s D%d M%d: %-17s recorded m1 %.6e eV, delta %.3f deg, s23^2 %.4f, class %d, R_lo %.4g'
            % (h, j, k, s['source'], s['rec']['ml'], s['rec']['delta_deg'], s['rec']['s23'], s['cls'], s['rec']['R_lo']))
    say('known points (sec. 1.3): %d points in %d cells' % (len(recpts), len(known)))
    for (j, k), d in sorted(known.items()):
        say('  D%d M%d: H1 %d (max R_hi %s), H2 %d (max R_hi %s)'
            % (j, k, len(d['H1']), '%.3g' % max(d['H1']) if d['H1'] else '-', len(d['H2']),
               '%.3g' % max(d['H2']) if d['H2'] else '-'))
    ev = {(h, j, k): dict(s1=None, s2=None, points=[], search_points=[],
                          known_same=list(known.get((j, k), {}).get(h, [])), nonempty=False)
          for h in H for j, k in D.cells()}
    jobs, pts_store, done = {}, [], set()
    ckpt = D.OUT / ('bau_delta_run_run%d_checkpoint.jsonl' % ctx['run'])
    say('per-job checkpoint: %s' % ckpt.name)
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % D.NPROC)
    with mpc.Pool(D.NPROC) as pool:
        tabs = B.build_tables(pool)
    with mpc.Pool(D.NPROC, initializer=D.worker_init, initargs=(tabs,)) as pool:
        # ---- phase A: stage 1 with the seeds ---------------------------------------------------------------------
        tasks = []
        for h in H:
            for j, k in D.cells():
                tasks.append((len(tasks), 1, j, k, h, D.TINY if D.SYNTH else D.sizes_for(k, 1), D.SYNTH,
                              spts.get((j, k), [])))
        say('phase A: %d stage-1 jobs in a pool of %d worker processes%s'
            % (len(tasks), D.NPROC, ' -- SYNTHETIC development run' if D.SYNTH else ''))
        resA = run_searches(ctx, pool, tasks, ckpt, 'phase A')
        for idx, v in resA.items():
            _, _, j, k, h, _, _, pts = tasks[idx]
            key = (h, j, k)
            ev[key]['s1'] = v['summary']['label']
            for e in v['res']['exact']:
                e['stage'], e['origin'] = 1, h
            ev[key]['search_points'] += v['res']['exact']
            ev[key]['points'] += v['res']['exact'] + v['evals']
            for pt in pts:
                done.add(D.point_key(h, j, k, pt['u'], pt['cls']))
            jobs['1|D%d M%d|%s' % (j, k, h)] = v
        D.update_nonempty(ev, known)
        # ---- phase A2: every known point in the other history -----------------------------------------------------
        hdr('phase A2: the known points, evaluated in the other history')
        ta = []
        for ht, j, k, pt in kcross:
            key = D.point_key(ht, j, k, pt['u'], pt['cls'])
            if key in done:
                continue
            done.add(key)
            ta.append((len(ta), j, k, ht, pt['u'], pt['cls'], pt['tag'], D.SYNTH, pt['origin']))
        run_points(pool, ta, ev, 'phase A2', ckpt, pts_store)
        # the invariant of sec. 0.3: every known point is accepted in the other history (checked in the real run)
        a2 = [x for x in pts_store if x['label'] == 'phase A2']
        bad = [x for x in a2 if not x['rec'].get('accepted') and not x['rec'].get('eval_error')]
        say('phase A2: %d of %d known points accepted in the other history, %d evaluation errors, %d not accepted'
            % (sum(1 for x in a2 if x['rec'].get('accepted')), len(a2),
               sum(1 for x in a2 if x['rec'].get('eval_error')), len(bad)))
        a2_check = dict(n=len(a2), not_accepted=len(bad), history_dependent=0, not_reproduced=0)
        if bad and not D.SYNTH:
            tb = [(i, x['j'], x['k'], x['rec']['origin'], x['rec']['u'], x['rec']['cls'], 'own-history check',
                   D.SYNTH, x['rec']['origin']) for i, x in enumerate(bad)]
            for idx, e in pool.imap_unordered(D.run_point_job, tb):
                if e.get('accepted'):
                    a2_check['history_dependent'] += 1
                else:
                    a2_check['not_reproduced'] += 1
            say('phase A2 invariant check: %d accepted in their own history but not in the other (history-dependent '
                'acceptance), %d accepted in neither (not reproduced in the cell chart)'
                % (a2_check['history_dependent'], a2_check['not_reproduced']))
            if a2_check['history_dependent']:
                line = 'Test BAU-D: BROKEN (acceptance depends on the history at %d known point(s))' \
                    % a2_check['history_dependent']
                hdr(line)
                D.save(ctx, dict(verdict_line=line, a2_check=a2_check), compact=True)
                B.abort(line, code=4)
        D.update_nonempty(ev, known)
        # ---- phase B: cross-history points, then boundary points; leading candidates ------------------------------
        hdr('phase B: cross-history points, then boundary points')
        run_points(pool, [] if nopts else D.cross_tasks(ev, done, D.SYNTH), ev, 'phase B cross', ckpt, pts_store)
        D.update_nonempty(ev, known)
        run_points(pool, [] if nopts else D.boundary_tasks(ev, done, D.SYNTH), ev, 'phase B boundary', ckpt,
                   pts_store)
        D.update_nonempty(ev, known)
        lead, prefixes = D.leading_candidates(ev)
        say('phase B: %d leading candidates: %s' % (len(lead), ', '.join('%s D%d M%d' % x for x in lead)))
        # ---- phase C: stage 2 ------------------------------------------------------------------------------------
        tasks2 = [(i, 2, j, k, h, D.TINY if D.SYNTH else D.sizes_for(k, 2), D.SYNTH, [])
                  for i, (h, j, k) in enumerate(lead)]
        resC = run_searches(ctx, pool, tasks2, ckpt, 'phase C') if tasks2 else {}
        for idx, v in resC.items():
            _, _, j, k, h = tasks2[idx][:5]
            key = (h, j, k)
            ev[key]['s2'] = v['summary']['label']
            for e in v['res']['exact']:
                e['stage'], e['origin'] = 2, h
            ev[key]['search_points'] += v['res']['exact']
            ev[key]['points'] += v['res']['exact']
            jobs['2|D%d M%d|%s' % (j, k, h)] = v
        D.update_nonempty(ev, known)
        # ---- phase D: cross-history points, then boundary points, of everything new ------------------------------
        hdr('phase D: cross-history points, then boundary points')
        run_points(pool, [] if nopts else D.cross_tasks(ev, done, D.SYNTH), ev, 'phase D cross', ckpt, pts_store)
        D.update_nonempty(ev, known)
        run_points(pool, [] if nopts else D.boundary_tasks(ev, done, D.SYNTH), ev, 'phase D boundary', ckpt,
                   pts_store)
        D.update_nonempty(ev, known)

    # ---- final statuses, reliability, readings (sec. 1.4, 2) ---------------------------------------------------------
    st = {key: D.cell_status(ev[key], key[2]) for key in ev}
    prim = {h: [[st[(h, j, k)] for k in range(D.NK)] for j in range(D.NJ)] for h in H}
    rel = D.reliability(ev, prefixes)
    strict = {h: (D.voided(prim[h]) if rel[h]['misses'] > 0 else prim[h]) for h in H}
    dec = {h: (D.voided(prim[h]) if rel[h]['gate'] else prim[h]) for h in H}
    try:
        agg = D.aggregate(dec)
        agg_p = D.aggregate(prim)
        agg_s = D.aggregate(strict)
    except AssertionError as err:
        line = 'Test BAU-D: BROKEN (%s)' % err
        hdr(line)
        D.save(ctx, dict(verdict_line=line, statuses={'%s|D%d|M%d' % key: s for key, s in st.items()}), compact=True)
        B.abort(line, code=4)
    if not all(any(st[(h, j, k)]['p'] is not None for j, k in D.cells()) for h in H):
        line = 'Test BAU-D: BROKEN (a history has no strict pass although its seeds are strict passes)'
        hdr(line)
        D.save(ctx, dict(verdict_line=line), compact=True)
        B.abort(line, code=4)
    rv = {}
    for name, kw in RV.items():
        g = {h: [[dict(dec[h][j][k], p=min([D.clamp_m1(e['ml'], k) for e in strict_records((h, j, k), ev, **kw)],
                                          default=None),
                      p_robust=min([D.clamp_m1(e['ml'], k) for e in strict_records((h, j, k), ev, **kw)
                                    if e['R_lo'] >= 3 * B.R_THR], default=None))
                  for k in range(D.NK)] for j in range(D.NJ)] for h in H}
        a = D.aggregate(g)
        rv[name] = {h: dict(label=a['per'][h]['label'], tier=a['per'][h]['tier'], desi=a['per'][h]['desi'])
                    for h in H}
    n_neg = sum(1 for key in ev for e in strict_records(key, ev) if e['sgn'] < 0)
    columns = {}
    for h in H:
        T_c = B.HISTORIES[h]['T_c']
        columns[h] = []
        for j in range(D.NJ):
            c, p, ks = agg['per'][h]['cols'][j]
            recs = [(e, k) for k in range(D.NK) for e in strict_records((h, j, k), ev)]
            columns[h].append(dict(delta_bin=D.DELTA_BINS[j], c=c, p=p, kstar=ks, Sigma_c=D.sigma_of(c),
                                   Sigma_p=D.sigma_of(p), lowest=lowest_detail(recs, T_c),
                                   lowest_robust=lowest_detail([x for x in recs if x[0]['R_lo'] >= 3 * B.R_THR], T_c),
                                   lowest_interior=lowest_detail([x for x in recs if (D.z_dom(x[0], T_c) or 99) < 2.9],
                                                                 T_c),
                                   desi=agg['per'][h]['desi'][j]))

    # ---- report ------------------------------------------------------------------------------------------------------
    for h in H:
        per = agg['per'][h]
        hdr('%s: final cell statuses (rows: m_1 bins; columns: delta bins D_0 ... D_7)%s'
            % (h, ' -- RELIABILITY GATE FIRED: exclusions voided in the decisive reading' if rel[h]['gate'] else ''))
        say('  %-24s %s' % ('delta bins (deg)', ' '.join('%-10s' % ('%d-%d' % b) for b in D.DELTA_BINS)))
        for k in range(D.NK):
            lo, hi = D.M1_BINS[k]
            say('  M%d [%s, %s] meV  %s' % (k, meV(lo), meV(hi), ' '.join(
                '%-10s' % ('%s%s%s' % (ABBR[st[(h, j, k)]['label']], '(x)' if st[(h, j, k)]['excluded'] else '',
                                       '!' if D.overturned(ev[(h, j, k)]) else ''))
                for j in range(D.NJ))))
        say('  (x) excluded before the gate ; ! a stage-1 exclusion overturned (contradicted, or FAIL/EMPTY mixed)')
        for j in range(D.NJ):
            say('  D%d stage labels by m_1 bin (stage 1/stage 2): %s' % (j, ' '.join(
                '%s/%s' % (ABBR[ev[(h, j, k)]['s1']], ABBR[ev[(h, j, k)]['s2']]) for k in range(D.NK))))
        for j in range(D.NJ):
            col = columns[h][j]
            low = col['lowest']
            say('  D%d [%d, %d] deg: certified edge %s meV (Sigma %s meV), lowest strict %s meV (Sigma %s meV)%s ; '
                'lowest robust %s ; lowest interior %s ; DESI %s%s'
                % (j, D.DELTA_BINS[j][0], D.DELTA_BINS[j][1], meV(col['c']), meV(col['Sigma_c']), meV(col['p']),
                   meV(col['Sigma_p']),
                   (' at delta %.1f deg, s23^2 %.3f, class %d, vt %.2e GeV, z_start %s, R_lo %.3g, from %s (found in %s)%s'
                    % (low['delta_deg'], low['s23'], low['cls'], low['vt'],
                       '%.3f' % low['z_dom'] if low['z_dom'] is not None else '-', low['R_lo'], low['source'],
                       low['origin'], ', on a chart edge' if low['u_edge'] else '')) if low else '',
                   meV(col['lowest_robust']['ml']) if col['lowest_robust'] else '-',
                   meV(col['lowest_interior']['ml']) if col['lowest_interior'] else '-', col['desi'],
                   ' ; no strict pass below 6.5 meV, higher m_1 not scanned in this bin' if math.isinf(col['p']) else ''))
        r = rel[h]
        say('  %s reliability: leading candidates overturned %d of %d (r = %.2f), last cells %d of %d (r_last = %.2f), '
            'gate %s ; stage-1 exclusions: tested %d, overturned %d'
            % (h, r['n_overturned'], r['n_lead'], r['r'], r['n_last_overturned'], r['n_last'], r['r_last'],
               'FIRED' if r['gate'] else 'passed', r['tested'], r['misses']))
        w = per['wit']
        if per['label'] == 'DELTA-DEPENDENT':
            say('  %s decisive: %s/%s ; witnesses D%d (edge %s meV) vs D%d (pass %s meV), gap %.2f meV ; robust D%d, gap '
                '%.2f meV ; MAJOR pairs %s' % (h, per['label'], per['tier'], w['j_hi'], meV(per['cols'][w['j_hi']][0]),
                                              w['j_lo'], meV(per['cols'][w['j_lo']][1]), w['gap'] * 1e3,
                                              w['j_lo_robust'], w['gap_robust'] * 1e3, w['pairs'][:12]))
        else:
            say('  %s decisive: %s' % (h, per['label']))
    hdr('primary (before the gate), strict reading and rule variants (reported only)')
    for h in H:
        for nm, a in (('primary', agg_p), ('strict', agg_s)):
            say('  %s %s reading: %s%s, DESI %s' % (h, nm, a['per'][h]['label'],
                                                    '/' + a['per'][h]['tier'] if a['per'][h]['tier'] else '',
                                                    a['per'][h]['desi']))
        for name in RV:
            say('  %s RV-%s: %s%s, DESI %s' % (h, name, rv[name][h]['label'],
                                              '/' + rv[name][h]['tier'] if rv[name][h]['tier'] else '',
                                              rv[name][h]['desi']))
    p1, p2 = agg['per']['H1'], agg['per']['H2']

    def wtxt(per):
        if per['label'] != 'DELTA-DEPENDENT':
            return '-'
        w = per['wit']
        return ('D%d edge %s meV vs D%d pass %s meV, gap %.2f meV (robust D%d, %.2f meV)'
                % (w['j_hi'], meV(per['cols'][w['j_hi']][0]), w['j_lo'], meV(per['cols'][w['j_lo']][1]),
                   w['gap'] * 1e3, w['j_lo_robust'], w['gap_robust'] * 1e3))

    def rtxt(h):
        r = rel[h]
        return '%s r %d/%d, last %d/%d, gate %s, tested %d, overturned %d' % (
            h, r['n_overturned'], r['n_lead'], r['n_last_overturned'], r['n_last'], 'FIRED' if r['gate'] else 'passed',
            r['tested'], r['misses'])
    line = ('Test BAU-D: floor(delta) [H1 %s%s, H2 %s%s]%s; witnesses H1 %s, H2 %s; global edge H1 [%s, %s] meV, H2 '
            '[%s, %s] meV; lowest strict pass by delta bin H1 [%s] meV, H2 [%s] meV; certified edge by delta bin H1 [%s] '
            'meV, H2 [%s] meV; DESI by delta bin H1 %s, H2 %s (T in both: %s; C in both: %s); reliability %s; %s; primary '
            'reading [H1 %s, H2 %s]; strict reading [H1 %s, H2 %s]; vt < 0 strict passes %d'
            % (p1['label'], '/' + p1['tier'] if p1['tier'] else '', p2['label'], '/' + p2['tier'] if p2['tier'] else '',
               (', ROBUST (common pairs %s)' % ', '.join('D%d>D%d' % pr for pr in agg['common_pairs'][:6])
                if agg['robust'] and agg['common_pairs'] else (', ROBUST' if agg['robust'] else '')),
               wtxt(p1), wtxt(p2), meV(p1['edge'][0]), meV(p1['edge'][1]),
               meV(p2['edge'][0]), meV(p2['edge'][1]), ', '.join(meV(p) for _, p, _ in p1['cols']),
               ', '.join(meV(p) for _, p, _ in p2['cols']), ', '.join(meV(c) for c, _, _ in p1['cols']),
               ', '.join(meV(c) for c, _, _ in p2['cols']), p1['desi'], p2['desi'],
               ','.join('D%d' % j for j in agg['t_both']) or 'none', ','.join('D%d' % j for j in agg['c_both']) or 'none',
               rtxt('H1'), rtxt('H2'), agg_p['per']['H1']['label'], agg_p['per']['H2']['label'],
               agg_s['per']['H1']['label'], agg_s['per']['H2']['label'], n_neg))
    prec = sum(v['extra'].get('n_precision_fallback', 0) for v in jobs.values())
    if prec:
        line += '; precision fallback at %d exact point(s)' % prec
    errs = sum(1 for key in ev for e in ev[key]['points'] if e.get('eval_error'))
    if errs:
        line += '; evaluation errors at %d recorded, cross-history or boundary point(s)' % errs
    if D.SYNTH:
        line += ' -- SYNTHETIC development run (not T0)'
    hdr(line)
    evsum = {'%s|D%d|M%d' % key: dict(s1=v['s1'], s2=v['s2'], n_points=len(v['points']),
                                      n_accepted=sum(1 for e in v['points'] if e.get('accepted')),
                                      n_known_same=len(v['known_same']),
                                      known_same_max=max(v['known_same'], default=None), nonempty=v['nonempty'],
                                      contradicted=D.contradicted(v), overturned=D.overturned(v), tested=D.tested(v),
                                      status=st[key])
             for key, v in sorted(ev.items())}
    D.save(ctx, dict(verdict_line=line, labels={h: agg['per'][h]['label'] for h in H},
                     tiers={h: agg['per'][h]['tier'] for h in H}, witnesses={h: agg['per'][h]['wit'] for h in H},
                     robust=agg['robust'], common_pairs=agg['common_pairs'], columns=columns,
                     desi={h: agg['per'][h]['desi'] for h in H}, t_both=agg['t_both'], c_both=agg['c_both'],
                     global_edge={h: agg['per'][h]['edge'] for h in H}, reliability=rel,
                     primary_reading={h: dict(label=agg_p['per'][h]['label'], tier=agg_p['per'][h]['tier'],
                                              desi=agg_p['per'][h]['desi']) for h in H},
                     strict_reading={h: dict(label=agg_s['per'][h]['label'], tier=agg_s['per'][h]['tier'],
                                             desi=agg_s['per'][h]['desi']) for h in H},
                     rule_variants=rv, n_vt_neg=n_neg, leading_candidates=lead, a2_check=a2_check,
                     prefixes={'%s|D%d' % key: ks for key, ks in prefixes.items()}, evidence=evsum,
                     seeds={'%s|D%d|M%d' % key: s for key, s in seeds.items()},
                     known={'D%d|M%d' % key: d for key, d in known.items()}, points=pts_store, synthetic=D.SYNTH,
                     jobs={key: dict(summary=v['summary'], extra=v['extra'], stats=v['res']['stats'],
                                     exact=[D.compact(e) for e in v['res']['exact']],
                                     evals=[D.compact(e) for e in v['evals']]) for key, v in sorted(jobs.items())}),
           compact=True)


if __name__ == '__main__':
    main()
