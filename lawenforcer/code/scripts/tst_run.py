"""tst_run.py -- Test S-nu-T, the run (protocol secs. 2-3 and 7).  Run after tst_controls.py: python tst_run.py --run N.

Stages, in one pool of worker processes (the kappa tables built first, once):
  R0     grid point 3 alone, at the frozen tail threshold z = 3: Test S-nu's eight cone jobs (Test BAU-L's four cone cards,
         both histories, through Test S-nu's M_WR rebinding and this test's tail rebinding), compared with Test S-nu run
         1's checkpoint (every exact point, the scan statistics and the strict counts; 1e-12 relative, expected 0).  A
         failure gives "Test S-nu-T: INCONCLUSIVE (controls: R0 ...)" and nothing else runs.
  A      design A: Test S-nu run 1's 42 carriers (sigma >= sigma_hi; 17 cell entries at their grid point, 25 fixed points
         at M*) re-evaluated exactly at the tail thresholds 3 (the reproduction column), 2.9, 3/1.4, 2 and 1, and with the
         starting temperatures moved by x/2, x/1.4, x1.4, x2 (classification held).  A stage-A worker that does not
         restore its state, a z = 3 evaluation that does not reproduce the record, a failed deduction check, or a carrier
         whose recomputed sigma differs from the recorded one gives "Test S-nu-T: INCONCLUSIVE (controls: stage A |
         reproduction | deduction | sigma ...)".
  B      design B: the re-search: Test S-nu's grid stage at grid points 2-7 with the tail threshold z = 2 (decisive) and
         z = 1 (recorded).  A failed job at z = 2 gives "Test S-nu-T: INCOMPLETE (...)"; at z = 1 it is recorded.
  S      the decisive stage at each threshold (main process): tsn_run.decisive_stage on the strict passes (the cells and
         the link classification, sigma at M_k), the fixed-point search with every evaluation at the threshold, the
         carriers that stay strict, Test S's rule on the union (a FULL reported as OVERLAP), the head (EDGE-ROBUST /
         EDGE-DEPENDENT / INCONCLUSIVE), the flags, the qualifier of protocol sec. 3.3, the verdict line and the record.

Development (pre-freeze only): TST_DRY=1 TST_SYNTH=1 [TST_SYNTH_GRID=k,...] [TST_SYNTH_Z=z,...] [TST_SYNTH_EMPTY=1|B]
[TST_SYNTH_R0_FAIL=1] [TST_SYNTH_REPRO_FAIL=1] [TST_SYNTH_JOB_FAIL=j] [TST_SYNTH_FP_ERROR=1] [TST_SYNTH_A_ERROR=1] --
synthetic texture, tiny sizes, R0 against Test S-nu's synthetic dry run 14, synthetic carriers and pins; a coverage pass of
the decisive stage with a relaxed predicate (accepted, R_hi > 0) is added and recorded; outputs only in
SR/notes/test_s_nu_tail_2026-10-14/dry/.  tst_run.py refuses TST_DRY without TST_SYNTH."""
import sys
import json
import math
import time
import pathlib
import traceback
import multiprocessing

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tst_common as S  # noqa: E402

B, L, T, N, NR, R, np = S.B, S.L, S.T, S.N, S.NR, S.R, S.np
say, hdr = S.say, S.hdr
TAG = ' (SYNTHETIC DRY RUN, NOT PHYSICS)' if S.SYNTH else ''


def run_stage(pool, tasks, results_by_z, failed, ckpt, label, t_all):
    """The cone jobs of one stage (tst_job: the tail rebinding around Test S-nu's tsn_job), longest first; every job is
    appended to the checkpoint; a job is usable iff it returned a result and every restoration holds."""
    by_id = {t[0]: t for t in tasks}
    order = sorted(tasks, key=lambda t: -N.job_cost(t[:4]))
    t0 = time.time()
    n = 0
    for jid, k, res, summary, extra, lines, secs, restored, z in pool.imap_unordered(S.tst_job, order):
        n += 1
        t = by_id[jid]
        _, name, hist = N.result_key(t[:4])
        hdr('%s: k%d (M_WR %.4e GeV) z_tail %g %s -- %s  [job %d, %.0f s ; %d of %d ; stage %.0f s ; wall %.0f s]'
            % (label, k, t[2]['M'], z, name, hist, jid, secs, n, len(tasks), time.time() - t0, time.time() - t_all))
        for ln in lines:
            say(ln)
        good = (res is not None) and restored.get('mwr') and restored.get('baul') and restored.get('tail')
        if not good:
            why = 'job failed' if res is None else 'state not restored (%s)' % restored
            failed.append(dict(jid=jid, k=k, z=z, card=name, history=hist, why=why))
            say('  JOB NOT USABLE: %s' % why)
        else:
            results_by_z.setdefault(z, {})[(k, name, hist)] = dict(res=res, summary=summary, extra=extra, seconds=secs,
                                                                   jid=jid)
        with open(ckpt, 'a', encoding='ascii', errors='replace', newline='\n') as fh:
            fh.write(json.dumps(N._jsonable(dict(jid=jid, k=k, z=z, M_WR=t[2]['M'], card=name, history=hist, seconds=secs,
                                                  failed=not good, restored=restored, lines=lines, summary=summary,
                                                  extra=extra, res=res))) + '\n')
    return time.time() - t0


def job_record(results_by_z):
    out = {}
    for z, results in sorted(results_by_z.items()):
        for (k, name, hist), v in sorted(results.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
            out['z%g|k%d|%s|%s' % (z, k, name, hist)] = dict(summary=v['summary'], extra=v['extra'],
                                                              stats=v['res']['stats'], n_exact=len(v['res']['exact']),
                                                              seconds=v['seconds'], jid=v['jid'])
    return out


def design_a(pool, carriers, synth):
    """Stage A: every carrier at the thresholds of Z_A and the temperature factors of X_A2 (tst_eval in the pool)."""
    tasks = S.design_a_tasks(carriers, synth, force_dec_error=(synth and S.SYNTH_A_ERROR))
    t0 = time.time()
    ares, restored = {}, True
    for eid, r, secs in pool.imap_unordered(S.tst_eval, tasks):
        ares[tuple(eid)] = r
        restored &= bool(r.get('restored'))
    A = S.summarise_design_a(carriers, ares)
    A['restored'] = restored
    A['seconds'] = time.time() - t0
    A['n_evaluations'] = len(tasks)
    say('  stage A: %d evaluations of %d carriers (%.0f s) ; every worker restored %s ; evaluation errors %d (per '
        'threshold column %s ; temperature columns %d)%s'
        % (len(tasks), len(carriers), A['seconds'], restored, len(A['errors']), A['n_errors_z'], A['n_errors_x'],
           ' -- TST_SYNTH_A_ERROR (development): the decisive column raises' if (synth and S.SYNTH_A_ERROR) else ''))
    say('  reproduction (z = 3, x = 1): %s ; max relative deviation %.3e ; mismatches %s'
        % ('PASS' if A['repro']['ok'] else 'FAIL', A['repro']['max_dev'], A['repro']['bad'][:4]))
    for key in ['%.6g' % z for z in S.Z_A]:
        a = A['z'][key]
        say('  z_tail %-8s carriers strict %d of %d (sigma >= sigma_hi %d, sigma max %s) ; tail set unchanged %d ; '
            'deduction check %s ; evaluation errors %d'
            % (key, a['n_strict'], a['n'], a['n_strict_ge_hi'], S.fmt(a['sigma_max_strict']), a['n_unchanged'],
               'PASS' if a['deduction_bad'] == 0 else 'FAIL (%d)' % a['deduction_bad'], a['n_errors']))
    for key in ['%.6g' % x for x in S.X_A2]:
        a = A['x'][key]
        say('  temperatures x %-8s carriers strict (classification held) %d of %d ; classification moved %d ; evaluation '
            'errors %d' % (key, a['n_strict'], a['n'], a['classification_moved'], a['n_errors']))
    tl = A['temperature']
    say('  temperature labels (Test BAU-E\'s rule on the carriers with sigma >= sigma_hi): %s ; overall (some carrier in '
        'either history) %s (strict at x/1.4, x1, x1.4: %d of %d ; at all five factors: %d)'
        % (', '.join('%s %s (%d of %d)' % (h, v['label'], v['n_primary'], v['n']) for h, v in tl['by_history'].items()),
           tl['label'], tl['n_primary'], tl['n'], tl['n_all']))
    for c in carriers:
        cells = []
        for z in S.Z_A:
            r = ares.get((c['i'], 'z', z), {})
            cells.append('z%g:%s' % (z, ('S' if r.get('strict') else '-') if r.get('ok') else 'E'))
        for x in S.X_A2:
            r = ares.get((c['i'], 'x', x), {})
            cells.append('x%.3g:%s' % (x, ('S' if r.get('strict') else '-') if r.get('ok') else 'E'))
        r3 = ares.get((c['i'], 'z', S.Z_FROZEN), {})
        say('    carrier %2d %-4s k%d %-10s %-3s M_WR %.4e sigma %8.4g z_dom %s R_lo %s : %s'
            % (c['i'], c['kind'], c['k'], c['card'], c['hist'], c['M_eval'], c['sigma'], S.fmt(r3.get('z_dom'), '%.5f'),
               S.fmt(r3.get('R_lo')), ' '.join(cells)))
    return A, ares


def decisive_at(pool, z, results, ks, G, pins, chains, E, s1_pass, card_holds, carriers, ares, synth, empty, empty_car):
    """The decisive stage at one tail threshold z: the entries, cells and sigma (tsn_run.decisive_stage), the fixed-point
    search under z, the carriers that stay strict under z, Test S's rule on the union (a FULL reported as OVERLAP with
    the FULL condition recorded, referee S2), the errors (search errors, detail disagreements and the carriers' stage-A
    evaluation errors at this threshold, referee S1), the head, the flags (CELL-ONLY and Test S-nu's two FIXED-POINT
    flags, referee S4) and the producer z_start profile of the strict passes of stage B (referee S5)."""
    chain, corner = chains['primary']
    out = {}
    sets = [('decisive', N.strict_pred, empty)]
    if synth:
        sets.append(('coverage', N.coverage_pred, False))
    for set_name, pred, emp in sets:
        hdr('z_tail %g: entries %s (%s)' % (z, set_name, 'strict passes' if set_name == 'decisive' else
                                             'SYNTHETIC coverage predicate: accepted, R_hi > 0'))
        dec = NR.decisive_stage(results, ks, G, pins, chains, E, pred, emp, s1_pass, card_holds,
                                '[z_tail %g %s]' % (z, set_name))
        hdr('z_tail %g: fixed-point search (%s set; every evaluation at z_tail %g)' % (z, set_name, z))
        fp = S.fixed_point_iteration(pool, dec, pins, chains, synth, s1_pass, z,
                                     force_error=(S.SYNTH_FP_ERROR and set_name == 'decisive'))
        out[set_name] = dict(dec=dec, fp=fp)
    dec, fp = out['decisive']['dec'], out['decisive']['fp']
    use_car = (z in S.Z_A) and not empty_car
    car = S.carrier_rows_at(carriers, ares, z, pins, chain, corner) if use_car else ([], [], {'P': [], 'PZ': []},
                                                                                     {'P': [], 'PZ': []})
    lab, par = S.union_labels(dec, fp, car, s1_pass)
    n_unres = len(fp['unresolved'])
    n_aerr = (sum(1 for c in carriers if not (ares.get((c['i'], 'z', z)) or {}).get('ok')) if use_car else 0)
    n_err = len(fp['errors']) + fp['n_detail_bad'] + n_aerr
    head = S.edge_head(lab['label'], n_unres, n_err)
    inter = S.interior_counts(dec, fp, carriers if use_car else [], ares, z)
    cells = S.demote_full(dec['labels']['decisive'])
    fpl = S.demote_full(fp['label'])
    fp_text = fp['text'] if not fpl['full_condition'] else 'OVERLAP (FULL condition met)' + fp['text'][len('FULL'):]
    flags = dict(cell_only=S.cell_only(lab['label'], fp['fp_rows'], car[0]), fp_fragile=bool(fp['fragile']),
                 fp_candidates=bool(fp['candidates']))
    zprof = S.strict_z_profile(results, ks, G, z)
    cks = dict(dec['consistent_ks'])
    n_fp_strict = len(fp['fp_rows'])
    if n_fp_strict:
        cks['fixed points'] = n_fp_strict
    if car[0]:
        cks['carriers'] = len(car[0])
    say('  z_tail %g: union of cells, fixed points and carriers: %s (n %d, sigma max %s) ; cells %s ; fixed points %s ; '
        'carriers strict %d ; X-parity P %s, P o Z2^L %s ; interior %s ; producer z_start of the strict passes of stage '
        'B: %s ; unresolved %d ; search errors %d (fixed-point search %d, detail disagreements %d, stage-A %d) ; flags %s '
        '-> head %s'
        % (z, S.shown(lab), lab['n'], S.fmt(lab['sigma_max']), S.shown(cells), S.shown(fpl), len(car[0]),
           S.shown(par['P']), S.shown(par['PZ']), inter, S.zprof_text(zprof), n_unres, n_err, len(fp['errors']),
           fp['n_detail_bad'], n_aerr, S.flags_text(flags) or 'none', head))
    return dict(z=z, sets=out, label=lab, parity=par, head=head, interior=inter, consistent_ks=cks, n_car=len(car[0]),
                n_unres=n_unres, n_err=n_err, n_aerr=n_aerr, cells=cells, fp_label=fpl, fp_text=fp_text, flags=flags,
                zprof=zprof)


def body(ctx, REC):
    hdr('pins (C0 re-run at start-up)')
    pins_ok = S.check_pins(say)
    REC['pins_ok'] = pins_ok
    if not pins_ok and not S.DRY:
        S.abort('a pin differs at start-up: Test S-nu-T: INCONCLUSIVE (controls: pins) ; qualifier: %s ; no record is '
                'written (protocol rule 4)' % S.qualifier('INCONCLUSIVE'))
    ctrl = S.require_controls(ctx.run)
    REC['control_gate'] = bool(ctrl.get('all_pass'))
    tsc = S.load_json(N.TSS_CTRL1)
    tsr = S.load_json(N.TSS_RUN1)
    s1_pass = bool(tsc.get('s1_structural_pass'))
    card_holds = bool(tsr.get('pu_card', {}).get('holds'))
    REC.update(s1_structural_pass=s1_pass, pu_card_holds=card_holds)
    ks = list(S.KS_B)
    if S.SYNTH and S.SYNTH_GRID:
        ks = sorted(set(int(x) for x in S.SYNTH_GRID.split(',') if x.strip()) & set(S.KS_B)) or [S.K_R0]
    zs = [S.Z_DECISIVE] + list(S.Z_B_RECORDED)
    if S.SYNTH and S.SYNTH_Z:
        zs = [float(x) for x in S.SYNTH_Z.split(',') if x.strip()]
        if S.Z_DECISIVE not in zs:
            zs = [S.Z_DECISIVE] + zs
    G = {k: N.grid_inputs(k) for k in sorted(set(ks) | {S.K_R0})}
    carriers, cinfo = S.load_carriers(S.SYNTH, perturb=(S.SYNTH and S.SYNTH_REPRO_FAIL))
    cinfo.update(S.attach_checkpoint_points(carriers, S.SYNTH))
    REC['carriers'] = dict(info=cinfo, list=[{kk: c[kk] for kk in ('i', 'kind', 'k', 'M_eval', 'card', 'hist', 'cls', 'sgn',
                                                                    'u', 'parities', 'sources', 'sigma', 'flag', 'M')}
                                             for c in carriers])
    REC['grid'] = dict(ks=ks, k_r0=S.K_R0, z_tails=zs, z_A=list(S.Z_A), x_A2=list(S.X_A2), inputs=G,
                       edges=N.cell_edges(), cap_mode=N.CAP_MODE)
    hdr('the test (protocol secs. 1-2)%s' % (' -- SYNTHETIC texture, tiny sizes, synthetic carriers and pins' if S.SYNTH else ''))
    say('  re-search grid points %s at z_tail %s (decisive %g) ; R0 at grid point %d, z_tail %g ; design A: %d carriers '
        '(%d cells, %d fixed points, %d chart points) at z_tail %s and temperature factors %s'
        % (ks, zs, S.Z_DECISIVE, S.K_R0, S.Z_FROZEN, cinfo['n'], cinfo['n_cell'], cinfo['n_fp'], cinfo['n_chart_points'],
           ['%.6g' % z for z in S.Z_A], ['%.6g' % x for x in S.X_A2]))
    t_all = time.time()
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (pool of %d)' % S.NPROC)
    with mpc.Pool(S.NPROC) as pool:
        tabs = B.build_tables(pool, log=say)
    ckpt = S.guard_out_path(S.OUT / ('tst_run_run%d_checkpoint.jsonl' % ctx.run))
    if ckpt.exists():
        S.abort('%s exists: failed runs are kept; rerun with a new --run N' % ckpt)
    REC['checkpoint'] = str(ckpt)
    results_by_z, failed = {}, []
    timing = {}
    job_fail = int(S.SYNTH_JOB_FAIL) if (S.SYNTH and S.SYNTH_JOB_FAIL) else None
    with mpc.Pool(S.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        # ---- stage R0 ------------------------------------------------------------------------------------------------
        hdr('stage R0: grid point %d at z_tail %g against %s' % (S.K_R0, S.Z_FROZEN, 'Test S-nu dry run 14 (synthetic)'
                                                                if S.SYNTH else 'Test S-nu run 1'))
        tasks0 = [t + (S.Z_FROZEN, False) for t in N.tasks_for(S.K_R0, G[S.K_R0], S.SYNTH, 0)]
        r0res = {}
        timing['R0'] = run_stage(pool, tasks0, r0res, failed, ckpt, 'stage R0', t_all)
        if failed:
            why = '(%d job(s) not usable: %s)' % (len(failed), ', '.join('%s %s: %s' % (f['card'], f['history'], f['why'])
                                                                       for f in failed))
            REC.update(failed=failed, r0=dict(pass_=False, reason=why))
            return finish(ctx, REC, {}, S.verdict_line(dict(tag=TAG, r0_failed=why)), ckpt, code=4)
        ref, info = S.r0_reference(S.SYNTH)
        if S.SYNTH and S.SYNTH_R0_FAIL:
            e0 = next(e for e in ref['jobs']['L-II-U|H2']['exact'] if e.get('accepted'))
            e0['M'] = [float(x) * (1 + 1e-9) for x in e0['M']]
            info['perturbed'] = 'TST_SYNTH_R0_FAIL: the first accepted exact point of L-II-U|H2 scaled by 1 + 1e-9'
            say('  TST_SYNTH_R0_FAIL (development): %s' % info['perturbed'])
        rz = r0res.get(S.Z_FROZEN, {})
        rep = N.r0_compare({'%s|%s' % (c, h): rz[(S.K_R0, c, h)] for c, _ in N.CONE for h in N.HISTS
                            if (S.K_R0, c, h) in rz}, ref)
        rep.update(reference=info)
        REC['r0'] = rep
        say('  R0: %s ; %d exact points compared ; max relative deviation %.3e ; per job %s'
            % ('PASS' if rep['pass'] else 'FAIL', rep['n_points'], rep['max_dev'],
               {kk: (v['n'], v['n_strict'], v['n_strict_ref']) for kk, v in rep['jobs'].items()}))
        for m in rep['mismatches']:
            say('    mismatch: %s' % m)
        if not rep['pass']:
            line = S.verdict_line(dict(tag=TAG, r0_failed='(%d mismatches; max dev %.3e)' % (len(rep['mismatches']),
                                                                                             rep['max_dev'])))
            return finish(ctx, REC, {}, line, ckpt, code=4)
        # ---- stage A ---------------------------------------------------------------------------------------------------
        hdr('stage A (design A): the carriers at z_tail %s and temperature factors %s'
            % (['%.6g' % z for z in S.Z_A], ['%.6g' % x for x in S.X_A2]))
        t0 = time.time()
        A, ares = design_a(pool, carriers, S.SYNTH)
        timing['A'] = time.time() - t0
        A_rec = {k_: v for k_, v in A.items()}
        A_rec['evaluations'] = [dict(i=e[0], col=e[1], val=e[2], **{kk: v for kk, v in r.items() if kk != 'exact'})
                                for e, r in sorted(ares.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))]
        REC['design_A'] = A_rec
        if not A['restored']:                     # referee N9: a stage-A worker that did not restore its state
            why = '(a worker did not restore its state)'
            return finish(ctx, REC, {}, S.verdict_line(dict(tag=TAG, stage_a_failed=why)), ckpt, code=4)
        if not A['repro']['ok']:
            why = '(%d carrier(s): %s)' % (len(A['repro']['bad']), A['repro']['bad'][:3])
            return finish(ctx, REC, {}, S.verdict_line(dict(tag=TAG, repro_failed=why)), ckpt, code=4)
        ded = {k_: v['deduction_bad'] for k_, v in A['z'].items() if v['deduction_bad']}
        if ded:                                   # a carrier with an unchanged tail set gave different numbers
            why = '(tail set unchanged but the evaluation differs from z_tail 3; per threshold: %s)' % ded
            return finish(ctx, REC, {}, S.verdict_line(dict(tag=TAG, deduction_failed=why)), ckpt, code=4)
        # the carriers' sigma recomputed with Test S-nu's sigma_row equals the recorded sigma (referee N6)
        pins = N.decisive_pins(S.SYNTH)
        chains = N.make_chains(pins)
        sig_ok, sig_dev, sig_bad, _ = S.check_carrier_sigma(carriers, pins, *chains['primary'])
        REC['carrier_sigma'] = dict(ok=sig_ok, max_dev=sig_dev, mismatches=sig_bad[:10])
        say('  the carriers\' sigma recomputed (Test S-nu\'s sigma_row, %s pins): %s ; max relative deviation %.3e ; '
            'mismatches %d' % ('synthetic' if S.SYNTH else 'Test S\'s', 'PASS' if sig_ok else 'FAIL', sig_dev,
                               len(sig_bad)))
        if not sig_ok:
            why = '(%d carrier(s): %s)' % (len(sig_bad), sig_bad[:3])
            return finish(ctx, REC, {}, S.verdict_line(dict(tag=TAG, sigma_failed=why)), ckpt, code=4)
        # ---- stage B ---------------------------------------------------------------------------------------------------
        hdr('stage B (design B): the re-search at grid points %s, z_tail %s' % (ks, zs))
        tasks, jid = [], len(tasks0)
        for z in zs:
            for k in ks:
                tt = N.tasks_for(k, G[k], S.SYNTH, jid)
                jid += len(tt)
                tasks += [t + (z, job_fail is not None and t[0] == job_fail) for t in tt]
        timing['B'] = run_stage(pool, tasks, results_by_z, failed, ckpt, 'stage B', t_all)
        failed_dec = [f for f in failed if f['z'] == S.Z_DECISIVE]
        failed_rec = [f for f in failed if f['z'] != S.Z_DECISIVE]
        REC['failed'] = failed
        if failed_dec:
            why = '%d job(s) not usable: %s' % (len(failed_dec), ', '.join('%s %s at k%d z_tail %g (%s)' % (
                f['card'], f['history'], f['k'], f['z'], f['why']) for f in failed_dec))
            return finish(ctx, REC, results_by_z, S.verdict_line(dict(tag=TAG, incomplete=why)), ckpt, code=4)
        # ---- the decisive stage ----------------------------------------------------------------------------------------
        E = N.cell_edges()
        REC['decisive_pins'] = pins
        REC['corners'] = {k_: v[1] for k_, v in chains.items()}
        t0 = time.time()
        DZ = {}
        for z in zs:
            fz = [f for f in failed_rec if f['z'] == z]
            if fz:
                DZ[z] = dict(z=z, failed='%d job(s) not usable' % len(fz))
                continue
            hdr('decisive stage at z_tail %g (protocol secs. 2.3-3)%s' % (z, ' -- SYNTHETIC pins' if S.SYNTH else ''))
            try:
                DZ[z] = decisive_at(pool, z, results_by_z[z], ks, G, pins, chains, E, s1_pass, card_holds, carriers,
                                    ares, S.SYNTH, S.SYNTH_EMPTY, S.SYNTH_EMPTY_CAR)
            except Exception:
                traceback.print_exc(file=sys.stdout)
                if z == S.Z_DECISIVE:
                    raise
                DZ[z] = dict(z=z, failed='crashed')
        timing['decisive'] = time.time() - t0
    d = DZ[S.Z_DECISIVE]
    fpd = d['sets']['decisive']['fp']
    decd = d['sets']['decisive']['dec']
    if not fpd.get('restored', False):
        why = 'the fixed-point search at z_tail %g had a worker that did not restore its state' % S.Z_DECISIVE
        REC['timing'] = timing
        return finish(ctx, REC, results_by_z, S.verdict_line(dict(tag=TAG, incomplete=why)), ckpt, code=4)
    for z in zs:                              # referee S6: the recorded threshold's search workers restored too
        if (z != S.Z_DECISIVE and not DZ[z].get('failed')
                and not DZ[z]['sets']['decisive']['fp'].get('restored', False)):
            DZ[z] = dict(z=z, failed='a search worker did not restore its state')
    recorded = []
    for z in zs:
        if z == S.Z_DECISIVE:
            continue
        x = DZ[z]
        if x.get('failed'):
            recorded.append(dict(z=z, failed=x['failed']))
            continue
        recorded.append(dict(z=z, label=x['label']['label'], full_condition=x['label'].get('full_condition'),
                             n=x['label']['n'], sigma_max=x['label']['sigma_max'],
                             n_cells=sum(len(v) for v in x['sets']['decisive']['dec']['rows_c'].values()),
                             n_fp=len(x['sets']['decisive']['fp']['fp_rows']), n_car=x['n_car'],
                             grid_short=bool(x['n_unres']), n_errors=x['n_err'], n_aerr=x['n_aerr'],
                             head_if_decisive=x['head'], zprof=x['zprof'], **x['flags']))
    z1 = [r for r in recorded if r['z'] == 1.0]
    z1_label = (z1[0]['label'] if z1 and not z1[0].get('failed') else None)
    unres = fpd['unresolved']
    n_unres_below = sum(1 for u in unres if u['below_grid'])
    A['z_order'] = ['%.6g' % z for z in S.Z_A]
    A['n'] = len(carriers)
    A['n_hi'] = sum(1 for c in carriers if c['sigma'] >= T.SIGMA_HI)
    A['source'] = 'Test S-nu synthetic dry run 14' if S.SYNTH else 'Test S-nu run 1'
    ks_text = ('k%d' % ks[0]) if len(ks) == 1 else ('k%d-k%d' % (min(ks), max(ks)))
    V = dict(tag=TAG, head=d['head'], z=S.Z_DECISIVE, decisive=d['label'], ks_text=ks_text, ks=ks,
             consistent_ks=d['consistent_ks'], parity=d['parity'], cells=d['cells'], fp_text=d['fp_text'],
             interior=d['interior'], grid=[decd['per_k'][k]['summary'] for k in ks], recorded=recorded, A=A,
             r0_points=REC['r0']['n_points'], r0_max_dev=REC['r0']['max_dev'], grid_short=bool(unres),
             n_below=fpd['n_below'], n_unres_below=n_unres_below, n_unres_bottom=len(unres) - n_unres_below,
             n_errors=d['n_err'], n_aerr=d['n_aerr'], E_bottom=N.cell_edges()[-1], detail_bad=fpd['n_detail_bad'],
             zprof=d['zprof'], z1_label=z1_label, sigma_dev=REC['carrier_sigma']['max_dev'], **d['flags'])
    REC['head'] = d['head']
    REC['qualifier'] = S.qualifier(d['head'], z1_label, ks)
    REC['decisive'] = {}
    for z, x in DZ.items():
        if x.get('failed'):
            REC['decisive']['z%g' % z] = x
            continue
        REC['decisive']['z%g' % z] = dict(
            label=x['label'], parity=x['parity'], head=x['head'], interior=x['interior'], consistent_ks=x['consistent_ks'],
            n_car=x['n_car'], n_unres=x['n_unres'], n_err=x['n_err'], n_aerr=x['n_aerr'], cells=x['cells'],
            fp_label=x['fp_label'], flags=x['flags'], zprof=x['zprof'],
            sets={s: dict(labels=v['dec']['labels'], per_k={k: dict(summary=w['summary'], entries=w['entries'],
                                                                     linkcap=w['linkcap'], capk=w['capk'])
                                                            for k, w in v['dec']['per_k'].items()},
                          fixed_point={kk: vv for kk, vv in v['fp'].items() if kk not in ('fp_caps', 'fp_caps_par')})
                  for s, v in x['sets'].items()})
    REC['grid_short'] = dict(short=bool(unres), n_below=fpd['n_below'], unresolved=unres, n_unres_below=n_unres_below)
    REC['search_errors'] = fpd['errors']
    REC['timing'] = timing
    if S.SYNTH and 'coverage' in d['sets']:
        cv = d['sets']['coverage']
        say('  coverage pass (synthetic, z_tail %g): cells %s ; fixed points %s'
            % (S.Z_DECISIVE, cv['dec']['labels']['decisive']['label'], cv['fp']['text']))
    return finish(ctx, REC, results_by_z, S.verdict_line(V), ckpt, code=0)


def finish(ctx, REC, results_by_z, line, ckpt, code=0):
    REC['jobs'] = job_record(results_by_z)
    REC['verdict_line'] = line
    if pathlib.Path(ckpt).exists():
        REC['checkpoint_sha256'] = S.sha256_file(ckpt)
    hdr('VERDICT')
    say(line)
    S.write_json(ctx, REC)
    if code:
        sys.exit(code)
    return code


def main():
    ctx = S.startup('run', __file__)
    REC = dict(tsn_reference=(S.TSN_DRY14 if S.SYNTH else S.TSN_RUN1))
    try:
        body(ctx, REC)
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc(file=sys.stdout)
        last = traceback.format_exc().strip().splitlines()[-1]
        line = 'Test S-nu-T%s: INVALID (crash: %s) ; qualifier: %s' % (TAG, last, S.qualifier('INVALID'))
        hdr(line)
        REC['verdict_line'] = line
        try:
            S.write_json(ctx, REC)
        except Exception:
            traceback.print_exc(file=sys.stdout)
        sys.exit(9)


if __name__ == '__main__':
    main()
