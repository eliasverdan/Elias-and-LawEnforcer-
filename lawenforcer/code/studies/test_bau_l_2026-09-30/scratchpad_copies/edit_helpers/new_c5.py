# ------------------------------------------------------------------------------------------------------------- C5
def c5(pool):
    """(a) Synthetic end-to-end pipeline (in-process): baul_common's job runner, labels, verdict line and card F-L on the
    synthetic texture at tiny sizes (all eight cards, both histories); (b) the label logic on hand-made records."""
    tasks = []
    for name, vi, kind, kw, sizes, sgn, cap, chart in L.job_specs():
        kw2 = dict(kw)
        kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kind, kw2, L.SIZES_TINY, sgn, cap, chart, hist))
    t0 = time.time()
    results, failed, checks = {}, [], []
    for idx, res, summary, extra, lines, secs in pool.imap_unordered(L.run_l_job, sorted(tasks, key=lambda t: -L.job_cost(t))):
        t = tasks[idx]
        if res is None:
            failed.append((t[1], t[9], lines[-1][:400]))
            continue
        results[idx] = dict(res=res, summary=summary, extra=extra)
        name, vi, sgn, cap, chart, hist = t[1], t[2], t[6], t[7], t[8], t[9]
        st = extra['state_during']
        ok = (extra['classes'] == set(range(8, 16) if sgn > 0 else range(8))
              and extra['seeds'] == L.expected_seeds(vi, sgn, hist)
              and extra['max_abs_vt'] <= L.CHART_CEIL[chart] * (1 + 1e-12)
              and extra['n_outside_ceiling'] == 0 and (chart != 'U' or extra['n_tuned_accepted'] == 0)
              and st['VT_HI'] == {'L': L.VT_HI_L, 'U': L.VT_HI_L, 'Y': L.VT_HI_Y}[chart]
              and st['vt_chart'] == ('vt_chart_U' if chart == 'U' else 'vt_chart') and st['eps_total'] == 'eps_total_f1'
              and st['M_DELTA'] == [B.IN['mR']] and st['cap'] == cap
              and all('doublet' in e for e in res['exact']) and all(e['sgn'] == sgn for e in res['exact']))
        checks.append((name, hist, bool(ok), len(res['exact']), round(secs)))
    wall = time.time() - t0
    line, fl_ok, V = '', False, None
    if not failed:
        V = L.assemble(tasks, results)
        FL = L.card_FL(synth=True, log=lambda *a: None)
        fl_ok = FL['counts'].get('n') == len(L.fl_points()) and FL['synthetic'] and \
            all('vt_recorded' not in x for x in FL['rows'])
        line = L.verdict_line(V, FL)
        json.dumps(B._jsonable(dict(V=V, FL=FL, jobs={i: v['extra'] for i, v in results.items()})))
    aft = pool.map(_after, range(4 * L.NPROC))
    restored = all(x['restored'] for x in aft)
    oka = (not failed) and all(c[2] for c in checks) and fl_ok and line.startswith('Test BAU-L: doublet content') \
        and restored
    say('C5 (a) synthetic end-to-end (%d jobs at sizes %s on the synthetic texture, %.0f s wall): failed %s ; per-job checks '
        '(name, history, ok, exact points, s) %s ; F-L synthetic rows ok (no recorded vt written) %s ; worker state '
        'restored %s -> %s' % (len(tasks), L.SIZES_TINY[:5], wall, failed, checks, fl_ok, restored,
                              'PASS' if oka else 'FAIL'))
    say('C5 synthetic verdict line (not a T0 result): %s' % line)
    b = c5b()
    ok = oka and b['pass_']
    say('C5 -> %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), a=dict(pass_=bool(oka), failed=failed, checks=checks, wall_s=wall, line=line), b=b)


def main():
    ctx = L.startup('controls')
    controls = {}
    hdr('C0 pins, constants, seeds')
    controls['C0'] = dict(pass_=ctx['pins']['pass_'], pins=ctx['pins'])
    hdr('C1 the sign of the doublet type II')
    t = time.time()
    controls['C1'] = c1()
    say('[C1 %.0f s]' % (time.time() - t))
    hdr('C2 the type-II vertex without M_Delta')
    t = time.time()
    controls['C2'] = c2()
    say('[C2 %.0f s]' % (time.time() - t))
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % L.NPROC)
    with mpc.Pool(L.NPROC) as pool:
        tabs = B.build_tables(pool)
    with mpc.Pool(L.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        hdr('C3 the charts and their ceilings')
        t = time.time()
        controls['C3'] = c3(pool)
        say('[C3 %.0f s]' % (time.time() - t))
        hdr('C4 inheritance (recorded Test BAU run-1 points, M_Delta band restored)')
        t = time.time()
        controls['C4'] = c4(pool)
        say('[C4 %.0f s]' % (time.time() - t))
        hdr('C5 synthetic end-to-end pipeline and the label logic')
        t = time.time()
        controls['C5'] = c5(pool)
        say('[C5 %.0f s]' % (time.time() - t))
    allp = all(v['pass_'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items()
                                                                          if not v['pass_'])))
    recs = {}
    for k, v in controls.items():
        recs[k] = {kk: vv for kk, vv in v.items() if kk != 'pass_'}
        recs[k]['pass'] = bool(v['pass_'])
    L.save(ctx, dict(all_pass=bool(allp), controls=recs))


if __name__ == '__main__':
    main()
