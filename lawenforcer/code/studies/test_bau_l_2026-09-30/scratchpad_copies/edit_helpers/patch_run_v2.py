"""Patch baul_run.py for the author's decisions (task tuple with the card kind, V6-L)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

p = pathlib.Path(str(_REPO / "code/scripts/baul_run.py"))
s = p.read_text(encoding='utf-8')


def rep(a, b):
    global s
    assert s.count(a) == 1, 'pattern not unique/missing: ' + a[:80]
    s = s.replace(a, b)


rep("""Jobs: L-II (decisive; primary sizes), V-sgn and V-capG (primary sizes), V3-L and V4-L (variant sizes), each in H1 and H2,
the eight classes of the card's sign, in one pool, longest first; card F-L in the main process.""",
    """Jobs: L-II (decisive; primary sizes), V-sgn and V-capG (primary sizes), V3-L, V4-L and V6-L (complex vt; variant sizes),
each in H1 and H2, the eight classes of the card's sign (V6-L: its eight branch classes), in one pool, longest first;
card F-L in the main process.""")

rep("""    for name, vi, kw, sizes, sgn, cap in L.job_specs():
        kw2 = dict(kw)
        if L.SYNTH:
            kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kw2, L.SIZES_TINY if L.SYNTH else sizes, sgn, cap, hist))""",
    """    for name, vi, kind, kw, sizes, sgn, cap in L.job_specs():
        kw2 = dict(kw)
        if L.SYNTH:
            kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kind, kw2, L.SIZES_TINY if L.SYNTH else sizes, sgn, cap, hist))""")

rep("""    for t in tasks:
        say('  job %2d %-7s %s sizes %s sign %+d cap %.6e seeds %s..%s'
            % (t[0], t[1], t[7], t[4][:5], t[5], t[6], min(L.expected_seeds(t[2], t[5], t[7])),
               max(L.expected_seeds(t[2], t[5], t[7]))))""",
    """    for t in tasks:
        say('  job %2d %-7s %s kind %s sizes %s sign %+d cap %.6e seeds %s..%s'
            % (t[0], t[1], t[8], t[3], t[5][:5], t[6], t[7], min(L.expected_seeds(t[2], t[6], t[8])),
               max(L.expected_seeds(t[2], t[6], t[8]))))
    say('chart ceiling %.10e GeV (y_t^PS <= sqrt(4 pi), sin^2 <= %.10f) ; vt_EW %.10e GeV'
        % (L.VT_CEIL, L.SIN2_PERT, L.VT_EW))""")

rep("""            hdr('%s -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
                % (t[1], t[7], idx, secs, len(results) + len(failed) + 1, len(tasks), time.time() - t_all))""",
    """            hdr('%s -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
                % (t[1], t[8], idx, secs, len(results) + len(failed) + 1, len(tasks), time.time() - t_all))""")

rep("""                fh.write(json.dumps(B._jsonable(dict(idx=idx, name=t[1], history=t[7], seconds=secs,""",
    """                fh.write(json.dumps(B._jsonable(dict(idx=idx, name=t[1], history=t[8], seconds=secs,""")

rep("""        line = 'Test BAU-L: INCOMPLETE (%d job(s) failed: %s)' % (len(failed), ', '.join(
            '%s %s' % (tasks[i][1], tasks[i][7]) for i in sorted(failed)))""",
    """        line = 'Test BAU-L: INCOMPLETE (%d job(s) failed: %s)' % (len(failed), ', '.join(
            '%s %s' % (tasks[i][1], tasks[i][8]) for i in sorted(failed)))""")

rep("""                'classes %s M_dom %s z_dom %s (EW-dominated %d, y_t <= 1 %d, y_t <= sqrt(4 pi) %d)'""",
    """                'classes %s M_dom %s z_dom %s (EW-dominated %d, y_t <= 1 %d)'""")

rep("""                       d['classes'], L.fmt_range(d['M_dom']), L.fmt_range(d['z_dom']), d['n_ew_dominated'],
                       d['n_yt_le_1'], d['n_yt_le_sqrt4pi']))""",
    """                       d['classes'], L.fmt_range(d['M_dom']), L.fmt_range(d['z_dom']), d['n_ew_dominated'],
                       d['n_yt_le_1']))""")

rep("""                     constants=dict(vt_EW=L.VT_EW, VT_HI_L=L.VT_HI_L, w_d=L.W_D, sin2_yt1=L.SIN2_YT1, cap=L.CAP,
                                    cap_G=L.CAP_G, S_SCAN=L.S_SCAN_L),
                     jobs={'%s|%s' % (tasks[i][1], tasks[i][7]): dict(summary=v['summary'], extra=v['extra'],""",
    """                     constants=dict(vt_EW=L.VT_EW, vt_ceil=L.VT_CEIL, VT_HI_L=L.VT_HI_L, sin2_pert=L.SIN2_PERT,
                                    w_d=L.W_D, sin2_yt1=L.SIN2_YT1, cap=L.CAP, cap_G=L.CAP_G, S_SCAN=L.S_SCAN_L),
                     jobs={'%s|%s' % (tasks[i][1], tasks[i][8]): dict(summary=v['summary'], extra=v['extra'],""")

p.write_bytes(s.encode('utf-8'))
print('patched')
