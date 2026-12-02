"""Patch baul_controls.py for the author's decisions (ceiling, V6-L)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

here = pathlib.Path(__file__).resolve().parent
p = pathlib.Path(str(_REPO / "code/scripts/baul_controls.py"))
s = p.read_text(encoding='utf-8')


def rep(a, b):
    global s
    assert s.count(a) == 1, 'pattern not unique/missing: ' + a[:80]
    s = s.replace(a, b)


# C3: whole block from _probe to the C4 marker
start = s.index('def _probe(spec):')
end = s.index('# ' + '-' * 109 + ' C4')
s = s[:start] + (here / 'new_c3.py').read_text(encoding='utf-8') + s[end:]

# C5: tasks with the kind, the V6-L job, the class and ceiling checks
rep("""    tasks = []
    for name, vi, kw, sizes, sgn, cap in L.job_specs():
        kw2 = dict(kw)
        kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kw2, L.SIZES_TINY, sgn, cap, hist))""",
    """    tasks = []
    for name, vi, kind, kw, sizes, sgn, cap in L.job_specs():
        kw2 = dict(kw)
        kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kind, kw2, L.SIZES_TINY, sgn, cap, hist))""")

rep("""        if res is None:
            failed.append((t[1], t[7], lines[-1][:400]))
            continue
        results[idx] = dict(res=res, summary=summary, extra=extra)
        name, vi, sgn, cap, hist = t[1], t[2], t[5], t[6], t[7]
        st = extra['state_during']
        ok = (extra['classes'] == set(range(8) if sgn < 0 else range(8, 16))
              and extra['seeds'] == L.expected_seeds(vi, sgn, hist) and extra['max_abs_vt'] < L.VT_EW
              and extra['n_outside_edge'] == 0 and st['VT_HI'] == L.VT_HI_L and st['eps_total'] == 'eps_total_f1'""",
    """        if res is None:
            failed.append((t[1], t[8], lines[-1][:400]))
            continue
        results[idx] = dict(res=res, summary=summary, extra=extra)
        name, vi, sgn, cap, hist = t[1], t[2], t[6], t[7], t[8]
        st = extra['state_during']
        ok = (extra['classes'] == set(range(8, 16) if sgn > 0 else range(8))
              and extra['seeds'] == L.expected_seeds(vi, sgn, hist) and extra['max_abs_vt'] <= L.VT_CEIL * (1 + 1e-12)
              and extra['n_outside_ceiling'] == 0 and st['VT_HI'] == L.VT_HI_L and st['eps_total'] == 'eps_total_f1'""")

rep("""    say('C5 synthetic end-to-end (10 jobs at sizes %s on the synthetic texture, %.0f s wall): failed %s ; per-job checks '""",
    """    say('C5 synthetic end-to-end (12 jobs at sizes %s on the synthetic texture, %.0f s wall): failed %s ; per-job checks '""")

rep("""    \"\"\"Synthetic end-to-end pipeline (in-process): baul_common's job runner, labels, verdict line and card F-L on the
    synthetic texture at tiny sizes (all five cards, both histories).\"\"\"""",
    """    \"\"\"Synthetic end-to-end pipeline (in-process): baul_common's job runner, labels, verdict line and card F-L on the
    synthetic texture at tiny sizes (all six cards, both histories).\"\"\"""")

rep("""    hdr('C3 the chart and the EW edge')""", """    hdr('C3 the chart and its ceiling')""")

p.write_bytes(s.encode('utf-8'))
print('patched')
