"""glnr_supp.py -- Test GL-NR, deviation D1: the items of protocol s.5 that glnr_analyze.py does not code, applied as
written to the same evidence.  DECISIVE as a reading only: asserts the frozen prefix hash.
- The qualifier of an EXCLUDED class: CERTIFIED iff every search job of the class has the record's label FAIL or EMPTY;
  otherwise SEARCH-BASED.
- Reading (c): for an EXCLUDED class, whether f_need <= 0.95 (an admitted pass with M_3 <= 0.95 k m_R / g_R at its k).
- Reading (d): |vt| of the window passes against 5e-10 GeV and 5e-10/k GeV.
Output: glnr_supp_run<N>_output.txt and GLNR_SUPP_run<N>.json."""
import sys
import json
sys.dont_write_bytecode = True
import glnr_lib as L
import glnr_analyze as A

H = L.assert_frozen()
run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_supp_run%d_output.txt' % run))
print('GL-NR supplement (D1) run %d, %s, prefix %s' % (run, L.utc(), H))
evs = A.evaluations()
jobs = []
for p in sorted((L.GLNR / 'search_out').glob('job_*.json')):
    jb = json.loads(p.read_text(encoding='utf-8'))
    jobs.append((jb['job'], jb.get('label'), jb.get('failed')))
out = {}
for c in ('H1', 'H2', 'P_F'):
    v, wp = A.verdict_of(evs, c)
    if c == 'H1':
        cj = [x for x in jobs if x[0]['hist'] == 'H1' and x[0]['band'] == 'abs']
    elif c == 'H2':
        cj = [x for x in jobs if x[0]['hist'] == 'H2' and x[0]['band'] == 'abs']
    else:
        cj = [x for x in jobs if x[0]['band'] == 'mov']
    labels = [x[1] for x in cj]
    q = None
    if v == 'EXCLUDED':
        q = 'CERTIFIED' if (cj and all(lab in ('FAIL', 'EMPTY') for lab in labels)) else 'SEARCH-BASED'
    print('\nclass %s: %s%s ; its search jobs %d, labels %s' % (c, v, (' (%s)' % q) if q else '', len(cj),
                                                                 {lab: labels.count(lab) for lab in set(labels)}))
    # reading (c)
    rc = None
    if v == 'EXCLUDED':
        cand = [ev for ev in evs if A.in_class(ev, c) and ev['admitted'] and ev['M3'] is not None
                and ev['M3'] <= 0.95 / L.FCAP * L.m3max(ev['k']) and 1.14 - 1e-12 <= ev['k'] <= 1.70 + 1e-12]
        rc = len(cand)
        print('   reading (c): admitted passes with f_need <= 0.95 at their k: %d' % rc)
        for ev in sorted(cand, key=lambda x: x['M3'] / L.m3max(x['k']))[:10]:
            print('      ' + A.fmt_ev(ev))
    # reading (d)
    rd = []
    for ev in wp:
        vt = ev['out']['sgn'] * ev['out']['avt']
        rd.append((vt, vt / 5e-10, vt / (5e-10 / ev['k'])))
    if rd:
        print('   reading (d): window passes |vt| %.3e-%.3e GeV ; |vt|/5e-10 %.3f-%.3f ; |vt|/(5e-10/k) %.3f-%.3f ; '
              'above 5e-10/k: %d of %d' % (min(x[0] for x in rd), max(x[0] for x in rd), min(x[1] for x in rd),
                                         max(x[1] for x in rd), min(x[2] for x in rd), max(x[2] for x in rd),
                                         sum(1 for x in rd if x[2] > 1), len(rd)))
    out[c] = dict(verdict=v, qualifier=q, job_labels=labels, reading_c=rc,
                  reading_d=[list(x) for x in rd])
(L.GLNR / ('GLNR_SUPP_run%d.json' % run)).write_text(json.dumps(L.jsonable(out), indent=1), encoding='utf-8')
print('done %s' % L.utc())
