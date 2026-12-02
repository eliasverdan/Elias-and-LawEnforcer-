"""glnr_count3.py -- GL-NR pre-freeze read-out of the record (no evaluation): sizes of the candidate carry-over sets.
Window set W: distinct accepted points, vt > 0, M_3 <= m3max(1.70).  Counted by the recorded history and by
thresholds on the recorded R_lo / R_hi.  Gap set G: the record's admitted passes with M_3 <= 1.2e14 GeV.
Output: glnr_count3_run<N>_output.txt."""
import sys
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_count3_run%d_output.txt' % run))
B, np = L.B, L.np
M3W = L.m3max(1.70)
W = {}
G = {}
for src, hist, bf, e, pfr in L.record_points():
    if not e.get('accepted') or 'M' not in e or L.vt_of(e) <= 0:
        continue
    M3 = max(e['M'])
    key = (L.point_key(e), hist)
    if M3 <= M3W:
        d = W.setdefault(key, dict(M3=M3, bf=bf, R_lo=-np.inf, R_hi=-np.inf, strict=False))
        d['R_lo'] = max(d['R_lo'], e['R_lo'])
        d['R_hi'] = max(d['R_hi'], e['R_hi'])
        d['strict'] |= L.is_strict(e)
    if M3 <= 1.2e14 and L.is_strict(e) and (e.get('pf') or {}).get('pf_consistent'):
        G.setdefault(key, (M3, src, bf))
for h in ('H1', 'H2'):
    ws = [v for (kk, hh), v in W.items() if hh == h]
    print('%s: window set %d (best-fit %d) ; R_hi >= R_thr %d ; R_lo >= R_thr/2 %d ; R_lo >= R_thr %d ; strict %d' % (
        h, len(ws), sum(1 for v in ws if v['bf']), sum(1 for v in ws if v['R_hi'] >= B.R_THR),
        sum(1 for v in ws if v['R_lo'] >= B.R_THR / 2), sum(1 for v in ws if v['R_lo'] >= B.R_THR),
        sum(1 for v in ws if v['strict'])))
    nb = sum(1 for v in ws if v['R_hi'] >= B.R_THR and v['bf'])
    print('    of R_hi >= R_thr: best-fit %d ; M_3 < 5.41e13 %d' % (
        nb, sum(1 for v in ws if v['R_hi'] >= B.R_THR and v['M3'] < L.m3max(1.14))))
print('gap set (record admitted, own history, M_3 <= 1.2e14): %d (H1 %d, H2 %d)' % (
    len(G), sum(1 for (kk, hh) in G if hh == 'H1'), sum(1 for (kk, hh) in G if hh == 'H2')))
print('done %s' % L.utc())
