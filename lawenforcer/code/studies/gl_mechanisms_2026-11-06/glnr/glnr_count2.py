"""glnr_count2.py -- GL-NR pre-freeze read-out of the record (no evaluation, no decisive quantity): the recorded points
that the carry-over would re-evaluate, deduplicated: accepted, vt > 0, M_3 <= m3max(1.70) (= 8.069e13 GeV), with and
without R_hi >= R_thr/3 in the history of record; and the record's admitted passes (strict, vt > 0, P_F-consistent)
with M_3 <= 1.2e14 GeV, by history and angle setting.  Output: glnr_count2_run<N>_output.txt."""
import sys
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_count2_run%d_output.txt' % run))
B, np = L.B, L.np
R3 = B.R_THR / 3
M3W = L.m3max(1.70)
print('m3max(1.70) = %.6e GeV ; m3max(1.14) = %.6e GeV' % (M3W, L.m3max(1.14)))
pts = {}
for src, hist, bf, e, pfr in L.record_points():
    if not e.get('accepted') or 'M' not in e or L.vt_of(e) <= 0:
        continue
    M3 = max(e['M'])
    if M3 > 1.2e14:
        continue
    key = L.point_key(e)
    d = pts.setdefault(key, dict(M3=M3, bf=bf, srcs=[], R_hi={}, adm={}, strict={}))
    d['srcs'].append(src)
    d['R_hi'][hist] = max(d['R_hi'].get(hist, -np.inf), e.get('R_hi', -np.inf))
    d['strict'][hist] = d['strict'].get(hist, False) or L.is_strict(e)
    d['adm'][hist] = d['adm'].get(hist, False) or (L.is_strict(e) and bool((e.get('pf') or {}).get('pf_consistent')))
win = {k: v for k, v in pts.items() if v['M3'] <= M3W}
print('distinct accepted vt>0 points with M_3 <= 1.2e14: %d ; with M_3 <= m3max(1.70): %d (best-fit %d)'
      % (len(pts), len(win), sum(1 for v in win.values() if v['bf'])))
w3 = [v for v in win.values() if max(v['R_hi'].values()) >= R3]
print('   ... and R_hi >= R_thr/3 in some recorded history: %d (best-fit %d)' % (len(w3), sum(1 for v in w3 if v['bf'])))
print('   M_3 distribution of the window set (all): <5.3e13 %d ; 5.3-6.5e13 %d ; 6.5-8.07e13 %d' % (
    sum(1 for v in win.values() if v['M3'] < 5.3e13), sum(1 for v in win.values() if 5.3e13 <= v['M3'] < 6.5e13),
    sum(1 for v in win.values() if v['M3'] >= 6.5e13)))
for h in ('H1', 'H2'):
    for bf in (True, False):
        a = sorted(v['M3'] for v in pts.values() if v['adm'].get(h) and v['bf'] == bf)
        s = sorted(v['M3'] for v in pts.values() if v['strict'].get(h) and v['bf'] == bf)
        print('record admitted %s %-10s M_3 <= 1.2e14: %4d (lightest %s) ; strict vt>0 (any P_F) %4d (lightest %s)' % (
            h, 'best-fit' if bf else 'free', len(a), ('%.4e' % a[0]) if a else '-', len(s), ('%.4e' % s[0]) if s else '-'))
print('done %s' % L.utc())
