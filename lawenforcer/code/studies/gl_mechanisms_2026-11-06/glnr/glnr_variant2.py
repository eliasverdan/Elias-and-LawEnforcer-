"""glnr_variant2.py -- Test GL-NR, post-hoc reading V2 (designed after the results were seen; never a verdict).
Question: by the H2 scaling (protocol s.4.1), a window pass of class H2 at k should be an admitted pass at M_WR = m_R
(the record's own setting, k = 1) with vt -> vt/k.  Check it for the two best-fit window-pass points (search jobs 22
and 23) and for the angles-free search points (jobs 10, 11): exact evaluation with the record's machinery untouched
(k = 1, the record's cap, absolute band, the record's tail rule), H2, with the P_F record.
Output: glnr_variant2_run<N>_output.txt."""
import sys
import json
import math
sys.dont_write_bytecode = True
import glnr_lib as L
import glnr_analyze as A

H = L.assert_frozen()
run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
logp = L.GLNR / ('glnr_variant2_run%d_output.txt' % run)
if logp.exists():
    raise SystemExit('ABORT: %s exists' % logp)
sys.stdout = L.Tee(logp)
print('GL-NR post-hoc reading V2, run %d, %s, prefix %s' % (run, L.utc(), H))
assert L.is_restored()
for idx in (22, 23, 10, 11):
    jb = json.loads((L.GLNR / 'search_out' / ('job_%02d.json' % idx)).read_text(encoding='utf-8'))
    j = jb['job']
    st = [L.numeric(e) for e in jb['res']['exact'] if L.is_strict(e)]
    for e in st:
        e1 = dict(e, avt=e['avt'] / j['k'])          # the k = 1 preimage: vt / k
        o = L.eval_fixed(e1, 1.0, 'H2', with_pf=True)
        o2 = dict(o)
        o2['vt_used'] = o['sgn'] * o['avt']
        adm = A._admitted_fields(o2)
        pf = o.get('pf') or {}
        print('job %d (k %.2f, %s): at k = 1, H2: M %s | R_lo %.4f (at k: %.4f) R_core_lo %.4f | hier %s DL2 %s Delta %.2f'
              ' | vt %.4e | P_F %s window %s | admitted at M_WR = m_R: %s | delta %.1f deg s23 %.3f m_1 %.3f meV' % (
                  idx, j['k'], j['ang'], ['%.4e' % x for x in o['M']], o['R_lo'], e['R_lo'], o['R_core_lo'],
                  o['hierarchical'], o['DL2'], o['Delta'], o['sgn'] * o['avt'], pf.get('verdict'),
                  ['%.3e' % x for x in pf.get('window_abs_vt', [])], adm, math.degrees(o['delta']), o['s23'],
                  1e3 * o['ml']))
print('record best-fit admitted floor (GL-N referee item 1, control C2): 8.8923e13 GeV')
print('done %s' % L.utc())
