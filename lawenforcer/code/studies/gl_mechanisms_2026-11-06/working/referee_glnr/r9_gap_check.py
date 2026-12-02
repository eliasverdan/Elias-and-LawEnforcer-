"""r9_gap_check.py -- referee item 6: direct exact evaluation of the off-grid moving-band gap point.  Test BAU-D's D4 M3
H2 pass with M_3 = 6.212e13 GeV (physical parameters from GL-NR's carry_out/A1.jsonl), moving band, H2, primary tail,
the record's Lambda_beta band, the referee's frame, at k = 1.14, 1.2375, 1.25, 1.3088 (its k_need).
Output: r9_gap_check_run1_output.txt."""
import sys, json
sys.dont_write_bytecode = True
import rlib as L
B, np = L.B, L.np
sys.stdout = L.Tee(L.HERE / 'r9_gap_check_run1_output.txt')
print('referee r9_gap_check run 1, start %s' % L.utc())
e1 = None
for line in open(L.GLNR / 'carry_out' / 'A1.jsonl', encoding='utf-8'):
    r = json.loads(line)
    if r['src'].startswith('BAU-D 1|D4 M3|H2') and abs(r['M3_rec'] - 6.212e13) < 1e10:
        e1 = r['e1']
        break
assert e1 is not None
print('point: m_1 %.4f meV delta %.2f deg s23 %.4f cls %d vt(k=1) %.6e' % (1e3 * e1['ml'], np.degrees(e1['delta']),
                                                                          e1['s23'], e1['cls'], e1['sgn'] * e1['avt']))
for k in (1.14, 1.2375, 1.25, L.MR and 6.2120e13 / L.m3max(1.0)):
    with L.Frame(k, 'mov', 'mov'):
        o = L.evaluate(e1, k * e1['sgn'] * e1['avt'], 'H2')
        c = L.conditions(o, k)
    print('k %.4f: M_3 %.4e ratio %.4f | R_lo %.4f R_core_lo %.4f DL2 %s hier %s strict %s | P_F %s margin %.4f | '
          'admitted %s window pass %s' % (k, c['M'][2], c['ratio'], c['R_lo'], c['R_core_lo'], not c['not_DL2'],
                                          c['hier'], c['strict'], c['pf_verdict'], c['pf_margin_hi'], c['admitted'],
                                          c['admitted'] and c['in_window_cap']))
assert L.is_record()
print('done %s' % L.utc())
