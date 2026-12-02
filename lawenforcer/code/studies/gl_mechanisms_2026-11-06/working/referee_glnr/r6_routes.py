"""r6_routes.py -- referee item 6: the fixed-vt route (exact_from_mhat with ('fixed', vt) at the physical point) against
the record's chart route (exact_eval through the card chart, the vt chart shifted by log10 k), with the referee's frame.
Points: the strict passes of GL-NR search jobs 22, 23 (BF) and 10, 11 (FREE).  For each, at k_job and at two other k:
the chart route with the job's u (the chart image maps vt -> (k/k_job) vt), against the fixed route with
vt = (k/k_job) vt_job.  Also the record's untouched chart at k = 1 (no shift) for the k = 1 preimage, where u differs.
Output: r6_routes_run1_output.txt."""
import sys
import math
sys.dont_write_bytecode = True
import rlib as L

B, S, np = L.B, L.S, L.np
sys.stdout = L.Tee(L.HERE / 'r6_routes_run1_output.txt')
print('referee r6_routes run 1, start %s' % L.utc())
FIELDS = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'Delta', 'DL2_max')
worst = 0.0
for idx in (22, 23, 10, 11):
    jb = L.load_job(idx)
    j = jb['job']
    e = [L.num(x) for x in jb['res']['exact'] if x.get('accepted') and L.strict(L.num(x))][0]
    kj = j['k']
    for k in (kj, 1.14, 1.70) if kj != 1.70 else (kj, 1.14, 1.40):
        with L.Frame(k, 'abs', 'mov'):
            card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(j['ang'] == 'FREE'))
            cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
            oc = B.exact_eval(card, e['u'], cls)
            Gd, V, vtu, p = S.exact_G(card, e['u'], cls)
            pfc = S.pf_record(vtu, Gd, V, card.D)
            of = L.evaluate(e, (k / kj) * L.vt_signed(e), 'H2')
        dv = max(abs(oc[f] - of[f]) / max(abs(of[f]), 1e-300) for f in FIELDS)
        dM = max(abs(a - b) / b for a, b in zip(oc['M'], of['M']))
        dvt = abs(oc['avt'] - abs(of['vt_real'])) / abs(of['vt_real'])
        dw = max(abs(a - b) / b for a, b in zip(pfc['window_abs_vt'], of['pf']['window_abs_vt']))
        worst = max(worst, dv, dM, dvt, dw)
        print('job %d k %.2f: chart vs fixed: R/Delta/DL2 %.1e, M %.1e, |vt| %.1e (chart %.6e, fixed %.6e), P_F window '
              '%.1e ; verdicts %s / %s' % (idx, k, dv, dM, dvt, oc['avt'], abs(of['vt_real']), dw, pfc['verdict'],
                                           of['pf']['verdict']))
print('worst relative deviation, chart route vs fixed route: %.2e' % worst)
assert L.is_record()
print('done %s' % L.utc())
