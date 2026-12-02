"""glnr_variant.py -- Test GL-NR, post-hoc reading V1 (designed AFTER the frozen results were seen; it never changes a
frozen verdict).  Question: the frozen phase B evaluates a search point in the other history only at its job's k, so
class H1's window passes are the H2 search points at their job's k, on the window cap.  Is there an H1 window pass with
M_3 below the cap?  Method: every distinct physical point of a window pass of class H2 or H1 (primary tail rule) is
evaluated in H1 with the absolute band at every k of K(point) (glnr_carry.kset), with the record's exact evaluator and
the P_F record, as in glnr_carry.py.  Output: glnr_variant_run<N>_output.txt, carry_out_variant/V1.jsonl.
Asserts the frozen prefix hash (the evidence files are the decisive outputs)."""
import sys
import json
import math
sys.dont_write_bytecode = True
import glnr_lib as L
import glnr_analyze as A

H = L.assert_frozen()
run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
logp = L.GLNR / ('glnr_variant_run%d_output.txt' % run)
if logp.exists():
    raise SystemExit('ABORT: %s exists' % logp)
sys.stdout = L.Tee(logp)
OUTD = L.GLNR / 'carry_out_variant'
OUTD.mkdir(exist_ok=True)
K_C = (1.14, 1.25, 1.40, 1.55, 1.70)


def kset(M3):
    k0 = max(1.14, M3 * L.GR_W1 / (L.FCAP * L.MR0) * (1 + 1e-9))
    return [k0] + [k for k in K_C if k >= k0 and abs(k - k0) > 1e-12]


print('GL-NR post-hoc reading V1, run %d, %s, prefix %s' % (run, L.utc(), H))
evs = A.evaluations()
pts = {}
for c in ('H2', 'H1'):
    v, wp = A.verdict_of(evs, c)
    for ev in wp:
        e1 = ev['e1']
        pts.setdefault(L.point_key(e1), (e1, ev['M3'], ev['bf'], ev['src']))
print('distinct window-pass points (classes H2, H1): %d' % len(pts))
rows = []
with open(OUTD / 'V1.jsonl', 'w', encoding='utf-8') as f:
    for key, (e1, M3, bf, src) in sorted(pts.items(), key=lambda x: x[1][1]):
        for k in kset(M3):
            L.set_k(k, 'abs', tail='mov', cap='record')
            try:
                o = L.eval_fixed(e1, k, 'H1', with_pf=True)
            finally:
                L.restore_k()
            o2 = dict(o)
            o2['vt_used'] = o['sgn'] * o['avt']
            adm = A._admitted_fields(o2)
            win = bool(adm and max(o['M']) <= L.m3max(k))
            rows.append((M3 / L.m3max(k), win, adm, src, k, bf, o))
            f.write(json.dumps(L.jsonable(dict(src=src, k=k, bf=bf, M3=M3, admitted=adm, window=win, R_lo=o['R_lo'],
                                                R_core_lo=o['R_core_lo'], hier=o['hierarchical'], DL2=o['DL2'],
                                                pf=(o.get('pf') or {}).get('verdict')))) + '\n')
            print('  %-14s bf %-5s k %.4f M_3 %.4e ratio %.4f | R_lo %.3f R_core_lo %.3f hier %s DL2 %s (%.2f) | P_F %s'
                  ' | admitted %s window %s' % (src[:14], bf, k, M3, M3 / L.m3max(k), o['R_lo'], o['R_core_lo'],
                                                o['hierarchical'], o['DL2'], o['DL2_max'],
                                                (o.get('pf') or {}).get('verdict'), adm, win))
w = [r for r in rows if r[1]]
print('\nH1 (absolute band) window passes in V1: %d ; best fit %d ; with M_3 <= 0.975 m3max(k): %d (best fit %d)' % (
    len(w), sum(1 for r in w if r[5]), sum(1 for r in w if r[0] <= 0.975), sum(1 for r in w if r[0] <= 0.975 and r[5])))
if w:
    r = min(w, key=lambda x: x[0])
    print('lowest ratio: %.4f at k %.4f (%s, best fit %s), R_lo %.3f' % (r[0], r[4], r[3], r[5], r[6]['R_lo']))
print('done %s' % L.utc())
