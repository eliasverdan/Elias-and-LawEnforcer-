"""glnr_probe.py -- GL-NR pre-freeze machinery probe (no decisive quantity): imports, environment, the timing of one
exact evaluation of a recorded Test BAU run-1 H1 strict pass at k = 1 through the record's chart route, and the timing
of one kappa-table row.  Output: glnr_probe_run<N>_output.txt."""
import sys
import time
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_probe_run%d_output.txt' % run))
print('GL-NR probe run %d, %s' % (run, L.utc()))
for k, v in L.environment().items():
    print('  env %-24s %s' % (k, v))
B, np = L.B, L.np
print('restored:', L.is_restored())
run1 = L.load_json('bau_run_run1.json')
ex = [L.numeric(e) for e in run1['cards']['T0-P(real)|H1']['exact']]
st = [e for e in ex if L.is_strict(e)]
best = max(st, key=lambda e: e['R_lo'])
print('run-1 H1 strict passes: %d ; best R_lo %.6f R_hi %.6f M %s cls %d vt %.4e' % (
    len(st), best['R_lo'], best['R_hi'], best['M'], best['cls'], L.vt_of(best)))
card = B.Card('T0-P(real)', 'R', history='H1')
cls = [c for c in card.classes if c[0] == int(best['cls'])][0]
t0 = time.time()
e = B.exact_eval(card, best['u'], cls)
dt = time.time() - t0
print('chart route at k=1: %.1f s ; R_lo %.12g (rec %.12g) R_hi %.12g (rec %.12g) R_core_lo %.12g (rec %.12g)' % (
    dt, e['R_lo'], best['R_lo'], e['R_hi'], best['R_hi'], e['R_core_lo'], best['R_core_lo']))
print('   M %s (rec %s)' % (e['M'], best['M']))
t0 = time.time()
row = B.table_row(('thermal', 36))
print('one kappa-table row (thermal, log10 K = %.3f): %.1f s; %d rows per initial condition, 2 conditions' % (
    B.TAB_LOGK[36], time.time() - t0, len(B.TAB_LOGK)))
print('restored at end:', L.is_restored())
print('done %s' % L.utc())
