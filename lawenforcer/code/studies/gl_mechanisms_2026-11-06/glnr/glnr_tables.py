"""glnr_tables.py -- GL-NR machinery (pre-freeze): build the record's kappa tables once with the record's own
build_tables (single process, no pool), pickle them to glnr/kappa_tables.pkl, and check the pickle round trip.  The
tables do not depend on k (they are functions of K, P0, z0 and the initial abundance only).
Output: glnr_tables_run<N>_output.txt."""
import sys
import time
import pickle
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_tables_run%d_output.txt' % run))
B, np = L.B, L.np
print('GL-NR kappa tables, run %d, start %s' % (run, L.utc()))
if L.TABS_PKL.exists():
    raise SystemExit('kappa_tables.pkl exists; not rebuilt')
t0 = time.time()
tabs = B.build_tables(pool=None, log=print)
with open(L.TABS_PKL, 'wb') as f:
    pickle.dump(tabs, f)
with open(L.TABS_PKL, 'rb') as f:
    t2 = pickle.load(f)
ok = all(np.array_equal(tabs[k], t2[k]) for k in ('omega', 'thermal', 'zero', 'thermal_U', 'zero_U'))
z = np.linspace(1e-4, 30, 7)
ok &= all(np.array_equal(tabs[k](z), t2[k](z)) for k in ('thermal_Ucs', 'zero_Ucs'))
print('pickle round trip identical: %s ; %.0f s ; sha256 %s' % (ok, time.time() - t0, L.sha256_file(L.TABS_PKL)))
print('done %s' % L.utc())
