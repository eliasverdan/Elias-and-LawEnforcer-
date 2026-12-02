"""r0_tables.py -- referee: build the record's kappa tables with the record's own build_tables (single process), and
pickle them to working/referee_glnr/r_kappa_tables.pkl for the referee's searches.  Compare with GL-NR's pickle."""
import sys
import time
import pickle
import hashlib
sys.dont_write_bytecode = True
import rlib as L

B, np = L.B, L.np
out = L.HERE / 'r_kappa_tables.pkl'
log = L.Tee(L.HERE / 'r0_tables_run1_output.txt')
sys.stdout = log
print('referee kappa tables, start %s' % L.utc())
t0 = time.time()
tabs = B.build_tables(pool=None, log=print)
with open(out, 'wb') as f:
    pickle.dump(tabs, f)
print('built in %.0f s ; sha256 %s' % (time.time() - t0, hashlib.sha256(out.read_bytes()).hexdigest()))
try:
    with open(L.GLNR / 'kappa_tables.pkl', 'rb') as f:
        g = pickle.load(f)
    same = all(np.array_equal(tabs[k], g[k]) for k in ('omega', 'thermal', 'zero', 'thermal_U', 'zero_U'))
    z = np.linspace(1e-4, 30, 11)
    same &= all(np.array_equal(tabs[k](z), g[k](z)) for k in ('thermal_Ucs', 'zero_Ucs'))
    print('equal to GL-NR kappa_tables.pkl (arrays and splines on 11 nodes): %s' % same)
except Exception as ex:
    print('comparison failed: %r' % ex)
print('done %s' % L.utc())
