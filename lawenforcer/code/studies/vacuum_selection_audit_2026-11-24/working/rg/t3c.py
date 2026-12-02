# wider (quick) coverage of the claimed grid: other Lambda_b, lamN, patterns.
import numpy as np
import rge, gwlib
from rge import pattern
cases = [(3e16, 0.001, 'D', 0.5681), (3e16, 0.3, 'H', 0.5681), (3e17, 0.03, 'S', 0.5681), (3e17, 1.0, 'D', 0.5681),
         (1e18, 0.003, 'H', 0.5681), (1e18, 0.3, 'S', 0.5681), (1e18, 1.0, 'D', 0.1), (2.435e18, 0.001, 'H', 0.01),
         (2.435e18, 1.0, 'D', 0.5681), (2.435e18, 0.03, 'S', 0.5681), (1e17, 0.3, 'H', 0.3), (1e16, 0.001, 'S', 0.5681),
         (1e17, 1.0, 'S', 1e-5), (2.435e18, 1.0, 'S', 1e-5)]
nD5 = 0
for Lb, lam, pat, fm in cases:
    o = gwlib.quick(Lb, lam, pattern(pat, fm), n_random=10, n_each=1)
    tag = "Lb=%.3e lamN=%-5g %s f=%-6g" % (Lb, lam, pat, fm)
    if 'mu_star' not in o: print(tag, " FAIL:", o.get('fail'), flush=True); continue
    non = o.get('best_nonD5_at_star')
    nD5 += o['first_is_D5']
    print(tag, ": mu*=%.3e first D5=%s Hmin=%.2e nzero=%d smallest+ %.2e B=%.3e M_WR=%.3e | best non-D5 local min V=%s" % (
        o['mu_star'], o['first_is_D5'], o['hess_min'], o['n_zero'], o['hess_smallest_pos'], o['gw']['B'], o.get('M_WR', np.nan), ("%.3e" % non[0]) if non else 'none'), flush=True)
print("D5 first at %d of %d" % (nD5, len(cases)))
print("DONE")
