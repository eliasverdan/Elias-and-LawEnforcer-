# T5 proxy: renormalisation-scale variation of the gauge/Yukawa couplings inside the quartic beta (mu -> kappa*mu),
# a standard stand-in for the size of uncomputed higher-order terms.  Effect on selection and on mu*.
import numpy as np
import rge, gwlib
from rge import pattern
for (Lb, lam, pat, fm) in [(1e16, 1.0, "D", 0.5681), (1e16, 0.1, "D", 0.3)]:
    for kap in [0.5, 1.0, 2.0]:
        o = gwlib.quick(Lb, lam, pattern(pat, fm), n_random=8, n_each=1, shift=np.log(kap))
        if 'mu_star' not in o: print("FAIL", o.get('fail')); continue
        print("Lb=%.3e lamN=%g %s %g kappa=%.1f: mu*=%.4e D5 first=%s Hmin=%.1e smallest+ %.3e B=%.4e M_WR=%.4e" % (
            Lb, lam, pat, fm, kap, o['mu_star'], o['first_is_D5'], o['hess_min'], o['hess_smallest_pos'], o['gw']['B'], o.get('M_WR', np.nan)), flush=True)
print("DONE")
