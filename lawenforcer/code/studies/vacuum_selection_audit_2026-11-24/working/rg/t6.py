# Lambda_b / M_WR as a function of lamN at Lambda_b=1e16 (pattern D, f_max=0.3)
import numpy as np
import rge, gwlib
from rge import pattern
for lam in [0.05, 0.1, 0.2, 0.5, 1.0]:
    o = gwlib.quick(1e16, lam, pattern('D', 0.3), n_random=8, n_each=1)
    print("lamN=%g: mu*=%.4e  <phi>=%.4e  M_WR=%.4e  Lambda_b/M_WR=%.4g  Lambda_b/mu*=%.4g  D5 first=%s  B=%.4e" % (
        lam, o['mu_star'], o['phi_min'], o['M_WR'], 1e16/o['M_WR'], 1e16/o['mu_star'], o['first_is_D5'], o['gw']['B']), flush=True)
print("DONE")
