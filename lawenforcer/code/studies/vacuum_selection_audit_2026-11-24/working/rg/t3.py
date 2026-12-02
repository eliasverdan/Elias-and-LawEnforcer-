import numpy as np, pickle, sys, time
import rge, gwlib
from rge import pattern
pts = []
for Lb in [1e16, 1e17, 2.435e18]:
    for lam in [0.01, 0.1, 1.0]:
        pts.append((Lb, lam, 'D', 0.3))
pts += [(1e16, 1.0, 'D', 0.5681), (1e16, 1.0, 'S', 1e-5)]
out = []
for Lb, lam, pat, fm in pts:
    print("=== Lambda_b=%.3e lamN=%g pattern %s f_max=%g" % (Lb, lam, pat, fm), flush=True)
    o = gwlib.analyse(Lb, lam, pattern(pat, fm), n_random=70, n_each=3, seed=1, log=lambda s: print(s, flush=True))
    print("  "+gwlib.summary(o), flush=True)
    o.pop('run', None)
    out.append(((Lb, lam, pat, fm), o))
    pickle.dump(out, open('t3_results.pkl', 'wb'))
print("DONE")
