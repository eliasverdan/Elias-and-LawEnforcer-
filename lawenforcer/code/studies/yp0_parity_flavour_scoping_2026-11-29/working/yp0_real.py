import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]
from yp0_test import *
import numpy as np
for fl in [0.02, 0.01]:
    import yp0_test as Y
    Y.lsig = {k: max(sig[k]/val[k], fl)*val[k] for k in LK}
    res = scan('real', nstart=150, seed=7)
    print(f"== real mode, lepton floor {fl}")
    for c2, su, sd, p, f in res[:6]:
        print(f"  chi2={c2:9.3f} su={su} sd={sd} x={p[10]:.5g} y={p[11]:.5g} lepton pulls={np.round(f[-3:],2)} nuis pulls={np.round(f[:-3],2)}")
