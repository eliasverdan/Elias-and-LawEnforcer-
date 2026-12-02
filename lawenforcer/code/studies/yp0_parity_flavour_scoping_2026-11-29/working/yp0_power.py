from yp0_test import *
import numpy as np
true = np.array([val[k] for k in LK])
for i, name in enumerate(LK):
    row = []
    for f in [0.2, 0.33, 0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0]:
        tgt = true.copy(); tgt[i] *= f
        tgt = np.sort(tgt)
        if not np.allclose(np.argsort(tgt), [0,1,2]): pass
        best = scan('real', lep_target=list(tgt), nstart=40, seed=3)[0][0]
        row.append((f, best))
    print(name, ' '.join(f"x{f}:{c:.2f}" for f, c in row), flush=True)
