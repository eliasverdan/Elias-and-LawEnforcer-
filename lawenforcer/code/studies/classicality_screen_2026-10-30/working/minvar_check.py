"""Global minimum of the G-variance over unit H in Sym^2(C^8) (Perelomov's minimal-uncertainty criterion)."""
import numpy as np
from scipy.optimize import minimize
from kirwan_check import stats, sym, D5, S6
rng=np.random.default_rng(2)
for w4,w2 in ((1,1),(1,0.2),(1,5)):
    best=9;arg=None
    for t in range(12):
        r=minimize(lambda x:stats(sym(x),w4,w2)[1],rng.normal(size=128),method="BFGS")
        if r.fun<best: best,arg=r.fun,sym(r.x)
    H=arg/np.linalg.norm(arg)
    # weight of H in the (6,1) part: antisymmetric in colour
    Hr=H.reshape(4,2,4,2); anti=0.5*(Hr-Hr.transpose(2,1,0,3))
    print(f"w4={w4} w2={w2}: min var={best:.4f}; var(D5)={stats(D5,w4,w2)[1]:.3f}, var(S6)={stats(S6,w4,w2)[1]:.3f}; (6,1) weight of minimiser={np.linalg.norm(anti)**2:.3f}; rank={np.linalg.matrix_rank(H,1e-4)}")
