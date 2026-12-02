# Adversarial search: inf over complex symmetric Y^a of (Tr Y2^2 + T2)/Tr Y2^2, and of T2/Tr Y2^2
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(7)
def unpack(v, nS, nF):
    Y = (v[:nS*nF*nF] + 1j*v[nS*nF*nF:]).reshape(nS, nF, nF)
    return 0.5*(Y + np.transpose(Y, (0, 2, 1)))
def parts(Y):
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    Y2 = np.einsum('aij,ajk->ik', Yd, Y)
    t = np.trace(Y2 @ Y2).real
    T2 = 2*np.einsum('aij,bjk,akl,bli->', Yd, Y, Yd, Y).real
    return t, T2
res = {}
for nS in (1, 2, 3, 4, 6):
    for nF in (2, 3, 4, 6):
        best = 1e9; bestT = 1e9
        for s in range(12):
            v0 = rng.normal(size=2*nS*nF*nF)
            f = lambda v: (lambda p: (p[0] + p[1])/p[0])(parts(unpack(v, nS, nF)))
            g = lambda v: (lambda p: p[1]/p[0])(parts(unpack(v, nS, nF)))
            r = minimize(f, v0, method='BFGS', options={'maxiter': 400}); best = min(best, r.fun)
            r = minimize(g, v0, method='BFGS', options={'maxiter': 400}); bestT = min(bestT, r.fun)
        res[(nS, nF)] = (best, bestT)
        print(nS, nF, 'inf (TrY2^2+T2)/TrY2^2 ~ %.4f   inf T2/TrY2^2 ~ %.4f' % (best, bestT), flush=True)
