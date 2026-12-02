exec(open('ref2.py').read().split("print('central predictions")[0])
import itertools
from scipy.optimize import minimize
rng = np.random.default_rng(9)
def scan(l, lsg, n=8):
    out = []
    for a,b,c,d in itertools.product((1,-1),repeat=4):
        s = np.array([a,b,1,c,d,1.0]); bb = (1e9, None)
        for k in range(n):
            z0 = np.zeros(10) if k == 0 else rng.uniform(-6, 6, 10)
            r = minimize(lambda w: chi2(w, s, 'VdagDV', l, lsg), z0, method='Powell', options=dict(maxiter=40000, xtol=1e-7, ftol=1e-10))
            if r.fun < bb[0]: bb = (r.fun, r.x)
        out.append((bb[0], (a,b,c,d), masses(qv+bb[1][:6]*qs, cv+bb[1][6:]*cs, s)))
    out.sort(key=lambda t: t[0]); return out[0]
for drop in (0, 1):
    w = np.ones(3); w[drop] = 1e6
    c2, p, m = scan(lep, ls*w)
    print('drop', LK[drop], 'chi2 %.3f pattern %s masses MeV %s' % (c2, p, np.round(m*1e3, 3).tolist()), flush=True)
# m_mu power with m_e dropped
for f in (0.5, 0.8, 1.25, 1.5):
    l = lep.copy(); s = ls.copy(); l[1] *= f; s[1] *= f; s[0] *= 1e6
    c2, p, m = scan(l, s, n=6)
    print('drop e, m_mu x%.2f: chi2 %.3f' % (f, c2), flush=True)
