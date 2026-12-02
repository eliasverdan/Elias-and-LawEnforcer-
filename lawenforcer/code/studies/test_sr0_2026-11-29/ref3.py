_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
exec(open('ref2.py').read().split("print('central predictions")[0])
import json
o = json.load(open(str(_REPO / "code/results/sr0_run1.json")))['primary']
z = np.array(o['nuisance_pulls']); sg = np.array(list(o['signs_u'])+[1.0]+list(o['signs_d'])+[1.0])
print('pattern', sg, 'my chi2 at SR0 best pulls', chi2(z, sg))
for dd in (-1, 0, 1, 2):
    zz = z.copy(); zz[9] += dd; print(' delta pull', zz[9], chi2(zz, sg))
from scipy.optimize import minimize
best = (chi2(z, sg), z)
rng = np.random.default_rng(5)
for k in range(30):
    z0 = z + (0 if k == 0 else rng.normal(size=10)*1.5)
    r = minimize(lambda w: chi2(w, sg), z0, method='Powell', options=dict(maxiter=100000, xtol=1e-8, ftol=1e-12))
    r = minimize(lambda w: chi2(w, sg), r.x, method='Nelder-Mead', options=dict(maxiter=100000, maxfev=100000, xatol=1e-9, fatol=1e-12))
    if r.fun < best[0]: best = (r.fun, r.x)
print('polished min', best[0], np.round(best[1], 3))
zb = best[1]; q = qv+zb[:6]*qs; m = masses(q, cv+zb[6:]*cs, sg)
print('m_d ratio', q[3]/qv[3], 'm_d(mR) MeV', q[3]*1e3, 'm_e/m_d pred', m[0]/q[3], 'data m_e/m_d(central)', lep[0]/qv[3], 'lepton pulls', np.round((m-lep)/ls, 2))
# wide global search with Powell from many random starts in +-8 sigma box, all 16 t,b>0 patterns
import itertools
allb = []
for a,b,c,d in itertools.product((1,-1),repeat=4):
    s = np.array([a,b,1,c,d,1.0]); bb = 1e9
    for k in range(25):
        z0 = rng.uniform(-8, 8, 10) if k else z
        r = minimize(lambda w: chi2(w, s), z0, method='Powell', options=dict(maxiter=50000, xtol=1e-7, ftol=1e-10))
        bb = min(bb, r.fun)
    allb.append((round(bb, 2), (a,b,c,d)))
print(sorted(allb))
