# Cheap scan machinery: first-flat-direction detection on a growing library of directions,
# with global-search verification on demand.  Discovered directions are added to the library.
import numpy as np
import model as m, rge
from rge import find_mustar, ivals, MR

DIRS = dict(rge.LIB)
_rng = np.random.default_rng(99)
for nm, x in rge.structured_starts(_rng, 3): DIRS['s:%s#%d' % (nm, len(DIRS))] = x
# a few more hand-made competitors
DIRS['R=L colour-identity x identity'] = rge.dirvec(HR=rge.delta_from(np.eye(4), rge.I2), HL=rge.delta_from(np.eye(4), rge.I2))
DIRS['R colour-rank1 x identity + L same'] = rge.dirvec(HR=rge.delta_from(rge.ll, rge.I2), HL=rge.delta_from(rge.ll, rge.I2))
DIRS['R+L rank-1 same + Phi diag(1,0)'] = rge.dirvec(HR=rge.delta_from(rge.ll, rge.P_up), HL=rge.delta_from(rge.ll, rge.P_up), Phi=np.diag([1.0, 0]))

def probe(Lb, lam, f0, extra=None, **kw):
    run = rge.Run(Lb, lam, f0, extra=extra, tmin=-14.0, **kw)
    if not run.ok: return dict(status='runfail: '+run.fail)
    names = list(DIRS); IV = ivals(np.array([DIRS[k] for k in names]))
    v0 = IV @ run.c0
    if np.min(v0) <= 0: return dict(status='start-not-positive', first=names[int(np.argmin(v0))], run=run)
    ts, name = find_mustar(run, DIRS)
    if ts is None: return dict(status='no-crossing (run ended at mu=%.2e)' % (MR*np.exp(run.tend)), run=run)
    d5 = bool(rge.is_D5(DIRS[name]))
    u = run.u(ts)
    r = dict(status='ok', t=ts, mu=MR*np.exp(ts), first=name, d5=d5, run=run, u=u, ub=run.u(run.tb), saddle=False)
    gw = rge.GW(run.c(ts), DIRS[name], u[0], u[1], u[2:5], u[5])
    r['hmin'] = gw['hess_tangent'][0]; r['B'] = gw['B']; r['hess'] = gw['hess_tangent']
    scale = np.max(np.abs(gw['hess_tangent']))
    if r['hmin'] < -1e-7*scale: r['saddle'] = True
    return r
def good(r):
    return r['status'] == 'ok' and r['d5'] and not r['saddle'] and r['B'] > 0
def verify(r, seed=0, n_random=14, n_each=1, dt=0.0):
    """global search at mu* (or dt below): if a lower direction exists add it to DIRS and return its key."""
    run = r['run']; cs = run.c(r['t']-dt)
    res = rge.global_search(cs, n_random=n_random, n_each=n_each, seed=seed, polish=2)
    vmin, nm, x = res[0]
    if dt == 0.0 and vmin < -1e-7*np.max(np.abs(cs)):
        key = 'found#%d:%s' % (len(DIRS), nm); DIRS[key] = x; return key, res
    if dt > 0 and not rge.is_D5(x):
        key = 'found#%d:%s' % (len(DIRS), nm); DIRS[key] = x; return key, res
    return None, res
def robust_probe(Lb, lam, f0, extra=None, seed=0, max_iter=4, **kw):
    """probe + global-search verification loop (library is enlarged until the search finds nothing lower)."""
    for it in range(max_iter):
        r = probe(Lb, lam, f0, extra=extra, **kw)
        if r['status'] != 'ok': return r
        if r['saddle']:
            key, res = verify(r, seed=seed+it, dt=0.02)
            r['below'] = rge.fmt_desc(res[0][2])
            if key is None: return r
            continue
        key, res = verify(r, seed=seed+it)
        if key is None:
            r['frac_d5'] = np.mean([rge.is_D5(x) for _, _, x in res])
            non = [(v, x) for v, _, x in res if not rge.is_D5(x)]
            r['best_non'] = (non[0][0], rge.fmt_desc(non[0][1])) if non else None
            return r
    return r
def desc(r):
    if r['status'] != 'ok': return r['status']+(' ['+r.get('first', '')+']' if r.get('first') else '')
    s = "mu*=%.3e first='%s' D5=%s%s Hmin=%.2e B=%.3e" % (r['mu'], r['first'], r['d5'], ' SADDLE' if r['saddle'] else '', r['hmin'], r['B'])
    if not r['d5'] or r['saddle']: s += " | "+rge.fmt_desc(DIRS[r['first']])
    if 'below' in r: s += " | lowest just below: "+r['below']
    return s
