# T4(a): raise f_max until D5 stops being the first flat direction / Hessian turns negative / B<=0.
import numpy as np, sys
import rge, gwlib
from rge import pattern
def probe(Lb, lam, pat, fm):
    f0 = pattern(pat, fm)
    o = gwlib.quick(Lb, lam, f0)
    if not o.get('ok', False) or 'mu_star' not in o:
        return dict(status='FAIL: '+str(o.get('fail')), d5first=None)
    d5 = gwlib.d5_crossing(o['run'])
    r = dict(status='ok', d5first=o['first_is_D5'], first=o['first'], mu=o['mu_star'], desc=rge.fmt_desc(o['x_first']),
             B_first=o['gw']['B'], hess_first=o['hess_min'], fb=o['u_b'][2:5], fs=o['u_star'][2:5])
    if d5: r.update(mu_d5=d5['mu'], B_d5=d5['B'], hess_d5=d5['hess_min'], nneg=int(np.sum(d5['hess'] < -1e-9)))
    return r
def show(tag, fm, r):
    if r['status'] != 'ok': print("  %s f_max=%.4f: %s" % (tag, fm, r['status']), flush=True); return
    print("  %s f_max=%.4f: first=%s (D5=%s) mu*=%.3e | f(Lb)=%s | at D5 crossing: mu=%.3e B=%.3e Hess_min=%.3e (#neg %d) | first dir: B=%.3e Hmin=%.2e %s" % (
        tag, fm, r['first'], r['d5first'], r['mu'], np.round(r['fb'], 3), r.get('mu_d5', np.nan), r.get('B_d5', np.nan), r.get('hess_d5', np.nan), r.get('nneg', -1), r['B_first'], r['hess_first'], '' if r['d5first'] else r['desc']), flush=True)
for (Lb, lam) in [(1e16, 1.0), (1e16, 0.1), (1e17, 0.01), (2.435e18, 0.1)]:
    for pat in ['D', 'S']:
        print("=== Lambda_b=%.3e lamN=%g pattern %s" % (Lb, lam, pat), flush=True)
        lastgood = None; firstbad = None
        for fm in [0.5681, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0]:
            r = probe(Lb, lam, pat, fm); show('scan', fm, r)
            good = (r['status'] == 'ok' and r['d5first'] and r.get('hess_d5', -1) > -1e-9 and r.get('B_d5', -1) > 0)
            if good: lastgood = fm
            else: firstbad = (fm, r); break
        if firstbad and lastgood:
            lo, hi = lastgood, firstbad[0]
            for it in range(5):
                mid = 0.5*(lo+hi); r = probe(Lb, lam, pat, mid); show('bisect', mid, r)
                good = (r['status'] == 'ok' and r['d5first'] and r.get('hess_d5', -1) > -1e-9 and r.get('B_d5', -1) > 0)
                if good: lo = mid
                else: hi = mid
            print("  --> critical f_max(m_R) in [%.4f, %.4f]" % (lo, hi), flush=True)
print("DONE")
