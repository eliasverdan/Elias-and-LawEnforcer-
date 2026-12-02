# T4(a) continued, library-first detection with global-search verification at the bracket ends.
import numpy as np, time
import rge, scanlib as S
from rge import pattern
def crit(Lb, lam, pat):
    t0 = time.time()
    grid = [0.5681, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2.0]
    for attempt in range(3):
        lo = None; hi = None; rlo = None; rhi = None
        for fm in grid:
            r = S.probe(Lb, lam, pattern(pat, fm))
            if S.good(r): lo = fm; rlo = r
            else: hi = fm; rhi = r; break
        if hi is None: print("  no change up to f_max=%g" % grid[-1], flush=True); return
        if lo is None: print("  already fails at f_max=%g: %s" % (hi, S.desc(rhi)), flush=True); return
        for it in range(6):
            mid = 0.5*(lo+hi); r = S.probe(Lb, lam, pattern(pat, mid))
            if S.good(r): lo = mid; rlo = r
            else: hi = mid; rhi = r
        key, res = S.verify(rlo, seed=attempt)
        if key is None: break
        print("  (verification at f_max=%.4f found a lower direction '%s'; library enlarged, redoing)" % (lo, key), flush=True)
    print("  critical f_max(m_R) in [%.4f, %.4f]   (%.0fs)" % (lo, hi, time.time()-t0), flush=True)
    print("    below: f(Lb)=%s f(mu*)=%s : %s ; verification: %.0f%% of starts -> D5" % (np.round(rlo['ub'][2:5], 3), np.round(rlo['u'][2:5], 3), S.desc(rlo), 100*np.mean([rge.is_D5(x) for _, _, x in res])), flush=True)
    if rhi['status'] == 'ok':
        if rhi['saddle']: k2, res2 = S.verify(rhi, seed=7, dt=0.02); rhi['below'] = rge.fmt_desc(res2[0][2])
        print("    above: f(Lb)=%s f(mu*)=%s : %s" % (np.round(rhi['ub'][2:5], 3), np.round(rhi['u'][2:5], 3), S.desc(rhi)), flush=True)
    else: print("    above: %s" % S.desc(rhi), flush=True)
for (Lb, lam) in [(1e16, 1.0), (1e16, 0.1), (1e16, 0.01), (1e17, 0.01), (2.435e18, 0.1), (2.435e18, 1.0)]:
    for pat in ['D', 'S', 'H']:
        print("=== Lambda_b=%.3e lamN=%g pattern %s" % (Lb, lam, pat), flush=True)
        crit(Lb, lam, pat)
print("DONE")
