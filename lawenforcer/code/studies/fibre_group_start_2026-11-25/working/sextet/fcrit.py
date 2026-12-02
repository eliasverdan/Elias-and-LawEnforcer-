# Critical f_max (pattern D) at which D5 stops being the first flat direction (or becomes a saddle).
# usage: SX_CONTENT=.. py -3.11 -u fcrit.py MODE Lb lamN
import sys, numpy as np, pickle, time
import rx, gx
mode, Lb, lam = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
pat = sys.argv[4] if len(sys.argv) > 4 else 'D'
rng = np.random.default_rng(99)
DIRS = dict(rx.LIB)
for nm, x in rx.structured_starts(rng, 3): DIRS['s:%s#%d' % (nm, len(DIRS))] = x
t0 = time.time()
def good(f):
    r = gx.probe(Lb, lam, rx.pattern(pat, f), mode, DIRS)
    if r['status'] != 'ok': return None, r
    return (r['d5'] and not r['saddle'] and r['B'] > 0), r
def desc(r):
    if r['status'] != 'ok': return r['status']
    return "mu*=%.3e first='%s' D5=%s saddle=%s hmin=%.2e B=%.3e" % (r['mu'], r['first'], r['d5'], r['saddle'], r['hmin'], r['B'])
lo, hi = 0.5681, 1.6
for it in range(6):
    glo, rlo = good(lo); print("f=%.4f: %s" % (lo, desc(rlo)), flush=True)
    ghi, rhi = good(hi); print("f=%.4f: %s" % (hi, desc(rhi)), flush=True)
    if glo and (ghi is False or ghi is None): break
    if not glo: print("D5 not good at lower end"); break
    hi = hi*1.3
while hi-lo > 0.002:
    mid = 0.5*(lo+hi)
    g, r = good(mid); print("f=%.4f: %s  (%.0fs)" % (mid, desc(r), time.time()-t0), flush=True)
    if g: lo = mid
    else: hi = mid
print("BRACKET f_crit in [%.4f, %.4f]" % (lo, hi), flush=True)
_, r = good(hi); print("just above: %s | %s" % (desc(r), rx.fmt_desc(DIRS[r['first']]) if r['status'] == 'ok' else ''), flush=True)
if r['status'] == 'ok': print("   unbroken dim of the winner: %d" % rx.unbroken_dim(DIRS[r['first']]), flush=True)
# global-search check at the last good value
o = gx.analyse(Lb, lam, rx.pattern(pat, lo), mode, n_random=24, n_each=2, seed=5, below=None, dirs=DIRS, log=lambda s: print(s, flush=True))
print("global check at f=%.4f: %s" % (lo, gx.summary(o)), flush=True)
