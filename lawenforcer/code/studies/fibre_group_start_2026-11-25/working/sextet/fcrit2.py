# Critical f_max with an adaptive library: bisection on the library, global search at the last good value,
# add anything lower to the library, repeat.  usage: SX_CONTENT=.. py -3.11 -u fcrit2.py MODE Lb lamN [hi]
import sys, numpy as np, pickle, time
import rx, gx
mode, Lb, lam = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
hi0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.97
rng = np.random.default_rng(99)
DIRS = dict(rx.LIB)
for nm, x in rx.structured_starts(rng, 3): DIRS['s:%s#%d' % (nm, len(DIRS))] = x
t0 = time.time()
def good(f):
    r = gx.probe(Lb, lam, rx.pattern('D', f), mode, DIRS)
    if r['status'] != 'ok': return False, r
    return (r['d5'] and not r['saddle'] and r['B'] > 0), r
def desc(r):
    if r['status'] != 'ok': return r['status']
    return "mu*=%.3e first='%s' D5=%s saddle=%s B=%.3e" % (r['mu'], r['first'], r['d5'], r['saddle'], r['B'])
lo, hi = 0.5681, hi0
for rnd in range(5):
    g, r = good(lo)
    if not g: print("D5 not first at f=%.4f: %s" % (lo, desc(r)), flush=True); break
    while hi-lo > 0.002:
        mid = 0.5*(lo+hi); g, r = good(mid)
        print("  f=%.4f: %s (%.0fs)" % (mid, desc(r), time.time()-t0), flush=True)
        if g: lo = mid
        else: hi = mid
    print("ROUND %d: library bracket [%.4f, %.4f] (library size %d)" % (rnd, lo, hi, len(DIRS)), flush=True)
    _, r = good(hi)
    if r['status'] == 'ok':
        x = DIRS[r['first']]
        print("   just above: %s | %s | unbroken dim %d" % (desc(r), rx.fmt_desc(x), rx.unbroken_dim(x)), flush=True)
    o = gx.analyse(Lb, lam, rx.pattern('D', lo), mode, n_random=24, n_each=2, seed=5+rnd, below=None, dirs=DIRS,
                   log=lambda s: print(s, flush=True))
    new = {k: v for k, v in o['dirs_used'].items() if k not in DIRS}
    print("   global check at f=%.4f: first='%s' D5=%s, new directions: %d" % (lo, o.get('first'), o.get('first_is_D5'), len(new)), flush=True)
    if 'gw' in o and not o['first_is_D5']:
        x = o['x_first']
        print("   winner: %s | unbroken dim %d | tangent Hessian min %.2e, zero modes %d" % (rx.fmt_desc(x), rx.unbroken_dim(x), o['hess_min'], o['n_zero']), flush=True)
        pickle.dump(dict(x=x, f=lo, mode=mode, Lb=Lb, lam=lam), open('fcrit2_winner_%s_%g_%g.pkl' % (mode, Lb, lam), 'wb'))
    if not new:
        print("FINAL BRACKET f_crit in [%.4f, %.4f] (verified by global search at %.4f)" % (lo, hi, lo), flush=True)
        print(gx.summary(o), flush=True)
        break
    for k, v in new.items(): DIRS['r%d:%s' % (rnd, k)] = v
    hi = lo; lo = 0.5681
