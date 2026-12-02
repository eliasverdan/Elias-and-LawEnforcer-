# usage: SX_CONTENT=.. py -3.11 -u runpt.py MODE TAG tier "Lb,lam,pat,fm;Lb,lam,pat,fm;..."
#   tier: full (n_random=40,n_each=3, below) | quick (n_random=12, n_each=1, no below)
import sys, pickle, numpy as np, time
import rx, gx
mode, tag, tier, spec = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
pts = []
for s in spec.split(';'):
    a = s.split(','); pts.append((float(a[0]), float(a[1]), a[2], float(a[3])))
out = []
fn = 'res_%s_%s.pkl' % (mode, tag)
for Lb, lam, pat, fm in pts:
    print("=== %s Lambda_b=%.3e lamN=%g pattern %s %g" % (mode, Lb, lam, pat, fm), flush=True)
    kw = dict(n_random=40, n_each=3, below=0.05) if tier == 'full' else dict(n_random=12, n_each=1, below=None)
    o = gx.analyse(Lb, lam, rx.pattern(pat, fm), mode, seed=1, log=lambda s: print(s, flush=True), **kw)
    print("  "+gx.summary(o), flush=True)
    o.pop('run', None); o.pop('dirs_used', None)
    out.append(((Lb, lam, pat, fm), o))
    pickle.dump(out, open(fn, 'wb'))
print("DONE", flush=True)
