# Fixed-order one-loop radial depth at mu* (rg_report weakness 7 method): along unit direction n,
# V = phi^4 [V4(n) + A(n) + B(n) ln(phi^2/mu*^2)]; radial minimum depth (B/2) mu*^4 exp(-1 - 2(V4+A)/B) if B > 0.
# Directions: library + distinct local minima of V4 on the sphere at mu* (global search).
# usage: SX_CONTENT=.. py -3.11 -u depth.py MODE Lb lamN pat fm
import sys, numpy as np
import rx, gx
mode, Lb, lam, pat, fm = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5])
run = gx.make_run(Lb, lam, rx.pattern(pat, fm), mode)
ts, name = rx.find_mustar(run)
cs = run.c(ts); g4, g2, fT, fS, y = run.cpl(ts)
print("mode %s Lb %.3e lamN %g %s %g: mu* = %.4e first '%s'" % (mode, Lb, lam, pat, fm, rx.MR*np.exp(ts), name), flush=True)
res = rx.global_search(cs, n_random=30, n_each=2, seed=11)
dirs = dict(rx.LIB)
seen = []
for v, nm, x in res:
    if any(abs(v-s) < 1e-6 for s in seen): continue
    seen.append(v); dirs['min#%d(%s) V=%.3e' % (len(seen), nm, v)] = x
rows = []
for nm, x in dirs.items():
    gw = rx.GW(cs, x, g4, g2, fT, fS, y)
    if gw['B'] <= 0: rows.append((nm, gw['V'], gw['B'], np.nan, np.nan)); continue
    lnr = -0.5-(gw['V']+gw['A'])/gw['B']
    depth = 0.5*gw['B']*np.exp(-1-2*(gw['V']+gw['A'])/gw['B'])
    rows.append((nm, gw['V'], gw['B'], depth, np.exp(0.5*lnr)))
d5 = [r for r in rows if r[0] == 'D5 (R rank-1)'][0][3]
rows.sort(key=lambda r: -np.nan_to_num(r[3], nan=-1))
print("%-60s %-10s %-10s %-12s %-8s" % ('direction', 'V4(mu*)', 'B', 'depth/D5', 'phi/mu*'))
for r in rows[:25]:
    print("%-60s %-10.3e %-10.3e %-12.4g %-8.3f" % (r[0][:60], r[1], r[2], r[3]/d5, r[4]))
