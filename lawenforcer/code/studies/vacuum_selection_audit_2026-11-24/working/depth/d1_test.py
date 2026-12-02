import time, numpy as np
import dlib as D, scanfull as S
from dlib import rge, MR
t0 = time.time(); lib = S.Library(); print("lib %d dirs, %.1fs" % (len(lib.names), time.time()-t0))
for i, (nm, ds) in enumerate(zip(lib.names, lib.desc)): pass #print("  %2d %-45s %s" % (i, nm, ds))
for key in [(1e16, 1.0, 'D', 0.5681), (1e16, 0.01, 'D', 0.3)]:
    t1 = time.time(); o = S.analyse(*key, lib, full=True); dt = time.time()-t1
    print("\n", key, "time %.1fs  mu*=%.4e first=%s  t_lo=%.2f t_hi=%.2f (mu/Lb=%.2f) t_pert(c=1): mu/Lb=%.3f lambar_b=%.4f" % (dt, o['mu_star'], o['first'], o['t_lo'], o['t_hi'], np.exp(o['t_hi']-o['tb']), np.exp(o['t_pert']['1']-o['tb']), o['lambar_b']))
    # control of the tables: compare spline values with direct evaluation at 3 scales for 3 directions
    fl = D.Flow(*key[:2], D.pattern(key[2], key[3]), t_lo=-4.0); aux = o['aux']
    err = 0
    for t in [o['t_star'], o['t_star']+0.537, o['tb']-0.0123]:
        k = int(np.argmin(np.abs(aux['tf']-t))); tt = aux['tf'][k]
        P = D.QPot(fl.c(tt), fl.u(tt))
        for j in [0, 5, len(lib.names)-1]:
            v, A, B, parts, mv, nz = P.ABV(lib.X[j])
            err = max(err, abs(v-aux['V4'][j, k]), abs(A-aux['Af'][j, k]), abs(B-aux['Bf'][j, k]))
    print("   table/spline vs direct max abs error (V4, A, B): %.2e" % err)
    f = o['fo']; print("   fixed order mu*: win=%s V=%.3e phi/Lb=%.3f | D5 V=%.3e phi/Lb=%.3f  (phi_D5=%.4e GeV, M_WR=%.4e) | R1 win=%s" % (f['win'], f['V_win'], np.exp(f['lnphi_win']), f['V_D5'], np.exp(f['lnphi_D5']), key[0]*np.exp(f['lnphi_D5']), o['u_star'][1]*key[0]*np.exp(f['lnphi_D5'])/np.sqrt(2), f['winR1']))
    for sch in S.SCHEMES:
        for rg_ in S.RANGES:
            r = o['rg'][(sch, rg_)]
            print("   c=%-4s %-3s win=%-34s V=%10.3e phi/Lb=%8.4f int=%-5s lambar=%.3f | D5 V=%10.3e phi/Lb=%8.4f int=%-5s | non-D5 %-30s V=%10.3e phi/Lb=%7.4f" % (
                sch, rg_, r['win'][:34], r['V_win'], np.exp(r['lnphi_win']), r['int_win'], r['lambar_win'], r['V_D5'], np.exp(r['lnphi_D5']), r['int_D5'], r['non'][:30], r['V_non'], np.exp(r['lnphi_non'])))
