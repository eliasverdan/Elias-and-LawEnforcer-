# B4 at (Lambda_b = 1e16, lambda_N = 0.03, pattern D 0.3): D5 against the named competitors in several scale choices.
# usage: py -3.11 -u r3_b4.py [lamN]
import sys, time, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import brentq, minimize
log = lambda s: print(s, flush=True)
lamN = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03
fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3), t_lo=-2.0, up=np.log(4.0))
n5 = R.DIRS['D5']
f = lambda t: R.Point(fl.c(t), fl.u(t)).tree(n5)[0]
ts = np.linspace(fl.tb, fl.tb-6, 300); vs = np.array([f(t) for t in ts]); i = np.where(vs <= 0)[0][0]
tstar = brentq(f, ts[i], ts[i-1], xtol=1e-12)
log("lamN=%g: mu*/Lb = %.5f" % (lamN, np.exp(tstar-fl.tb)))
for nm, V in [('c=0.5', R.VRG(fl, 0.5)), ('c=1', R.VRG(fl, 1.0)), ('c=2', R.VRG(fl, 2.0)), ('fixed order at mu*', R.VRG(fl, 1.0, fixed_t=tstar)),
              ('fixed order at Lb', R.VRG(fl, 1.0, fixed_t=fl.tb))]:
    log("--- scheme %s" % nm)
    rows = []
    for dn, n in R.DIRS.items():
        mins, rs, vv = V.radial_min(n, 0.02, 3.0, ng=80)
        ins = [a for a in mins if a[0] <= 1.0]
        best_in = min(ins, key=lambda a: a[1]) if ins else None
        best_all = min(mins, key=lambda a: a[1]) if mins else None
        vb = V.val(n)       # value on the boundary phi = Lb
        gn = np.nan
        if best_in is not None:
            x = best_in[0]*n; v, g = V.grad(x); gn = np.linalg.norm(g)/best_in[0]**3
        rows.append((dn, best_in, best_all, vb, gn))
    VD = rows[0][1][1]
    for dn, bi, ba, vb, gn in rows:
        log("   %-32s interior min (phi<=Lb): %s  V/V_D5=%s  |grad|/phi^3=%.1e | min within 3 Lb: %s | V(phi=Lb)/|V_D5|=%+.3f" % (
            dn, ('phi=%.4f V=%.4e' % bi) if bi else 'none', ('%.4f' % (bi[1]/VD)) if bi else '  -  ', gn,
            ('phi=%.4f V/V_D5=%.4f' % (ba[0], ba[1]/VD)) if ba else 'none', vb/abs(VD)))
log("DONE")
