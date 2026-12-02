# Claim (5): all quartics zero at Lambda_b; minimiser of V4(m_R) on the unit sphere.
import numpy as np
import rge
from rge import pattern
for Lb in [1e16, 1e17, 2.435e18]:
    for pat, fm in [('D', 0.3), ('D', 0.5681), ('S', 1e-5)]:
        run = rge.Run(Lb, 0.0, pattern(pat, fm), tmin=0.0)
        c = run.c(0.0)
        res = rge.global_search(c, n_random=60, n_each=3, seed=3)
        v, nm, x = res[0]
        non = [(vv, n2, xx) for vv, n2, xx in res if not rge.is_D5(xx)]
        print("Lb=%.3e %s f=%g: quartic run reached t=%.3f; min V4(m_R) on sphere = %.5e from '%s' D5=%s  %s" % (Lb, pat, fm, run.tend, v, nm, rge.is_D5(x), rge.fmt_desc(x)), flush=True)
        print("      frac of starts -> D5: %.2f ; best non-D5 local min: %s" % (np.mean([rge.is_D5(xx) for _, _, xx in res]), ("V=%.5e [%s] %s" % (non[0][0], non[0][1], rge.fmt_desc(non[0][2]))) if non else "none"), flush=True)
        u = run.u(0.0); gw = rge.GW(c, x, u[0], u[1], u[2:5], u[5])
        wt = gw['hess_tangent']
        print("      tangent Hessian at minimiser: min %.3e, #|eig|<1e-9: %d, smallest positive %.3e" % (wt[0], np.sum(np.abs(wt) < 1e-9)-1, wt[wt > 1e-9][0]), flush=True)
print("DONE")
