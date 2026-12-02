# B3 at (Lambda_b = 1e16, lambda_N = 1, pattern D 0.5681): D5 radial minimum in several scale choices, M_WR, Hessian for c = 0.5.
import sys, time, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import brentq, minimize_scalar
log = lambda s: print(s, flush=True)
Lb = 1e16
fl = R.Flow(Lb, 1.0, rge.pattern('D', 0.5681), t_lo=-2.5, up=np.log(1.5))
log("flow window: t_bot=%.3f (mu=%.3e GeV), tb=%.3f, t_top-tb=%.3f" % (fl.t_bot, R.MR*np.exp(fl.t_bot), fl.tb, fl.t_top-fl.tb))
n5 = R.DIRS['D5']
# mu*: V4(D5) = 0
f = lambda t: R.Point(fl.c(t), fl.u(t)).tree(n5)[0]
ts = np.linspace(fl.tb, max(fl.t_bot, -2.0)+0.01, 200); vs = np.array([f(t) for t in ts])
i = np.where(vs <= 0)[0][0]; tstar = brentq(f, ts[i], ts[i-1], xtol=1e-12)
ustar = fl.u(tstar)
log("mu* = %.5e GeV (t*=%.5f), g_R(mu*)=%.5f  max|c| at mu*: %.3f" % (R.MR*np.exp(tstar), tstar, ustar[1], np.max(np.abs(fl.c(tstar)))))
res = {}
# fixed order at mu*
V = R.VRG(fl, 1.0, fixed_t=tstar)
mins, _, _ = V.radial_min(n5, 0.003, 0.6, ng=80)
r0, v0 = min(mins, key=lambda a: a[1])
log("fixed order at mu*: phi=%.4e GeV, M_WR(g at mu*)=%.4e GeV, V=%.5e Lb^4" % (r0*Lb, ustar[1]*r0*Lb/np.sqrt(2), v0))
VFO = v0; MFO = ustar[1]*r0*Lb/np.sqrt(2)
# direction-dependent scale (one-loop term removed): phi = mu/c_n(mu), V = phi^4 V4(n; mu)
def auto(t):
    tot, det = R.Point(fl.c(t), fl.u(t)).val(n5, 0.0, detail=True)
    A = det['lS']+det['lV']+det['lF']; cn = np.exp(A/(2*det['B'])); phi = np.exp(t-fl.tb)/cn
    return phi**4*det['v4'], phi, cn
r_ = minimize_scalar(lambda t: auto(t)[0]/abs(VFO), bracket=(tstar-0.6, tstar-0.3, tstar-0.01), tol=1e-10)
va, pa, cn = auto(r_.x)
log("direction-dependent c (c_n=%.4f): phi=%.4e GeV, M_WR(g at mu*)=%.4e, M_WR(g at mu)=%.4e, V/V_FO=%.4f" % (cn, pa*Lb, ustar[1]*pa*Lb/np.sqrt(2), fl.u(r_.x)[1]*pa*Lb/np.sqrt(2), va/VFO))
log("   c       phi_min/Lb   phi (GeV)    M_WR[g(mu*)]   M_WR[g(c phi)]  /M_WR(FO)   V/V_FO    lam_bar-ish max|c|(mu)   loops/tree at min")
keep = {}
for c in (0.2, 0.25, 0.35, 0.47, 0.5, 0.7, 1.0, 1.4, 2.0):
    V = R.VRG(fl, c)
    r_hi = 0.6 if c <= 0.5 else min(0.6, 0.98*np.exp(fl.t_top-fl.tb)/c)
    r_lo = max(0.003, 1.02*np.exp(fl.t_bot-fl.tb)/c)
    mins, rs, vv = V.radial_min(n5, r_lo, r_hi, ng=90)
    if not mins:
        log("  %.2f     no interior minimum with V<0 along D5 for phi in [%.4f, %.2f] Lb ; V at ends %.3e, %.3e ; sign pattern: %s" % (c, r_lo, r_hi, vv[0], vv[-1], ''.join('-' if a < 0 else '+' for a in vv[::6])))
        continue
    # take the minimum at the smallest phi (the GW one); list the others
    mins.sort(); r1, v1 = mins[0]; t1 = V.t_of(r1)
    tot, det = V.P(t1).val(r1*n5, 2*(t1-fl.tb), detail=True)
    log("  %.2f     %.5f      %.4e   %.4e     %.4e      %.3f      %.3f     %.3f     %.3f   %s" % (c, r1, r1*Lb, ustar[1]*r1*Lb/np.sqrt(2), fl.u(t1)[1]*r1*Lb/np.sqrt(2),
        ustar[1]*r1*Lb/np.sqrt(2)/MFO, v1/VFO, np.max(np.abs(fl.c(t1))), (det['lS']+det['lV']+det['lF'])/det['v4'],
        ('other minima: %s' % mins[1:]) if len(mins) > 1 else ''))
    keep[c] = (r1, v1)
# Hessian at the c = 0.5 minimum
c = 0.5; V = R.VRG(fl, c); r1, v1 = keep[c]; x = r1*n5
t0 = time.time(); v, g = V.grad(x); H, asym = V.hessian(x); w = np.linalg.eigvalsh(H); sm = R.summarize(w, r1*r1)
log("c=0.5 D5 minimum: phi/Lb=%.5f (%.4e GeV), M_WR=%.4e (g at mu*) / %.4e (g at mu=c phi) GeV, |grad|/phi^3=%.1e" % (r1, r1*Lb, ustar[1]*r1*Lb/np.sqrt(2), fl.u(V.t_of(r1))[1]*r1*Lb/np.sqrt(2), np.linalg.norm(g)/r1**3))
log("   Hessian/phi^2: %d negative, %d zero (max |zero| %.1e), smallest positive %.5e, max %.4e  [%.0fs]" % (sm['n_neg'], sm['n_zero'], np.max(np.abs(sm['zero'])) if sm['n_zero'] else 0, sm['min_pos'], sm['max'], time.time()-t0))
pos = sm['w'][sm['w'] > 1e-6*sm['max']]
log("   lowest positive eigenvalues/phi^2: %s" % np.array2string(pos[:14], precision=4))
# same Hessian without the scalar loop (Goldstone / negative-m^2 log test)
V2 = R.VRG(fl, c, parts=(0, 1, 1)); mins, _, _ = V2.radial_min(n5, 0.004, 0.5, ng=80)
if mins:
    r2, v2 = sorted(mins)[0]; H2, _ = V2.hessian(r2*n5); sm2 = R.summarize(np.linalg.eigvalsh(H2), r2*r2)
    log("c=0.5 without the scalar loop: phi/Lb=%.5f ; Hessian/phi^2: %d negative, %d zero, smallest positive %.5e" % (r2, sm2['n_neg'], sm2['n_zero'], sm2['min_pos']))
else: log("c=0.5 without the scalar loop: no D5 minimum")
log("DONE")
