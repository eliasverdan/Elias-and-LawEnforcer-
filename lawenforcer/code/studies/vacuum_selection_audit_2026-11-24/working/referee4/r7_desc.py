# lambda_N = 0.001 (1e16, D 0.3): does a completely broken Delta_R = Delta_L vacuum exist and is it several times deeper than D5?
# Descents in R^128 on the fixed-order potential at mu = Lambda_b (norm-only quartic, no running; cheap), then, from that end point,
# a short descent in the mu = 0.5 phi scheme and the Hessian there.
# usage: py -3.11 -u r7_desc.py [lamN] [do_c05: 0/1]
import sys, time, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import minimize
log = lambda s: print(s, flush=True)
lamN = float(sys.argv[1]) if len(sys.argv) > 1 else 0.001
do_c = int(sys.argv[2]) if len(sys.argv) > 2 else 1
fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3), t_lo=-2.0, up=np.log(8.0))
n5 = R.DIRS['D5']
rng = np.random.default_rng(5)

def describe(x, tt):
    r = np.linalg.norm(x); HR, HL, Ph = m.fields(x/r)
    fr = (2*np.sum(np.abs(HR)**2), 2*np.sum(np.abs(HL)**2), 2*np.sum(np.abs(Ph)**2))
    svR = np.linalg.svd(HR.reshape(8, 8), compute_uv=False); svL = np.linalg.svd(HL.reshape(8, 8), compute_uv=False)
    mv = R.vec_masses(x, fl.u(tt)); nz = mv[mv > 1e-9*mv[-1]]
    return "frac(R,L,Phi)=(%.3f,%.3f,%.3f) svR=%s svL=%s ; %d massless vectors, massive %.3f-%.3f Lb" % (
        *fr, np.round(svR, 3), np.round(svL, 3), 21-len(nz), np.sqrt(nz[0]), np.sqrt(nz[-1]))

def descend(V, x0, VD, rmax=12.0, maxiter=600):
    def fg(x):
        r = np.linalg.norm(x)
        if r > rmax or r < 0.05: return 1e6, np.zeros(128)
        v, g = V.grad(x); return v/abs(VD), g/abs(VD)
    res = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-10, ftol=1e-15))
    x = res.x; v, g = V.grad(x); return x, v, np.linalg.norm(g)/np.linalg.norm(x)**3, res.nfev

def hess(V, x, label):
    t0 = time.time(); r = np.linalg.norm(x); H, asym = V.hessian(x); sm = R.summarize(np.linalg.eigvalsh(H), r*r)
    log("      %s Hessian/phi^2: %d negative, %d zero, smallest positive %.3e, most negative %.3e [%.0fs]" % (label, sm['n_neg'], sm['n_zero'], sm['min_pos'], sm['neg'][0] if sm['n_neg'] else 0.0, time.time()-t0))

V = R.VRG(fl, 1.0, fixed_t=fl.tb)
rD, VD = min(V.radial_min(n5, 0.3, 8.0, ng=90)[0], key=lambda a: a[1])
log("lamN=%g fixed order at Lb: D5 radial minimum phi/Lb=%.4f V=%.5e" % (lamN, rD, VD))
best = None
starts = [('D5 + 5%% random', rD*n5+0.05*rD*R.unit(rng.normal(size=128))),
          ('D5 + 5%% random (2)', rD*n5+0.05*rD*R.unit(rng.normal(size=128))),
          ('R=L maximal rank + 5%% random', 2.3*(R.DIRS['R=L maximal rank']+0.05*R.unit(rng.normal(size=128)))),
          ('random direction, phi = 2 Lb', 2.0*R.unit(rng.normal(size=128))),
          ('random direction, phi = 2 Lb (2)', 2.0*R.unit(rng.normal(size=128))),
          ('random Delta-only direction, phi = 1.5 Lb', 1.5*R.unit(np.concatenate([rng.normal(size=120), np.zeros(8)])))]
for nm, x0 in starts:
    t0 = time.time(); x, v, gn, nf = descend(V, x0, VD)
    log("   from %-40s -> phi/Lb=%.4f V/V_D5=%.4f |grad|/phi^3=%.1e nfev=%d ; %s [%.0fs]" % (nm % (), np.linalg.norm(x), v/VD, gn, nf, describe(x, fl.tb), time.time()-t0))
    if best is None or v < best[1]: best = (x, v)
hess(V, best[0], 'deepest end point (fixed order at Lb)')
if do_c:
    for c in (0.5,):
        Vc = R.VRG(fl, c)
        rDc, VDc = min(Vc.radial_min(n5, 0.3, 8.0, ng=70)[0], key=lambda a: a[1])
        t0 = time.time(); x, v, gn, nf = descend(Vc, best[0], VDc, maxiter=150)
        log("mu = %.1f phi: D5 radial minimum phi/Lb=%.4f V=%.5e ; descent from the fixed-order end point -> phi/Lb=%.4f V/V_D5=%.4f |grad|/phi^3=%.1e nfev=%d ; %s [%.0fs]" % (
            c, rDc, VDc, np.linalg.norm(x), v/VDc, gn, nf, describe(x, Vc.t_of(np.linalg.norm(x))), time.time()-t0))
        hess(Vc, x, 'end point (mu = %.1f phi)' % c)
log("DONE")
