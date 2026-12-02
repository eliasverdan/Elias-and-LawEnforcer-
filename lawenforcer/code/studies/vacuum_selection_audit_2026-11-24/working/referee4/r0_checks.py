# sanity checks of my implementation + timing
import time, numpy as np
import r4lib as R
from r4lib import rge, m
log = lambda s: print(s, flush=True)
rng = np.random.default_rng(1)
fl = R.Flow(1e16, 0.01, rge.pattern('D', 0.3))
log("tb=%.4f  t_bot=%.3f t_top=%.3f" % (fl.tb, fl.t_bot, fl.t_top))
log("couplings at Lb: g4=%.5f g2=%.5f f=%s y=%.5f" % (fl.u(fl.tb)[0], fl.u(fl.tb)[1], fl.u(fl.tb)[2:5], fl.u(fl.tb)[5]))
# 1. norm-only start: V4 = lamN |x|^4/4 ?
x = rng.normal(size=128)
P = R.Point(fl.c(fl.tb), fl.u(fl.tb))
log("V4(x)/(lamN |x|^4/4) at Lb = %.12f" % (P.tree(x)[0]/(0.01*(x @ x)**2/4)))
wS = np.linalg.eigvalsh(P.scal_hess(R.unit(x)))
log("scalar masses^2 at norm-only (unit x), /lamN: min %.6f max %.6f (expect 1 x127, 3 x1)" % (wS[0]/0.01, wS[-1]/0.01))
# 2. gradient check (fixed couplings, fixed mu) vs finite differences
t = fl.tb-0.7; P = R.Point(fl.c(t), fl.u(t)); x = 0.8*R.unit(rng.normal(size=128))
t0 = time.time(); v, g = P.val_grad(x, 0.3); t1 = time.time()-t0
gn = np.zeros(128)
for i in range(0, 128, 9):
    e = np.zeros(128); e[i] = 1e-5
    gn[i] = (P.val(x+e, 0.3)-P.val(x-e, 0.3))/2e-5
idx = np.arange(0, 128, 9)
log("fixed-t gradient: analytic vs FD max rel diff %.2e  (one val_grad %.3fs)" % (np.max(np.abs(g[idx]-gn[idx]))/np.max(np.abs(g)), t1))
# 3. full gradient of V_RG vs FD
V = R.VRG(fl, 1.0); x = 1.1*R.unit(rng.normal(size=128))
t0 = time.time(); v, g = V.grad(x); t1 = time.time()-t0
for i in idx:
    e = np.zeros(128); e[i] = 1e-5
    gn[i] = (V.val(x+e)-V.val(x-e))/2e-5
log("V_RG gradient: analytic vs FD max rel diff %.2e  (one grad %.3fs)" % (np.max(np.abs(g[idx]-gn[idx]))/np.max(np.abs(g)), t1))
# 4. Callan-Symanzik check along D5: d/dt [V4(n;t)] vs 2B (+ 4 gamma V4)  at several t
n5 = R.DIRS['D5']
for dt_ in (0.0, -0.5, -1.0, 0.3):
    t = fl.tb+dt_; h = 1e-4
    d = (R.Point(fl.c(t+h), fl.u(t+h)).tree(n5)[0]-R.Point(fl.c(t-h), fl.u(t-h)).tree(n5)[0])/(2*h)
    tot, det = R.Point(fl.c(t), fl.u(t)).val(n5, 0.0, detail=True)
    log("t-tb=%+.1f: V4=%.5e dV4/dt=%.6e 2B=%.6e  (dV4/dt-2B)/(4 V4)=%.4e" % (dt_, det['v4'], d, 2*det['B'], (d-2*det['B'])/(4*det['v4']) if det['v4'] else np.nan))
# same along Phi identity and colour-rank1 x id (anomalous dimensions differ between Delta and Phi)
for nm in ('Phi unitary (identity)', 'R colour-rank1 x identity', 'R=L rank one (same vector)'):
    n = R.DIRS[nm]; t = fl.tb-0.5; h = 1e-4
    d = (R.Point(fl.c(t+h), fl.u(t+h)).tree(n)[0]-R.Point(fl.c(t-h), fl.u(t-h)).tree(n)[0])/(2*h)
    tot, det = R.Point(fl.c(t), fl.u(t)).val(n, 0.0, detail=True)
    log("%-28s t-tb=-0.5: V4=%.5e dV4/dt=%.6e 2B=%.6e  gamma_eff=(dV4/dt-2B)/(4 V4)=%.4e" % (nm, det['v4'], d, 2*det['B'], (d-2*det['B'])/(4*det['v4'])))
# 5. A/B on D5 at Lb
tot, det = R.Point(fl.c(fl.tb), fl.u(fl.tb)).val(n5, 0.0, detail=True)
A = det['lS']+det['lV']+det['lF']
log("D5 at Lb (lamN=0.01): V4=%.5e A=%.5e B=%.5e A/B=%.4f  -4A-2B=%.5f 4B=%.5f" % (det['v4'], A, det['B'], A/det['B'], -4*A-2*det['B'], 4*det['B']))
log("vector masses^2 at unit D5: %s" % np.round(R.vec_masses(n5, fl.u(fl.tb)), 5))
