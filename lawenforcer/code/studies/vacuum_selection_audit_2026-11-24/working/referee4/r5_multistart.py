# Independent random-start descents in the full R^128 on the FIXED-ORDER one-loop potential (couplings and mu frozen at mu*,
# the first-flat scale; this is a fixed function on field space, cheap to evaluate).  Not a proof; a cross-check of
# "D5 is the deepest minimum" at lambda_N = 0.03 and of "D5 is not" at 0.01.
# usage: py -3.11 -u r5_multistart.py <lamN> <nstarts> [mu: star|Lb]
import sys, time, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import brentq, minimize
log = lambda s: print(s, flush=True)
lamN = float(sys.argv[1]); N = int(sys.argv[2]); where = sys.argv[3] if len(sys.argv) > 3 else 'star'
fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3), t_lo=-2.0, up=0.5)
n5 = R.DIRS['D5']
f = lambda t: R.Point(fl.c(t), fl.u(t)).tree(n5)[0]
ts = np.linspace(fl.tb, fl.tb-6, 300); vs = np.array([f(t) for t in ts]); i = np.where(vs <= 0)[0][0]
tstar = brentq(f, ts[i], ts[i-1], xtol=1e-12)
t0_ = tstar if where == 'star' else fl.tb
V = R.VRG(fl, 1.0, fixed_t=t0_)
mins, _, _ = V.radial_min(n5, 0.02, 3.0, ng=80); rD, VD = min(mins, key=lambda a: a[1])
log("lamN=%g fixed order at mu/Lb=%.4f : D5 minimum phi/Lb=%.4f V=%.5e" % (lamN, np.exp(t0_-fl.tb), rD, VD))
rng = np.random.default_rng(11)
def rc(shape): return rng.normal(size=shape)+1j*rng.normal(size=shape)
def start(k):
    typ = k % 6
    if typ == 0: n = R.unit(rng.normal(size=128))
    elif typ == 1: x = np.zeros(128); x[:60] = rng.normal(size=60); n = R.unit(x)
    elif typ == 2: x = np.zeros(128); x[:120] = rng.normal(size=120); n = R.unit(x)
    elif typ == 3:
        a = rc((4, 4)); s = rc((2, 2)); n = rge.dirvec(HR=rge.delta_from(a+a.T, s+s.T))
    elif typ == 4:
        a = rc((4, 4)); s = rc((2, 2)); b = rc((4, 4)); s2 = rc((2, 2)); n = rge.dirvec(HR=rge.delta_from(a+a.T, s+s.T), HL=rge.delta_from(b+b.T, s2+s2.T), Phi=0.5*rc((2, 2)))
    else:
        x = np.zeros(128); x[120:] = rng.normal(size=8); x[:120] = 0.3*rng.normal(size=120); n = R.unit(x)
    return n*rD*np.exp(rng.uniform(np.log(0.3), np.log(2.5)))
RMAX = 6.0
ends = []
for k in range(N):
    x0 = start(k); t1 = time.time()
    def fg(x):
        r = np.linalg.norm(x)
        if r > RMAX or r < 1e-3: return 1e6, np.zeros(128)
        v, g = V.grad(x); return v/abs(VD), g/abs(VD)
    res = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=1500, gtol=1e-9, ftol=1e-15))
    x = res.x; r = np.linalg.norm(x); v, g = V.grad(x)
    HR, HL, Ph = m.fields(x/r)
    fr = (2*np.sum(np.abs(HR)**2), 2*np.sum(np.abs(HL)**2), 2*np.sum(np.abs(Ph)**2))
    sv = np.linalg.svd((HR if fr[0] >= fr[1] else HL).reshape(8, 8), compute_uv=False)
    isD5 = bool(rge.is_D5(x/r, tol=1e-3))
    mv = R.vec_masses(x, fl.u(t0_)); nun = int(np.sum(mv < 1e-9*mv[-1]))
    ends.append((v/VD, r, isD5, nun))
    log("  start %2d (type %d, phi0/phiD5=%.2f, V0/|VD|=%+.2e) -> phi/Lb=%.4f V/V_D5=%.5f |g|/phi^3=%.1e nfev=%d D5=%s unbroken=%d frac=(%.2f,%.2f,%.2f) sv=%s [%.0fs]" % (
        k, k % 6, np.linalg.norm(x0)/rD, V.val(x0)/abs(VD), r, v/VD, np.linalg.norm(g)/r**3, res.nfev, isD5, nun, *fr, np.round(sv[:4], 3), time.time()-t1))
e = np.array([(a, b, c, d) for a, b, c, d in ends])
log("SUMMARY lamN=%g: %d starts ; ended on D5 orbit: %d ; deepest end V/V_D5 = %.5f (D5=%s, phi/Lb=%.3f) ; ends deeper than D5 by >1e-4: %d" % (
    lamN, N, int(np.sum(e[:, 2])), np.max(e[:, 0]), bool(e[np.argmax(e[:, 0]), 2]), e[np.argmax(e[:, 0]), 1], int(np.sum(e[:, 0] > 1+1e-4))))
vals = sorted(set(np.round(e[:, 0], 3)), reverse=True)
log("distinct end values V/V_D5 (rounded): %s" % vals[:12])
log("DONE")
