"""Referee C: the angle-averaged C1|E1|P1 variant (the report's 'marginal' entry), reduced search, one optimisation
sample per process. Usage: python -E ref_e1_avg.py SEED > ref_e1_avg_SEED.txt
(The full ref_e1.py 'b' run was stopped by the referee after 17 minutes without finishing one seed.)"""
import sys, time
import numpy as np
from scipy.optimize import minimize
seed = int(sys.argv[1]); sys.argv = ['x', 'none']
import ref_e1 as E
R = E.R; T0 = time.time()
GRID = E.GRID; g4, gR = 1.0, 1.0; N = 256
en = E.Eng('C1', seed, N); ev = E.Eng('C1', 777001, 2000)
f = lambda l: en.fg(GRID, g4, gR, l)
kbar = np.mean([R.a_t(c) - c for c in GRID])
mm = lambda k, gam: E.F5 @ np.array([gam, -k * g4 ** 2, -2 * k * gR ** 2, 0, 0])
starts = [('momentmap gam=%g' % g, mm(kbar, g)) for g in (100.0, 400.0, 1500.0)] + [('opposite-sign momentmap gam=400', mm(-kbar, 400.0)),
          ('pure t^2 gam=400', mm(0.0, 400.0))]
print('C1|E1|P1|avg, optimisation sample seed %d N = %d; kbar = %.4f; gauge-only %.5f; t^2 ray %.6f' % (seed, N, kbar, f(np.zeros(5))[0], f(mm(0, 1e7))[0]), flush=True)
res = []
for nm, s0 in starts:
    r = minimize(f, s0, jac=True, method='L-BFGS-B', bounds=[(-2e4, 2e4)] * 5, options={'maxiter': 400, 'ftol': 1e-15, 'gtol': 1e-10})
    res.append((r.fun, r.x, nm))
    print('   %.7f [%s] its %d  %s' % (r.fun, nm, r.nit, E.desc(r.x)), flush=True)
res.sort(key=lambda t: t[0]); best = res[0][1]
cons = [{'type': 'eq', 'fun': lambda l: np.array([E.etaA @ l]), 'jac': lambda l: E.etaA[None, :]}]
cb = None
for s0 in [best, res[1][1], mm(0.0, 400.0)]:
    s0 = s0 - E.etaA * (E.etaA @ s0) / (E.etaA @ E.etaA)
    r = minimize(f, s0, jac=True, method='SLSQP', constraints=cons, bounds=[(-2e4, 2e4)] * 5, options={'maxiter': 500, 'ftol': 1e-15})
    if cb is None or r.fun < cb[0]:
        cb = (r.fun, r.x)
pb = ev.per_sample(GRID, g4, gR, best); pc = ev.per_sample(GRID, g4, gR, cb[1]); dd = pc - pb
pt = ev.per_sample(GRID, g4, gR, mm(0, 1e7)) - pb
print('best %.7f %s' % (res[0][0], E.desc(best)))
print('best with eta_A = 0: %.7f %s' % (cb[0], E.desc(cb[1])))
print('depth: opt %.3e ; eval paired %.3e +- %.1e (%.1f s.e.) ; t^2 ray minus best, eval paired %.3e +- %.1e' % (
    cb[0] - res[0][0], dd.mean(), dd.std() / np.sqrt(2000), dd.mean() / (dd.std() / np.sqrt(2000)), pt.mean(), pt.std() / np.sqrt(2000)))
# profile along gam at fixed (c1, c3) of the best point: is the minimum in gam genuine or a slow runaway?
co = E.Minv @ best
print('profile in gam at the best (c1, c3, c13, c5):')
for gmul in (0.25, 0.5, 1.0, 2.0, 4.0, 16.0):
    l = E.F5 @ np.array([co[0] * gmul, co[1], co[2], co[3], co[4]])
    print('   gam %10.2f  opt-sample value %.7f' % (co[0] * gmul, f(l)[0]))
print('(%.0f s)' % (time.time() - T0))
