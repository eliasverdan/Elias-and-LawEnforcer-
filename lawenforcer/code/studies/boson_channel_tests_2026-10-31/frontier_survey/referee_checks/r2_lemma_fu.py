"""Referee check 1 (31 Oct 2026): Lemma FU, numerical test by DIRECT evaluation of depth_core.V4 at the special
states (depth_scan.Hstate/V4M for D5, E, S, T; depth_core.coeffs for Q, Ku, Kd, du; a Phi-unit vector), for random
members of the class, NOT through fast_scan's LIN table. The true Phi-sphere minimum is min(du, dunit) exactly
(r1_closed_forms_output.txt); it is also re-checked here by multi-start on a subsample.
Also: an adversarial search by differential evolution (a different optimiser from the author's SLSQP), the
behaviour of the depth ratio as c_Sp -> -infinity, and two relaxations of the hypothesis (c_Sm below F(2); c_X10
above F(6)) to see which channel the obstruction can be lifted in.
Output: r2_lemma_fu_output.txt
"""
import os, sys, time
import numpy as np
from scipy.optimize import differential_evolution, minimize
HERE = os.path.dirname(os.path.abspath(__file__))
DEPTH = os.path.join(HERE, '..', '..', 'depth')
sys.path.insert(0, DEPTH)
import depth_core as DC
import depth_scan as DS

OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

HS = {k: DS.Hstate(k) for k in ('D5', 'E', 'S', 'T')}
xun = np.zeros(80); xun[DC.NH + 0] = 1/np.sqrt(2); xun[DC.NH + 6] = 1/np.sqrt(2)   # Phi = 1/sqrt2 (unitary)

def direct(c):
    """all quantities by direct V4 evaluation."""
    w = DC.weights(c)
    co = DC.coeffs(w)
    VE, VS, VT = (DS.V4M(HS[k], w) for k in ('E', 'S', 'T'))
    dun = DC.V4(xun, w)
    return co['Q'], co['Ku'], co['Kd'], co['du'], dun, VE, VS, VT

def closed(c):
    g = lambda k: c.get(k, 0.0)
    c1, c3, c13, x, cm, cp, cL3 = g('R15'), g('R3'), g('R153'), g('X10'), g('Sm'), g('Sp'), g('L3')
    Q = 1 - 3/8*c1 - c3/8 - 3/8*c13 - (cm + cp)/16
    return (Q, 0.5 - c3/8 - x/4 - cp/8, (c3 - cp)/8, 1/8 - (cL3 + c3)/32 - cp/16, (1 - cp)/16,
            Q + (2*c1 + c3 - 3*c13)/8, Q + (c3 + 3*c13 - 4)/8, Q + (c1 + c13 - 2)/4)

def cls(s, t, r, f0, p, x10=None, sm=None):
    c = dict(L15=t, L3=r, L153=s, R15=t, R3=r, R153=s, X6=t, X10=s if x10 is None else x10,
             Sm=f0 if sm is None else sm, Sp=p)
    return c

def status(c, fast=False):
    Q, Ku, Kd, du, dun, VE, VS, VT = (closed(c) if fast else direct(c))
    W = (Q > 0) and (VE > Q) and (VS > Q) and (VT > Q)
    O = (Ku > 0) and (Kd > Ku)
    dmin = min(du, dun)
    R = (dmin > 0) and (Ku**2 < 4*Q*dmin)
    ratio = Ku**2/(4*Q*dmin) if (Q > 0 and dmin > 0) else np.inf
    return W, O, R, ratio, 4*Q*dmin - Ku**2

rng = np.random.default_rng(20261031)
t0 = time.time()
pr('R2 REFEREE: LEMMA FU by direct depth_core.V4 evaluation (no LIN table)')
# 1. random members of the class, concentrated near F = 1 where W&O is non-empty
N = 20000
nWO = nWOR = 0; best = np.inf; bestc = None
for i in range(N):
    s = rng.uniform(0.85, 1.35)
    u, v, w = rng.exponential(0.06, 3)
    t, r = s + u, s + u + v
    f0 = r + (w if rng.random() < 0.7 else 0.0)
    p = rng.uniform(-2.5, 1.2) if rng.random() < 0.8 else rng.uniform(-40, -2.5)
    W, O, Rr, ratio, mg = status(cls(s, t, r, f0, p))
    if W and O:
        nWO += 1
        if ratio < best: best, bestc = ratio, (s, t, r, f0, p)
        if Rr: nWOR += 1
pr(f'  random class members: N = {N}, W&O = {nWO}, W&O&R = {nWOR}, min depth ratio on W&O = {best:.6f}')
pr('   at (s, t, r, f0, p) =', np.round(bestc, 5).tolist(), f'  [{time.time()-t0:.0f} s]')

# 2. adversarial search (differential evolution) for the max depth margin on W&O, p in [-3, 3]
def neg_margin(x, pen=50.0):
    s, u, v, w, p = x
    c = cls(s, s + u, s + u + v, s + u + v + w, p)
    Q, Ku, Kd, du, dun, VE, VS, VT = closed(c)
    dmin = min(du, dun)
    cons = [Q, VE - Q, VS - Q, VT - Q, Ku, Kd - Ku, dmin]
    viol = sum(max(0.0, -g) for g in cons)
    return -(4*Q*dmin - Ku**2) + pen*viol
best_de = []
for seed in (1, 2, 3):
    r = differential_evolution(neg_margin, bounds=[(0.6, 1.8), (0, 0.6), (0, 0.8), (0, 0.4), (-3, 3)], seed=seed,
                               tol=1e-13, maxiter=1500, popsize=40, polish=True)
    s, u, v, w, p = r.x
    W, O, Rr, ratio, mg = status(cls(s, s + u, s + u + v, s + u + v + w, p))   # direct recheck
    best_de.append((mg, r.x, W, O, ratio))
    pr(f'  DE seed {seed}: max margin 4Q dmin - Ku^2 = {mg:.3e} at (s,u,v,w,p) = {np.round(r.x, 5).tolist()}; '
       f'W {W} O {O} ratio {ratio:.6f}')

# 3. near-miss structure: the ratio as c_Sp -> -infinity at fixed non-uniform F
pr('  depth ratio along c_Sp -> -inf at fixed F (s, t, r, f0) = (1.02, 1.02, 1.05, 1.05):')
for p in (0.0, -1.0, -5.0, -20.0, -100.0, -1000.0):
    W, O, Rr, ratio, mg = status(cls(1.02, 1.02, 1.05, 1.05, p))
    pr(f'    p = {p:8.1f}: W {W} O {O} R {Rr} ratio {ratio:.6f} margin {mg:.4e}')

# 4. true Phi-sphere minimum by multistart on a subsample (60 starts each)
def phi_sphere_min(c, starts=60):
    w = DC.weights(c); sub = np.arange(DC.NH, 80); best = np.inf
    def f(y):
        x = np.zeros(80); x[sub] = y; n2 = y @ y
        v, g = DC.V4grad(x, w)
        return v/n2**2, g[sub]/n2**2 - 4*v*y/n2**3
    for _ in range(starts):
        res = minimize(f, rng.standard_normal(8), jac=True, method='BFGS', options={'gtol': 1e-12, 'maxiter': 2000})
        best = min(best, res.fun)
    return best
devm = 0.0
for k in range(12):
    c = cls(*([1.0 + 0.1*rng.random()]*1 + [1.05, 1.1, 1.15]), rng.uniform(-1, 1))
    Q, Ku, Kd, du, dun, *_ = direct(c)
    devm = max(devm, abs(phi_sphere_min(c) - min(du, dun)))
pr(f'  multistart Phi-sphere min vs min(du, dunit) on 12 class members: max |diff| = {devm:.2e}')

# 5. relaxations: (a) c_Sm = sigma F(2) below the hypothesis; (b) c_X10 = (1 + delta) F(6) above the Casimir value
pr('  relaxations near F = 1 (F = a/(1 + eps C2), a scanned, c_Sp = 0):')
def F5(a, eps, sm_frac=None, x10_fac=1.0):
    F = lambda C: a/(1 + eps*C)
    return cls(F(6), F(4), F(2), F(0), 0.0, x10=F(6)*x10_fac, sm=None if sm_frac is None else sm_frac*F(0))
for eps in (0.01, 0.05):
    agrid = np.linspace(0.95, 1.6, 1301)
    # (a) chi_minus suppression needed (sigma_max) at this eps
    lo, hi = 0.0, 1.0
    for _ in range(30):
        mid = (lo + hi)/2
        if any(all(status(F5(a, eps, sm_frac=mid), fast=True)[:3]) for a in agrid):
            lo = mid
        else:
            hi = mid
    # (b) least X10 excess delta with c_Sm = F(0)
    lo2, hi2 = 0.0, 1.0
    for _ in range(30):
        mid = (lo2 + hi2)/2
        if any(all(status(F5(a, eps, x10_fac=1 + mid), fast=True)[:3]) for a in agrid):
            hi2 = mid
        else:
            lo2 = mid
    okA = [a for a in agrid if all(status(F5(a, eps, sm_frac=lo), fast=True)[:3])]
    okB = [a for a in agrid if all(status(F5(a, eps, x10_fac=1 + hi2), fast=True)[:3])]
    dA = status(F5(okA[0], eps, sm_frac=lo)) if okA else None
    dB = status(F5(okB[0], eps, x10_fac=1 + hi2)) if okB else None
    pr(f'    eps = {eps}: sigma_max (c_Sm = sigma F(0)) = {lo:.4f} (a = {okA[0] if okA else None}; direct recheck W,O,R = '
       f'{dA[:3] if dA else None});  least X10 excess with c_Sm = F(0): delta = {hi2:.4f} (a = {okB[0] if okB else None}; '
       f'direct recheck {dB[:3] if dB else None}); t at that point = '
       f'{(1+hi2)*(1/(1+6*eps))/((1/(1+4*eps)+1/(1+2*eps)+1/(1+6*eps))/3)-1:.4f}')
pr(f'  run time {time.time()-t0:.0f} s')
with open(os.path.join(HERE, 'r2_lemma_fu_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
