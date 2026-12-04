"""sigma_max(eps) for the flavour-universal family and strict-tolerance recheck of two F1/G3 rows (31 Oct 2026). [C]
 S1  c_r = a/(1 + eps C2(r)) on su(16) channels, c_Sm = sigma a, c_Sp = 0: for each eps, the largest sigma for which
     some a passes W&O&R, and the minimum depth ratio at sigma = 1 (the SU(16)_V value).
     Also the equivalent compensating double trace gamma_min = (1 - sigma_max) a/16 (on the arena the Sm channel
     is -(c_Sm/16)|H|^4, so a declared +gamma |H|^4 is the same as lowering c_Sm by 16 gamma).
 S2  Strict W (all window margins > 1e-9) for the two membership rows where ties appear (h = u8L+u8R, su16).
Output: sigma_eps_output.txt
"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
from fast_scan import conds, CH, Q0, LIN
MEM = json.load(open(os.path.join(HERE, 'membership.json')))
CAS = MEM['casimir']; IX = {k: i for i, k in enumerate(CH)}
cas = np.array([CAS[k] for k in CH])
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def strictW(C, tol=1e-9):
    q = Q0 + C @ LIN
    Q, Ku, Kd, du, VE, VS, VT, dun = q.T
    return (Q > tol) & (VE - Q > tol) & (VS - Q > tol) & (VT - Q > tol)

def passes(a, eps, sigma):
    C = a[:, None]/(1 + eps*cas[None, :]); C[:, IX['Sm']] = sigma*a; C[:, IX['Sp']] = 0
    W, O, R, ratio, q = conds(C)
    m = W & O & strictW(C)
    return m & R, np.where(m, ratio, np.nan)

pr('S1 FLAVOUR-UNIVERSAL FAMILY c_r = a/(1+eps C2), c_Sp = 0: sigma_max(eps), min ratio at sigma = 1')
a = np.linspace(0.9, 2.5, 160001)
for eps in (0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3):
    m1, r1 = passes(a, eps, 1.0)
    rmin = np.nanmin(r1) if np.isfinite(r1).any() else np.nan
    lo, hi = 0.0, 1.0
    if not passes(a, eps, 0.0)[0].any():
        pr(f'  eps = {eps:6.3f}: no passer even at sigma = 0'); continue
    for _ in range(40):
        mid = (lo + hi)/2
        if passes(a, eps, mid)[0].any(): lo = mid
        else: hi = mid
    m, r = passes(a, eps, lo)
    ia = np.where(m)[0]
    # eta_eff at the passing a (units b = 1): c1 + c3/2 - 3/2 c13
    g = lambda c: 1/(1 + eps*c)
    eta = a[ia]*(g(4) + g(2)/2 - 1.5*g(6))
    pr(f'  eps = {eps:6.3f}: sigma_max = {lo:.4f} (a = {a[ia].min():.4f}..{a[ia].max():.4f}),'
       f' gamma_min = (1-sigma_max) a/16 = {(1-lo)*a[ia].min()/16:.5f};'
       f' eta_eff there = {eta.min():.4f}; min ratio at sigma = 1: {rmin:.4f}')

pr('\nS2 STRICT-TOLERANCE RECHECK OF MEMBERSHIP ROWS WITH TIES (tolerance 1e-9 on every window margin)')
g = np.linspace(0, 3, 1201)
ci, co = np.meshgrid(g, g, indexing='ij'); ci, co = ci.ravel(), co.ravel()
for h in ('u8L+u8R', 'su16'):
    f = MEM['membership'][h]
    fv = np.array([min(max(f[k], 0.0), 1.0) for k in CH])
    for sing in ('in pattern', 'exempt'):
        C = ci[:, None]*fv[None, :] + co[:, None]*(1 - fv[None, :])
        if sing == 'exempt': C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
        W, O, R, ratio, q = conds(C); Ws = strictW(C)
        pr(f'  h = {h:8s} singlets {sing:10s}: W (fast) {int(W.sum())}, W (strict) {int((W & Ws).sum())},'
           f' W&O&R (strict) {int((W & Ws & O & R).sum())}')
with open(os.path.join(HERE, 'sigma_eps_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
