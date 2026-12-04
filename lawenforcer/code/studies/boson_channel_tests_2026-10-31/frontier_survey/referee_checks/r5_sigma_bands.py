"""Referee check 5/6/10 (31 Oct 2026): flavour-universal family c_r = a/(1 + eps C2(r)), c_Sm = sigma a, c_Sp = 0.
Own closed forms (derived by hand and verified exactly against own projectors and depth_core in r1).
Method: for each (eps, a) the largest admissible c_Sm is explicit (only Q depends on c_Sm), so sigma_max and
gamma_min are 1-D maximisations/minimisations in a (fine grid + bounded refinement), not grid bisection.
Also: Sm = Sp = 0 bands (exact endpoints by root finding), eta_eff ceilings, the X10-excess alternative with
c_Sm = F(0), and the PREREG expected outcomes at the five Lambda_B/M values.
Output: r5_sigma_bands_output.txt
"""
import os, sys
import numpy as np
from scipy.optimize import minimize_scalar, brentq
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def gs(eps):
    return 1/(1 + 4*eps), 1/(1 + 2*eps), 1/(1 + 6*eps)       # g4 (R15, X6, L15), g2 (R3, L3), g6 (R153, X10, L153)

def parts(a, eps, x10fac=1.0):
    g4, g2, g6 = gs(eps)
    c1, c3, c13, x, cL3 = a*g4, a*g2, a*g6, a*g6*x10fac, a*g2
    Q0 = 1 - 3/8*c1 - c3/8 - 3/8*c13            # Q without the singlet terms
    Ku = 0.5 - c3/8 - x/4
    Kd = c3/8
    du = 1/8 - (cL3 + c3)/32
    dun = 1/16
    okW = (2*c1 + c3 > 3*c13) and (c3 + 3*c13 > 4) and (c1 + c13 > 2)
    okO = (Ku > 0) and (Kd > Ku)
    dmin = min(du, dun)
    return c1, c3, c13, Q0, Ku, Kd, dmin, okW, okO

def cSm_max(a, eps, x10fac=1.0):
    """largest c_Sm with W&O&R (strict sup); -inf if impossible. R: Ku^2 < 4 Q dmin, Q = Q0 - cSm/16."""
    c1, c3, c13, Q0, Ku, Kd, dmin, okW, okO = parts(a, eps, x10fac)
    if not (okW and okO and dmin > 0):
        return -np.inf
    return 16*(Q0 - Ku**2/(4*dmin))

def cSm_vec(a, eps, x10fac=1.0):
    a = np.asarray(a, float)
    g4, g2, g6 = gs(eps)
    c1, c3, c13, x, cL3 = a*g4, a*g2, a*g6, a*g6*x10fac, a*g2
    Q0 = 1 - 3/8*c1 - c3/8 - 3/8*c13
    Ku = 0.5 - c3/8 - x/4; Kd = c3/8
    dmin = np.minimum(1/8 - (cL3 + c3)/32, 1/16)
    ok = (2*c1 + c3 > 3*c13) & (c3 + 3*c13 > 4) & (c1 + c13 > 2) & (Ku > 0) & (Kd > Ku) & (dmin > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = 16*(Q0 - Ku**2/(4*dmin))
    return np.where(ok, v, -np.inf)

def eta(a, eps):
    g4, g2, g6 = gs(eps)
    return a*(g4 + g2/2 - 1.5*g6)

def tval(eps):
    g4, g2, g6 = gs(eps)
    return g6/((g4 + g2 + g6)/3) - 1

def refine(f, agrid, mode):
    vals = f(agrid)
    ok = np.isfinite(vals)
    if not ok.any():
        return None, None
    i = np.nanargmax(np.where(ok, vals, -np.inf)) if mode == 'max' else np.nanargmin(np.where(ok, vals, np.inf))
    lo, hi = agrid[max(i - 1, 0)], agrid[min(i + 1, len(agrid) - 1)]
    sgn = -1 if mode == 'max' else 1
    ff = lambda a: float(f(np.array([a]))[0])
    r = minimize_scalar(lambda a: sgn*ff(a) if np.isfinite(ff(a)) else 1e9, bounds=(lo, hi), method='bounded',
                        options={'xatol': 1e-12})
    cand = [(ff(r.x), r.x), (float(vals[i]), agrid[i])]
    cand = [c for c in cand if np.isfinite(c[0])]
    v, x = (max(cand) if mode == 'max' else min(cand))
    return x, v

agrid = np.linspace(0.9, 2.6, 340001)
pr('R5 REFEREE: flavour-universal family; sigma_max, gamma_min, bands (own closed forms, 1-D refinement)')
pr(' eps    sigma_max  a*        gamma(a*)=(1-s)a*/16  gamma_min(over a)  a_gmin    eta(a*)   t        | note: sigma_max gamma_min eta')
NOTE = {0.005: (0.942, 0.0037, 0.020), 0.01: (0.888, 0.0074, 0.039), 0.02: (0.790, 0.0145, 0.074),
        0.05: (0.559, 0.0344, 0.167), 0.1: (0.312, 0.0643, 0.289), 0.15: (0.1592, 0.09129, 0.3824),
        0.2: (0.059, 0.1164, 0.457)}
rows = {}
for eps in (0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3):
    a_s, s_val = refine(lambda a: cSm_vec(a, eps)/a, agrid, 'max')
    a_g, g_val = refine(lambda a: (a - cSm_vec(a, eps))/16, agrid, 'min')
    if a_s is None:
        pr(f' {eps:5.3f}  no W&O&R point at any sigma'); continue
    rows[eps] = (s_val, a_s, g_val, a_g)
    nt = NOTE.get(eps)
    pr(f' {eps:5.3f}  {s_val:8.5f}  {a_s:8.5f}  {(1 - s_val)*a_s/16:10.6f}            {g_val:10.6f}        {a_g:8.5f}  '
       f'{eta(a_s, eps):7.4f}  {tval(eps):7.4f}  | {nt if nt else ""}')

pr('\n Bands with Sm = Sp = 0 (exact endpoints): a-interval where W&O&R hold; eta range; t')
NOTEB = {0.002: (1.0100, 1.1152), 0.005: (1.0250, 1.1297), 0.01: (1.0499, 1.1537), 0.02: (1.0996, 1.2014),
         0.05: (1.2480, 1.3420), 0.1: (1.4933, 1.5698), 0.15: (1.7372, 1.7909), 0.2: (1.9800, 2.0064)}
best_eta = (-1, None)
for eps in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.22, 0.24, 0.25, 0.26, 0.28, 0.3):
    ok = cSm_vec(agrid, eps) > 0     # c_Sm = 0 admissible
    if not ok.any():
        pr(f'  eps = {eps:5.3f}: no band'); continue
    idx = np.where(ok)[0]
    # exact endpoints by root finding on cSm_max = 0 / on the constraint boundaries (bracket on the grid)
    def edge(i0, i1):
        f = lambda a: cSm_max(a, eps) if np.isfinite(cSm_max(a, eps)) else -1.0
        try:
            return brentq(f, agrid[i0], agrid[i1], xtol=1e-13)
        except Exception:
            return agrid[i1] if ok[i1] else agrid[i0]
    lo = edge(idx[0] - 1, idx[0]) if idx[0] > 0 else agrid[0]
    hi = edge(idx[-1], idx[-1] + 1) if idx[-1] < len(agrid) - 1 else agrid[-1]
    contiguous = (idx[-1] - idx[0] + 1) == len(idx)
    e_lo, e_hi = eta(lo, eps), eta(hi, eps)
    if e_hi > best_eta[0]: best_eta = (e_hi, (eps, hi))
    nb = NOTEB.get(eps)
    pr(f'  eps = {eps:5.3f}: a in [{lo:.5f}, {hi:.5f}] (rel. width {(hi - lo)/((hi + lo)/2):.4f}; contiguous {contiguous}); '
       f'eta in [{e_lo:.4f}, {e_hi:.4f}]; t = {tval(eps):.4f}' + (f'  | note band {nb}' if nb else ''))
pr(f'  largest eta_eff on any Sm = Sp = 0 band point scanned: {best_eta[0]:.4f} b at (eps, a) = {best_eta[1]}')
# finer: maximise eta over (eps, a) with c_Sm = 0 admissible
from scipy.optimize import minimize
def neg_eta(z):
    e, a = z
    if e <= 0: return 10.0
    return -eta(a, e) if cSm_max(a, e) > 0 else 10.0
bestz = None; bestv = 0
for e0 in np.linspace(0.18, 0.29, 23):
    for a0 in np.linspace(1.8, 2.5, 15):
        if cSm_max(a0, e0) > 0:
            r = minimize(neg_eta, [e0, a0], method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
            if -r.fun > bestv: bestv, bestz = -r.fun, r.x
pr(f'  sup of eta_eff over the whole Sm = Sp = 0 passing set (Nelder-Mead from a grid): {bestv:.4f} b at (eps, a) = '
   f'{np.round(bestz, 5).tolist() if bestz is not None else None}')
pr(f'  RO cutoff-reading totals -0.377 and -4.556 are in RO units with b = 0.4365: {-0.377/0.4365:.3f} b and '
   f'{-4.556/0.4365:.2f} b; RO mass-independent +0.027..+0.075 = {0.027/0.4365:.3f}..{0.075/0.4365:.3f} b')

pr('\n Alternative escape with chi_minus at full strength (c_Sm = F(0) = a): least X10 excess delta, c_X10 = (1+delta)F(6)')
for eps in (0.005, 0.01, 0.02, 0.05, 0.1):
    best = None
    for d in np.linspace(0, 0.6, 12001):
        m = cSm_vec(agrid, eps, 1 + d) > agrid
        if m.any():
            best = (d, agrid[m][0], agrid[m][-1]); break
    if best:
        d, a0, a1 = best
        g4, g2, g6 = gs(eps)
        tt = (1 + d)*g6/((g4 + g2 + g6)/3) - 1
        pr(f'  eps = {eps:5.3f}: delta_min = {d:.4f} (passing a in [{a0:.4f}, {a1:.4f}] at that delta); '
           f't = c_X10/<c_RR> - 1 there = {tt:+.4f}; compare 1 - sigma_max = {1 - rows[eps][0] if eps in rows else float("nan"):.4f}')
    else:
        pr(f'  eps = {eps:5.3f}: no passer for delta <= 0.6')

pr('\n PREREG expected outcomes: eps = (6 g^2/16 pi^2) ln(Lambda_B/M), g = 0.5')
for L in (10, 1e2, 1e3, 1e5, 1e7):
    eps = 6*0.25/(16*np.pi**2)*np.log(L)
    a_g, g_val = refine(lambda a: (a - cSm_vec(a, eps))/16, agrid, 'min')
    if a_g is None:
        pr(f'  L = {L:8.0e}: eps = {eps:.4f}: no passer at any gamma'); continue
    out = []
    for gam in (g_val + 0.005, 1/16):
        if gam > 1/16 + 1e-15 and gam != 1/16:
            out.append(f'gamma = {gam:.4f} > 1/16 (off grid)'); continue
        m = cSm_vec(agrid, eps) > agrid - 16*gam
        if m.any():
            ok = agrid[m]
            out.append(f'gamma = {gam:.4f}: a in [{ok[0]:.4f}, {ok[-1]:.4f}], eta in [{eta(ok[0], eps):.4f}, {eta(ok[-1], eps):.4f}]')
        else:
            out.append(f'gamma = {gam:.4f}: no band')
    pr(f'  L = {L:8.0e}: eps = {eps:.4f}; gamma_min = {g_val:.5f} (a = {a_g:.4f}) ' + ('<= 1/16' if g_val <= 1/16 else '> 1/16')
       + ' ; ' + ' ; '.join(out))
pr('  control: gamma = a/16 removes chi_minus entirely; for every band a > 1, so gamma = a/16 > 1/16 lies OUTSIDE the')
pr('  frozen gamma grid [0, 1/16]; and bands_output.txt has no eps in {%s}' % ', '.join(
    f'{6*0.25/(16*np.pi**2)*np.log(L):.4f}' for L in (10, 1e2, 1e3, 1e5, 1e7)))
with open(os.path.join(HERE, 'r5_sigma_bands_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
