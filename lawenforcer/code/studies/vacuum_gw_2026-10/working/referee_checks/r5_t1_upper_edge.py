"""Referee r5: the T1 upper edge (G7 near the grid end), on the saved T1 tensors.

1. At kappa in {1.095, 1.095625, 1.09625, 1.0975}: the code's 200-point grid, the sign of dV/drho at the grid end, the
   bounded minimisation on the last grid interval (what G7's "bounded scalar minimisation around the best grid point"
   gives when the best point is the last one), and the referee's own analytic radius (own spectrum, r_indep).
2. G8 (the code's 54 starts, the code's arena()) at the refined GW points that the code labelled NO-GW (1.095625, 1.09625).
3. The continuum edge: the kappa at which the analytic GW radius reaches the grid end 0.98/yM (bisection), and the same
   for a wall at 1.0/yM and 0.95/yM; and, for the scale variation mu = mu* e^{+-1/2} (T1 tensor and loops at t +- 1/2),
   the kappa at which that radius reaches 0.98/yM.
Usage: python r5_t1_upper_edge.py
"""
import os
import sys
import time
import json
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import minimize_scalar, brentq  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
import r_indep as I  # noqa: E402

T0 = time.time()
P16 = 16*np.pi**2
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
M = GC.load_T1()
q5 = EC.QD5
END = 0.98/EC.YM


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def Rv(q, L):
    qq = np.kron(q, q)
    return float(qq @ (L @ qq))/24/float(q @ q)**2


r0 = {n: Rv(q5, M[n]) for n in ('LS', 'LX', 'P', 'Q', 'R')}


def tD5(kap):
    R0 = r0['LS'] + kap*r0['LX']
    R1 = (r0['P'] + kap*r0['Q'] + kap*kap*r0['R'])/P16
    return -R0/R1


def Lof(kap, t):
    L = np.array(M['LS'])
    L += kap*np.asarray(M['LX'])
    for n_, c_ in (('P', 1.0), ('Q', kap), ('R', kap*kap)):
        L += (t*c_/P16)*np.asarray(M[n_])
    return L


def an_radius(kap, dt=0.0):
    t = tD5(kap)
    L = Lof(kap, t + dt)
    Q, Bc, Dc, _ = I.ray_coeffs(q5, L, I.G_C, I.G_C, I.YM0, None)
    rho, _ = I.gw_radius(Q, Bc, Dc, np.exp(t + dt))
    del L
    return rho


out = {}
# 1 and 2
for kap in (1.095, 1.095625, 1.09625, 1.0975):
    t = tD5(kap)
    L = Lof(kap, t)
    pot = GC.PotT1(L, t)
    mu = np.exp(t)
    xs = np.linspace(np.log(1e-3*mu), np.log(END), 200)
    vals = np.array([pot(np.exp(x)*q5)[0] for x in xs])
    i = int(np.argmin(vals))
    dVend = float(pot(END*q5)[1] @ q5)
    rr = minimize_scalar(lambda x: pot(np.exp(x)*q5)[0], bounds=(xs[max(i - 1, 0)], xs[min(i + 1, 199)]), method='bounded',
                         options=dict(xatol=1e-13))
    rho = float(np.exp(rr.x))
    dV = lambda r_: float(pot(r_*q5)[1] @ q5)
    h = 1e-4*rho
    d2 = (dV(rho + h) - dV(rho - h))/(2*h)
    Vr = float(pot(rho*q5)[0])
    interior_cont = rho < END*(1 - 1e-9)
    Q, Bc, Dc, _ = I.ray_coeffs(q5, L, I.G_C, I.G_C, I.YM0, None)
    rho_an, _ = I.gw_radius(Q, Bc, Dc, mu)
    code = RUN['T1'][f'{kap:.6f}']
    log(f'kappa {kap}: t_D5 {t:.6f}; grid argmin index {i} ({"END" if i == 199 else "interior"}); dV/drho at grid end {dVend:+.3e}; '
        f'bounded refinement rho {rho:.6f} (end {END:.6f}; interior {interior_cont}); V {Vr:+.5e}; d2 {d2:+.4e}; '
        f'own analytic radius {rho_an:.6f}; yM rho = {EC.YM*rho:.4f}; code: {code["reason"]}')
    entry = dict(t=t, grid_index=i, dV_end=dVend, rho_refined=rho, V=Vr, d2=d2, rho_an=rho_an, code_reason=code['reason'],
                 GW_refined=bool(interior_cont and Vr < 0 and d2 > 0))
    if code['reason'] == 'NO-GW' and entry['GW_refined']:
        ar = GC.arena(pot, rho, Vr)
        bn = ar['best_nonD5']
        entry['arena'] = dict(n=ar['n'], n_D5=ar['n_D5'], n_bad=ar['n_bad'], GLOBAL=ar['GLOBAL'],
                              best_nonD5=(None if bn is None else dict(start=bn['start'], dV_rel=bn['dV_rel'], wall=bn['cls']['wall'])))
        log(f'   G8 at the refined point (code starts and arena()): {ar["n_D5"]}/{ar["n"]} on D5, bad {ar["n_bad"]}, '
            f'GLOBAL {ar["GLOBAL"]} -> D7_GW would hold: {ar["GLOBAL"]}; best non-D5 {entry["arena"]["best_nonD5"]}')
    out[str(kap)] = entry
    del L, pot

# 3. continuum edges
res3 = {}
for lab, end, dt in (('0.98/yM', END, 0.0), ('1.00/yM', 1.0/EC.YM, 0.0), ('0.95/yM', 0.95/EC.YM, 0.0),
                     ('0.98/yM, mu* e^+1/2', END, 0.5), ('0.98/yM, mu* e^-1/2', END, -0.5)):
    f = lambda k: an_radius(k, dt) - end
    lo, hi = 1.0, 1.14
    flo, fhi = f(lo), f(hi)
    if flo*fhi > 0:
        # scan for a bracket
        ks = np.linspace(1.0, 1.14, 15)
        fv = [f(k) for k in ks]
        br = [(ks[j], ks[j + 1]) for j in range(14) if fv[j]*fv[j + 1] <= 0]
        if not br:
            res3[lab] = None
            log(f'edge [{lab}]: no crossing in [1.0, 1.14]; f values {np.round(fv, 4).tolist()}')
            continue
        lo, hi = br[0]
    kx = brentq(f, lo, hi, xtol=1e-7)
    res3[lab] = kx
    log(f'edge [{lab}]: analytic GW radius reaches the wall at kappa = {kx:.6f}')
out['edges'] = res3
# kappa_ref under the scale variation: where does its radius sit?
for dt in (0.0, 0.5, -0.5):
    rk = an_radius(1.07, dt)
    log(f'kappa_ref, dt {dt:+.1f}: analytic radius {rk:.5f} (wall end {END:.5f}); yM rho = {EC.YM*rk:.4f}')
    out[f'kref_dt{dt:+.1f}'] = rk
(HERE/'r5_t1_upper_edge_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
