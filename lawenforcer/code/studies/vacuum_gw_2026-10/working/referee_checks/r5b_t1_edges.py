"""Referee r5b: part 3 of r5 alone (r5 was stopped inside a spurious G8 at 1.0975, see referee.txt): the kappa at which
T1's analytic GW radius (referee's own spectrum, r_indep) reaches the grid end 0.98/yM, and the same for an end at
1.00/yM and 0.95/yM, and for the scale variation mu = mu* e^{+-1/2} (T1 tensor and loops at t +- 1/2); then kappa_ref's
analytic radius under the scale variation. Code otherwise identical to r5_t1_upper_edge.py.
Usage: python r5b_t1_edges.py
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
(HERE/'r5b_t1_edges_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
