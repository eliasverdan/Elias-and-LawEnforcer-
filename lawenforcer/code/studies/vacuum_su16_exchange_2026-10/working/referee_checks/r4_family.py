"""Referee r4: the (alpha, beta) family V4 = alpha Tr P^2 + beta (Tr P)^2 at points off the su(16) slice (NOTE sec. 3.4,
task 5a), from my matrices: Q, k_u, k_d (exact polarisation), d along one doublet and on the unitary direction, the
tuned ratio against (alpha + 4 beta)^2/((alpha + beta)(2 alpha + 16 beta)); the shape (H-sphere minimum), the ordering
and the phi-sphere minimum against the sign of alpha; boundedness (80-sphere minimum) against alpha + beta > 0.
Usage: python r4_family.py > r4_family_run<k>_output.txt
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
T0 = time.time()
B, G4 = R.B, R.GSQ**2


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def smin(c, starts, dims):
    """Minimum of V4/|x|^4 over unit vectors supported on `dims` (an index array)."""
    def fun(zz):
        z = np.zeros(80)
        z[dims] = zz
        V, Gr = R.V4_grad_batch(z[:, None], c)
        V, Gr = float(V[0]), Gr[dims, 0]
        n2 = float(zz @ zz)
        return V/n2**2*1e2, (Gr/n2**2 - 4*V*zz/n2**3)*1e2
    best = None
    for z0 in starts:
        r = minimize(fun, z0[dims]/np.linalg.norm(z0[dims]), jac=True, method='L-BFGS-B',
                     options=dict(maxiter=800, ftol=1e-15, gtol=1e-10))
        zz = r.x/np.linalg.norm(r.x)
        z = np.zeros(80)
        z[dims] = zz
        v = R.V4f(z, c)
        if best is None or v < best[0]:
            best = (v, z)
    return best


rng = np.random.default_rng(1234)
H_IDX = np.arange(72)
P_IDX = np.arange(72, 80)
ALL = np.arange(80)
pts = [('in: (-0.02, 0.09) b', -0.02*B, 0.09*B), ('in: (-0.4, 0.55) b', -0.4*B, 0.55*B),
       ('in: (-1.3, 1.31) b', -1.3*B, 1.31*B)]
for i in range(3):
    u_, v_ = rng.uniform(0.01, 2), rng.uniform(0.01, 2)
    pts.append((f'in: random {i} ({-u_:.3f}, {u_ + v_:.3f}) b', -u_*B, (u_ + v_)*B))
pts += [('out: alpha > 0 (0.5, 0.2) b', 0.5*B, 0.2*B), ('out: alpha > 0, beta < 0 (1, -0.05) b', 1.0*B, -0.05*B),
        ('out: alpha + beta < 0 (-0.5, 0.3) b', -0.5*B, 0.3*B)]
rows = []
for nm, al, be in pts:
    c = dict(a2=al, a11=be, aO=0.0, dl=0.0)
    Q = R.V4f(R.XD5, c)
    ps = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))
    ku, kd = ps['k_u'], ps['k_d']
    d1, dU = R.V4f(R.E_U, c), R.V4f(R.E_UNI, c)
    pred = dict(Q=(al + be)/B**2, ku=(4*al + 16*be)/(8*B**2), kd=16*be/(8*B**2), d1=G4*(2*al + 16*be),
                dU=G4*(al + 16*be))
    dev = max(abs(Q - pred['Q']), abs(ku - pred['ku']), abs(kd - pred['kd']), abs(d1 - pred['d1']),
              abs(dU - pred['dU']))/max(abs(v) for v in pred.values())
    RD5, RSP = Q/4, R.V4f(R.XSP, c)/4
    st_h = [R.XD5, R.XE, R.XSP, R.XC4] + [rng.normal(size=80) for _ in range(12)]
    hm = smin(c, st_h, H_IDX)
    Hm = R.H_of(hm[1][:72])
    sv = np.linalg.svd(Hm, compute_uv=False)
    pm = smin(c, [R.E_U, R.E_UNI] + [rng.normal(size=80) for _ in range(10)], P_IDX)
    psv = np.linalg.svd(R.Phi_of(pm[1][72:]), compute_uv=False)
    am = smin(c, st_h + [R.E_U, R.E_UNI, R.XD5 + R.E_U] + [rng.normal(size=80) for _ in range(8)], ALL)
    ratio = ku*ku/(16*Q*d1) if Q > 0 and d1 > 0 else None
    rf = (al + 4*be)**2/((al + be)*(2*al + 16*be)) if (al + be) != 0 and (2*al + 16*be) != 0 else None
    row = dict(name=nm, alpha_over_b=al/B, beta_over_b=be/B, formula_dev=dev, Q=Q, k_u=ku, k_d=kd, d1=d1, dU=dU,
               R_D5=RD5, R_spread=RSP, H_min=hm[0], H_min_sv=(sv/sv[0])[:4].tolist(), phi_min=pm[0], phi_min_sv=psv.tolist(),
               all_min=am[0], ratio=ratio, ratio_formula=rf)
    rows.append(row)
    shape = 'rank one' if abs(hm[0] - RD5) <= 1e-9*abs(RD5) and sv[1]/sv[0] < 1e-4 else f'sv {np.round(sv/sv[0], 3)[:4].tolist()}'
    log(f'{nm}: formulas to {dev:.1e}; 8b^2 k_u/(4a+16b) ok; shape {shape} (H-sphere min {hm[0]:.6e}, R(D5) {RD5:.6e}, '
        f'R(spread) {RSP:.6e}); k_u {"<" if ku < kd else ">"} k_d ({8*B*ku:.6f}, {8*B*kd:.6f} in 8b); phi-sphere min '
        f'{pm[0]:.6e} at Phi sv {np.round(psv, 4).tolist()} (one doublet {d1:.6e}, unitary {dU:.6e}); 80-sphere min '
        f'{am[0]:.6e} ({"bounded" if am[0] > 0 else "UNBOUNDED"}); tuned up ratio {ratio} vs formula {rf}')
(HERE/'r4_family.json').write_text(json.dumps(rows, indent=1, default=float), encoding='utf-8')
log('done')
