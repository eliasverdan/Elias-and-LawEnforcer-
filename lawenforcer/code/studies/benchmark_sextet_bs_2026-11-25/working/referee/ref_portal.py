"""Referee BS: a bound that does not rely on multistart for sextet-containing directions.
With sextet number exact, V(r + x) = V(r) + V(x) + P(r, x) exactly (no odd powers of X). If P >= 0 and V(x) > 0 on
the sphere, every point with X != 0 lies strictly above min_{X=0} V, so the sextet cannot create a new lowest orbit.
Computes, at the stored GW coefficients c_e (BS1a, BS1b): (i) the exact split check, (ii) min of V on the pure-X unit
sphere, (iii) min of P(r, x) over unit r (non-X block), unit x (X block), from many random starts (BFGS)."""
import sys, os, math, pathlib, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
W = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(W))
import numpy as np
from scipy.optimize import minimize
import bs_model as bm
t0 = time.time()
M = bm.build(); C = M.C; B = M.B
mX = C.mask('X'); iX = np.where(mX)[0]; iR = np.where(~mX)[0]
print(f'model built {time.time() - t0:.0f} s; n {C.n}', flush=True)
for tag in sys.argv[1:] or ['BS1a', 'BS1b']:
    ce = np.load(W / 'out' / f'{tag}_order_in.npz')['ce']
    V = lambda p: float(ce @ np.array(B.val(p)))
    G = lambda p: ce @ np.array(B.grad(p))
    rng = np.random.default_rng(7)
    err = 0.0
    for _ in range(5):
        p = rng.normal(size=C.n); r = p.copy(); r[mX] = 0; x = p - r
        P = V(p) - V(r) - V(x)
        # bi-degree check: P(t r, x) = t^2 P(r, x)
        P2 = V(2 * r + x) - V(2 * r) - V(x)
        err = max(err, abs(P2 - 4 * P) / (abs(P) + 1e-30))
    print(f'[{tag}] bi-degree (2,2) check of the portal: worst rel {err:.1e}', flush=True)

    def fx(z):
        p = np.zeros(C.n); p[iX] = z; nz = np.linalg.norm(z); u = p / nz
        g = G(u)[iX]; v = V(u); g = (g - 4 * v * z / nz) / nz
        return v, g
    vx = []
    for _ in range(20):
        res = minimize(fx, rng.normal(size=len(iX)), jac=True, method='BFGS', options=dict(gtol=1e-12))
        vx.append(res.fun)
    print(f'[{tag}] min V on the pure-sextet unit sphere (20 starts): {min(vx):+.6e}; distinct {sorted(set(np.round(vx, 7)))}', flush=True)

    def fp(z):
        r = z[:len(iR)]; x = z[len(iR):]
        nr, nx = np.linalg.norm(r), np.linalg.norm(x)
        ur, ux = r / nr, x / nx
        pr = np.zeros(C.n); pr[iR] = ur; px = np.zeros(C.n); px[iX] = ux
        P = V(pr + px) - V(pr) - V(px)
        gp = G(pr + px) - G(pr) - G(px)
        gr = gp[iR]; gx = gp[iX]
        gr = (gr - 2 * P * ur) / nr; gx = (gx - 2 * P * ux) / nx      # P is degree 2 in each
        return P, np.concatenate([gr, gx])
    best = []
    nst = int(os.environ.get('NPORT', '40'))
    for k in range(nst):
        z0 = rng.normal(size=C.n)
        if k < 4:                                   # start from D5 in the r block
            z0[:len(iR)] = 0; z0[:len(iR)] += np.load(W / 'out' / f'{tag}_order_in.npz')['starts'][0][iR] + 0.05 * rng.normal(size=len(iR))
        res = minimize(fp, z0, jac=True, method='BFGS', options=dict(gtol=1e-11, maxiter=5000))
        r = res.x[:len(iR)]; r = r / np.linalg.norm(r); pr = np.zeros(C.n); pr[iR] = r
        blk = {nm: float(pr[C.mask(nm)] @ pr[C.mask(nm)]) for nm in 'RLPS'}
        best.append((res.fun, blk))
    best.sort(key=lambda t: t[0])
    print(f'[{tag}] min portal P(r, x) over unit r, x ({nst} starts): ' + '; '.join(
        f'{b[0]:+.5e} (r weights R {b[1]["R"]:.2f} L {b[1]["L"]:.2f} P {b[1]["P"]:.2f} S {b[1]["S"]:.2f})' for b in best[:4]),
        flush=True)
print(f'done {time.time() - t0:.0f} s', flush=True)
