"""Referee r3: T1 arena robustness (G8) at the GW scale, on the saved T1 tensors, with the code's PotT1 as the objective
(validated against the referee's own pieces in r3a) and the referee's own starts.

A. Extended multi-start: n_gauss seeded Gaussian directions (seed 2027) at radii log-uniform in [0.1, 3] rho*, plus 40
   targeted states (spread manifold U U^T, colour-decuplet weak-polarised family incl. C4, sextet, E, rank-two lines,
   random rank-k) at radii uniform in [0.3, 2] rho*. L-BFGS-B on V/|V*| (the code's options). Endpoints classified with
   the record's classifier (D5 orbit, wall) and the referee's own Takagi/marginal summary.
B. Basin-free check: V minimised on fixed-radius spheres |q| = c sqrt2 rho*, c in {0.5, 0.8, 1, 1.25, 1.6, 2}, from 10
   starts each; the sphere minimum is compared with D5's ray at the same radius.
Usage: python r3_t1_arena.py kappa n_gauss
"""
import os
import sys
import time
import json
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402

KAP = float(sys.argv[1])
NG = int(sys.argv[2])
T0 = time.time()
P16 = 16*np.pi**2
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)
CPR = EC.cfg_params('R')


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def haar(n, rng):
    Z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q*(np.diag(R)/np.abs(np.diag(R)))


def unit(q):
    return q*np.sqrt(2)/np.linalg.norm(q)


def targeted(rng, n):
    out = []
    e = np.eye(8)
    eps = np.array([[0, 1], [-1, 0]], complex)
    for i in range(n):
        k = i % 8
        if k == 0:
            U = haar(8, rng)
            H, nm = U @ U.T, 'spread'
        elif k == 1:
            r = 1 + (i//8) % 4
            a = np.zeros(4)
            a[:r] = rng.dirichlet(np.ones(r))
            V = haar(4, rng)
            u = rng.normal(size=2) + 1j*rng.normal(size=2)
            H, nm = np.kron(V @ np.diag(a) @ V.T, np.outer(u, u)/np.vdot(u, u).real), f'dec_pol_r{r}'
        elif k == 2:
            V = haar(4, rng)
            H, nm = np.kron(V @ V.T, np.diag([1.0, 0.0])), 'C4_rot'
        elif k == 3:
            X = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
            H, nm = np.kron(X - X.T, eps), 'sextet'
        elif k == 4:
            v = rng.normal(size=8) + 1j*rng.normal(size=8)
            H, nm = np.outer(v, v), 'rank1'
        elif k == 5:
            a, b = rng.choice(8, size=2, replace=False)
            th = rng.uniform(0, np.pi/2)
            H, nm = (np.cos(th)*np.outer(e[a], e[a]) + np.sin(th)*np.outer(e[b], e[b])).astype(complex), 'line2'
        elif k == 6:
            V, Wm = haar(4, rng), haar(2, rng)
            H, nm = np.kron(V @ V.T, Wm @ Wm.T), 'dec_unp'
        else:
            kk = 2 + (i//8) % 7
            Vv = rng.normal(size=(8, kk)) + 1j*rng.normal(size=(8, kk))
            H, nm = Vv @ Vv.T, f'rank{kk}'
        out.append((nm, unit(EC.q_of_H(H))))
    return out


def own_class(q):
    H = EC.H_of(q)
    s = np.linalg.svd(H, compute_uv=False)
    return np.round(s/max(s[0], 1e-300), 3).tolist()[:5], float(EC.YM*s[0])


r = RUN['T1'][f'{KAP:.6f}']
t = r['t_D5']
M = GC.load_T1()
L = np.array(M['LS'])
L += KAP*np.asarray(M['LX'])
for n_, c_ in (('P', 1.0), ('Q', KAP), ('R', KAP*KAP)):
    L += (t*c_/P16)*np.asarray(M[n_])
pot = GC.PotT1(L, t)
rho, Vs = r['radial']['rho'], r['radial']['V']
Vchk = pot(rho*EC.QD5)[0]
scale = abs(Vs)
log(f'kappa {KAP} T1: t_D5 {t:.6f}, rho* {rho:.6f}, V* {Vs:+.6e} (recomputed {Vchk:+.6e}); threads {os.environ["OPENBLAS_NUM_THREADS"]}')
rng = np.random.default_rng(2027)
starts = []
for i in range(NG):
    z = rng.normal(size=72)
    starts.append(('gauss', float(np.exp(rng.uniform(np.log(0.1), np.log(3.0)))), unit(z)))
for nm, u in targeted(rng, 40):
    starts.append((nm, float(rng.uniform(0.3, 2.0)), u))


def fun(q):
    V, g = pot(q)
    return V/scale, g/scale


rows = []
for name, rad, u in starts:
    res = minimize(fun, rad*rho*u, jac=True, method='L-BFGS-B', options=OPT)
    Vf = float(res.fun*scale)
    cl = EC.classify(res.x, CPR)
    sig, mmax = own_class(res.x)
    rows.append(dict(start=name, rad=rad, V=Vf, dV_rel=(Vf - Vs)/scale, D5=cl['D5_orbit'], wall=cl['wall'], nit=int(res.nit),
                     sigma=sig, Mmax=mmax, colour=cl['colour_marg'], weak=cl['weak_marg'], norm=float(np.linalg.norm(res.x))))
nD5 = sum(x['D5'] for x in rows)
bad = [x for x in rows if x['V'] < Vs - 1e-9*scale and ((not x['D5']) or x['wall'])]
non = [x for x in rows if not x['D5']]
best = min(non, key=lambda x: x['V']) if non else None
lowest = min(rows, key=lambda x: x['V'])
log(f'A. {len(rows)} starts: {nD5} end on D5 orbit; bad {len(bad)}; lowest overall dV/|V*| {lowest["dV_rel"]:+.3e} '
    f'(D5 orbit {lowest["D5"]}); nit max {max(x["nit"] for x in rows)}')
if best:
    log(f'   best non-D5: {best["start"]} r={best["rad"]:.2f} dV/|V*| {best["dV_rel"]:+.4e}, sigma {best["sigma"]}, colour '
        f'{best["colour"]}, weak {best["weak"]}, |q| {best["norm"]:.3e} (D5 point |q| {np.sqrt(2)*rho:.3e}), wall {best["wall"]}')
kinds = {}
for x in non:
    key = (tuple(x['sigma'][:4]), x['wall'])
    kinds.setdefault(key, []).append(x['dV_rel'])
for k_, v in sorted(kinds.items(), key=lambda kv: min(kv[1])):
    log(f'   non-D5 endpoint type sigma {list(k_[0])} wall {k_[1]}: {len(v)} starts, dV/|V*| min {min(v):+.4e} max {max(v):+.4e}')

# B. fixed-radius spheres
sph = []
for c in (0.5, 0.8, 1.0, 1.25, 1.6, 2.0):
    R_ = c*rho*np.sqrt(2)
    Vray = pot(c*rho*EC.QD5)[0]
    ss = [('gauss', unit(rng.normal(size=72))) for _ in range(6)] + targeted(rng, 4)
    bestc = None
    for nm, u in ss:
        def fs(x):
            n = np.linalg.norm(x)
            q = R_*x/n
            V, g = pot(q)
            gx = (R_/n)*(g - (g @ x)*x/n**2)
            return V/scale, gx/scale
        res = minimize(fs, u, jac=True, method='L-BFGS-B', options=OPT)
        q = R_*res.x/np.linalg.norm(res.x)
        V = pot(q)[0]
        cl = EC.classify(q, CPR)
        if bestc is None or V < bestc[0]:
            bestc = (V, nm, cl, own_class(q)[0])
    gap = (bestc[0] - Vray)/scale
    sph.append(dict(c=c, V_ray=Vray, V_min=bestc[0], gap=gap, start=bestc[1], D5=bestc[2]['D5_orbit'], sigma=bestc[3]))
    log(f'B. sphere c={c}: V(D5 ray) {Vray:+.6e}, sphere min {bestc[0]:+.6e} [{bestc[1]}], (min - ray)/|V*| {gap:+.3e}, '
        f'min on D5 orbit {bestc[2]["D5_orbit"]}, sigma {bestc[3]}')
out = dict(kappa=KAP, t=t, rho=rho, V=Vs, n=len(rows), n_D5=nD5, n_bad=len(bad), best_nonD5=best, spheres=sph)
(HERE/f'r3_t1_arena_{KAP:.6f}_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
