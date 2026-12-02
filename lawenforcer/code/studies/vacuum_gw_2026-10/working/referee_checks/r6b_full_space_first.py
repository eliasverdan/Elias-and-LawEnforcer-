"""Referee r6b: the first flat direction on the full scalar space (H and the bidoublet phi) in the one-step treatment.

One RG step on the whole 80-field quartic, L80(t) = lam0(kappa) + t beta(lam0)/16pi^2 (T1's construction on every block).
R(x; t) = R0(x) + t R1(x) is linear in t, so:
  - the pure bidoublet direction: the minimum of R over the phi 8-sphere as a function of t, and its crossing t_phi;
  - the full 80-sphere: min_x R(x; t) at t = t_phi, t_phi + 1/4, t_phi + 1/2 and T1's t_D5 (batched projected descent
    from 160 starts, polished), with the minimiser's phi share and H Takagi ratios (a negative value at t_phi + 1/2 means
    a mixed direction crossed even earlier than the pure bidoublet).
Usage: python r6b_full_space_first.py kappa[,kappa...] [full]   (without 'full' only the pure-bidoublet part runs)
"""
import os
import sys
import time
import json
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
from ro_common import PI16  # noqa: E402

KAPS = [float(x) for x in sys.argv[1].split(',')]
FULL = len(sys.argv) > 2 and sys.argv[2] == 'full'
T0 = time.time()
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def Rg(x, L, n):
    xx = np.kron(x, x)
    Lx = L @ xx
    V = float(xx @ Lx)/24
    g = Lx.reshape(n, n) @ x/6
    n2 = float(x @ x)
    return V/n2**2, g/n2**2 - 4*V*x/n2**3


def evalb(L, X, n):
    m = X.shape[1]
    XX = (X[:, None, :]*X[None, :, :]).reshape(n*n, m)
    LQ = L @ XX
    return np.einsum('kn,kn->n', XX, LQ)/24, np.einsum('abn,bn->an', LQ.reshape(n, n, m), X)/6


def descend(L, X, n, iters):
    X = X/np.linalg.norm(X, axis=0)
    V, G = evalb(L, X, n)
    eta = np.full(X.shape[1], 1.0)
    for it in range(iters):
        RG = G - np.sum(G*X, axis=0)*X
        Xn = X - eta*RG
        Xn /= np.linalg.norm(Xn, axis=0)
        Vn, Gn = evalb(L, Xn, n)
        acc = Vn <= V
        X[:, acc] = Xn[:, acc]
        V[acc] = Vn[acc]
        G[:, acc] = Gn[:, acc]
        eta = np.where(acc, eta*1.3, eta*0.4)
    return X, V


def min_sphere(L, n, X0, iters=300, npol=6):
    X, V = descend(L, X0.copy(), n, iters)
    best = None
    for i in np.argsort(V)[:npol]:
        r_ = minimize(lambda x: Rg(x, L, n), X[:, i], jac=True, method='L-BFGS-B', options=OPT)
        x = r_.x/np.linalg.norm(r_.x)
        R = Rg(x, L, n)[0]
        if best is None or R < best[0]:
            best = (R, x)
    return best


E = GC.setup_engine()
eng = E['eng']
log('engine set up')
out = {}
q5n = np.concatenate([EC.QD5, np.zeros(8)])
for kap in KAPS:
    tD5 = RUN['T1'][f'{kap:.6f}']['t_D5']
    lam0 = E['lam_spec'] + kap*E['lam_X']
    b0, _, _ = eng.beta(lam0, E['Y0'], E['g0'])
    A = np.ascontiguousarray(lam0).reshape(6400, 6400)
    Bm = np.ascontiguousarray(b0).reshape(6400, 6400)/PI16
    del b0
    # pure bidoublet
    Ap = np.ascontiguousarray(lam0[72:, 72:, 72:, 72:]).reshape(64, 64)
    Bp = np.ascontiguousarray((Bm.reshape(80, 80, 80, 80))[72:, 72:, 72:, 72:]).reshape(64, 64)
    rng = np.random.default_rng(66)
    Xp = rng.normal(size=(8, 200))

    def rphi_min(t):
        return min_sphere(Ap + t*Bp, 8, Xp, iters=300, npol=4)
    r0p = rphi_min(0.0)
    lo, hi = -6.0, 0.0
    if rphi_min(lo)[0] > 0:
        t_phi = None
    else:
        for _ in range(40):
            mid = (lo + hi)/2
            if rphi_min(mid)[0] < 0:
                lo = mid
            else:
                hi = mid
        t_phi = (lo + hi)/2
    log(f'kappa {kap}: T1 t_D5 {tD5:.5f}; pure bidoublet: min R_phi at t = 0 {r0p[0]:+.5e}, at t_D5 '
        f'{rphi_min(tD5)[0]:+.5e}; its crossing t_phi = {t_phi}')
    # full space: largest t with min R < 0
    X0 = [rng.normal(size=80) for _ in range(120)]
    for i in range(40):
        x = q5n/np.linalg.norm(q5n)
        x = x.copy()
        x[72:] = rng.normal(size=8)*10**rng.uniform(-3, 0)
        x[:72] += 1e-2*rng.normal(size=72)
        X0.append(x)
    X0 = np.array(X0).T

    def full_min(t):
        L = A + t*Bm
        r = min_sphere(L, 80, X0, iters=200, npol=4)
        del L
        return r
    tref = t_phi if t_phi is not None else tD5
    scan = {}
    for tt in (sorted(set([tref, tref + 0.25, tref + 0.5, tD5])) if FULL else []):
        Rm, xm = full_min(tt)
        Hm = EC.H_of(xm[:72])
        s_ = np.linalg.svd(Hm, compute_uv=False)
        scan[f'{tt:.4f}'] = dict(R=Rm, phi_share=float(xm[72:] @ xm[72:]), H_sigma=np.round(s_/max(s_[0], 1e-300), 3).tolist()[:4])
        log(f'  full 80-sphere at t = {tt:+.4f}: min R {Rm:+.4e}, phi share {float(xm[72:] @ xm[72:]):.3f}, '
            f'H Takagi ratios {np.round(s_/max(s_[0], 1e-300), 3).tolist()[:4]}')
    t_first = None
    xm = np.zeros(80)
    out[str(kap)] = dict(tD5=tD5, Rphi0=r0p[0], t_phi=t_phi, full_scan=scan)
    del A, Bm, lam0
(HERE/'r6b_full_space_first_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
