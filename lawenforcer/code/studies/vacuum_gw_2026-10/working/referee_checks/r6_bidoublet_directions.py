"""Referee r6: does a bidoublet (phi) direction go flat before D5? (The frozen arena is H only, phi = 0.)

One RG step on the full 80-field quartic (the T1 construction applied to all blocks): L80(t) = lam0(kappa) + t beta(lam0)/16pi^2
with the engine's beta at the matching couplings. At T1's t_D5:
  - the H block is checked against the saved T1 tensor;
  - the one-step portal along D5: eigenvalues of K_phi(QD5) = (1/2) lambda[phi phi H H].(QD5 x QD5) (T1's loops use the
    tree portal, which is >= 0);
  - the pure phi^4 quartic: min over the 8-sphere of R_phi;
  - the full 80-sphere: min of R(x) = V4(x)/|x|^4 from 120 random starts and 40 starts D5 + small phi, by a batched
    projected descent and L-BFGS-B polish. A negative value means a direction with phi != 0 is already negative at t_D5.
Usage: python r6_bidoublet_directions.py kappa[,kappa...]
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
    V = np.einsum('kn,kn->n', XX, LQ)/24
    G = np.einsum('abn,bn->an', LQ.reshape(n, n, m), X)/6
    return V, G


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


E = GC.setup_engine()
eng = E['eng']
M = GC.load_T1()
log('engine set up')
out = {}
for kap in KAPS:
    t = RUN['T1'][f'{kap:.6f}']['t_D5']
    lam0 = E['lam_spec'] + kap*E['lam_X']
    b0, _, _ = eng.beta(lam0, E['Y0'], E['g0'])
    L80 = lam0 + t*b0/PI16
    del b0
    LH = GC.Hblock(L80)
    ref = np.array(M['LS']) + kap*np.asarray(M['LX'])
    for n_, c_ in (('P', 1.0), ('Q', kap), ('R', kap*kap)):
        ref += (t*c_/PI16)*np.asarray(M[n_])
    log(f'kappa {kap}: t_D5 {t:.6f}; H block vs saved T1 tensor: max |diff| {np.max(np.abs(LH - ref)):.1e} (max |L| {np.max(np.abs(ref)):.2e})')
    del ref, LH
    q5 = EC.QD5
    LP = GC.Pblock(L80)
    LP0 = GC.Pblock(lam0)
    k1 = np.linalg.eigvalsh((LP @ np.kron(q5, q5)).reshape(8, 8)/2)
    k0 = np.linalg.eigvalsh((LP0 @ np.kron(q5, q5)).reshape(8, 8)/2)
    log(f'  K_phi(QD5): tree {np.round(k0, 6).tolist()}; one step at t_D5 {np.round(k1, 6).tolist()}')
    Lphi = np.ascontiguousarray(L80[72:, 72:, 72:, 72:]).reshape(64, 64)
    Lphi0 = np.ascontiguousarray(lam0[72:, 72:, 72:, 72:]).reshape(64, 64)
    rng = np.random.default_rng(606)
    best = None
    for i in range(60):
        u = rng.normal(size=8)
        r_ = minimize(lambda x: Rg(x, Lphi, 8), u, jac=True, method='L-BFGS-B', options=OPT)
        Rv = Rg(r_.x/np.linalg.norm(r_.x), Lphi, 8)[0]
        if best is None or Rv < best:
            best = Rv
    best0 = min(Rg(rng.normal(size=8), Lphi0, 8)[0] for _ in range(200))
    log(f'  pure phi^4: min R_phi at t_D5 {best:+.5e} (tree sample min {best0:+.5e}); R(D5) at t_D5 '
        f'{Rg(np.concatenate([q5, np.zeros(8)]), L80.reshape(6400, 6400), 80)[0]:+.2e}')
    L2 = np.ascontiguousarray(L80).reshape(6400, 6400)
    del L80, lam0
    X0 = [rng.normal(size=80) for _ in range(120)]
    for i in range(40):
        x = np.concatenate([q5/np.linalg.norm(q5), np.zeros(8)])
        x[72:] = rng.normal(size=8)*10**rng.uniform(-3, 0)
        x[:72] += 1e-2*rng.normal(size=72)
        X0.append(x)
    X0 = np.array(X0).T
    X, V = descend(L2, X0, 80, 400)
    order = np.argsort(V)[:10]
    pol = []
    for i in order:
        r_ = minimize(lambda x: Rg(x, L2, 80), X[:, i], jac=True, method='L-BFGS-B', options=OPT)
        x = r_.x/np.linalg.norm(r_.x)
        pol.append((Rg(x, L2, 80)[0], x))
    pol.sort(key=lambda z: z[0])
    Rm, xm = pol[0]
    log(f'  full 80-sphere: descended min {V.min():+.4e}, below -1e-10: {int(np.sum(V < -1e-10))}/{X.shape[1]}; polished '
        f'min R {Rm:+.4e}; |phi|^2 share of the minimiser {float(xm[72:] @ xm[72:]):.3e}')
    out[str(kap)] = dict(t=t, kphi_tree=k0.tolist(), kphi_step=k1.tolist(), Rphi_min=best, R80_min=Rm,
                         phi_share=float(xm[72:] @ xm[72:]))
    del L2
(HERE/'r6_bidoublet_directions_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
