"""Referee r2b: the r2 sphere search (same start families and seed as r2_t1_sphere.py), batched for speed.

All starts are descended together on the unit sphere (projected gradient with a per-start adaptive step; one BLAS-3
product L @ [x_i x x_i] per iteration), then the best endpoint of every family and the 12 lowest endpoints overall are
polished with L-BFGS-B (own objective, the code's options). Reported: min R at t_D5, its classification and own
crossing t_c = -R0/R1, per-family minima, the number of endpoints below -1e-10 (after descent), and R at named points.
Usage: python r2b_t1_sphere_batched.py kappa[,kappa...] n_gauss iters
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
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402

KAPS = [float(x) for x in sys.argv[1].split(',')]
NG = int(sys.argv[2])
ITERS = int(sys.argv[3])
MODE = 'full'
T0 = time.time()
P16 = 16*np.pi**2
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)

# the start families and helpers of r2 (copied verbatim from r2_t1_sphere.py; same seed)
def Rg(q, L):
    qq = np.kron(q, q)
    Lq = L @ qq
    V = float(qq @ Lq)/24
    g = Lq.reshape(72, 72) @ q/6
    n2 = float(q @ q)
    return V/n2**2, g/n2**2 - 4*V*q/n2**3


def Rv(q, L):
    qq = np.kron(q, q)
    return float(qq @ (L @ qq))/24/float(q @ q)**2


def haar(n, rng):
    Z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q*(np.diag(R)/np.abs(np.diag(R)))


def own_class(q):
    H = EC.H_of(q)
    s = np.linalg.svd(H, compute_uv=False)
    G = H @ H.conj().T
    T = float(np.real(np.trace(G)))
    G4 = G.reshape(4, 2, 4, 2)
    A = np.einsum('iaja->ij', G4)
    B = np.einsum('iaib->ab', G4)
    return dict(sigma=np.round(s/s[0], 4).tolist(), colour=np.round(np.sort(np.linalg.eigvalsh(A).real/T)[::-1], 4).tolist(),
                weak=np.round(np.sort(np.linalg.eigvalsh(B).real/T)[::-1], 4).tolist())


def starts(rng):
    out = []
    e = np.eye(8)
    for i in range(NG):
        out.append(('gauss', rng.normal(size=72)))
    nf = 1 if MODE == 'full' else 0.5
    for i in range(int(60*nf)):
        U = haar(8, rng)
        out.append(('spread', EC.q_of_H(U @ U.T)))
    for i in range(int(60*nf)):
        r = 1 + i % 4
        a = np.zeros(4)
        a[:r] = rng.dirichlet(np.ones(r))
        V = haar(4, rng)
        u = rng.normal(size=2) + 1j*rng.normal(size=2)
        u /= np.linalg.norm(u)
        out.append(('dec_pol', EC.q_of_H(np.kron(V @ np.diag(a) @ V.T, np.outer(u, u)))))
    for i in range(int(30*nf)):
        r = 1 + i % 4
        a = np.zeros(4)
        a[:r] = rng.dirichlet(np.ones(r))
        V, Wm = haar(4, rng), haar(2, rng)
        out.append(('dec_unp', EC.q_of_H(np.kron(V @ np.diag(a) @ V.T, Wm @ Wm.T))))
    eps = np.array([[0, 1], [-1, 0]], complex)
    for i in range(int(30*nf)):
        X = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
        out.append(('sextet', EC.q_of_H(np.kron(X - X.T, eps))))
    for i in range(int(40*nf)):
        k = 1 + i % 8
        Vv = rng.normal(size=(8, k)) + 1j*rng.normal(size=(8, k))
        s = rng.uniform(0.2, 1.0, size=k)
        out.append((f'rank_k', EC.q_of_H((Vv*s) @ Vv.T)))
    for i in range(int(40*nf)):
        if i % 2 == 0:
            a, b = rng.choice(8, size=2, replace=False)
            th = rng.uniform(0, np.pi/2)
            H = np.cos(th)*np.outer(e[a], e[a]) + np.sin(th)*np.outer(e[b], e[b])
        else:
            v = rng.normal(size=8) + 1j*rng.normal(size=8)
            H = np.outer(v, v)
        out.append(('lines', EC.q_of_H(H.astype(complex))))
    for k, Hn in EC.named_points().items():
        q = EC.q_of_H(Hn)
        p = rng.normal(size=72)
        out.append(('named:' + k, q + 1e-3*np.linalg.norm(q)*p/np.linalg.norm(p)))
    return out




class R2:
    Rg = staticmethod(Rg)
    Rv = staticmethod(Rv)
    own_class = staticmethod(own_class)
    starts = staticmethod(starts)



def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def evalb(L, X):
    n = X.shape[1]
    XX = (X[:, None, :]*X[None, :, :]).reshape(5184, n)
    LQ = L @ XX
    V = np.einsum('kn,kn->n', XX, LQ)/24
    G = np.einsum('abn,bn->an', LQ.reshape(72, 72, n), X)/6
    return V, G


def descend(L, X, iters):
    X = X/np.linalg.norm(X, axis=0)
    V, G = evalb(L, X)
    eta = np.full(X.shape[1], 1.0)
    for it in range(iters):
        RG = G - np.sum(G*X, axis=0)*X
        Xn = X - eta*RG
        Xn /= np.linalg.norm(Xn, axis=0)
        Vn, Gn = evalb(L, Xn)
        acc = Vn <= V
        X[:, acc] = Xn[:, acc]
        V[acc] = Vn[acc]
        G[:, acc] = Gn[:, acc]
        eta = np.where(acc, eta*1.3, eta*0.4)
    RG = G - np.sum(G*X, axis=0)*X
    return X, V, np.linalg.norm(RG, axis=0)


M = GC.load_T1()
q5 = EC.QD5
r0 = {n: R2.Rv(q5, M[n]) for n in ('LS', 'LX', 'P', 'Q', 'R')}
summary = {}
for kap in KAPS:
    R0 = r0['LS'] + kap*r0['LX']
    R1 = (r0['P'] + kap*r0['Q'] + kap*kap*r0['R'])/P16
    t = -R0/R1
    code = RUN['T1'].get(f'{kap:.6f}', {})
    L = np.array(M['LS'])
    L += kap*np.asarray(M['LX'])
    for n_, c_ in (('P', 1.0), ('Q', kap), ('R', kap*kap)):
        L += (t*c_/P16)*np.asarray(M[n_])

    def a_b(q):
        rr = {n_: R2.Rv(q, M[n_]) for n_ in ('LS', 'LX', 'P', 'Q', 'R')}
        return rr['LS'] + kap*rr['LX'], (rr['P'] + kap*rr['Q'] + kap*kap*rr['R'])/P16
    log(f'kappa {kap}: own t_D5 {t:.12f} (code {code.get("t_D5")}); code Rmin {code.get("first", {}).get("Rmin")}')
    rng = np.random.default_rng(4242)
    SS = R2.starts(rng)
    fams = [f.split(':')[0] for f, _ in SS]
    X0 = np.array([u for _, u in SS]).T.astype(float)
    X, V, gn = descend(L, X0, ITERS)
    log(f'  descended {X.shape[1]} starts x {ITERS} iterations: min R {V.min():+.4e}; below -1e-10: {int(np.sum(V < -1e-10))}; '
        f'median |grad| {np.median(gn):.1e}, max {gn.max():.1e}')
    cand = set(int(i) for i in np.argsort(V)[:12])
    for f in set(fams):
        idx = [i for i, ff in enumerate(fams) if ff == f]
        cand.add(int(idx[int(np.argmin(V[idx]))]))
    pol = []
    for i in sorted(cand):
        def fun(q):
            R, g = R2.Rg(q, L)
            return R/R0, g/R0
        res = minimize(fun, X[:, i], jac=True, method='L-BFGS-B', options=OPT)
        qn = res.x/np.linalg.norm(res.x)
        pol.append((R2.Rv(qn, L), i, qn))
    pol.sort(key=lambda x: x[0])
    Rmin, imin, qmin = pol[0]
    a, b = a_b(qmin)
    cl = R2.own_class(qmin)
    t_c = -a/b if b > 0 else None
    log(f'  polished {len(pol)} candidates: min R = {Rmin:+.4e} [{fams[imin]}]; sigma {cl["sigma"]}, colour {cl["colour"]}, '
        f'weak {cl["weak"]}; own crossing t_c = {t_c} (t_D5 {t:.6f})')
    per = {}
    for R, i, q in pol:
        f = fams[i]
        if f not in per or R < per[f][0]:
            per[f] = (R, q)
    for f, (R, q) in sorted(per.items()):
        c_ = R2.own_class(q)
        aa, bb = a_b(q)
        log(f'    family {f:<8} best (polished) R {R:+.4e}; sigma {c_["sigma"][:4]} colour {c_["colour"]} weak {c_["weak"]}; '
            f't_c {(-aa/bb if bb > 0 else None)}')
    named = {k: R2.Rv(EC.q_of_H(v), L) for k, v in EC.named_points().items()}
    log('    named points R at t_D5: ' + ', '.join(f'{k} {v:+.4e}' for k, v in named.items()))
    summary[str(kap)] = dict(t_D5=t, Rmin=Rmin, start_family=fams[imin], cls=cl, t_c=t_c,
                             n_below=int(np.sum(V < -1e-10)), n=X.shape[1], named=named)
    del L
(HERE/'r2b_t1_sphere_batched_run1.json').write_text(json.dumps(summary, indent=1, default=float), encoding='utf-8')
log('done')
