"""Referee r2: T1 first-flat robustness on the saved T1 tensors (G6), with a much larger and targeted sphere search.

L(kappa, t) = LS + kappa LX + t (P + kappa Q + kappa^2 R)/16pi^2 (the code's T1 tensor). The crossing t_D5 is recomputed
from the tensors (own contraction). At t_D5 the quartic form R(q) = V4(q)/|q|^4 is minimised (L-BFGS-B, own objective)
from a new start set:
  gauss   : n_gauss seeded Gaussian directions (seed 4242, not the code's seeds);
  spread  : 60 random points of the maximally spread manifold H = U U^T (U Haar in U(8)), i.e. G proportional to 1_8;
  dec_pol : 60 colour-decuplet, weak-polarised states (V A V^T) x (u u^T), A >= 0 diagonal with random rank 1-4,
            V Haar in U(4), u a random unit C^2 vector (contains D5, the rank-two colour states and C4 = I4 x uu^T);
  dec_unp : 30 colour-decuplet, weak-unpolarised states (V A V^T) x (W W^T), W Haar in U(2);
  sextet  : 30 states A_c x eps (A_c random antisymmetric 4x4, eps the weak antisymmetric form);
  rank_k  : 40 random complex symmetric states of rank k = 1..8 (5 each);
  lines   : 40 rank-two lines cos(th) e_a e_a^T + sin(th) e_b e_b^T and random rank-one entangled states;
  named   : the code's 8 named points, perturbed by 1e-3.
Reports: min R over everything and per family; the minimiser's classification (own SVD/marginals) and its own crossing
t_c = -R0/R1; the number of starts ending below -1e-10.
Usage: python r2_t1_sphere.py kappa[,kappa...] n_gauss [full|light]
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
import gw_common as GC  # noqa: E402  (only for the tensor files and the coordinates)
import e2e_common as EC  # noqa: E402

KAPS = [float(x) for x in sys.argv[1].split(',')]
NG = int(sys.argv[2])
MODE = sys.argv[3] if len(sys.argv) > 3 else 'full'
T0 = time.time()
P16 = 16*np.pi**2
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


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


M = GC.load_T1()
log(f'T1 tensors mapped from {GC.SCR}; threads {os.environ["OPENBLAS_NUM_THREADS"]}; mode {MODE}, {NG} Gaussian starts')
q5 = EC.QD5
r0 = {n: Rv(q5, M[n]) for n in ('LS', 'LX', 'P', 'Q', 'R')}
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
        rr = {n_: Rv(q, M[n_]) for n_ in ('LS', 'LX', 'P', 'Q', 'R')}
        return rr['LS'] + kap*rr['LX'], (rr['P'] + kap*rr['Q'] + kap*kap*rr['R'])/P16
    log(f'kappa {kap}: own t_D5 {t:.12f} (code {code.get("t_D5")}), R(D5) at t {Rv(q5, L):+.2e}; code Rmin {code.get("first", {}).get("Rmin")}')
    rng = np.random.default_rng(4242)
    SS = starts(rng)
    best = {}
    allrows = []
    for fam, u in SS:
        def fun(q):
            R, g = Rg(q, L)
            return R/R0, g/R0
        res = minimize(fun, u/np.linalg.norm(u), jac=True, method='L-BFGS-B', options=OPT)
        qn = res.x/np.linalg.norm(res.x)
        R = Rv(qn, L)
        famk = fam.split(':')[0]
        allrows.append((R, fam))
        if famk not in best or R < best[famk][0]:
            best[famk] = (R, qn, fam)
    Rmin, qmin, fmin = min(best.values(), key=lambda x: x[0])
    a, b = a_b(qmin)
    t_c = -a/b if b > 0 else None
    neg = sum(1 for R, _ in allrows if R < -1e-10)
    cl = own_class(qmin)
    log(f'  {len(SS)} starts: min R = {Rmin:+.4e} ({fmin}); class sigma {cl["sigma"]}, colour {cl["colour"]}, weak {cl["weak"]}; '
        f'its own crossing t_c = {t_c} (t_D5 {t:.6f}); starts below -1e-10: {neg}')
    fams = {}
    for k_, (R, q, f) in sorted(best.items()):
        c_ = own_class(q)
        aa, bb = a_b(q)
        fams[k_] = dict(R=R, start=f, sigma=c_['sigma'][:4], colour=c_['colour'], weak=c_['weak'],
                        t_c=(-aa/bb if bb > 0 else None))
        log(f'    family {k_:<8} best R {R:+.4e} [{f}] sigma {c_["sigma"][:4]} colour {c_["colour"]} weak {c_["weak"]} '
            f't_c {fams[k_]["t_c"]}')
    named = {k: Rv(EC.q_of_H(v), L) for k, v in EC.named_points().items()}
    log(f'    named points R at t_D5: ' + ', '.join(f'{k} {v:+.4e}' for k, v in named.items()))
    summary[str(kap)] = dict(t_D5=t, t_code=code.get('t_D5'), Rmin=Rmin, start=fmin, cls=cl, t_c=t_c, n_neg=neg,
                             n=len(SS), families=fams, named=named)
    del L
(HERE/'r2_t1_sphere_run1.json').write_text(json.dumps(summary, indent=1, default=float), encoding='utf-8')
log('done')
