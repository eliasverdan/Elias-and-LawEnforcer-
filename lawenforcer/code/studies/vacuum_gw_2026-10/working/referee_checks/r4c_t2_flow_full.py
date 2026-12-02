"""Referee r4c: as r4a (own RK4 loop, N uniform steps to the code's t_D5), and at the end point also the bidoublet blocks:
  - saves the H block, the portal block, the phi^4 block and the beta H block;
  - eig K_phi(QD5) (the bidoublet mass matrix per unit Takagi value squared at D5);
  - the minimum of R(x) = V4(x)/|x|^4 on the full 80-sphere (H and phi) by batched projected descent from 120 random starts
    and 40 starts D5 + small phi, polished by L-BFGS-B (a negative value: some direction with phi != 0 is already
    negative at D5's crossing, so D5 is not the first flat direction on the full scalar space).
Usage: python r4c_t2_flow_full.py kappa:N[,kappa:N ...]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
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

OUTDIR = pathlib.Path(os.environ.get('REF_SCRATCH', str(_REPO / "scratch/gw_referee")))
OUTDIR.mkdir(parents=True, exist_ok=True)
T0 = time.time()
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def R_of(q, LH):
    qq = np.kron(q, q)
    return float(qq @ (LH @ qq))/24/float(q @ q)**2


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


named = EC.named_points()
DIRS = {'D5': EC.QD5, 'C4': EC.q_of_H(named['C4_decuplet']), 'E': EC.q_of_H(named['E']),
        'spread': EC.q_of_H(named['spread'])}
E = GC.setup_engine()
eng = E['eng']
log(f"engine set up (Yukawa choice {E['choice']}); OPENBLAS threads {os.environ['OPENBLAS_NUM_THREADS']}")
for item in sys.argv[1].split(','):
    ks, ns = item.split(':')
    kap, N = float(ks), int(ns)
    t_code = RUN['T2'][f'{kap:.6f}']['t_D5']
    h = t_code/N
    lam = E['lam_spec'] + kap*E['lam_X']
    Y, g = E['Y0'].copy(), E['g0'].copy()
    t = 0.0
    log(f'kappa {kap}: {N} uniform RK4 steps of h = {h:.6f} to the code t_D5 = {t_code:.9f}')
    for s in range(N):
        k1 = eng.beta(lam, Y, g)
        accL, accY, accg = k1[0].copy(), k1[1].copy(), k1[2].copy()
        st = (lam + 0.5*h*k1[0]/PI16, Y + 0.5*h*k1[1]/PI16, g + 0.5*h*k1[2]/PI16)
        del k1
        k2 = eng.beta(*st)
        accL += 2*k2[0]; accY += 2*k2[1]; accg += 2*k2[2]
        st = (lam + 0.5*h*k2[0]/PI16, Y + 0.5*h*k2[1]/PI16, g + 0.5*h*k2[2]/PI16)
        del k2
        k3 = eng.beta(*st)
        accL += 2*k3[0]; accY += 2*k3[1]; accg += 2*k3[2]
        st = (lam + h*k3[0]/PI16, Y + h*k3[1]/PI16, g + h*k3[2]/PI16)
        del k3
        k4 = eng.beta(*st)
        del st
        accL += k4[0]; accY += k4[1]; accg += k4[2]
        del k4
        lam = lam + h*accL/(6*PI16)
        Y = Y + h*accY/(6*PI16)
        g = g + h*accg/(6*PI16)
        del accL
        t += h
        LH = GC.Hblock(lam)
        LP = GC.Pblock(lam)
        kphi = np.linalg.eigvalsh((LP @ np.kron(EC.QD5, EC.QD5)).reshape(8, 8)/2)
        log(f'  step {s + 1}/{N}: t = {t:+.6f}, R(D5) = {R_of(EC.QD5, LH):+.6e}, eig K_phi(QD5) min {kphi.min():+.5f} max {kphi.max():+.5f}')
        del LH
    LH = GC.Hblock(lam)
    LP = GC.Pblock(lam)
    LPP = np.ascontiguousarray(lam[72:, 72:, 72:, 72:]).reshape(64, 64)
    R_end = R_of(EC.QD5, LH)
    dl, _, _ = eng.beta(lam, Y, g)
    BH = GC.Hblock(dl)
    del dl
    slopes = {n: R_of(q, BH)/PI16 for n, q in DIRS.items()}
    t_star = t - R_end/slopes['D5']
    yM = GC.yM_of(Y)
    kphi = np.linalg.eigvalsh((LP @ np.kron(EC.QD5, EC.QD5)).reshape(8, 8)/2)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_LH.npy', LH)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_LP.npy', LP)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_LPP.npy', LPP)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_BH.npy', BH)
    res = dict(kappa=kap, N=N, h=h, t_end=t, t_code=t_code, R_D5_end=R_end, dRdt=slopes, t_newton=t_star,
               dt_newton_minus_code=t_star - t_code, g=g.tolist(), yM=yM, kphi=kphi.tolist(),
               code=dict(g=RUN['T2'][f'{kap:.6f}'].get('g_at_t'), yM=RUN['T2'][f'{kap:.6f}'].get('yM_at_t')))
    log(f'  end: R(D5) = {R_end:+.3e}; dR/dt {slopes}; Newton crossing t* = {t_star:.9f} (code {t_code:.9f}, diff '
        f'{t_star - t_code:+.2e}); g {np.round(g, 10).tolist()}; yM {yM:.10f} (code {res["code"]["yM"]})')
    log(f'  4 dR/dt(D5) = {4*slopes["D5"]:.6f} (code 2B = {2*RUN["T2"][f"{kap:.6f}"]["analytic"]["B"]:.6f}); eig K_phi(QD5) {np.round(kphi, 5).tolist()}')
    # full 80-sphere at the end point
    L2 = np.ascontiguousarray(lam).reshape(6400, 6400)
    del lam
    rng = np.random.default_rng(4040)
    X0 = [rng.normal(size=80) for _ in range(120)]
    for i in range(40):
        x = np.concatenate([EC.QD5/np.linalg.norm(EC.QD5), np.zeros(8)])
        x[72:] = rng.normal(size=8)*10**rng.uniform(-3, 0)
        x[:72] += 1e-2*rng.normal(size=72)
        X0.append(x)
    X, V = descend(L2, np.array(X0).T, 80, 400)
    pol = []
    for i in np.argsort(V)[:8]:
        r_ = minimize(lambda x: Rg(x, L2, 80), X[:, i], jac=True, method='L-BFGS-B', options=OPT)
        x = r_.x/np.linalg.norm(r_.x)
        pol.append((Rg(x, L2, 80)[0], x))
    pol.sort(key=lambda z: z[0])
    Rm, xm = pol[0]
    Hm = EC.H_of(xm[:72])
    s = np.linalg.svd(Hm, compute_uv=False)
    log(f'  full 80-sphere at t_D5: descended min {V.min():+.4e} (below -1e-10: {int(np.sum(V < -1e-10))}/{X.shape[1]}); '
        f'polished min R {Rm:+.4e}; phi share {float(xm[72:] @ xm[72:]):.3f}; H part Takagi ratios {np.round(s/max(s[0], 1e-300), 4).tolist()[:4]}')
    res.update(R80_min=Rm, phi_share=float(xm[72:] @ xm[72:]), H_sigma=(s/max(s[0], 1e-300)).tolist())
    (OUTDIR/f'T2ref_{kap:.6f}.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
    del L2, LH, LP, BH, Y, g
log('done')
