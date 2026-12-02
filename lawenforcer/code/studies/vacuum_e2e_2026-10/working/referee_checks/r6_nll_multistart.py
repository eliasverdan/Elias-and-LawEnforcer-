"""Referee r6: D7 on the whole arena at next-to-leading log (R), the check NOTE l.67-68 and l.215-216 call for.
V_NLL(q) = (m0^2/2) q.(u10 P10 + u6 P6) q + lambda_LL q^4/24                      (one-step LL, engine tensor from r4)
         + sum fs(eig Hess V_LL(q); mu = w)                                        (H loop with LL masses, own code)
         + vector, fermion and bidoublet loops at mu = w with the matching-scale couplings (e2e_common pieces, mu2 = w^2;
           their formulas were reproduced independently in r1b)  + the record's EFT wall (mu0).
u10, u6 with the bidoublet mass a = 0 (consistent with R's fixed order).  m0^2 tuned self-consistently so D5 is stationary
at r_w; D5 a vacuum iff d2V/dr2 > 0; D7 decided with the record's 34 starts plus 20 new Gaussian starts.
Usage: python r6_nll_multistart.py <scratch_dir>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402

SCR = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
P16 = 16*np.pi**2
P64 = 64*np.pi**2


def u_a0(kap):
    pts = json.loads((HERE.parent/'e2e_ll_windows_run1.json').read_text(encoding='utf-8'))['configs']['R']['points']
    t = float(np.log(1.479/9.766))
    b = 1/(8*0.53513**2)
    phi = t*(2/b)/P16
    k1, k2 = 1.03, 1.05                                   # u is linear in kappa (B is linear in lambda_0)
    u1, u2 = np.array(pts[str(k1)]['u'][:2]), np.array(pts[str(k2)]['u'][:2])
    u = u1 + (kap - k1)*(u2 - u1)/(k2 - k1)
    return u[0] - phi, u[1] - phi


def run(kap):
    import e2e_common as EC
    from scipy.optimize import minimize, brentq
    LH = np.load(SCR/f'LH_R_{kap}.npy')
    cp = EC.cfg_params('R')
    r, mu02, w2 = cp['r_w'], cp['mu2'], cp['w']**2
    u10, u6 = u_a0(kap)
    M = u10*EC.MODEL.P10[:72, :72] + u6*EC.MODEL.P6[:72, :72]

    def V_and_grad(q, m0):
        qq = np.kron(q, q)
        Lq = LH @ qq
        L2 = Lq.reshape(72, 72)
        Mq = M @ q
        V = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
        g = m0*Mq + L2 @ q/6
        Hs = m0*M + L2/2
        x, U = np.linalg.eigh(Hs)
        ax = np.abs(x)
        msk = ax > 1e-300
        lg = np.zeros_like(x)
        lg[msk] = np.log(ax[msk]/w2)
        V += float(np.sum(np.where(msk, x*x*(lg - 1.5), 0.0)))/P64
        f1 = np.where(msk, x*(2*lg - 2), 0.0)/P64
        Wm = (U*f1) @ U.T
        g = g + (Wm.reshape(-1) @ LH).reshape(72, 72) @ q
        for v_, g_ in (EC.vec_part(q, w2), EC.ferm_part(q, w2), EC.phi_part(q, w2, 0.0), EC.wall_part(q, mu02)):
            V += v_
            g = g + g_
        return V, g
    qd = r*EC.QD5
    Q = float(np.kron(qd, qd) @ (LH @ np.kron(qd, qd)))/24/r**4
    m_LL = -2*Q*r*r/u10
    # gradient check of V_NLL along 4 random directions at a random point (central differences)
    rg = np.random.default_rng(3)
    qt = rg.normal(size=72)*0.06
    gerr = 0.0
    for _ in range(4):
        dv = rg.normal(size=72); dv /= np.linalg.norm(dv)
        hh = 1e-6
        fd = (V_and_grad(qt + hh*dv, m_LL)[0] - V_and_grad(qt - hh*dv, m_LL)[0])/(2*hh)
        an = float(V_and_grad(qt, m_LL)[1] @ dv)
        gerr = max(gerr, abs(fd - an)/max(abs(an), 1e-12))

    def force(m0, rr=r):
        return float(V_and_grad(rr*EC.QD5, m0)[1] @ EC.QD5)
    D = max(abs(m_LL), 1e-3)
    lo, hi = m_LL - D, m_LL + D
    k = 0
    while force(lo)*force(hi) > 0 and k < 40:
        D *= 2; lo, hi = m_LL - D, m_LL + D; k += 1
    m0 = brentq(force, lo, hi, xtol=1e-16, rtol=1e-14)
    h = 1e-5*r
    d2 = (force(m0, r + h) - force(m0, r - h))/(2*h)
    VD = V_and_grad(qd, m0)[0]
    scale = abs(VD)
    import e2e_run as ER
    rng = np.random.default_rng(778)
    starts = list(ER.STARTS)
    for i in range(20):
        z = rng.normal(size=72)
        starts.append((f'gauss{i:02d}', [0.5, 0.8, 1.0, 1.3, 2.0][i % 5], z*np.sqrt(2)/np.linalg.norm(z)))
    rows = []

    def fun(q):
        V, g = V_and_grad(q, m0)
        return V/scale, g/scale
    for name, rad, u in starts:
        res = minimize(fun, rad*r*u, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = EC.classify(res.x, cp)
        rows.append(dict(start=name, dV_rel=float(res.fun - VD/scale), D5_orbit=cl['D5_orbit'], wall=cl['wall'],
                         sig=cl['sigma_ratios'][:4], colour=cl['colour_marg'], weak=cl['weak_marg'], sextet=cl['sextet_frac'],
                         nit=int(res.nit)))
    bad = [x for x in rows if x['dV_rel'] < -1e-9 and ((not x['D5_orbit']) or x['wall'])]
    nonD5 = [x for x in rows if not x['D5_orbit']]
    best = min(nonD5, key=lambda x: x['dV_rel']) if nonD5 else None
    return dict(kappa=kap, grad_check=gerr, u10=u10, u6=u6, Q_LL=Q, m_LL=m_LL, m0sq=m0, d2=d2, vacuum=bool(d2 > 0), V_D5=VD, n=len(rows),
                n_D5=sum(x['D5_orbit'] for x in rows), n_bad=len(bad), D7=bool(d2 > 0 and not bad), best_nonD5=best)


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    T0 = time.time()
    ks = [float(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [1.02, 1.03, 1.04, 1.05, 1.06, 1.07]
    out = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(run, ks):
            out[str(res['kappa'])] = res
            b = res['best_nonD5']
            print(f"NLL R k={res['kappa']}: grad check {res['grad_check']:.1e}; m0^2 {res['m_LL']:+.4e} (LL) -> {res['m0sq']:+.4e}; d2V/dr2 {res['d2']:+.4e} "
                  f"(vacuum {res['vacuum']}); V_D5 {res['V_D5']:+.5e}; {res['n_D5']}/{res['n']} end on D5's orbit; bad {res['n_bad']}; "
                  f"D7 {res['D7']} | best non-D5: " + ('none' if b is None else
                  f"{b['start']} dV/|V| {b['dV_rel']:+.3e} sigma {b['sig']} colour {b['colour']} weak {b['weak']} sextet {b['sextet']:.3f}")
                  + f"  [{round(time.time() - T0)} s]", flush=True)
            (HERE/'r6_nll_multistart_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
