"""Referee r8: the L-R block example at smaller couplings, where D5 also stays the quartic's 80-sphere minimum.

V4 = su(16) at kappa = 1.03 plus aO 2 Tr(P_LR P_LR^dag), aO = -c b. On the (D5, phi_u) plane D5 stays the sphere minimum
iff k_u >= 2Q (r3's plane algebra), i.e. c <= 0.18 at kappa = 1.03; the tuned ratio is below 1 for c > 0.0898. For
c = 0.10 and 0.15: the 80-sphere minimum, the tuned 80-field multi-start (common masses as in E5), the Hessian at D5, and
the variant with the up doublet slightly tachyonic at D5 (eps = -1e-3 k_u rho*^2).
Usage: python r8_lr_window.py > r8_lr_window_run<k>_output.txt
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
from scipy.linalg import expm  # noqa: E402
T0 = time.time()
OUT = {}
RHO, B = R.RHO, R.B


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def sphere_min(c, n_rand=40, seed=4):
    rs = np.random.default_rng(seed)
    st = [R.XD5, R.XE, R.XSP, R.XD5 + 0.5*R.E_U, R.XD5 + R.E_U, R.E_U, R.E_UNI]
    st += [rs.normal(size=80) for _ in range(n_rand)]
    for _ in range(20):
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        x[72:] = rs.normal(size=8)*rs.uniform(0.2, 1.5)
        st.append(x)

    def fun(z):
        V, Gr = R.V4_grad_batch(z[:, None], c)
        V, Gr = float(V[0]), Gr[:, 0]
        n2 = float(z @ z)
        return V/n2**2*1e2, (Gr/n2**2 - 4*V*z/n2**3)*1e2
    best = None
    for z0 in st:
        r = minimize(fun, z0/np.linalg.norm(z0), jac=True, method='L-BFGS-B',
                     options=dict(maxiter=1500, ftol=1e-15, gtol=1e-10))
        z = r.x/np.linalg.norm(r.x)
        v = R.V4f(z, c)
        if best is None or v < best[0]:
            best = (v, z)
    return best


def starts(seed):
    rs = np.random.default_rng(seed)
    s0 = np.sqrt(2)*RHO
    st = []
    for i in range(40):
        z = rs.normal(size=80)
        st.append(np.exp(rs.uniform(np.log(0.2), np.log(5)))*s0*z/np.linalg.norm(z))
    for i in range(30):
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        w = rs.normal(size=8)
        sh = rs.uniform(0, 0.9)
        st.append(rs.uniform(0.5, 2)*s0*np.concatenate([np.sqrt(1 - sh)*x[:72]/np.linalg.norm(x[:72]),
                                                         np.sqrt(sh)*w/np.linalg.norm(w)]))
    for i in range(10):
        w = np.zeros(80)
        w[72:] = rs.normal(size=8)
        st.append(rs.uniform(0.3, 3)*s0*w/np.linalg.norm(w))
    for base in (R.XD5, R.XD5R, R.XE, R.XC4, R.XSP):
        for f in (0.7, 1.0, 1.4):
            st.append(f*RHO*base)
        st.append(RHO*base + 0.5*RHO*R.E_U)
    for r in (10, 30, 80):
        for i in range(3):
            z = rs.normal(size=80)
            st.append(r*RHO*z/np.linalg.norm(z))
        z = 0.7*R.XD5/np.sqrt(2)
        z[R.PHI_U[0]] = 0.7
        st.append(r*RHO*z/np.linalg.norm(z))
    return st


def multistart(c, mH2, mphi2, scale, extra=()):
    def f(x):
        V, G = R.tree_point(x, c, mH2, mphi2)
        return V/scale, G/scale
    res = []
    for x0 in list(starts(13)) + list(extra):
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-16, gtol=1e-13, maxls=60))
        res.append((float(r.fun*scale), r.x))
    res.sort(key=lambda t: t[0])
    return res


for cc in (0.10, 0.15):
    c = dict(R.su16_coeffs(1.03), aO=-cc*B)
    Q = R.V4f(R.XD5, c)
    ps = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))
    ku, kd = ps['k_u'], ps['k_d']
    d1 = R.V4f(R.E_U, c)
    ratio = ku*ku/(16*Q*d1)
    d_eff = d1 - ku*ku/(16*Q)
    sm = sphere_min(c)
    q = sm[1][:72]
    log(f'c = {cc}: 8b k_u {8*B*ku:.6f} 8b k_d {8*B*kd:.6f}; k_u/(2Q) {ku/(2*Q):.4f}; tuned ratio {ratio:.6f}; d_eff {d_eff:+.4e}; '
        f'80-sphere min {sm[0]:.10e} vs R(D5) {Q/4:.10e} (H share {q @ q:.6f})')
    out = dict(k_u=ku, k_d=kd, ratio=ratio, d_eff=d_eff, sphere_min=sm[0], R_D5=Q/4, sphere_H_share=float(q @ q))
    for lab, eps in (('massless', 0.0), ('tachyonic', -1e-3)):
        mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2*(1 - eps)
        VD5 = -Q*RHO**4
        Vvev = VD5 - (eps*ku*RHO**2)**2/(16*d_eff) if eps < 0 else VD5
        Vdb = -mphi2**2/(16*d1)
        extra = [RHO*R.XD5 + np.sqrt(-eps*ku*RHO**2/(4*d_eff))*R.E_U] if eps < 0 else []
        res = multistart(c, mH2, mphi2, abs(VD5), extra)
        Vb, xb = res[0]
        nreach = sum(1 for t in res if abs(t[0] - Vb) <= 1e-9*abs(VD5))
        Hm = R.H_of(xb[:72])
        sH = np.linalg.svd(Hm, compute_uv=False)
        Gm = Hm @ Hm.conj().T
        GR = sum(Gm[2*k_:2*k_+2, 2*k_:2*k_+2] for k_ in range(4))
        xc = xb.copy()
        if float(xb[72:] @ xb[72:])/float(xb @ xb) < 1e-10:
            xc[72:] = 0
        ub = R.unbroken(xc)
        Hs = R.hessian(RHO*R.XD5, c, mH2, mphi2)
        ev = np.linalg.eigvalsh(Hs)
        tol = 1e-9*np.max(np.abs(ev))
        log(f'   {lab}: {len(res)} starts; global {Vb:.10e} ({nreach} reach it); D5 {VD5:.10e}, D5 + vev {Vvev:.10e}, '
            f'doublet-only {Vdb:.10e}; best: H sv {np.round(sH/sH[0], 4)[:3].tolist()}, R marginal '
            f'{np.round(np.linalg.eigvalsh(GR), 6).tolist()}, Phi sv {np.round(np.linalg.svd(R.Phi_of(xb[72:]), compute_uv=False), 6).tolist()}, '
            f'unbroken dim {ub["dim"]} {ub["per_factor"]}; Hessian at D5: {int(np.sum(ev < -tol))} negative, '
            f'{int(np.sum(np.abs(ev) <= tol))} zero')
        out[lab] = dict(global_V=Vb, n_reach=nreach, V_D5=VD5, V_vev=Vvev, V_doublet=Vdb, unbroken=ub['dim'])
    OUT[f'c={cc}'] = out
(HERE/'r8_lr_window.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
