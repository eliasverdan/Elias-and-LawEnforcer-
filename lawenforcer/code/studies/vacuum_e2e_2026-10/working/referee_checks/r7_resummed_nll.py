"""Referee r7: RESUMMED leading log plus the one-loop potential at mu = w on R's D5 and C4 rays (engine + own code).
Flow (RK4, 4 steps, mu0 -> w): lambda (80^4), Y, g, and the block masses m^2 = (m10^2, m6^2, mphi^2) with
16pi^2 dm^2_r/dt = sum_s B_rs m^2_s (record's mass_beta_matrix at every stage), m^2(mu0) = m0^2 (1, 1, 0) (R: a = 0).
At mu = w: V_NLL(r) = u10 m0^2 r^2 + Q r^4 + V_1(r; mu = w) with every coupling run:
  H loop: eig[m0^2 (u10 P10 + u6 P6) + r^2 K_w(Hhat)] (K_w from the resummed H block);
  vectors: own generators with g4(w), gR(w); fermions: yM(w) (from the resummed Majorana Yukawa);
  bidoublet: mphi^2(w) + r^2 eig K_phi(Hhat) (resummed portal), x1 (the 8 phi fields directly).
m0^2 tuned self-consistently at r_w on the D5 ray; d2V/dr2 decides the D5 vacuum.  C4: minimum along its ray vs V_D5.
Usage: python r7_resummed_nll.py <scratch_dir> <kappa list>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
RO = HERE.parents[2]/'rankone_orientation_2026-10'/'working'
sys.path.insert(0, str(RO))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
from ro_common import Engine, PSModel, invariance_residual, quartic_value, mass_beta_matrix, PI16  # noqa: E402
import r0_indep as I  # noqa: E402
from scipy.optimize import brentq, minimize_scalar  # noqa: E402

SCR = pathlib.Path(sys.argv[1])
KAPS = [float(a) for a in sys.argv[2].split(',')]
T0 = time.time()
G_C = 0.53513
GSQ = G_C**2
B_ = 1/(8*GSQ)
YM = np.sqrt(8)*G_C
c = I.cfg('R')
t_R, r_w, w2 = c['t'], c['r_w'], c['w']**2
OUT = {}
JS = HERE/'r7_resummed_nll_run1.json'


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


m80 = PSModel('complex')
rng = np.random.default_rng(1)
choice = None
for cpj in (False, True):
    for ch in (False, True):
        if invariance_residual(m80.build_Y(G_C, YM, cpj, ch), m80.theta, m80.tauF, rng) < 1e-9 and choice is None:
            choice = (cpj, ch)
Y0 = m80.build_Y(G_C, YM, *choice)
eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
g0 = np.array([G_C]*3)
lam_spec = Engine.three_channels(eng.fermion_tensor(Y0))/GSQ
dd = np.eye(72)
lam_X = np.zeros_like(lam_spec)
lam_X[:72, :72, :72, :72] = (-lam_spec[:72, :72, :72, :72]
                             + 2*(np.einsum('ab,cd->abcd', dd, dd) + np.einsum('ac,bd->abcd', dd, dd)
                                  + np.einsum('ad,bc->abcd', dd, dd))/(8*B_))
D5m = I.D5
C4m = I.C4
qD5 = m80.q_of_H(D5m)
qC4 = m80.q_of_H(C4m)
P10 = m80.P10[:72, :72]
P6 = m80.P6[:72, :72]
log('set up')


def rk4(k, t_end, nstep=4):
    lam = lam_spec + k*lam_X
    Y, g = Y0.copy(), g0.copy()
    m = np.array([1.0, 1.0, 0.0])
    h = t_end/nstep
    for s in range(nstep):
        accL = np.zeros_like(lam); accY = np.zeros_like(Y); accg = np.zeros_like(g); accm = np.zeros(3)
        lam_s, Y_s, g_s, m_s = lam, Y, g, m
        for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
            dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
            Bm, _ = mass_beta_matrix(eng, m80, lam_s, Y_s, g_s)
            dm = Bm @ m_s
            accL += wgt*dl; accY += wgt*dY; accg += wgt*dg; accm += wgt*dm
            if fac is not None:
                lam_s = lam + fac*h*dl/PI16; Y_s = Y + fac*h*dY/PI16; g_s = g + fac*h*dg/PI16; m_s = m + fac*h*dm/PI16
            del dl
        lam = lam + h*accL/(6*PI16); Y = Y + h*accY/(6*PI16); g = g + h*accg/(6*PI16); m = m + h*accm/(6*PI16)
        del accL, lam_s
    return lam, Y, g, m


def vec_m2_groups(H, g4, gR):
    X = np.array([T @ H + H @ T.T for T in I.GEN]).reshape(18, 64)
    gg = np.array([g4]*15 + [gR]*3)
    M2 = 2*np.outer(gg, gg)*np.real(np.conj(X) @ X.T)
    ev = np.linalg.eigvalsh(M2)
    ev[np.abs(ev) < 1e-12*np.max(np.abs(ev))] = 0.0
    return ev


def hloop_derivs(A, K, r, mu2):
    x, U = np.linalg.eigh(A + r*r*K)
    D = U.T @ (2*r*K) @ U
    D2 = U.T @ (2*K) @ U
    f1 = I.d1(x, mu2, 1.5, 1.0)
    f2 = I.d2(x, mu2, 1.5, 1.0)
    dx = x[:, None] - x[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        Dl = (f1[:, None] - f1[None, :])/dx
    close = np.abs(dx) < 1e-10*max(1e-30, np.max(np.abs(x)))
    Dl[close] = ((f2[:, None] + f2[None, :])/2)[close]
    return float(np.sum(I.fs(x, mu2))), float(np.sum(f1*np.diag(D))), float(np.sum(Dl*D*D) + np.sum(f1*np.diag(D2)))


def simple_derivs(alpha, beta, r, mu2, cc, n):
    x = np.clip(alpha + beta*r*r, 0, None) if n != 1.0 else alpha + beta*r*r
    xp, xpp = 2*beta*r, 2*beta
    V = float(np.sum(I.cw(x, mu2, cc, n)))
    d1 = float(np.sum(I.d1(x, mu2, cc, n)*xp))
    with np.errstate(invalid='ignore'):
        t2 = I.d2(x, mu2, cc, n)*xp*xp
    t2 = np.where(np.abs(xp) < 1e-300, 0.0, t2)
    return V, d1, float(np.sum(t2 + I.d1(x, mu2, cc, n)*xpp))


for k in KAPS:
    lam, Y, g, m = rk4(k, t_R)
    LH = np.ascontiguousarray(lam[:72, :72, :72, :72]).reshape(5184, 5184)
    np.save(SCR/f'LHres_R_{k}.npy', LH)
    yMw = float(np.max(np.abs(Y[:72, 8:, 8:])))*np.sqrt(2)
    res = dict(kappa=k, g_w=g.tolist(), yM_w=yMw, u=m.tolist())
    for name, Hm, qX in (('D5', D5m, qD5), ('C4', C4m, qC4)):
        qH = qX[:72]
        K = (LH @ np.kron(qH, qH)).reshape(72, 72)/2
        Kphi = np.einsum('abcd,c,d->ab', lam[72:, 72:, :72, :72], qH, qH)/2
        res[name] = dict(Q=quartic_value(lam, qX), K=K, mu=np.linalg.eigvalsh(Kphi), v=vec_m2_groups(Hm, g[0], g[2]),
                         f=np.linalg.eigvalsh(yMw**2*(Hm @ Hm.conj().T)))
    del lam
    u10, u6, uphi = m
    Mu = u10*P10 + u6*P6

    def total(m0, X='D5', r=r_w):
        d = res[X]
        Vh, d1h, d2h = hloop_derivs(m0*Mu, d['K'], r, w2)
        Vv, d1v, d2v = simple_derivs(0.0, d['v'], r, w2, 5/6, 3.0)
        Vf, d1f, d2f = simple_derivs(0.0, d['f'], r, w2, 1.5, -2.0)
        Vp, d1p, d2p = simple_derivs(uphi*m0, d['mu'], r, w2, 1.5, 1.0)
        Q = d['Q']
        return (u10*m0*r*r + Q*r**4 + Vh + Vv + Vf + Vp, 2*u10*m0*r + 4*Q*r**3 + d1h + d1v + d1f + d1p,
                2*u10*m0 + 12*Q*r*r + d2h + d2v + d2f + d2p)
    m_LL = -2*res['D5']['Q']*r_w**2/u10
    D = max(abs(m_LL), 1e-3)
    lo, hi = m_LL - D, m_LL + D
    n_ = 0
    while total(lo)[1]*total(hi)[1] > 0 and n_ < 40:
        D *= 2; lo, hi = m_LL - D, m_LL + D; n_ += 1
    m0 = brentq(lambda x: total(x)[1], lo, hi, xtol=1e-16, rtol=1e-14)
    VD, _, d2D = total(m0)
    rc = minimize_scalar(lambda rr: total(m0, 'C4', rr)[0], bounds=(0.2*r_w, 3*r_w), method='bounded', options=dict(xatol=1e-12))
    out = dict(kappa=k, Q_D5=res['D5']['Q'], Q_C4=res['C4']['Q'], u=[u10, u6, uphi], g_w=res['g_w'], yM_w=yMw,
               LL_d2=8*res['D5']['Q']*r_w**2, m_LL=m_LL, m0_NLL=m0, NLL_d2=d2D, NLL_vacuum=bool(d2D > 0), V_D5=VD,
               V_C4=float(rc.fun), r_C4=float(rc.x)/r_w)
    OUT[str(k)] = out
    log(f"R k={k} resummed: Q_D5 {out['Q_D5']:+.6f}, Q_C4 {out['Q_C4']:+.6f}, u {np.round(m, 4).tolist()}, g(w) "
        f"{np.round(g, 5).tolist()}, yM(w)/yM {yMw/YM:.4f} | LL curvature {out['LL_d2']:+.3e}; NLL: m0^2 {m_LL:+.3e} -> {m0:+.3e}, "
        f"d2V/dr2 {d2D:+.3e} (vacuum {d2D > 0}); V_D5 {VD:+.5e} vs V_C4 {rc.fun:+.5e} at {out['r_C4']:.3f} r_w")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
