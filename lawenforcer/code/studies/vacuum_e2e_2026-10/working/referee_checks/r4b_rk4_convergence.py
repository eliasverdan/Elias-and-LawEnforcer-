"""Referee r4b: step-number convergence of r4's resummed flow (RK4) at R, kappa = 1.07: Q_D5 and Q_C4 with 1 and 2 RK4
steps, against r4's 4 steps (Q_D5 = +0.039455, Q_C4 = +0.175397) and the one-step Euler value (+0.021959)."""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
RO = HERE.parents[2]/'rankone_orientation_2026-10'/'working'
sys.path.insert(0, str(RO))
import numpy as np  # noqa: E402
from ro_common import Engine, PSModel, invariance_residual, quartic_value, PI16  # noqa: E402

T0 = time.time()
G_C = 0.53513
GSQ = G_C**2
B_ = 1/(8*GSQ)
YM = np.sqrt(8)*G_C
t_R = float(np.log(1.479/9.766))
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


def e8(i):
    v = np.zeros(8, complex); v[i] = 1; return v


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


qD5 = m80.q_of_H(unitT(np.outer(e8(6), e8(6))))
qC4 = m80.q_of_H(unitT(sum(np.outer(e8(2*c), e8(2*c)) for c in range(4))))


def rk4(k, t_end, nstep):
    lam = lam_spec + k*lam_X
    Y, g = Y0.copy(), g0.copy()
    h = t_end/nstep
    for s in range(nstep):
        accL = np.zeros_like(lam); accY = np.zeros_like(Y); accg = np.zeros_like(g)
        lam_s, Y_s, g_s = lam, Y, g
        for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
            dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
            accL += wgt*dl; accY += wgt*dY; accg += wgt*dg
            if fac is not None:
                lam_s = lam + fac*h*dl/PI16; Y_s = Y + fac*h*dY/PI16; g_s = g + fac*h*dg/PI16
            del dl
        lam = lam + h*accL/(6*PI16); Y = Y + h*accY/(6*PI16); g = g + h*accg/(6*PI16)
        del accL, lam_s
    return lam


out = {}
for n in (1, 2):
    lam = rk4(1.07, t_R, n)
    out[n] = dict(Q_D5=quartic_value(lam, qD5), Q_C4=quartic_value(lam, qC4))
    del lam
    print(f"RK4 with {n} step(s): Q_D5 {out[n]['Q_D5']:+.6f}, Q_C4 {out[n]['Q_C4']:+.6f}  (4 steps, r4: +0.039455, +0.175397; "
          f"one-step Euler +0.021959)  [{round(time.time() - T0)} s]", flush=True)
(HERE/'r4b_rk4_convergence_run1.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
