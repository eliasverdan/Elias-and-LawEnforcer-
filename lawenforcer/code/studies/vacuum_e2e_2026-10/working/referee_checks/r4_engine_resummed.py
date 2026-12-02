"""Referee r4 (engine check; imports the record's ro_common, NOT e2e_common):
 (a) one-step tensors from three beta calls (as A4) and projections Q_D5, Q_C4 (compare with r3's RG identity);
 (b) size of the one step on the H block: ||t beta/16pi^2|| / ||lambda_0|| (Frobenius and max entry), and on D5;
 (c) the record's mass-beta matrix B at kappa = 1.07: the bidoublet column (record convention m_phi^2(mu0) = m0^2);
 (d) RESUMMED one-loop flow (RK4, 4 steps, lambda, Y and g all running) from mu0 to w for R at kappa in
     {1.005, 1.015, 1.07, 1.08} and for W at {1.04, 1.05}: resummed Q_D5, Q_C4 and the edges;
 (e) engine eigenvalues of the LL Hessian K_LL(D5) at kappa = 1.07 (for comparison with r3b's RG-identity Hessian);
 (f) saves the one-step H-block tensors for R at kappa in {1.05, 1.07, 1.075} (scratch) for the multi-start check r5b.
Usage: python r4_engine_resummed.py <scratch_dir>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
RO = HERE.parents[2]/'rankone_orientation_2026-10'/'working'
sys.path.insert(0, str(RO))
import numpy as np  # noqa: E402
from ro_common import Engine, PSModel, invariance_residual, quartic_value, mass_beta_matrix, PI16  # noqa: E402

SCR = pathlib.Path(sys.argv[1])
SCR.mkdir(parents=True, exist_ok=True)
T0 = time.time()
G_C = 0.53513
GSQ = G_C**2
B_ = 1/(8*GSQ)
YM = np.sqrt(8)*G_C
LAM, MN, MR = 9.766e14, 1.479e14, 4.431e13
t_R = float(np.log(MN/LAM))
t_W = float(np.log(MR/LAM))
OUT = dict(t_R=t_R, t_W=t_W)


def dump():
    (HERE/'r4_engine_resummed_run1.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')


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
log(f'tensors built; Yukawa convention {choice}')


def e8(i):
    v = np.zeros(8, complex); v[i] = 1; return v


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


qD5 = m80.q_of_H(unitT(np.outer(e8(6), e8(6))))
qC4 = m80.q_of_H(unitT(sum(np.outer(e8(2*c), e8(2*c)) for c in range(4))))


def Qproj(lam, q):
    return quartic_value(lam, q)/1.0          # unit T: r = 1


# (a) one-step decomposition
P = eng.beta(lam_spec, Y0, g0)[0]
log('beta(spec)')
bp = eng.beta(lam_spec + lam_X, Y0, g0)[0]
log('beta(spec+X)')
bm = eng.beta(lam_spec - lam_X, Y0, g0)[0]
log('beta(spec-X)')
Qb = (bp - bm)/2
Rb = (bp + bm)/2 - P
del bp, bm


def lam0(k):
    return lam_spec + k*lam_X


def beta1(k):
    return P + k*Qb + k*k*Rb


rows = {}
for k in (1.005, 1.01, 1.015, 1.02, 1.04, 1.045, 1.05, 1.07, 1.075, 1.08):
    l0 = lam0(k)
    b1 = beta1(k)
    rows[str(k)] = dict(Q_D5_tree=Qproj(l0, qD5), Q_C4_tree=Qproj(l0, qC4), bQ_D5=Qproj(b1, qD5), bQ_C4=Qproj(b1, qC4))
    del l0, b1
OUT['one_step'] = rows
for k, v in rows.items():
    print(f"(a) k={k}: Q_D5 tree {v['Q_D5_tree']:.6f}, 16pi^2 dQ_D5/dt {v['bQ_D5']:.6f}; Q_C4 tree {v['Q_C4_tree']:.6f}, "
          f"16pi^2 dQ_C4/dt {v['bQ_C4']:.6f}; one-step Q_D5(R) {v['Q_D5_tree'] + t_R*v['bQ_D5']/PI16:+.6f}", flush=True)
dump()

# (b) size of the one step on the H block
for k in (1.03, 1.07):
    LH0 = lam0(k)[:72, :72, :72, :72]
    dLH = t_R*beta1(k)[:72, :72, :72, :72]/PI16
    fro = float(np.linalg.norm(dLH)/np.linalg.norm(LH0))
    mx = float(np.max(np.abs(dLH))/np.max(np.abs(LH0)))
    OUT[f'step_size|{k}'] = dict(frobenius_ratio=fro, maxentry_ratio=mx)
    log(f'(b) k={k}: ||t beta/16pi^2||_F / ||lambda_0||_F on H = {fro:.4f}; max-entry ratio {mx:.4f}')
    del LH0, dLH
dump()

# (c) mass-beta matrix at kappa = 1.07
Bm, offd = mass_beta_matrix(eng, m80, lam0(1.07), Y0, g0)
OUT['B_1.07'] = Bm.tolist()
log(f'(c) B (rows/cols 10, 6, phi) = {np.round(Bm, 5).tolist()}; off-block residual {offd:.1e}; 2/b = {2/B_:.5f}')
dump()

# (e) engine K_LL(D5) eigenvalues at kappa = 1.07 (one step, R)
lamLL = lam0(1.07) + t_R*beta1(1.07)/PI16
LH = np.ascontiguousarray(lamLL[:72, :72, :72, :72]).reshape(5184, 5184)
qH = qD5[:72]
KLL = (LH @ np.kron(qH, qH)).reshape(72, 72)/2
OUT['K_LL_D5_1.07_eigs'] = np.linalg.eigvalsh(KLL).tolist()
log('(e) engine K_LL(D5) eigenvalues saved')
del lamLL
# (f) save H-block one-step tensors for the multi-start check
for k in (1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.075):
    lamLL = lam0(k) + t_R*beta1(k)/PI16
    np.save(SCR/f'LH_R_{k}.npy', np.ascontiguousarray(lamLL[:72, :72, :72, :72]).reshape(5184, 5184))
    del lamLL
log('(f) one-step H blocks saved')
del P, Qb, Rb, LH, KLL
dump()


# (d) resummed RK4 flow
def rk4(k, t_end, nstep=4):
    lam = lam0(k).copy()
    Y = Y0.copy()
    g = g0.copy()
    h = t_end/nstep
    for s in range(nstep):
        accL = np.zeros_like(lam); accY = np.zeros_like(Y); accg = np.zeros_like(g)
        lam_s, Y_s, g_s = lam, Y, g
        for stage, (wgt, fac) in enumerate(((1, 0.5), (2, 0.5), (2, 1.0), (1, None))):
            dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
            accL += wgt*dl; accY += wgt*dY; accg += wgt*dg
            if fac is not None:
                lam_s = lam + fac*h*dl/PI16
                Y_s = Y + fac*h*dY/PI16
                g_s = g + fac*h*dg/PI16
            del dl
        lam = lam + h*accL/(6*PI16)
        Y = Y + h*accY/(6*PI16)
        g = g + h*accg/(6*PI16)
        del accL, lam_s
    return lam, Y, g


res = {}
for cfg_, t_end, ks in (('R', t_R, (1.07, 1.08, 1.005, 1.015)), ('W', t_W, (1.04, 1.05))):
    for k in ks:
        lam, Y, g = rk4(k, t_end)
        qD, qC = Qproj(lam, qD5), Qproj(lam, qC4)
        res[f'{cfg_}|{k}'] = dict(Q_D5=qD, Q_C4=qC, g_end=g.tolist(), yM_end=float(np.max(np.abs(Y[:72, 8:, 8:]))))
        log(f'(d) {cfg_} k={k} resummed (RK4, 4 steps): Q_D5 {qD:+.6f}, Q_C4 {qC:+.6f}, Q_D5 - Q_C4 {qD - qC:+.6f}; g(w) {np.round(g, 5).tolist()}')
        OUT['resummed'] = res
        dump()
        del lam, Y
log('done')
