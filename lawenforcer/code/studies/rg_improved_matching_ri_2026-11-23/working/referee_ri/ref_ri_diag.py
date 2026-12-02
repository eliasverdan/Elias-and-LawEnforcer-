"""Referee diagnostics for Check RI (read-only; writes only into working/referee_ri/).

 D  the fast plane at tau != 0 against computation CB's PlanePotential built at c(tau) in units of mu (the path RI-C1
    does not test); continuity of the couplings at tau = 0.
 A  the stored one-loop vacua (k = 1/2, 1, 2): formula (b) at the stored s0 and m_t^2, the vacuum slope and the tuning
    residual; lambda with the stored dl_mf, M_h = mh_of(lambda, mu_vac).
 B  RG consistency of V0(c(tau)) + V1h(tau) at fixed field (k = 1 one-loop vacuum and two nearby points):
    D_tot = d/dtau [V0 + V1h], split into dV0/dtau (running couplings), the explicit mu-dependence of V1h, and
    beta . d_c V1h; compared with D_gamma = sum_a gamma_a phi_a d_a V0 (one-loop Landau-gauge anomalous dimensions,
    Check BV's bv_flow.gamma_vector) and with the light-state part (STr_full - STr_heavy) M^4 / 32 pi^2 at m_t^2 = 0.
 C  the plane direction r (K1's light direction at m_R) against the light direction of V4''(n) at c(tau).
 E  the two-loop step at the k = 1 two-loop vacuum: explicit mu-dependence of V2 (couplings frozen) and beta . d_c V1h.

Usage: py -3.11 ref_ri_diag.py   Output: stdout; out/ref_ri_diag.json.
"""
import os
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '4'
import sys
sys.dont_write_bytecode = True
import json
import math
import pathlib
import time

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

t0 = time.time()
import ri_common as RC   # noqa: E402
import bv_flow as BF   # noqa: E402  (Check BV, read-only)

BL = RC.BL; CBL = RC.CBL; RF = RC.RF; hs = RC.hs; C = RC.C
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
K32 = 32 * math.pi ** 2
res = dict(setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    (OUTD / 'ref_ri_diag.json').write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


runs = {k: json.loads((WORK / 'out' / f'ri_run_k{k:g}.json').read_text(encoding='utf-8')) for k in (0.5, 1.0, 2.0)}
fp = RC.FastPlane()
log('fast plane built')

# ------------------------------------------------------------------------------------------------ D
dres = {}
for tau in (math.log(2.0), math.log(0.5), -0.214064):
    c, g, fam = RC.couplings(tau)
    e = math.exp(-tau); mt2 = -0.25
    P = CBL.PlanePotential(RC.cp, c, g, fam, RC.RDIR, np.zeros((2, 2), complex), mt2 * e * e, two_loop=False)
    P.set_vacuum(3.0 * e)
    snap = fp.at(tau)
    worst = 0.0
    for s, h in ((3.0, 0.0), (3.0, 0.09), (2.5, 0.05)):
        a0 = P.V0(s * e, h * e) * math.exp(4 * tau); b0 = RC.FastPlane.V0(snap, s, h, mt2)
        a1 = P.V1(s * e, h * e) * math.exp(4 * tau); b1 = fp.V1(s, h, mt2, tau)
        worst = max(worst, abs(a0 - b0) / abs(a0), abs(a1 - b1) / abs(a1))
    dres[f'{tau:+.6f}'] = worst
    log(f'D: tau {tau:+.6f}: fast plane vs PlanePotential at c(tau) in mu units, worst rel {worst:.1e}')
cm, gm, fm = RC.couplings(-1e-10); cp_, gp, fpp = RC.couplings(1e-10)
dc = float(np.abs(cm - cp_).max()); dg = max(abs(gm[k] - gp[k]) for k in gm)
dfam = max(abs(fm[i][k] - fpp[i][k]) for i in range(3) for k in fm[i])
dres['continuity_at_0'] = dict(c=dc, g=dg, fam=dfam)
log(f'D: continuity at tau = 0: |dc| {dc:.1e}, |dg| {dg:.1e}, |dfam| {dfam:.1e}')
res['D'] = dres; save()

# ------------------------------------------------------------------------------------------------ A
ares = {}
for k in (1.0, 0.5, 2.0):
    one = runs[k]['one']
    V = RC.RGIPotential(fp, k=k, mode='rgi')
    V.mt2 = one['mt2']; s0 = one['s0']
    tv = V.tau_of(s0, 0.0)
    d2 = BL.d2h(V, s0, 1e-3 * s0, False)
    ds = 1e-4 * s0
    slope = (V.V(s0 + ds, 0.0, False) - V.V(s0 - ds, 0.0, False)) / (2 * ds)
    curv = (V.V(s0 + ds, 0.0, False) - 2 * V.V(s0, 0.0, False) + V.V(s0 - ds, 0.0, False)) / ds ** 2
    fb = BL.formula_b(V, s0, False)
    lam = fb['two_field_b'] + one['dl_mf']
    Mh = RF.mh_of(lam, RC.MR * math.exp(tv))[0]
    ares[str(k)] = dict(tau=tv, tau_stored=one['tau_vac'], d2=d2, slope=slope, curv=curv, B=fb['B_eff'], K=fb['K_eff'],
                        Lam=fb['Lam_eff'], lam=lam, Mh=Mh, lam_stored=one['lam'], Mh_stored=one['Mh'],
                        clamped=V.n_clamped)
    log(f'A k={k:g}: tau {tv:+.9f} (stored {one["tau_vac"]:+.9f}); d2 {d2:+.1e}; slope {slope:+.1e} (curv {curv:.3e}); '
        f'B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.9f} (stored {one["lam"]:+.9f}); '
        f'M_h {Mh:.4f} (stored {one["Mh"]:.4f}); clamped {V.n_clamped}')
    BL._CACHE.clear()
res['A'] = ares; save()

# ------------------------------------------------------------------------------------------------ B
one = runs[1.0]['one']
V = RC.RGIPotential(fp, k=1.0, mode='rgi'); V.mt2 = one['mt2']; s0 = one['s0']


def vraw(tau):
    t = math.log(RC.MR) + tau
    return np.asarray(RC.BELOW[0].sol(t) if tau < 0 else RC.RUN['su'].sol(t), float)


def V0f(s, h, tau, mt2):
    return RC.FastPlane.V0(fp.at(tau), s, h, mt2)


def V1f(s, h, tau_c, tau_mu, mt2):
    snap = fp.at(tau_c); e = math.exp(-tau_mu)
    return fp.V1mu(snap, s * e, h * e, mt2 * e * e) * math.exp(4 * tau_mu)


def Dgamma(s, h, tau, mt2):
    snap = fp.at(tau)
    Gam, gam = BF.gamma_vector(hs, vraw(tau))
    phi = s * fp.n + h * fp.r
    H = s * s * snap['Hn'] + h * h * snap['Hr'] + 2 * s * h * snap['Hx']
    grad = H @ phi / 3.0
    q = float(np.sum(Gam * phi * grad))
    m = float(mt2 * h * h * np.sum(Gam * fp.r * fp.r * fp.PD))
    chk = float(phi @ grad) - 4 * RC.FastPlane.V0(snap, s, h, 0.0)
    return q, m, chk, {k_: float(v_) for k_, v_ in gam.items()}


def str_heavy(s, h, tau, mt2):
    snap = fp.at(tau)
    Ms = s * s * snap['Hn'] + h * h * snap['Hr'] + 2 * s * h * snap['Hx']
    Ms[np.diag_indices_from(Ms)] += mt2 * fp.PD
    ms = np.linalg.eigvalsh(fp.Qs.T @ Ms @ fp.Qs)
    Mv = s * s * snap['Vn'] + h * h * snap['Vr'] + 2 * s * h * snap['Vx']
    mv = np.linalg.eigvalsh(snap['Qv'].T @ Mv @ snap['Qv'])
    mf = []
    for Fn, Fr, Q in zip(snap['Fn'], snap['Fr'], snap['Qf']):
        if Q.shape[1]:
            MF = s * Fn + h * Fr
            mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
    mf = np.array(mf)
    return float(np.sum(ms ** 2) + 3 * np.sum(mv ** 2) - 2 * np.sum(mf ** 2))


bres = {}
pts = [('vac', s0, 0.0), ('vac_h', s0, 0.035 * s0), ('vac_s+', 1.002 * s0, 0.0), ('vac_s-', 0.998 * s0, 0.0)]
for name, s, h in pts:
    tau = V.tau_of(s, h)
    row = dict(s=s, h=h, tau=tau)
    for dl in (1e-3, 2e-3):
        Dt = (V0f(s, h, tau + dl, V.mt2) + V1f(s, h, tau + dl, tau + dl, V.mt2)
              - V0f(s, h, tau - dl, V.mt2) - V1f(s, h, tau - dl, tau - dl, V.mt2)) / (2 * dl)
        dV0 = (V0f(s, h, tau + dl, V.mt2) - V0f(s, h, tau - dl, V.mt2)) / (2 * dl)
        dV1e = (V1f(s, h, tau, tau + dl, V.mt2) - V1f(s, h, tau, tau - dl, V.mt2)) / (2 * dl)
        dV1c = (V1f(s, h, tau + dl, tau, V.mt2) - V1f(s, h, tau - dl, tau, V.mt2)) / (2 * dl)
        dV0z = (V0f(s, h, tau + dl, 0.0) - V0f(s, h, tau - dl, 0.0)) / (2 * dl)
        dV1ez = (V1f(s, h, tau, tau + dl, 0.0) - V1f(s, h, tau, tau - dl, 0.0)) / (2 * dl)
        row[f'dl{dl:g}'] = dict(D_tot=Dt, dV0=dV0, dV1_expl=dV1e, dV1_coup=dV1c, D_spur=dV0 + dV1e,
                                D_spur_mt2_0=dV0z + dV1ez)
    c_, g_, fam_ = RC.couplings(tau)
    phi = s * fp.n + h * fp.r
    sf = BF.strM4(hs, c_, g_, fam_, phi)
    sh = str_heavy(s, h, tau, 0.0)
    q, m, chk, gam = Dgamma(s, h, tau, V.mt2)
    snap = fp.at(tau)
    row.update(D_gamma_quartic=q, D_gamma_mass=m, grad_check=chk, gamma_groups=gam, STr_full=sf, STr_heavy0=sh,
               light_pred=(sf - sh) / K32, dV1_expl_pred=-str_heavy(s, h, tau, V.mt2) / K32,
               V0=RC.FastPlane.V0(snap, s, h, V.mt2), V1=V1f(s, h, tau, tau, V.mt2), a4=snap['v4'].tolist())
    bres[name] = row
    d1 = row['dl0.001']; d2_ = row['dl0.002']
    log(f'B {name}: tau {tau:+.6f}; D_tot {d1["D_tot"]:+.6e} ({d2_["D_tot"]:+.6e}); dV0 {d1["dV0"]:+.6e}; dV1_expl '
        f'{d1["dV1_expl"]:+.6e} (pred {row["dV1_expl_pred"]:+.6e}); dV1_coup {d1["dV1_coup"]:+.6e}; D_spur '
        f'{d1["D_spur"]:+.6e}; D_spur(mt2=0) {d1["D_spur_mt2_0"]:+.6e}; D_gamma {q:+.6e} (+mass {m:+.2e}); light '
        f'{row["light_pred"]:+.6e}; V0 {row["V0"]:+.6e} V1 {row["V1"]:+.6e}; grad chk {chk:.1e}')
log(f'B: gamma per group at the vacuum scale: {bres["vac"]["gamma_groups"]}')
# B's GW scale for comparison: 2 B s0^4 (the vertex part of beta(a0) s^4)
bres['B_eff_k1'] = one['B_eff']; bres['twoB_s0_4'] = 2 * one['B_eff'] * s0 ** 4
log(f'B: 2 B_eff s0^4 = {bres["twoB_s0_4"]:.6e} (compare D_gamma at the vacuum)')
res['B'] = bres; save()

# ------------------------------------------------------------------------------------------------ C
cres = {}
idx = None
for tau in (-0.910470, -0.865124, -0.214064, -0.204751, 0.0, 0.529931, 0.660571):
    c_ = RC.couplings(tau)[0]
    ol = RF.own_light(RC.R, c_)
    idx = ol['idx']
    r8 = RC.RDIR[idx]
    pair = ol['U8'][:, :2]
    ov = float(np.linalg.norm(pair.T @ r8))
    Vpp8 = 0.5 * (ol['Vpp'] + ol['Vpp'].T)[np.ix_(idx, idx)]
    q = float(r8 @ Vpp8 @ r8)
    w8 = ol['w8']
    cres[f'{tau:+.6f}'] = dict(overlap=ov, angle=math.sqrt(max(0.0, 1 - ov * ov)), rayleigh=q, w8=w8.tolist(),
                               excess=q - float(w8[0]), gap=float(w8[2] - w8[0]))
    log(f'C tau {tau:+.6f}: |pair . r| {ov:.10f} (angle {cres[f"{tau:+.6f}"]["angle"]:.2e}); r V4\'\' r - w0 '
        f'{q - w8[0]:+.3e}; gap w2 - w0 {w8[2] - w8[0]:.4e}; w8 {np.round(w8[:4], 6).tolist()}')
cres['rdir_outside_idx'] = float(np.linalg.norm(np.delete(RC.RDIR, idx)))
res['C'] = cres; save()

# ------------------------------------------------------------------------------------------------ E
two = runs[1.0]['two']
tau2 = runs[1.0]['one']['tau_vac']
s2 = two['s0']; mt2_2 = two['mt2']
c2, g2, fam2 = RC.couplings(tau2)
P2 = CBL.PlanePotential(RC.cp, c2, g2, fam2, RC.RDIR, np.zeros((2, 2), complex), 0.0, two_loop=True)
P2.state = 0
P2.set_vacuum(runs[1.0]['one']['s0'] * math.exp(-tau2))
V.mt2 = mt2_2
tv2 = V.tau_of(s2, 0.0)


def V2f(s, h, tau_mu, mt2):
    e = math.exp(-tau_mu)
    P2.mt2 = mt2 * e * e
    return P2.V2g(s * e, h * e) * math.exp(4 * tau_mu)


eres = dict(tau_vac2=tv2, tau2=tau2)
dl = 2e-3
v2 = V2f(s2, 0.0, tv2, mt2_2)
dV2e = (V2f(s2, 0.0, tv2 + dl, mt2_2) - V2f(s2, 0.0, tv2 - dl, mt2_2)) / (2 * dl)
dV1c = (V1f(s2, 0.0, tv2 + dl, tv2, mt2_2) - V1f(s2, 0.0, tv2 - dl, tv2, mt2_2)) / (2 * dl)
dV0 = (V0f(s2, 0.0, tv2 + dl, mt2_2) - V0f(s2, 0.0, tv2 - dl, mt2_2)) / (2 * dl)
dV1e = (V1f(s2, 0.0, tv2, tv2 + dl, mt2_2) - V1f(s2, 0.0, tv2, tv2 - dl, mt2_2)) / (2 * dl)
q, m, chk, gam = Dgamma(s2, 0.0, tv2, mt2_2)
eres.update(V2=v2, dV2_expl=dV2e, dV1_coup=dV1c, dV0=dV0, dV1_expl=dV1e, D_gamma=q,
            two_loop_sum=dV1c + dV2e, one_loop_sum=dV0 + dV1e)
log(f'E (k = 1 two-loop vacuum s {s2:.6f}, tau {tv2:+.6f}): V2 {v2:+.6e}; dV2_expl {dV2e:+.6e}; beta.d_c V1h {dV1c:+.6e}; '
    f'sum (two-loop order) {dV1c + dV2e:+.6e}; one-loop D_spur {dV0 + dV1e:+.6e} (D_gamma {q:+.6e})')
res['E'] = eres
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
