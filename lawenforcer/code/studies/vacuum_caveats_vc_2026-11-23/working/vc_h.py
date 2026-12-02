"""Check VC, Part H (PROTOCOL_VC s.3) at x = 1, convention F (light direction re-tuned as in s.1):
 H2  after inflation: the one-loop thermal potential VT on X. The D5 branch is followed up in T; T_sp,D5 is where it
     is lost (bisection, 9 steps). Also the origin's local stability (T_o), T_c where VT(D5 branch) = VT(origin), the
     doublet branch from the T = 0 deepest point (out/vc_t_x1_F.json), kappa = m_light,T^2 / T^2 at T = 0.1 m_R and the
     thermal-tunnelling ESTIMATE S_3/T = 18.9 sqrt(kappa) / |lambda~_min(1, F)|;
 H3  during inflation, with the record's conformal coupling (every scalar of X gets + H^2 |y|^2): H_D5, the largest
     H at which the D5 branch survives (bisection, 9 steps), against the record's GL-I bound 0.78 sqrt(B) v; the D5-
     mirror barrier Delta V_M (minimum of V_F on the parity-symmetric line s = s_L, d = 0, against V_fv) and
     H_M = (8 pi^2 Delta V_M / 540)^(1/4); the light-direction Hawking-Moss ESTIMATE B_HM = S_lower(1, H) of Part T;
 H4  K1's recorded history (H3 of GL-NT, T_RH = 5.617e8 GeV): T_max,bound = 0.449 (T_RH^2 H_e Mbar)^(1/4) with
     H_e = min(H_D5, 4.70e13 GeV) and Mbar = 2.435e18 GeV; Lambda_I (where the SM's lambda crosses zero) for
     lambda(m_R) = the record's -0.009984 and Check BV's x = 1 values, reported.

EXPECTED OUTCOME (written before the first run; PROTOCOL_VC s.5): T_sp,D5 in [0.1, 0.6] m_R (Q6, 60 %); H_D5 within
30 % of the GL-I bound 0.209 m_R (Q7, 55 %); T_max,bound about 1e12 GeV, far below T_sp,D5; S_3/T estimate above 150;
H_M above H_D5; label H: MET 50 % / CONDITIONAL 35 % / VIOLATED 15 % (Q8).

RUN 1 RESULT (vc_h_run1_output.txt, out/vc_h.json; joint vacuum and tuning, DEVIATIONS_VC D6):
 - T_sp,D5 = 0.3348 m_R = 1.51e13 GeV. T_o (origin locally stable) = 0.457 m_R. T_c: none, because the D5 branch is lost
   before the origin is stable. The doublet branch persists to T = 0.5 m_R and lies far below D5 throughout.
 - kappa(0.1 m_R) = 0.118; S_3/T estimate 628.
 - Inflation: the D5 branch is LOST at the first grid point, H = 0.02 m_R; H_D5 is undefined.
 - D5-mirror line: Delta V_M = 0.284 m_R^4, H_M = 0.451 m_R = 2.04e13 GeV.
 - T_max,bound = 1.10e12 GeV, with H_e = 4.70e13 (H_D5 undefined): 0.073 of T_sp,D5.
 - Lambda_I = 1.43e10 (record), 1.04e10 (BV one loop), 1.90e10 GeV (BV two loops).
 Diagnostic (vc_h_diag.py, vc_h_diag_run1_output.txt): both losses are the light doublet multiplet turning tachyonic.
 - During inflation: m^2 = -0.44 H^2, matching 2 H^2 (1 - K/2B) with K/2B = 1.221 from the X potential.
 - At finite T: from T = 0.335 m_R, as the thermal fall of the D5 vev de-tunes it faster than its thermal mass grows.
 In both, the D5 vev itself barely moves.

Usage: py -3.11 vc_h.py    Output: out/vc_h.json; stdout to vc_h_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402
from scipy.optimize import brentq, minimize   # noqa: E402

t0 = time.time()
import vc_common as VC   # noqa: E402

out = dict(setup_sec=VC.SETUP_SEC, driver_sha256=VC.file_sha(__file__), common_sha256=VC.file_sha(VC.__file__))
fn = VC.OUT / 'vc_h.json'
MRG = VC.MR
T_RH = 5.617e8; H_STAR = 4.70e13; MBAR = 2.435e18; B_REC = 0.008073


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    out['sec'] = round(time.time() - t0, 1)
    fn.write_text(json.dumps(VC.clean(out), indent=1), encoding='utf-8')


P = VC.Sub(1.0, log=log)
DIM = VC.DIM
out['tuning'] = P.retune_joint('F')                 # DEVIATIONS_VC D2, D6
y_fv = P.y_fv
V_fv = P.V(y_fv, 'F')
tF = json.loads((VC.OUT / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
tH = json.loads((VC.OUT / 'vc_t_x1_H.json').read_text(encoding='utf-8'))
y_tv = np.array(tF['T1']['distinct'][0]['y'])
lam_F = tF['T2']['lam_min']
log(f'V_fv {V_fv:+.10e}; lambda~_min(1, F) {lam_F:+.6e}; S_lower(1, H) {tH["T2"]["S_lower"]:.1f}')


def fT(T):
    return lambda y: P.VT_and_grad(y, T)


def fH(H):
    def f(y):
        v, g = P.V_and_grad(y, 'F')
        return v + H * H * float(y @ y), g + 2 * H * H * y
    return f


def minimise(fun, y0):
    res = minimize(fun, y0, jac=True, method='L-BFGS-B', options=dict(maxiter=800, gtol=1e-12, ftol=1e-15))
    return res.x, float(res.fun)


def hess(fun, y, h=1e-4):
    H = np.zeros((DIM, DIM))
    for a in range(DIM):
        e = np.zeros(DIM); e[a] = h
        H[:, a] = (fun(y + e)[1] - fun(y - e)[1]) / (2 * h)
    return 0.5 * (H + H.T)


def on_D5(fun, y):
    if not (y[0] >= 0.25 * P.s0 and abs(y[1]) <= 0.2 * P.s0 and np.linalg.norm(y[2:]) <= 0.2 * P.s0):
        return False
    return bool(np.linalg.eigvalsh(hess(fun, y))[0] >= -1e-8)


def follow(make, grid, label):
    """continue the D5 branch along the parameter grid; bisect the loss (9 steps)."""
    rows = []; y = y_fv.copy(); good = None; bad = None
    for p in grid:
        f = make(p)
        yn, v = minimise(f, y)
        ok = on_D5(f, yn)
        rows.append(dict(p=p, D5=ok, s=float(yn[0]), sL=float(yn[1]), d=float(np.linalg.norm(yn[2:])), V=v))
        log(f'{label} {p:.4f}: D5 branch {"kept" if ok else "LOST"} (s {yn[0]:+.4f}, sL {yn[1]:+.4f}, |d| '
            f'{np.linalg.norm(yn[2:]):.4f}); V {v:+.6e}')
        if ok:
            y = yn; good = (p, yn.copy())
        else:
            bad = p
            break
    if bad is None or good is None:
        return rows, None, None
    lo, ylo = good; hi = bad
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        f = make(mid)
        yn, v = minimise(f, ylo)
        if on_D5(f, yn):
            lo, ylo = mid, yn
        else:
            hi = mid
    return rows, 0.5 * (lo + hi), [lo, hi]


# ---------------------------------------------------------------- H2: after inflation
TGRID = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0]
rows, T_sp, br = follow(fT, TGRID, 'T')
out['H2'] = dict(D5_branch=rows, T_sp_D5=T_sp, T_sp_bracket=br)
log(f'T_sp,D5 = {T_sp} m_R' + (f' = {T_sp * MRG:.3e} GeV (bracket {br})' if T_sp else ''))
save()
orow = []
for T in TGRID:
    w = np.linalg.eigvalsh(hess(fT(T), np.zeros(DIM)))
    orow.append(dict(T=T, min_eig=float(w[0]), VT=P.VT_and_grad(np.zeros(DIM), T)[0]))
out['H2']['origin'] = orow
T_o = None
stab = [r['T'] for r in orow if r['min_eig'] > 0]
if stab:
    Tb = min(stab); i = TGRID.index(Tb)
    T_o = brentq(lambda T: float(np.linalg.eigvalsh(hess(fT(T), np.zeros(DIM)))[0]), TGRID[i - 1], Tb, xtol=1e-4) \
        if i > 0 else Tb
out['H2']['T_o'] = T_o
log(f'origin locally stable from T_o = {T_o} m_R' if T_o else 'origin unstable on the whole grid')
T_c = None
cand = [r for r in rows if r['D5'] and T_o is not None and r['p'] >= T_o]
for a, b in zip(cand, cand[1:]):
    va = a['V'] - P.VT_and_grad(np.zeros(DIM), a['p'])[0]; vb = b['V'] - P.VT_and_grad(np.zeros(DIM), b['p'])[0]
    if va * vb < 0:
        y0 = np.array([a['s'], a['sL']] + [0.0] * 16)
        T_c = brentq(lambda T: minimise(fT(T), y0)[1] - P.VT_and_grad(np.zeros(DIM), T)[0], a['p'], b['p'], xtol=1e-4)
        break
out['H2']['T_c'] = T_c
log(f'T_c (D5 branch = origin): {T_c}')
drow = []; yd = y_tv.copy()
for T in TGRID:
    yd, v = minimise(fT(T), yd)
    drow.append(dict(T=T, s=float(yd[0]), d=float(np.linalg.norm(yd[2:])), VT=v))
    if np.linalg.norm(yd[2:]) < 0.05:
        break
out['H2']['doublet_branch'] = drow
log('doublet branch: ' + '; '.join(f"T {r['T']}: s {r['s']:.3f} |d| {r['d']:.3f} VT {r['VT']:+.4e}" for r in drow))
T = 0.1
yk, _ = minimise(fT(T), y_fv)
u = P.y_light.copy(); h = 1e-3
m2 = float((P.VT_and_grad(yk + h * u, T)[1] - P.VT_and_grad(yk - h * u, T)[1]) @ u / (2 * h))
kappa = m2 / T ** 2
S3T = 18.9 * math.sqrt(max(kappa, 0.0)) / abs(lam_F) if lam_F < 0 else math.inf
out['H2']['kappa'] = dict(T=T, m2_light=m2, kappa=kappa, lam_min_F=lam_F, S3_over_T_estimate=S3T)
log(f'kappa at T = 0.1 m_R: {kappa:.4f}; S_3/T estimate {S3T:.1f}')
save()

# ---------------------------------------------------------------- H3: during inflation
HGRID = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8]
hrows, H_D5, hbr = follow(fH, HGRID, 'H')
H_GLI = 0.78 * math.sqrt(B_REC) * P.s0
out['H3'] = dict(D5_branch=hrows, H_D5=H_D5, H_D5_bracket=hbr, H_GLI=H_GLI,
                 H_D5_over_GLI=(H_D5 / H_GLI if H_D5 else None))
log(f'H_D5 = {H_D5} m_R' + (f' = {H_D5 * MRG:.3e} GeV; GL-I bound {H_GLI:.4f} m_R; ratio {H_D5 / H_GLI:.3f}'
                            if H_D5 else ''))
ss = np.linspace(0, 1.5 * P.s0, 301)
vline = []
for s in ss:
    y = np.zeros(DIM); y[0] = y[1] = s / math.sqrt(2)
    vline.append(P.V(y, 'F'))
vline = np.array(vline); i = int(np.argmin(vline))
dVM = float(vline[i] - V_fv)
HM = (8 * math.pi ** 2 * dVM / 540) ** 0.25 if dVM > 0 else 0.0
out['H3']['mirror_barrier'] = dict(line='s = s_L, |y| = s, d = 0', s_at_min=float(ss[i]), V_min=float(vline[i]),
                                   V_fv=V_fv, dV_M=dVM, H_M=HM, H_M_GeV=HM * MRG)
out['H3']['B_HM_light_estimate'] = tH['T2']['S_lower']
log(f'D5-mirror line: min V {vline[i]:+.6e} at |y| {ss[i]:.3f}; Delta V_M {dVM:+.6e}; H_M {HM:.4f} m_R = '
    f'{HM * MRG:.3e} GeV; light-direction HM estimate {tH["T2"]["S_lower"]:.1f}')
save()

# ---------------------------------------------------------------- H4: K1's recorded history
H_e = min(H_D5 * MRG, H_STAR) if H_D5 else H_STAR
Tmax = 0.449 * (T_RH ** 2 * H_e * MBAR) ** 0.25
out['H4'] = dict(T_RH=T_RH, H_e_GeV=H_e, T_max_bound_GeV=Tmax, T_sp_D5_GeV=(T_sp * MRG if T_sp else None),
                 ratio=(Tmax / (T_sp * MRG) if T_sp else None), Lambda_I={})
log(f'T_max bound for T_RH {T_RH:.3e} GeV, H_e {H_e:.3e} GeV: {Tmax:.3e} GeV' +
    (f' = {Tmax / (T_sp * MRG):.3e} of T_sp,D5' if T_sp else ''))
bvx1 = [r for r in json.loads((VC.RC.BVW / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))['scales']
        if abs(r['x'] - 1) < 1e-9][0]
for k, lm in dict(record=-0.009984, BV_one_loop=bvx1['one']['lam'], BV_two_loop=bvx1['two']['lam']).items():
    l0, sol = VC.lambda_sm_trajectory(lm)
    f = lambda t: float(sol.sol(t)[4])
    ts = np.linspace(math.log(172.57), math.log(MRG), 400)
    vals = [f(t) for t in ts]
    j = next(j for j in range(1, len(ts)) if vals[j - 1] > 0 >= vals[j])
    tI = brentq(f, ts[j - 1], ts[j], xtol=1e-10)
    out['H4']['Lambda_I'][k] = dict(lam_mR=lm, lam_Mt=l0, Lambda_I_GeV=math.exp(tI))
    log(f'Lambda_I ({k}, lambda(m_R) {lm:+.6f}): {math.exp(tI):.3e} GeV')
VC.EN.restore_setting()
log('done')
save()
