"""Referee VC at x = 1: the D3 finding, its effect on lambda, and Part H, independent of vc_c3_diag / vc_h / vc_h_diag:
 A. D3 at Check BV's point (s0, m_t^2 of out/bv_run_K1.json): the 16 x 16 doublet block from second differences of V
    (Richardson), in H and F; r's Rayleigh quotient, r's weight in the lowest multiplet, the rotation angle, the
    off-diagonal norm |H r - (r.H.r) r|; F also at its own stationary s (DEVIATIONS D2's point) with BV's m_t^2.
 B. lambda in the (n, r) plane as Check BV forms it (B_eff, K_eff, Lam_eff, 4 [Lam - K^2 / 4 B]) at BV's point, H;
    against BV's stored values; then lambda~ on the valley at small radii after the correct (lowest-eigenvalue) tuning:
    the size of D3's effect on the matched quartic.
 C. Part H (F, own tuning): K and B from second differences; the light doublet during inflation (V_F + H^2 |y|^2) at
    H = 0.01, 0.02, 0.05 from the doublet block of second differences at the shifted vacuum, against 2 H^2 (1 - K/2B);
    the thermal light doublet at T = 0.30, 0.33, 0.335, 0.34 at the thermal vacuum and at fixed s0 (de-tuning or
    thermal mass?); the conformal normalisation; J_B(0), J_F(0); T_max and H_GLI arithmetic.
 D. The D5-mirror pass: V_F on the parity-symmetric line (the check's Delta V_M) and on the hyperplane s = s_L (which
    contains the doublet point); parity of X (C.parity).

Usage: py -3.11 ref_vc_x1_H.py    Output: out_ref/ref_vc_x1_H.json; stdout to ref_vc_x1_H_output.txt.
"""
import sys

sys.dont_write_bytecode = True
import pathlib   # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_common as K   # noqa: E402
from ref_common import VC, np, log, DIM   # noqa: E402
import json   # noqa: E402
import math   # noqa: E402
from scipy.integrate import quad   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

x = 1.0
K.open_log('ref_vc_x1_H.log')
P = K.SubR(x, log=log)
bv = VC.BV[x]
bvj = [r for r in json.loads((VC.RC.BVW / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))['scales']
       if abs(r['x'] - 1) < 1e-9][0]['one']
out = dict(x=x, driver_sha256=K.sha(__file__), common_sha256=K.sha(VC.__file__), ref_common_sha256=K.sha(K.__file__))
fn = 'ref_vc_x1_H.json'
yr16 = P.y_r[2:] / np.linalg.norm(P.y_r[2:])

# ------------------------------------------------------------------ A. D3 at Check BV's point
A = {}
SKIP_A = 'skipA' in sys.argv          # part 2 of the run: section A was done in part 1 (ref_vc_x1_H_part1_output.txt)
for conv, s_at in (() if SKIP_A else (('H', bv['s0']), ('F', bv['s0']), ('F_D2', None))):
    c = conv[0]
    P.mt2 = bv['mt2']
    if s_at is None:
        s_at = K.vacuum_s(P, 'F', bv['s0'])
    y = np.zeros(DIM); y[0] = s_at
    Hd = K.hess_V(lambda z: P.V(z, c), y, range(2, DIM))
    w, U = np.linalg.eigh(Hd)
    gr = K.multiplets(w, 1e-6)
    wgt = float(np.sum((U[:, gr[0]].T @ yr16) ** 2))
    Hr = Hd @ yr16
    A[conv] = dict(s=s_at, mt2=bv['mt2'], levels=[float(w[g[0]]) for g in gr], mult=[len(g) for g in gr],
                   r_rayleigh=float(yr16 @ Hr), r_weight_lowest=wgt, angle_rad=math.acos(min(1.0, math.sqrt(wgt))),
                   offdiag_norm=float(np.linalg.norm(Hr - (yr16 @ Hr) * yr16)),
                   r_weight_by_level=[float(np.sum((U[:, g].T @ yr16) ** 2)) for g in gr])
    # second-order estimate of the lowest level from r's curvature and its coupling to the rest
    A[conv]['pert_estimate'] = float(yr16 @ Hr - sum(float(np.sum((U[:, g].T @ (Hr - (yr16 @ Hr) * yr16)) ** 2)) /
                                                     max(w[g[0]], 1e-9) for g in gr[1:]))
    log(f'D3 {conv} (s {s_at:.8f}, BV m_t^2): levels {[round(v, 7) for v in A[conv]["levels"]]} mult {A[conv]["mult"]}; '
        f'r Rayleigh {A[conv]["r_rayleigh"]:+.3e}; r weight lowest {wgt:.5f}, angle {A[conv]["angle_rad"]:.4f} rad; '
        f'|H r - (rHr) r| {A[conv]["offdiag_norm"]:.4e}; perturbative estimate {A[conv]["pert_estimate"]:+.4e}')
out['D3'] = A
K.save(fn, out)

# ------------------------------------------------------------------ B. lambda in the (n, r) plane vs the corrected tuning
P.mt2 = bv['mt2']
s0 = bv['s0']
nX = np.zeros(DIM); nX[0] = 1.0


def Vp(s, h, conv='H'):
    return P.V(s * nX + h * P.y_r, conv)


def d2h(s, dh=1e-3 * s0):
    f0 = Vp(s, 0.0)
    sd = lambda e: (Vp(s, e) - 2 * f0 + Vp(s, -e)) / (e * e)
    return (4 * sd(dh) - sd(2 * dh)) / 3


x0 = s0 * s0; dx = 2e-3 * x0
Vx = lambda xx: Vp(math.sqrt(xx), 0.0)
B_eff = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
K_eff = 0.5 * (d2h(math.sqrt(x0 + dx)) - d2h(math.sqrt(x0 - dx))) / (2 * dx)
ts = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035]) * s0
f0 = Vp(s0, 0.0)
yy = np.array([Vp(s0, t) - f0 for t in ts])
Xm = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
co, *_ = np.linalg.lstsq(Xm, yy, rcond=None)
lam_plane = 4 * (co[1] - K_eff ** 2 / (4 * B_eff))
Bpl = dict(B_eff=B_eff, K_eff=K_eff, Lam_eff=float(co[1]), a2=float(co[0]), lam_plane=lam_plane,
           BV=dict(B_eff=bvj['B_eff'], K_eff=bvj['K_eff'], Lam_eff=bvj['Lam_eff'], two_field_b=bvj.get('two_field_b'),
                   lam=bvj['lam']))
log(f'plane (BV point, H): B_eff {B_eff:.6e} (BV {bvj["B_eff"]:.6e}), K_eff {K_eff:.6e} (BV {bvj["K_eff"]:.6e}), Lam_eff '
    f'{co[1]:.6e} (BV {bvj["Lam_eff"]:.6e}); lambda_plane {lam_plane:+.6e} (BV lam {bvj["lam"]:+.6e}); a2 {co[0]:+.2e}')
# the plane valley along r with BV's m_t^2 (s re-minimised at each h): lambda~ at small h
pv = []
for h in (0.005, 0.01, 0.02, 0.05):
    from scipy.optimize import minimize_scalar
    r_ = minimize_scalar(lambda s: Vp(s, h), bracket=(0.99 * s0, s0, 1.01 * s0), method='brent', tol=1e-14)
    lam = 4 * (r_.fun - f0) / (h ** 4 + 0 * (r_.x - s0) ** 4)
    rho = math.hypot(h, r_.x - s0)
    pv.append(dict(h=h, lam_h4=lam, lam_rho4=4 * (r_.fun - f0) / rho ** 4, ds=float(r_.x - s0)))
    log(f'  plane valley along r (BV m_t^2), h {h}: 4 dV / h^4 = {lam:+.6e} (ds {r_.x - s0:+.2e})')
Bpl['plane_valley_r'] = pv
# the correct tuning (own, H) and the valley at small radii
tu = K.tune_own(P, 'H', bv['s0'], bv['mt2'])
y_fv = tu['y_fv']; V_fv = P.V(y_fv, 'H')
w = np.array(tu['w']); U = tu['U']; gr = K.multiplets(w, 1e-6)
yl16 = U[:, gr[0]] @ (U[:, gr[0]].T @ yr16); yl16 /= np.linalg.norm(yl16)
yl = np.zeros(DIM); yl[2:] = yl16
vv = []
u = yl.copy()
for rho in (0.005, 0.01, 0.02, 0.05):
    v, y = K.valley_at(P, 'H', y_fv, rho, u)
    u = (y - y_fv) / rho
    vv.append(dict(rho=rho, lam=4 * (v - V_fv) / rho ** 4))
    log(f'  corrected tuning (H), valley rho {rho}: lambda~ {4 * (v - V_fv) / rho ** 4:+.6e}')
Bpl['corrected'] = dict(s=tu['s'], mt2=tu['mt2'], shift=tu['mt2'] - bv['mt2'], valley=vv)
tuH = dict(mt2=tu['mt2'], y_fv=tu['y_fv'].copy(), V_fv=V_fv)
# M_h sensitivity from the record's own pair (lambda(m_R) -> M_h): record -0.009984 -> 124.754, BV -0.010601 -> 124.56
dMh_dlam = (124.754140 - bvj['Mh']) / (-0.009984 - bvj['lam'])
Bpl['dMh_dlam_from_record_pair'] = dMh_dlam
Bpl['dlam_estimate'] = vv[1]['lam'] - pv[1]['lam_h4']
Bpl['dMh_estimate_GeV'] = dMh_dlam * Bpl['dlam_estimate']
log(f'  D3 effect on lambda (valley after correct tuning minus plane along r at BV tuning, rho = h = 0.01): '
    f'{Bpl["dlam_estimate"]:+.5f}; dM_h/dlambda from the record pair {dMh_dlam:.1f} GeV -> dM_h ~ '
    f'{Bpl["dMh_estimate_GeV"]:+.2f} GeV (ESTIMATE)')
out['plane'] = Bpl
K.save(fn, out)

# ------------------------------------------------------------------ C. Part H (F)
tu = K.tune_own(P, 'F', bv['s0'], bv['mt2'])
y_fv = tu['y_fv']; P.y_fv = y_fv.copy(); sF = tu['s']
V_fv = P.V(y_fv, 'F')
w = np.array(tu['w']); log(f'F own tuning: s {sF:.10f}, m_t^2 {P.mt2:+.10f}, levels {w[:6]}')
H = {}
fF = lambda z: P.V(z, 'F')
hs = 1e-3
ms2 = (4 * ((fF(y_fv + hs * nX) - 2 * V_fv + fF(y_fv - hs * nX)) / hs ** 2)
       - (fF(y_fv + 2 * hs * nX) - 2 * V_fv + fF(y_fv - 2 * hs * nX)) / (2 * hs) ** 2) / 3
ml = []
for sg in (1, -1):
    yv = y_fv + sg * 1e-3 * nX
    ml.append(float(np.linalg.eigvalsh(K.hess_V(fF, yv, range(2, DIM)))[0]))
dm2_ds = (ml[0] - ml[1]) / 2e-3
K_ = dm2_ds / (2 * sF) / 2
B_ = ms2 / (8 * sF ** 2)
c_pred = 2.0 - dm2_ds * 2 * sF / ms2
H['KB'] = dict(m_s2=ms2, dm2_ds=dm2_ds, K=K_, B=B_, K_over_2B=K_ / (2 * B_), c_pred=c_pred)
log(f'K, B from second differences: m_s^2 {ms2:.6e}, dm_light^2/ds {dm2_ds:.6e}; K {K_:.6e}, B {B_:.6e}, K/2B '
    f'{K_ / (2 * B_):.4f}; predicted m_light^2 / H^2 = {c_pred:+.4f}')
infl = []
for Hh in (0.01, 0.02, 0.05):
    ext = lambda z, Hh=Hh: (Hh * Hh * float(z @ z), 2 * Hh * Hh * z)
    sH = K.vacuum_s(P, 'F', sF, extra=ext)
    yv = np.zeros(DIM); yv[0] = sH
    fI = lambda z, Hh=Hh: P.V(z, 'F') + Hh * Hh * float(z @ z)
    e = np.linalg.eigvalsh(K.hess_V(fI, yv, range(2, DIM)))
    Hx = K.hess_V(fI, yv, [0, 1])
    infl.append(dict(H=Hh, s=sH, ds=sH - sF, light=float(e[0]), light_over_H2=float(e[0] / Hh ** 2),
                     next=float(e[4]), ss_sLsL=np.linalg.eigvalsh(Hx).tolist()))
    log(f'inflation H {Hh}: s {sH:.6f} (ds {sH - sF:+.3e}); lowest doublet level {e[0]:+.5e} = {e[0] / Hh ** 2:+.4f} H^2 '
        f'(levels {e[:5]}); (s, s_L) block {np.linalg.eigvalsh(Hx)}')
H['inflation'] = infl
H['conformal_check'] = 'd^2/dy_i^2 of H^2 sum_j y_j^2 = 2 H^2 = (1/6) R for R = 12 H^2 (xi = 1/6), per real component'
K.save(fn, dict(out, H=H))


def sT_of(T, s_guess):
    def g(s):
        yv = np.zeros(DIM); yv[0] = s
        return P.VT_and_grad(yv, T)[1][0]
    a, b = 0.9 * s_guess, 1.02 * s_guess
    return brentq(g, a, b, xtol=1e-13)


therm = []
sg_ = sF
for T in (0.30, 0.335, 0.34):
    sT = sT_of(T, sg_); sg_ = sT
    yv = np.zeros(DIM); yv[0] = sT
    fT = lambda z, T=T: K.VT_only(P, z, T)
    e_T = np.linalg.eigvalsh(K.hess_V(fT, yv, range(2, DIM)))
    e_0 = np.linalg.eigvalsh(K.hess_V(fT, y_fv, range(2, DIM)))
    e_V = np.linalg.eigvalsh(K.hess_V(fF, yv, range(2, DIM)))
    therm.append(dict(T=T, s=sT, ds=sT - sF, light_at_sT=float(e_T[0]), light_at_s0=float(e_0[0]),
                      light_T0_potential_at_sT=float(e_V[0])))
    log(f'thermal T {T}: s {sT:.6f} (ds {sT - sF:+.4e}); light level at s(T) {e_T[0]:+.4e}; at fixed s0 {e_0[0]:+.4e}; '
        f'zero-T potential at s(T) {e_V[0]:+.4e} (de-tuning alone)')
H['thermal'] = therm
JB0 = float(VC.JB(0.0)); JF0 = float(VC.JF(0.0))
jb_q = lambda yv: quad(lambda u: u * u * math.log1p(-math.exp(-math.sqrt(u * u + yv))), 0, 80, limit=500)[0]
jf_q = lambda yv: quad(lambda u: u * u * math.log1p(math.exp(-math.sqrt(u * u + yv))), 0, 80, limit=500)[0]
H['J'] = dict(JB0=JB0, JB0_exact=-math.pi ** 4 / 45, JF0=JF0, JF0_exact=7 * math.pi ** 4 / 360,
              JB_1=[float(VC.JB(1.0)), jb_q(1.0)], JF_1=[float(VC.JF(1.0)), jf_q(1.0)],
              JB_10=[float(VC.JB(10.0)), jb_q(10.0)], JF_10=[float(VC.JF(10.0)), jf_q(10.0)])
log(f'J_B(0) {JB0:.8f} (exact {-math.pi ** 4 / 45:.8f}); J_F(0) {JF0:.8f} (exact {7 * math.pi ** 4 / 360:.8f}); '
    f'J_B(1) {H["J"]["JB_1"]}; J_F(10) {H["J"]["JF_10"]}')
gst = 106.75
cT = (3 / 8) ** 0.4 * (40 / math.pi ** 2) ** 0.125 * gst ** -0.125
TRH = 5.617e8; MB = 2.435e18
H['Tmax'] = dict(c=cT, T_max_H4p7e13=cT * (TRH ** 2 * 4.70e13 * MB) ** 0.25,
                 T_max_H_0p02mR=cT * (TRH ** 2 * 0.02 * VC.MR * MB) ** 0.25, H_GLI=0.78 * math.sqrt(0.008073) * sF,
                 H_GLI_GeV=0.78 * math.sqrt(0.008073) * sF * VC.MR)
log(f'T_max coefficient {cT:.4f}; T_max(H 4.70e13) {H["Tmax"]["T_max_H4p7e13"]:.4e} GeV; T_max(H 0.02 m_R) '
    f'{H["Tmax"]["T_max_H_0p02mR"]:.4e} GeV; H_GLI {H["Tmax"]["H_GLI"]:.4f} m_R = {H["Tmax"]["H_GLI_GeV"]:.3e} GeV')
out['H'] = H
K.save(fn, out)

# ------------------------------------------------------------------ D. the D5-mirror pass and parity on X
D = {}
ss = np.linspace(0, 1.5 * sF, 301)
vl = []
for s in ss:
    yv = np.zeros(DIM); yv[0] = yv[1] = s / math.sqrt(2)
    vl.append(P.V(yv, 'F'))
vl = np.array(vl); i = int(np.argmin(vl))
D['line'] = dict(s_at_min=float(ss[i]), dV_M=float(vl[i] - V_fv), H_M=float((8 * math.pi ** 2 * (vl[i] - V_fv) / 540) ** 0.25))
JF_ = K.load_json('vc_t_x1_F.json')
y_tv = np.array(JF_['T1']['distinct'][0]['y'])
D['doublet_point_on_hyperplane'] = dict(s=float(y_tv[0]), sL=float(y_tv[1]), V_minus_Vfv=float(P.V(y_tv, 'F') - V_fv))
# parity: is X mapped to itself, and what does parity do to the doublet point?
par = []
try:
    rng = np.random.default_rng(3)
    for k in range(3):
        yv = rng.normal(size=DIM)
        phi = VC.E @ yv
        pp = VC.C.parity(phi)
        yp = VC.coords(pp)
        par.append(dict(out_of_X=float(np.linalg.norm(pp - VC.E @ yp)), dV=float(P.V(yp, 'F') - P.V(yv, 'F'))))
    ptv = VC.coords(VC.C.parity(VC.E @ y_tv))
    D['parity_of_doublet_point'] = dict(dist_to_itself=float(np.linalg.norm(ptv - y_tv)),
                                        out_of_X=float(np.linalg.norm(VC.C.parity(VC.E @ y_tv) - VC.E @ ptv)),
                                        dV=float(P.V(ptv, 'F') - P.V(y_tv, 'F')))
except Exception as e:   # noqa: BLE001
    D['parity_error'] = repr(e)
D['parity_random'] = par
log(f'D5-mirror line: Delta V_M {D["line"]["dV_M"]:.6e} at |y| {D["line"]["s_at_min"]:.3f}, H_M {D["line"]["H_M"]:.4f} m_R; '
    f'the doublet point (s {y_tv[0]:+.1e}, s_L {y_tv[1]:+.1e}) lies on the hyperplane s = s_L at V - V_fv '
    f'{D["doublet_point_on_hyperplane"]["V_minus_Vfv"]:+.4e}; parity on random X points: {par}; parity of the doublet '
    f'point: {D.get("parity_of_doublet_point", D.get("parity_error"))}')
out['mirror'] = D
K.save(fn, out)

# ------------------------------------------------------------------ E. extra one-dimensional checks (ex ref_vc_extra)
E_ = {}
# a. the D5 vev alone during inflation (F): the largest H with a minimum along s (d = 0, s_L = 0)
def gs(s, Hh):
    yv = np.zeros(DIM); yv[0] = s
    return P.grad(yv, 'F')[0] + 2 * Hh * Hh * s


rows = []; last = None; s_prev = sF
for Hh in np.arange(0.02, 0.62, 0.02):
    ss = np.linspace(0.05, 1.05, 61) * s_prev
    vals = [gs(s, Hh) for s in ss]
    roots = [brentq(lambda s: gs(s, Hh), ss[i], ss[i + 1]) for i in range(len(ss) - 1) if vals[i] < 0 < vals[i + 1]]
    if not roots:
        rows.append(dict(H=float(Hh), s=None)); break
    s_prev = max(roots); rows.append(dict(H=float(Hh), s=float(s_prev))); last = float(Hh)
E_['inflation_s_only'] = dict(rows=rows, H_last_with_minimum=last, H_GLI=0.78 * math.sqrt(0.008073) * sF)
log(f'D5 vev alone during inflation (F, d = 0): a minimum along s exists up to H = {last} m_R (step 0.02); GL-I '
    f'{0.78 * math.sqrt(0.008073) * sF:.4f} m_R')
K.save(fn, dict(out, extra=E_))


# b. the D5 vev alone at finite T (F)
def gT(s, T):
    yv = np.zeros(DIM); yv[0] = s
    return P.VT_and_grad(yv, T)[1][0]


rowsT = []; lastT = None; s_prev = sF
for T in np.arange(0.30, 0.82, 0.02):
    ss = np.linspace(0.05, 1.05, 61) * s_prev
    vals = [gT(s, T) for s in ss]
    roots = [brentq(lambda s: gT(s, T), ss[i], ss[i + 1]) for i in range(len(ss) - 1) if vals[i] < 0 < vals[i + 1]]
    if not roots:
        rowsT.append(dict(T=float(T), s=None)); break
    s_prev = max(roots); rowsT.append(dict(T=float(T), s=float(s_prev))); lastT = float(T)
E_['thermal_s_only'] = dict(rows=rowsT, T_last_with_minimum=lastT)
log(f'D5 vev alone at finite T (F, d = 0): a minimum along s exists up to T = {lastT} m_R (step 0.02)')
K.save(fn, dict(out, extra=E_))
# c, d. rays: the mirror direction (s = 0, d = 0) and the Phi-only ray through the deepest point, both conventions
rays = {}
for conv, mt2c, yfc in (('F', P.mt2, y_fv.copy()), ('H', tuH['mt2'], tuH['y_fv'])):
    P.mt2 = mt2c
    Vf = P.V(yfc, conv)
    Jc = K.load_json(f'vc_t_x1_{conv}.json')
    cand = [q for q in Jc['T1']['distinct'] if q.get('w_Phi', 0) > 0.99 and q['d_norm'] > 1]
    uPhi = np.array(cand[0]['y']); uPhi /= np.linalg.norm(uPhi)
    for name, u in (('mirror', np.eye(DIM)[1]), ('Phi_only', uPhi)):
        rr = []
        for t in (1, 2, 3, 4, 4.43, 5, 6, 8, 10, 15, 20, 30, 50):
            yv = t * u
            v = P.V(yv, conv); rho = float(np.linalg.norm(yv - yfc))
            rr.append(dict(t=t, V_over_Vfv=v / Vf, rho=rho, lam=4 * (v - Vf) / rho ** 4))
        rays[f'{conv}_{name}'] = rr
        log(f'ray {conv} {name}: ' + '; '.join(f"t {q['t']}: V/V_fv {q['V_over_Vfv']:+.3f}, lambda~ {q['lam']:+.4e}"
                                             for q in rr))
E_['rays'] = rays
out['extra'] = E_
VC.EN.restore_setting()
out['sec'] = round(__import__('time').time() - K.T0, 1)
K.save(fn, out)
log('done')
