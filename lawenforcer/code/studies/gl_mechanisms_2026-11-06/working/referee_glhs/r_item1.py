"""Referee GL-HS item 1: independent recomputation of the electroweak-vacuum failure at one robust self-consistent
solution, (1e-5, H) LO, branch +, model G tan b 0.8 (record in glhs/out/B1_w0.jsonl).
Own code (r_common.py) on GL-S's model: GL-S's ORIGINAL up-run (W1's Yukawa beta) and down-run (GLS.beta_c), own c0
expansions, own blocks, own light state and E, own Lam_h and K (direct evaluations of V_4 and of the E term), own
GW point and CW B, own tree exchange and one-loop threshold, own SM side.
Usage: python r_item1.py [setting point sig model tb] -> r_item1_<tag>.json, printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

args = sys.argv[1:] or ['1e-05H_mR', 'LO', '1', 'G', '0.8']
SET, PT, SIG, MODEL, TB = args[0], args[1], int(args[2]), args[3], (None if args[4] == 'None' else float(args[4]))
tag = f'{SET}_{PT}_{SIG:+d}_{MODEL}_{TB}'
rec = None
for fn in ('B1_w0.jsonl', 'B1_w1.jsonl', 'POCKET_w0.jsonl', 'POCKET_w1.jsonl'):
    for line in open(R.GLHS / 'out' / fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'solution' and r['setting'] == SET and r['point'] == PT and r['sig'] == SIG and \
           r['model'] == MODEL and (r['tb_grid'] == TB or (TB is not None and r['tb_grid'] is not None and abs(r['tb_grid'] - TB) < 1e-9)) \
           and r.get('self_consistent'):
            rec = r; break
    if rec:
        break
assert rec, 'record not found'
y, s, Lb, cfg = rec['y'], rec['s'], rec['Lb'], tuple(rec['cfg'])
fm = float(SET.split('_')[0][:-1]); pat = SET.split('_')[0][-1]
sc = SET.endswith('_sc')
print(f'record {tag}: y {y:.8f} s {s:.8f} Lb {Lb:.6e} cfg {cfg} fm {fm} pat {pat} tanb {rec["tanb"]}', flush=True)
mend = R.MR; g0 = None; yt, yb, ytau = R.YT, R.YB, R.YTAU
if sc:
    # GL-W's rematch at mu_m = m_R(own) (glw/glw_thr_out), as the protocol s.2.10
    case = (fm, pat)
    for k in range(3):
        d = json.load(open(R.GLMF / 'glw' / 'glw_thr_out' / f'worker{k}.json'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) == case:
                scd = c['sc']
    mend = scd['mu_m']; g0 = {'4': scd['g4_match'], 'L': scd['gL_match'], 'R': scd['gL_match']}; yt = scd['yt_match']
    print('  sc rematch', mend, g0, yt)

out = dict(tag=tag, record=dict(y=y, s=s, Lb=Lb, cfg=cfg, tanb=rec['tanb'], lam_h=rec['lam_h'], Enorm=rec['Enorm'],
                                 M4_eig=rec['M4_eig'], Lam_h=rec['match']['Lam_h'], K=rec['match']['K'],
                                 K_plane=rec['match']['K_plane'], B=rec['GW']['B'], MWR=rec['GW']['MWR'],
                                 mu_e=rec['GW']['mu_e'], two_field=rec['match']['two_field'],
                                 dl_mf=rec['match'].get('dl_mf'), dl_1loop=rec['match'].get('dl_1loop'),
                                 lam_mR=rec['match'].get('lam_mR'), Mh=rec['match'].get('Mh')))
res = {}
for fast in (False, True):
    t0 = time.time()
    P = R.Ref(fast=fast)
    lab = 'fast' if fast else 'orig'
    su, adm = P.up(fm, pat, y, s, Lb, g0=g0, mR=mend)
    c0 = P.c0(1e4, cfg[0], cfg[1])
    sd = P.down(su, c0, Lb, mR=mend)
    cm = sd.sol(math.log(mend))
    Mu, Md, Hm = P.blocks(cm)
    res[lab] = dict(su=su, sd=sd, cm=cm, Mu=Mu, Md=Md, H=Hm, P=P, adm=adm, t=time.time() - t0)
    print(f'  [{lab}] admissible {adm}; up+down {time.time() - t0:.1f} s; |c0| {np.abs(c0).max():.3e}', flush=True)

P = res['orig']['P']
# c0 expansions: norm check and comparison with GL-H's expansions
nrm = float(np.abs(P.eA2 + 2 * P.eAP + P.eP2 - P.S.cN).max())
print(f'  own expansions: lstsq residual {P.exp_res:.1e}; A^2 + 2AP + P^2 - GL-S norm: {nrm:.1e}')
d_fast = float(np.abs(res['orig']['cm'] - res['fast']['cm']).max() / np.abs(res['orig']['cm']).max())
print(f'  c(m) orig vs fast (PolyYukawa + FastBeta): rel {d_fast:.2e}')
out['c_m_orig_vs_fast'] = d_fast

r = res['orig']; su, sd, cm, Mu, Md = r['su'], r['sd'], r['cm'], r['Mu'], r['Md']
print(f'  Mu {np.real(Mu).round(8).tolist()} (imag {np.abs(Mu.imag).max():.1e})')
print(f'  Md {np.real(Md).round(8).tolist()} (imag {np.abs(Md.imag).max():.1e})')
# finite-difference check of one block entry from the potential itself (independent of H_D5)
n = P.nD5; eps = 1e-3
def d2(e):
    f = lambda t: P.V4(cm, n + t * e)
    a = (f(eps) + f(-eps) - 2 * f(0)) / eps ** 2; b = (f(2 * eps) + f(-2 * eps) - 2 * f(0)) / (2 * eps) ** 2
    return (4 * a - b) / 3
ex = np.zeros(P.n); ex[P.xi[P.cu_idx[0]]] = 1.0
print(f'  FD check: d2V along Re z_phi_u = {d2(ex):.10f} vs Hessian {r["H"][P.xi[P.cu_idx[0]], P.xi[P.cu_idx[0]]]:.10f} '
      f'vs 2 Mu_pp... (z = (x+iy)/sqrt2 -> V_xx = Mu_pp) {np.real(Mu[0, 0]):.10f}')
out['fd_check'] = [d2(ex), float(np.real(Mu[0, 0]))]

# fit, u0, R_G
f = R.fit_G(y, s, SIG, yb, ytau)
wu, Uu = np.linalg.eigh(np.real(Mu)); wd, Ud = np.linalg.eigh(np.real(Md))
u0 = Uu[:, 0] * (1 if (y * Uu[0, 0] + R.KQ * s * Uu[1, 0]) > 0 else -1)
d0 = Ud[:, 0]
if MODEL == 'P':
    # model P: d = d0 (up to sign); tan b from the masses
    dd = d0 * np.sign(d0 @ f['d']) if f else d0
else:
    dd = f['d']
sb, cb = f['sb'], f['cb']
RG = cb * abs(y * u0[0] + R.KQ * s * u0[1]) - yt
ang = math.degrees(math.acos(min(1.0, abs(float(f['d'] @ d0)))))
print(f'  fit: tan b {f["tb"]:.8f}, d {f["d"].round(6).tolist()}, d0 {d0.round(6).tolist()} (angle {ang:.4f} deg), '
      f'u0 {u0.round(6).tolist()} (sigma share {u0[1]**2:.3e}); R_G {RG:.2e}')
yb_fit = sb * (y * dd[0] + R.KQ * s * dd[1]); ytau_fit = sb * (y * dd[0] + R.KL * s * dd[1])
print(f'  b, tau fit: y_b {yb_fit:.8f} (data {yb:.8f}), y_tau {ytau_fit:.8f} (data {ytau:.8f}); top {cb*(y*u0[0]+R.KQ*s*u0[1]):.8f} (data {yt:.8f})')
LS = R.light_state(Mu, Md, u0, dd, sb, cb)
print(f'  light state: lam_h {LS["lam"]:.8f}; M4 eig {np.round(LS["eig"], 8).tolist()}; |E| {LS["Enorm"]:.4e}; '
      f'resid {LS["resid"]:.1e}; S1 {LS["S1"]} (gap to next {LS["S1_gap"]:.3e})')
print(f'  Delta_ii = wu0 - wd0 = {wu[0]-wd[0]:.3e}; wd1 - wd0 = {wd[1]-wd[0]:.3e}; '
      f'tan^2 b sin^2 alpha (wd1-wd0) = {f["tb"]**2 * (1 - float(f["d"] @ d0)**2) * (wd[1]-wd[0]):.3e}')
out.update(lam_h=LS['lam'], M4_eig=LS['eig'], Enorm=LS['Enorm'], S1=LS['S1'], S1_gap=LS['S1_gap'], RG=RG, u0=u0, d=dd,
           d0=d0, tanb=f['tb'])

# Lam_h, K along h (direct evaluations)
h = LS['h']; E = LS['E']
rdir = P.real_dir(h[:2], h[2:])           # down part already real: conj(sb d) = sb d
Lam_h = P.V4(cm, rdir)
# K_plane = (1/2) r.V''(n).r, from the potential (exact for a quartic: two step sizes)
def a2b2(fun):
    e1, e2 = 0.05, 0.1
    g = lambda e: 0.5 * (fun(n + e * rdir) + fun(n - e * rdir) - 2 * fun(n))
    # g(e) = K e^2 + Lam e^4 (+ for the E term: K_E e^2 only)
    M = np.array([[e1 ** 2, e1 ** 4], [e2 ** 2, e2 ** 4]]); v = np.array([g(e1), g(e2)])
    return np.linalg.solve(M, v)
Kp, Lam_chk = a2b2(lambda phi: P.V4(cm, phi))
KE, _ = a2b2(lambda phi: P.E_term(E, phi))
odd = P.V4(cm, n + 0.1 * rdir) - P.V4(cm, n - 0.1 * rdir)
Kt = Kp + KE
print(f'  Lam_h {Lam_h:.8f} (plane {Lam_chk:.8f}); K_plane {Kp:.8f}; K_E {KE:.8f}; K {Kt:.8f}; lam_h/2 {LS["lam"]/2:.8f}; '
      f'odd part {odd:.1e}; lambda_D5(m) {cm @ P.S.vD5:.6f}')
out.update(Lam_h=Lam_h, K_plane=Kp, K_E=KE, K=Kt)

# GW point (W1's convention or extended) with own CW sums
gw = P.gw(sd, su, mR=mend)
A_, B_ = gw['A'], gw['B']
A_ref, B_ref, _ = P.S.cw_AB(gw['c_e'], gw['g'], gw['fam'])
mv = gw.get('mv')
MWR = None
if mv is not None:
    # W_R: the charged right-handed vector, mass g_R v sqrt(2) x (charge factor); identify as the record's index 18
    M2 = P.C.mass2(gw['v'] * P.nD5, {0: gw['g']['4'], 1: gw['g']['L'], 2: gw['g']['R']})
    MWR = math.sqrt(M2[18, 18])
    print(f'  vector masses at v (GeV, distinct): {sorted(set(np.round(mv[mv > 1], -9).tolist()))}')
print(f'  GW: conv {gw["conv"]}, mu_e {gw["mu_e"]:.6e}, lam_D5(mu_e) {gw["lam_D5"]:.2e}, A {A_:.6f}, B {B_:.8f} '
      f'(GL-S cw_AB: {B_ref:.8f}), v {gw.get("v", 0):.6e}, M_WR {MWR:.6e} = {MWR / R.MR:.4f} m_R', flush=True)
out.update(GW=dict(conv=gw['conv'], mu_e=gw['mu_e'], A=A_, B=B_, v=gw.get('v'), MWR=MWR))
two = 4 * (Lam_h - Kt * Kt / (4 * B_))
two_noE = 4 * (Lam_h - Kp * Kp / (4 * B_))
print(f'  K^2/(4B) {Kt*Kt/(4*B_):.6f} vs Lam_h {Lam_h:.6f}: two-field part {two:.6f} (GL-H K without E: {two_noE:.6f})')
out.update(two_field=two, two_field_noE=two_noE, Kexch=Kt * Kt / (4 * B_))

# the two-field minimisation itself (own grid): is D5 the global minimum of V(a, b)?
aa = np.linspace(0, 1.6, 801); bb = np.linspace(0, 3, 1501); AA, BB = np.meshgrid(aa, bb, indexing='ij')
with np.errstate(divide='ignore', invalid='ignore'):
    VV = B_ * np.where(AA > 0, AA ** 4 * np.log(AA ** 2), 0) - 0.5 * B_ * AA ** 4 + Kt * AA ** 2 * BB ** 2 + Lam_h * BB ** 4 - Kt * BB ** 2
i = np.unravel_index(np.argmin(VV), VV.shape)
print(f'  two-field V: global min at (a, b) = ({AA[i]:.3f}, {BB[i]:.3f}), V {VV[i]:.6f} vs D5 {-0.5*B_:.6f}')
out['twofield_min'] = [float(AA[i]), float(BB[i]), float(VV[i]), -0.5 * B_]

# tree exchange of the heavy scalars (own): -1/2 J^T H^-1 J, H = V'' + E'' - lam_h on the doublets, heavy subspace
S = P.S; Bas = S.M.B
eps = 1e-4
Hp = np.tensordot(cm, np.array(Bas.hess(n + eps * rdir)), axes=1); Hn = np.tensordot(cm, np.array(Bas.hess(n - eps * rdir)), axes=1)
J = ((Hp - Hn) / (2 * eps)) @ rdir
# E-term Hessian at n (|Delta_R|^2 = 1): numerical, on the 16 doublet coordinates only (E couples only them)
DOUB = list(range(P.C.off['P'], P.C.off['P'] + 8)) + [P.C.off['S'] + 56 + k for k in range(4)] + [P.C.off['S'] + 60 + 56 + k for k in range(4)]
HE = np.zeros((P.n, P.n)); he = 1e-3
for a_ in DOUB:
    for b_ in DOUB:
        ea = np.zeros(P.n); eb = np.zeros(P.n); ea[a_] = 1; eb[b_] = 1
        f4 = lambda x, y_: P.E_term(E, n + x * ea + y_ * eb)
        HE[a_, b_] = (f4(he, he) - f4(he, -he) - f4(-he, he) + f4(-he, -he)) / (4 * he * he)
Hh = r['H'] + HE
for i_ in DOUB:
    Hh[i_, i_] -= LS['lam']
rmass = float(rdir @ Hh @ rdir)
print(f'  r.(V2 + E2).r - lam_h after the tuning: {rmass:.2e} (r massless)')
Tn = (P.C.t @ n)
Gs = np.concatenate([Tn.T, n[:, None], rdir[:, None]], axis=1)
Uq, sv, _ = np.linalg.svd(Gs, full_matrices=False); Uq = Uq[:, sv > 1e-9 * sv.max()]
Pp = np.eye(P.n) - Uq @ Uq.T
w_, V_ = np.linalg.eigh(Pp @ Hh @ Pp)
Q = V_[:, np.abs(w_) > 1e-6]
Jh = Q.T @ J; Hq = Q.T @ Hh @ Q
dl_mf = float(-0.5 * Jh @ np.linalg.solve(Hq, Jh))
print(f'  tree exchange dl_mf {dl_mf:.3e}; |J| {np.linalg.norm(J):.3e}, |J along n| {abs(J @ n):.3e}, |J heavy| {np.linalg.norm(Jh):.2e}; '
      f'lightest heavy scalar {np.min(np.abs(np.linalg.eigvalsh(Hq))):.3e} v^2')
out['dl_mf'] = dl_mf

# one-loop threshold (own): p^4 coefficient of V1_heavy(v n + p r) at mu = matching scale
g_m, fam_m = P.couplings(su, math.log(mend))
v = gw['v']; gg = {0: g_m['4'], 1: g_m['L'], 2: g_m['R']}
HEv = HE  # E'' x |Delta_R|^2 = v^2 HE at phi = v n + p r  (constant along the path)
def Hs_at(phi):
    Hm = np.tensordot(cm, np.array(Bas.hess(phi)), axes=1); Hm = 0.5 * (Hm + Hm.T) + HEv * v * v
    for i_ in DOUB:
        Hm[i_, i_] -= LS['lam'] * v * v
    return Hm
H0 = Hs_at(v * n) / v ** 2
w0, V0 = np.linalg.eigh(Pp @ H0 @ Pp); Qs = V0[:, np.abs(w0) > 1e-6]
MV0 = P.C.mass2(v * n, gg); wv, Vv = np.linalg.eigh(MV0); Qv = Vv[:, wv > 1e-8 * v * v]
Qf = []
for cp in fam_m:
    MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A2 = MF @ MF.conj().T
    wf, Uf = np.linalg.eigh(A2); Qf.append(Uf[:, wf > 1e-8 * v * v])
def V1(p):
    phi = v * n + p * rdir
    tot = 0.0
    ms = np.linalg.eigvalsh(Qs.T @ Hs_at(phi) @ Qs)
    mvv = np.linalg.eigvalsh(Qv.T @ P.C.mass2(phi, gg) @ Qv)
    mf = []
    for cp, Qk in zip(fam_m, Qf):
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A2 = MF @ MF.conj().T
        mf += list(np.linalg.eigvalsh(Qk.conj().T @ A2 @ Qk))
    for m2, cst, mult in ((ms, 1.5, 1.0), (mvv, 5 / 6, 3.0), (np.array(mf), 1.5, -2.0)):
        m2 = m2[np.abs(m2) > 1e-30]
        tot += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mend ** 2) - cst))
    return R.K64 * tot
ts = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)
vals = np.array([V1(t * v) for t in ts])
X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in ts])
co, *_ = np.linalg.lstsq(X, vals, rcond=None); a4 = co[2] / v ** 4
co2, *_ = np.linalg.lstsq(X[:-1], vals[:-1], rcond=None)
X3 = np.array([[1, t ** 2, t ** 4, t ** 6, t ** 8] for t in ts]); co3, *_ = np.linalg.lstsq(X3, vals, rcond=None)
dl1 = 4 * a4
print(f'  one-loop threshold dl_1loop {dl1:.5f} (drop largest t: {4*co2[2]/v**4:.5f}; with t^8: {4*co3[2]/v**4:.5f}); '
      f'lightest heavy scalar mass^2 {np.min(np.abs(np.linalg.eigvalsh(Qs.T @ H0 @ Qs))):.3e} v^2', flush=True)
out['dl_1loop'] = dl1; out['dl_1loop_variants'] = [4 * co2[2] / v ** 4, 4 * co3[2] / v ** 4]
lam_m = two + dl_mf + dl1
print(f'  lambda(matching) = {two:.5f} + {dl_mf:.1e} + {dl1:.5f} = {lam_m:.5f}  (record {rec["match"].get("lam_mR")})')
out['lam_mR'] = lam_m

# SM side (own two-loop RGEs): the electroweak-vacuum threshold lambda_SM(mu_m; lambda(M_t) = 1e-4)
lth = R.sm_run(1e-4, mu1=mend).y[4, -1]
print(f'  SM: lambda(mu_m) for lambda(M_t) = 1e-4: {lth:.5f}  -> EW vacuum iff lambda(mu_m) > {lth:.5f}')
out['sm_threshold'] = lth
if lam_m > lth:
    lmt = brentq(lambda x: R.sm_run(x, mu1=mend).y[4, -1] - lam_m, 1e-4, 0.4, xtol=1e-12)
    Mh = 125.15 + (lmt - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206
    print(f'  M_h {Mh:.2f} GeV (lambda(M_t) {lmt:.5f})')
    out['Mh'] = Mh
else:
    print('  no electroweak vacuum'); out['Mh'] = None
# what lambda(mu_m) a long-lived vacuum needs (own scan)
def margin(lmt):
    s_ = R.sm_run(lmt, mu1=mend, dense=True)
    tt = np.linspace(math.log(172.57), math.log(mend), 600)
    lam = s_.sol(tt)[4]
    return float(np.min(lam - np.array([R.lam_crit(math.exp(t_)) for t_ in tt]))), float(s_.y[4, -1])
lo_, hi_ = 1e-4, 0.13
for _ in range(40):
    mid = 0.5 * (lo_ + hi_)
    if margin(mid)[0] < 0:
        lo_ = mid
    else:
        hi_ = mid
mm, lmR_ll = margin(hi_)
print(f'  long-lived needs lambda(M_t) >= {hi_:.5f}, i.e. lambda(mu_m) >= {lmR_ll:.5f} (M_h >= '
      f'{125.15 + (hi_ - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206:.1f} GeV)')
out['longlived_threshold_lam_mR'] = lmR_ll
json.dump(R.json.loads(json.dumps(out, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))),
          open(pathlib.Path(__file__).resolve().parent / f'r_item1_{tag}.json', 'w'), indent=1)
print('done')
