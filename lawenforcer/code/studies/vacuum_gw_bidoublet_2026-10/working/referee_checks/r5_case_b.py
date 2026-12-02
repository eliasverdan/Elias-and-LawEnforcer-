"""Referee check r5: case (b) (a declared bidoublet mass, H massless at mu0) at one kappa, on the saved state at t_D5,
with the referee's own potential and own searches:
  1. the reference GW point along D5 (M2 = 0);
  2. m_th from the own phi Hessian (brentq), and the tree estimate -k rho*^2/u_phi;
  3. u(t_D5): own boundary tensor lam(0) (own fermion box from own Yukawas) checked against the stored t = 0 node, own mass
     beta matrix B(t) at t = 0, t1, t_D5, the leading-log estimate t B(0)/16pi^2 and a quadratic-in-t integration;
  4. m_sc from the own phi Hessian at the own D5 radial minimum with every induced mass on;
  5. the D5 point at m_th, m_sc and the rungs (rho, depth, lowest phi and H eigenvalues);
  6. GLOBAL at a list of masses with N own starts (per-start L-BFGS-B) from |x| = 0.3 to 'rmax' times the D5 radius;
  7. (optional) the H-stability scan of the D5 point up to the window's top.
Usage: python r5_case_b.py <kappa> <n_global> <mass list, comma separated, in units of m_sc or absolute with suffix a>
       [rmax] [hscan]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
import r_search as RS  # noqa: E402

SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
KAP = float(sys.argv[1])
NG = int(sys.argv[2])
MASSES = [m_ for m_ in sys.argv[3].split(',') if m_]
RMAX = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
HSCAN = len(sys.argv) > 5 and sys.argv[5] == 'hscan'
PI16 = 16*np.pi**2
T0 = time.time()
OUT = dict(kappa=KAP)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
st = R['T2'][f'{KAP:.6f}']
b = st['b']
_f = SCR/f'bd_lam_tD5_{KAP:.6f}.npz'
Z = np.load(_f if _f.exists() else SCR.parent/'bd_referee'/f'ref_lam_tD5_{KAP:.6f}.npz')   # r9's rebuilt states
lam, Y, g, u, t = Z['lam'], Z['Y'], Z['g'], Z['m'], float(Z['t'])
mu = float(np.exp(t))
yM, yD, res = RO.couplings_of(Y)
L = RO.Own(lam, yM, yD, g, t).L
log(f'kappa {KAP}: t_D5 = {t:.10f} (stored {b["t_D5"]:.10f}), mu* = {mu:.6e}; u = {u.tolist()}; yM {yM:.6f}, yD {yD:.6f}')

# projectors (own): P10 (colour-symmetric part of H), P6 (colour-antisymmetric), Pphi
P6 = np.zeros((80, 80))
for B_ in range(72):
    Hm = RO.HB[B_].reshape(4, 2, 4, 2)
    Hs = (Hm - Hm.transpose(2, 1, 0, 3))/2
    P6[:72, B_] = RO.q_of(Hs.reshape(8, 8))
PH = np.zeros((80, 80))
PH[:72, :72] = np.eye(72)
P10 = PH - P6
Pphi = np.eye(80) - PH
log(f'   own projectors: tr P10 {np.trace(P10):.6f}, tr P6 {np.trace(P6):.6f}, idempotent {np.max(np.abs(P6 @ P6 - P6)):.1e}')


def M2_of(mm):
    return mm[0]*P10 + mm[1]*P6 + mm[2]*Pphi


def own_pot(M2=None):
    return RO.Own(None, yM, yD, g, t, M2=M2, L=L)


QD5 = RO.q_of(RS.unitH(RS.NAMED_H['D5']))
ND5 = np.concatenate([QD5, np.zeros(8)])/np.sqrt(2)
PHI = list(range(72, 80))
HI = list(range(72))

# 1. the reference point
pot0 = own_pot()
ref = RS.radial(pot0, ND5, mu)
rho, s_ref = ref['s']/np.sqrt(2), ref['s']
log(f'1. reference GW point: rho* {rho:.10f} V* {ref["V"]:+.10e} interior {ref["interior"]} d2 {ref["d2"]:+.3e} '
    f'(stored rho* {b["ref"]["rho_eq"]:.10f}, V* {b["ref"]["V"]:+.10e})')
OUT['ref'] = dict(rho=rho, V=ref['V'])

# 2. m_th
K = 0.5*np.einsum('ijab,a,b->ij', lam[72:, 72:, :72, :72], QD5, QD5)
kmin = float(np.linalg.eigvalsh(K)[0])
m_tree = -kmin*rho**2/u[2]
xs = s_ref*ND5


def phi_low(mp, x, M2full=False, rel=1e-5):
    M2 = M2_of(mp*u) if M2full else mp*u[2]*Pphi
    p = own_pot(M2)
    return float(np.linalg.eigvalsh(p.hess_block(x, PHI, rel=rel))[0])


f0 = phi_low(0.0, xs)
m_th = brentq(lambda z: phi_low(z, xs), 0.0, 4*m_tree, xtol=1e-10*m_tree, rtol=1e-12)
m_th4 = brentq(lambda z: phi_low(z, xs, rel=1e-4), 0.0, 4*m_tree, xtol=1e-10*m_tree, rtol=1e-12)
log(f'2. phi block at x* with no mass: lowest eigenvalue {f0:+.6e}; k(t_D5) {kmin:.6f}; m_th (own) {m_th:.8e} '
    f'(FD step 1e-4: {m_th4:.8e}); tree {m_tree:.8e}; stored m_th {b["m_th"]:.8e}, tree {b["m_th_tree"]:.8e}; '
    f'one-loop/tree {m_th/m_tree:.4f}')
OUT['m_th'] = m_th
OUT['m_th_tree'] = m_tree

# 3. u(t_D5): own lam(0), own mass beta matrix
Y0 = RO.yukawa_tensor(RO.YM0, RO.YD0)
Pm = np.einsum('aij,bjk->abik', np.conj(Y0), Y0)
Qm = (Pm + Pm.transpose(1, 0, 2, 3))/2
T4 = np.real(np.einsum('abij,cdji->abcd', Qm.reshape(80, 80, 16, 16), Qm.reshape(80, 80, 16, 16), optimize=True))
lspec = (T4 + T4.transpose(0, 2, 1, 3) + T4.transpose(0, 2, 3, 1))/RO.G0**2
del T4, Pm, Qm
bb = 1/(8*RO.G0**2)
lam0 = lspec.copy()
dd = np.eye(72)
iso = 2*(np.einsum('ab,cd->abcd', dd, dd) + np.einsum('ac,bd->abcd', dd, dd) + np.einsum('ad,bc->abcd', dd, dd))/(8*bb)
lam0[:72, :72, :72, :72] = (1 - KAP)*lspec[:72, :72, :72, :72] + KAP*iso
del iso
L0 = RO.sp.csr_matrix(lam0.reshape(6400, 6400))
XD5 = np.sqrt(2)*ND5
RD5_0 = float(RS.quartic_batch(L0, XD5[:, None])[0][0])/4
K0 = 0.5*np.einsum('ijab,a,b->ij', lam0[72:, 72:, :72, :72], QD5, QD5)
n0 = st['nodes'][0]
log(f'3. own lam(0): R80(XD5) {RD5_0:.12e} (stored node t=0 R_D5 {n0["R_D5"]:.12e}); portal eigenvalues '
    f'{np.round(np.linalg.eigvalsh(K0), 10).tolist()} (1/(2b) = {1/(2*bb):.10f})')
TH = RO.TH


def mass_beta(lm, Yt, gt):
    gx = np.asarray(gt)[RO.GRP]
    C2S = -np.einsum('x,xab,xbc->ac', gx**2, TH, TH)
    Y2 = np.real(np.einsum('aij,bij->ab', np.conj(Yt), Yt))
    gam = Y2 - 3*C2S
    Lr = lm.reshape(6400, 6400)
    PR = [P10, P6, Pphi]
    nR = [np.trace(P_) for P_ in PR]
    Bm = np.zeros((3, 3))
    for s_, Ps in enumerate(PR):
        Ks = (Lr @ Ps.reshape(-1)).reshape(80, 80) + gam @ Ps + Ps @ gam
        for r_, Pr in enumerate(PR):
            Bm[r_, s_] = np.trace(Pr @ Ks)/nR[r_]
    return Bm


B0 = mass_beta(lam0, Y0, np.array([RO.G0]*3))
del lam0, lspec, L0
_f1 = SCR/f'bd_lam_t1_{KAP:.6f}.npz'
Z1 = np.load(_f1 if _f1.exists() else SCR.parent/'bd_referee'/f'ref_lam_t1_{KAP:.6f}.npz')
t1 = float(Z1['t'])
B1 = mass_beta(Z1['lam'], Z1['Y'], Z1['g'])
u1_stored = Z1['m']
del Z1
BD = mass_beta(lam, Y, g)
log(f'   B(0) = {np.round(B0, 6).tolist()}; B_10,phi(0) = {B0[0, 2]:.10f} against 2/b = {2/bb:.10f}')
log(f'   B(t1) = {np.round(B1, 6).tolist()}; B(t_D5) = {np.round(BD, 6).tolist()}')
LL = t*B0[0, 2]/PI16
LL6 = t*B0[1, 2]/PI16
log(f'   leading log: u10 = t_D5 B_10,phi(0)/16pi^2 = {LL:+.6f}, u6 = {LL6:+.6f}; flow u10 {u[0]:+.6f} ({u[0]/LL:.3f} of LL), '
    f'u6 {u[1]:+.6f} ({u[1]/LL6:.3f} of LL)')
ts = np.array([0.0, t1, t])
Bs = np.array([B0, B1, BD])


def Bt(tt):
    # quadratic Lagrange interpolation in t through the three points
    out = np.zeros((3, 3))
    for i_ in range(3):
        w_ = 1.0
        for j_ in range(3):
            if j_ != i_:
                w_ *= (tt - ts[j_])/(ts[i_] - ts[j_])
        out += w_*Bs[i_]
    return out


uu = np.array([0.0, 0.0, 1.0])
nst = 400
hh = t/nst
tt = 0.0
u_at_t1 = None
for i_ in range(nst):
    k1 = Bt(tt) @ uu/PI16
    k2 = Bt(tt + hh/2) @ (uu + hh*k1/2)/PI16
    k3 = Bt(tt + hh/2) @ (uu + hh*k2/2)/PI16
    k4 = Bt(tt + hh) @ (uu + hh*k3)/PI16
    uu = uu + hh*(k1 + 2*k2 + 2*k3 + k4)/6
    tt += hh
log(f'   quadratic-B integration: u(t_D5) = {np.round(uu, 6).tolist()} against the flow {np.round(u, 6).tolist()} '
    f'(rel {np.max(np.abs(uu - u)/np.abs(u)):.1e}); stored u(t1) {np.round(u1_stored, 6).tolist()}')
OUT['u_check'] = dict(B0=B0.tolist(), LL=[LL, LL6], u_quad=uu.tolist(), u_flow=u.tolist())
mm_th = m_th*u
log(f'   induced at m_th: m10^2 {mm_th[0]:+.6e} m6^2 {mm_th[1]:+.6e} (stored {b["induced_at_th"]["m10_sq"]:+.6e}, '
    f'{b["induced_at_th"]["m6_sq"]:+.6e}); term on D5 at rho* {mm_th[0]*rho**2:+.4e}, /|V*| {mm_th[0]*rho**2/abs(ref["V"]):+.4f}')


# 4/5. D5 points with every induced mass on
def d5(mp, hess=True):
    p = own_pot(M2_of(mp*u))
    r_ = RS.radial(p, ND5, mu)
    x = r_['s']*ND5
    out = dict(mphi2=mp, rho=r_['s']/np.sqrt(2), V=r_['V'], depth=r_['V'] - p.V0, interior=r_['interior'], d2=r_['d2'],
               x=x, pot=p)
    if hess:
        ep = np.linalg.eigvalsh(p.hess_block(x, PHI))
        eh = np.linalg.eigvalsh(p.hess_block(x, HI))
        tolh = 1e-8*np.max(np.abs(eh))
        out.update(phi_min=float(ep[0]), phi_eig=ep.tolist(), H_min=float(eh[0]), H_neg=int(np.sum(eh < -tolh)),
                   H_low=eh[:12].tolist())
    return out


def phi_at_d5(mp):
    p = own_pot(M2_of(mp*u))
    r_ = RS.radial(p, ND5, mu)
    return float(np.linalg.eigvalsh(p.hess_block(r_['s']*ND5, PHI))[0])


m_sc = brentq(phi_at_d5, m_th, 3*m_th, xtol=1e-9*m_th, rtol=1e-12)
log(f'4. m_sc (own) {m_sc:.8e} = {m_sc/m_th:.4f} m_th (stored {b["m_sc"]:.8e}, {b["m_sc"]/b["m_th"]:.4f})')
OUT['m_sc'] = m_sc
pts = [('m_th', m_th)] + [(f'{c}m_sc', c*m_sc) for c in (1.05, 2.0, 4.0)]
for nm, mp in pts:
    p = d5(mp)
    log(f'5. D5 at {nm} (mphi2 {mp:.5e}): rho {p["rho"]:.8f} depth {p["depth"]:+.6e} interior {p["interior"]} '
        f'd2 {p["d2"]:+.2e}; phi min {p["phi_min"]:+.4e}; H min {p["H_min"]:+.3e}, H_neg {p["H_neg"]} (low H '
        f'{np.round(p["H_low"][:3], 12).tolist()}); induced term/depth {mp*u[0]*p["rho"]**2/p["depth"]:.3f}')
    OUT[f'd5_{nm}'] = {k_: v_ for k_, v_ in p.items() if k_ not in ('x', 'pot')}


# 6. GLOBAL
def mass_of(tok):
    return float(tok[:-1]) if tok.endswith('a') else float(tok)*m_sc


rng = np.random.default_rng(int(KAP*1e6) % 2**31 + 7)
types = list(RS.NAMED_H)
x_vac = np.array(st['a']['x_vac']) if st['a'].get('x_vac') else None
for tok in MASSES:
    mp = mass_of(tok)
    p = d5(mp, hess=True)
    s_d5 = float(np.linalg.norm(p['x']))
    pot = p['pot']
    starts = []
    for i in range(NG):
        r = s_d5*float(np.exp(rng.uniform(np.log(0.3), np.log(RMAX))))
        kind = i % 6
        if kind == 0:
            z = rng.normal(size=80)
            u_ = z/np.linalg.norm(z)
            nm = 'gauss'
        elif kind in (1, 2, 3):
            nm = types[rng.integers(len(types))] if kind != 1 else ('D5' if rng.uniform() < 0.5 else 'C4')
            u_ = RS.mixed(nm, rng.uniform(0.05, 0.9), rng, heavy=(kind == 3 and rng.uniform() < 0.5))
            nm += '+phi'
        elif kind == 4:
            nm = types[rng.integers(len(types))]
            u_ = RS.rotate(np.concatenate([RS.q_named(nm), np.zeros(8)]), rng)
            u_ = u_ + 0.05*rng.normal(size=80)/np.sqrt(80)
            u_ /= np.linalg.norm(u_)
        else:
            if x_vac is not None:
                u_ = RS.rotate(x_vac/np.linalg.norm(x_vac), rng) + 0.2*rng.normal(size=80)/np.sqrt(80)
                nm = 'xvac-dir'
            else:
                u_ = RS.mixed('D5', rng.uniform(0.05, 0.6), rng)
                nm = 'D5+phi(b)'
            u_ /= np.linalg.norm(u_)
        starts.append((nm, r*u_))
    rows = []
    sc = abs(p['depth'])
    n_fail = 0
    for i, (nm, x0) in enumerate(starts):
        try:
            V_, x_, nit_, gm_ = RS.polish(pot, x0, sc, pot.V0)
        except (np.linalg.LinAlgError, FloatingPointError, ValueError):
            n_fail += 1                      # a line search ran off to a non-finite point (far beyond the wall)
            continue
        c_ = RO.classify(x_)
        on = bool(RO.h_type(c_) == 'D5orb' and c_['phi_share'] < 1e-6)
        rows.append(dict(start=nm, r0=float(np.linalg.norm(x0)/mu), V=float(V_), dV_rel=float((V_ - p['V'])/sc), on=on,
                         phi_share=c_['phi_share'], norm_mu=c_['norm']/mu, type=RO.h_type(c_) +
                         ('' if c_['phi_share'] < 1e-6 else '+phi'), wall=bool(c_['fermion_max_Y0']**2 > 0.98),
                         gmax=gm_))
    bad = [r_ for r_ in rows if r_['V'] < p['V'] - 1e-9*sc and ((not r_['on']) or r_['wall'])]
    worst = min(bad, key=lambda z: z['V']) if bad else None
    off = sorted([r_ for r_ in rows if not r_['on']], key=lambda z: z['V'])
    types_end = {}
    for r_ in rows:
        types_end[(r_['type'], r_['on'])] = types_end.get((r_['type'], r_['on']), 0) + 1
    log(f'6. GLOBAL at mphi2 {mp:.5e} ({mp/m_sc:.3f} m_sc): D5 rho {p["rho"]:.6f} depth {p["depth"]:+.4e}, phi min '
        f'{p["phi_min"]:+.2e}, H_neg {p["H_neg"]}; {len(rows)} starts ({n_fail} failed) (|x| 0.3-{RMAX:g} x D5 radius); on D5 '
        f'{sum(r_["on"] for r_ in rows)}; bad {len(bad)}; deepest off-D5: '
        + (f"{off[0]['type']} dV/|depth| {off[0]['dV_rel']:+.4e} at |x|/mu* {off[0]['norm_mu']:.2f}, phi share "
           f"{off[0]['phi_share']:.4f}, wall {off[0]['wall']}" if off else 'none'))
    log(f'   endpoint types: {types_end}')
    OUT[f'global_{mp:.6e}'] = dict(mphi2=mp, over_m_sc=mp/m_sc, D5={k_: v_ for k_, v_ in p.items() if k_ not in ('x', 'pot')},
                                   n=len(rows), n_bad=len(bad), worst_bad=worst, best_off=(off[0] if off else None),
                                   types={f'{k_[0]}|{k_[1]}': v for k_, v in types_end.items()})
    (HERE/f'r5_case_b_{KAP}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')

# 7. H-stability of the D5 point across the window
if HSCAN:
    top = b['window'][1]
    mp = m_sc
    first_bad = None
    while mp <= top*(1 + 1e-12):
        p = d5(mp)
        log(f'7. H scan mphi2 {mp:.4e} ({mp/m_sc:.1f} m_sc): rho {p["rho"]:.5e} interior {p["interior"]} phi min '
            f'{p["phi_min"]:+.2e} H_neg {p["H_neg"]} H min {p["H_min"]:+.3e}; term/depth {mp*u[0]*p["rho"]**2/p["depth"]:.2f}')
        if p['H_neg'] > 0 and first_bad is None:
            first_bad = mp
        mp *= 2
    OUT['H_scan_first_unstable'] = first_bad
(HERE/f'r5_case_b_{KAP}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
