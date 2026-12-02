"""Tree-level vacuum check (TV_FROZEN.txt): does a tuned-light top doublet have a deeper vacuum than D5?

Usage: python tv_check.py <part> [<model> <kappa>]      (stdout is captured by the caller)
  K  the checks KT2 and KT4;
  A  the (D5, up-type doublet) plane at mu0 with a tree H mass, both models, the kappa grid KA (TV A1-A5);
  B  the 80-field tree multi-start with the tuned masses at mu0, both models, kappa in KB (TV B1-B3);
  C  the GW case for one (model, kappa): the T2 flow to D5's crossing, D5's GW depth there, the doublet-only vacuum at
     its own scale, and for kappa in KC_MS the one-scale 80-field multi-start at mu* (TV C1-C7).
Results: tv_<part>[_<model>_<kappa>]_run<k>.json (k from TV_RUN, default 1).
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fd23_common as F23  # noqa: E402  (frozen S23 code, unchanged; it verifies the S23, S1, BD and GW prefixes)
import numpy as np  # noqa: E402
FD, BC, GC, EC = F23.FD, F23.BC, F23.GC, F23.EC

TV_PROTOCOL = HERE/'TV_FROZEN.txt'
TV_SHA = 'efe0d3a2da9e70b14c4e30f054d941da65d781c74f5fbee41ab38c64922c03a1'
TV_FROZEN = TV_SHA != 'PLACEHOLDER'
TV_SHA_NOW = FD.prefix_sha(TV_PROTOCOL) if TV_PROTOCOL.exists() else None
if TV_FROZEN and TV_SHA_NOW != TV_SHA:
    raise RuntimeError(f'TV_FROZEN.txt frozen prefix sha256 {TV_SHA_NOW} != pinned {TV_SHA}')

RUN = os.environ.get('TV_RUN', '1')
KA = [1.00, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.08, 1.09, 1.10, 1.11, 1.12, 1.13, 1.14, 1.1425]
KB = [1.00, 1.07, 1.10]
KC = [1.00, 1.07, 1.10]
KC_MS = [1.07, 1.10]
MODELS = {'Honly': 'record', 'FD': 'FD'}
RHO_TREE = float(EC.cfg_params('R')['r_w'])          # e2e's reference Takagi value of the D5 vacuum, w sqrt(b)
SCR = F23.SCR
XD5 = BC.XD5
E_U = np.zeros(80)
E_U[F23.PHI_U[0]] = 1.0                                 # a unit up-type coordinate
_e7 = np.zeros(8, complex)
_e7[7] = 1.0                                            # (lepton, R down)
QD5R = EC.q_of_H(np.outer(_e7, _e7))                    # D5 rotated by SU(2)_R (unit T)
XD5R = np.concatenate([QD5R, np.zeros(8)])
PH = np.array(EC.MODEL.PH, float)                      # the projector on the 72 H coordinates
T0 = time.time()


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def dump(name, obj):
    (HERE/f'tv_{name}_run{RUN}.json').write_text(json.dumps(GC.jsonable(obj), indent=1), encoding='utf-8')


# ---------------------------------------------------------------- the plane quantities (TV D2)
def scalars(L):
    """Q = V_4(XD5) (unit T), the portals k_u, k_d at QD5 (unit T), d_u = V_4 along a unit up-type coordinate, and the
    same portals and Q at the SU(2)_R-rotated D5 (H = e e^T with e = (lepton, R down))."""
    pa = F23.portal_at(L)
    Kr = (L @ np.kron(XD5R, XD5R)).reshape(80, 80)[72:, 72:]/2
    return dict(Q=4*BC.R80(XD5, L), k_u=pa['k_u'], k_d=pa['k_d'], mix=pa['mix'], d_u=BC.R80(E_U, L),
                Q_rot=4*BC.R80(XD5R, L), k_u_rot=float(np.mean(np.linalg.eigvalsh(Kr[np.ix_(F23.IU, F23.IU)]))),
                k_d_rot=float(np.mean(np.linalg.eigvalsh(Kr[np.ix_(F23.ID, F23.ID)]))))


def plane(Q, k, d, mH2, mu2):
    """Stationary points of V(R, P) = mH2 R + (mu2/2) P + Q R^2 + (k/2) R P + d P^2 on R, P >= 0 (R = rho^2, P = phi^2;
    V(rho, phi) = mH2 rho^2 + (mu2/2) phi^2 + Q rho^4 + (k/2) rho^2 phi^2 + d phi^4, Pot80's normalisation)."""
    def V(R, P):
        return mH2*R + 0.5*mu2*P + Q*R*R + 0.5*k*R*P + d*P*P
    pts = dict(origin=dict(R=0.0, P=0.0, V=0.0))
    if mH2 < 0 and Q > 0:
        R = -mH2/(2*Q)
        pts['D5'] = dict(R=R, P=0.0, V=V(R, 0.0), dVdP=0.5*mu2 + 0.5*k*R)
    if mu2 < 0 and d > 0:
        P = -mu2/(4*d)
        pts['doublet'] = dict(R=0.0, P=P, V=V(0.0, P), dVdR=mH2 + 0.5*k*P)
    det = 4*Q*d - k*k/4                                 # det [[2Q, k/2], [k/2, 2d]]
    if abs(det) > 1e-300:
        R = (-mH2*2*d + 0.5*mu2*0.5*k)/det
        P = (-0.5*mu2*2*Q + mH2*0.5*k)/det
        if R > 0 and P > 0:
            pts['mixed'] = dict(R=R, P=P, V=V(R, P), nature=('minimum' if det > 0 else 'saddle'))
    mins = {n: p_ for n, p_ in pts.items() if n != 'origin' and not (n == 'mixed' and p_['nature'] == 'saddle')}
    # boundary points are minima of the quadrant only if the outward derivative is >= 0
    if 'D5' in mins and mins['D5']['dVdP'] < -1e-15*abs(mins['D5']['V']):
        mins.pop('D5')
    if 'doublet' in mins and mins['doublet']['dVdR'] < -1e-15*abs(mins['doublet']['V']):
        mins.pop('doublet')
    if k < 0 and det <= 0:
        return dict(points=pts, global_name='UNBOUNDED', global_V=float('-inf'), det=det,
                    d_eff=(d - k*k/(16*Q) if Q > 0 else None))
    glob = min(mins.items(), key=lambda kv: kv[1]['V']) if mins else ('origin', pts['origin'])
    return dict(points=pts, global_name=glob[0], global_V=glob[1]['V'], det=det,
                d_eff=(d - k*k/(16*Q) if Q > 0 else None))


def plane_range(pl):
    """3 times the largest R or P of the plane's stationary points (KT3's grid range)."""
    return 3*max([1e-300] + [p_[c] for p_ in pl['points'].values() for c in ('R', 'P')])


def plane_brute(Q, k, d, mH2, mu2, R_max, P_max, n=2001):
    """KT3: the plane's minimum on a grid of [0, R_max] x [0, P_max], refined twice around the best cell."""
    best = None
    r0, r1, p0, p1 = 0.0, R_max, 0.0, P_max
    for _ in range(3):
        R = np.linspace(r0, r1, n)[:, None]
        P = np.linspace(p0, p1, n)[None, :]
        Vg = mH2*R + 0.5*mu2*P + Q*R*R + 0.5*k*R*P + d*P*P
        i, j = np.unravel_index(int(np.argmin(Vg)), Vg.shape)
        best = (float(Vg[i, j]), float(R[i, 0]), float(P[0, j]))
        dr, dp = (r1 - r0)/(n - 1), (p1 - p0)/(n - 1)
        r0, r1 = max(0.0, best[1] - 3*dr), best[1] + 3*dr
        p0, p1 = max(0.0, best[2] - 3*dp), best[2] + 3*dp
    return best


def tuned_case(s, rho):
    """TV A2-A4 for one (model, kappa): the tree H mass that puts D5's vev at rho, the up-type mass tuned massless there,
    the D5 plane and the rotated plane."""
    Q, ku, du = s['Q'], s['k_u'], s['d_u']
    mH2 = -2*Q*rho*rho
    mu2 = -ku*rho*rho
    pl = plane(Q, ku, du, mH2, mu2)
    plr = plane(s['Q_rot'], s['k_u_rot'], du, mH2, mu2)
    ratio = ku*ku/(16*Q*du)
    return dict(rho=rho, mH2=mH2, mu2=mu2, ratio=ratio, label=('DOUBLET-DEEPER' if ratio > 1 else 'D5-DEEPER'),
                D5_saddle=bool(pl['d_eff'] is not None and pl['d_eff'] < 0), plane=pl, plane_rot=plr,
                tree_global=min((('D5 plane', pl['global_name'], pl['global_V']),
                                 ('rotated plane', plr['global_name'], plr['global_V'])), key=lambda z: z[2]))


def build_lams():
    E = BC.setup()
    lXF = F23.exchange_tensor(E['Y0'])
    return E, lXF


# ---------------------------------------------------------------- part K (KT2, KT4)
def part_K():
    E, lXF = build_lams()
    s1 = json.loads((HERE/'fd_step1_run1.json').read_text(encoding='utf-8'))
    out = dict(checks={})
    worst = 0.0
    for r in s1['F10']:
        s = scalars(BC.Lsparse(E['lam_spec'] + r['kappa']*lXF))
        pl = r['plane']
        worst = max(worst, abs(s['Q'] - pl['Q'])/abs(pl['Q']), abs(s['k_d'] - pl['k'])/abs(pl['k']),
                    abs(s['d_u'] - pl['d'])/abs(pl['d']))
    for r in s1['grid']:
        s = scalars(BC.Lsparse(E['lam_spec'] + r['kappa']*lXF))
        worst = max(worst, abs(s['k_u'] - r['k_u'])/abs(r['k_u']))
    s0 = scalars(BC.Lsparse(E['lam_spec'] + 1.07*E['lam_X']))
    hb = max(abs(s0['k_u'] - 1/(2*FD.B))*2*FD.B, abs(s0['k_d'])*2*FD.B, abs(s0['d_u'] - EC.GSQ/4)/(EC.GSQ/4))
    out['checks']['KT2'] = dict(fd_vs_step1=worst, honly_vs_record=hb, ok=bool(worst <= 1e-12 and hb <= 1e-12))
    log(f"KT2: FD scalars vs step 1 {worst:.2e}; H-only k_u = 1/(2b), k_d = 0, d_u = g^2/4 to {hb:.2e}: "
        f"{'PASS' if out['checks']['KT2']['ok'] else 'FAIL'}")
    # KT4: the batched tree potential with masses equals Pot80's tree part
    lam = E['lam_spec'] + 1.07*lXF
    L = BC.Lsparse(lam)
    rng = np.random.default_rng(41)
    M2 = np.diag(rng.normal(size=80))
    pot = BC.Pot80(L, E['Y0'], E['g0'], 0.0, E['Y0'], M2=M2)
    X = rng.normal(size=(80, 5))*0.3
    Vb, Gb = tree_batch(L, M2, X)
    k4 = 0.0
    for i in range(5):
        tr = [p_ for p_ in pot.parts(X[:, i]) if p_[0] == 'tree'][0]
        k4 = max(k4, abs(Vb[i] - tr[1])/abs(tr[1]), float(np.max(np.abs(Gb[:, i] - tr[2]))/np.max(np.abs(tr[2]))))
    out['checks']['KT4'] = dict(rel=k4, ok=bool(k4 <= 1e-12))
    log(f"KT4: tree batch vs Pot80 tree part {k4:.2e}: {'PASS' if k4 <= 1e-12 else 'FAIL'}")
    dump('K', out)


# ---------------------------------------------------------------- part A (TV A1-A5)
def part_A(kas=None, name='A'):
    E, lXF = build_lams()
    rows = []
    kt3 = 0.0
    for model in MODELS:
        for kap in (KA if kas is None else kas):
            lam = E['lam_spec'] + kap*(E['lam_X'] if model == 'Honly' else lXF)
            s = scalars(BC.Lsparse(lam))
            del lam
            tc = tuned_case(s, RHO_TREE)
            pl = tc['plane']
            for p_ in (pl, tc['plane_rot']):
                rg = plane_range(p_)
                bb = plane_brute(s['Q'] if p_ is pl else s['Q_rot'], s['k_u'] if p_ is pl else s['k_u_rot'], s['d_u'],
                                 tc['mH2'], tc['mu2'], rg, rg)
                kt3 = max(kt3, abs(bb[0] - p_['global_V'])/abs(p_['global_V']))
            rows.append(dict(model=model, kappa=kap, scalars=s, tuned=tc))
            log(f"A {model} kappa {kap:.4f}: Q {s['Q']:.6e} k_u {s['k_u']:.6e} d_u {s['d_u']:.6e} -> k_u^2/16Qd "
                f"{tc['ratio']:.4f} ({tc['label']}; D5 saddle {tc['D5_saddle']}); D5 plane global {pl['global_name']} "
                f"{pl['global_V']:.4e}; rotated (k_u_rot {s['k_u_rot']:.4e}) global {tc['plane_rot']['global_name']} "
                f"{tc['plane_rot']['global_V']:.4e}")
    out = dict(rho_tree=RHO_TREE, rows=rows, KT3=dict(rel=kt3, ok=bool(kt3 <= 1e-6)))
    log(f"KT3: analytic plane minima vs grid {kt3:.2e}: {'PASS' if kt3 <= 1e-6 else 'FAIL'}")
    dump(name, out)


# ---------------------------------------------------------------- part B (TV B1-B3)
def tree_batch(L, M2, X):
    V4, G4 = BC.quartic_batch(L, X)
    MX = M2 @ X
    return V4 + 0.5*np.sum(X*MX, axis=0), G4 + MX


def tree_polish(L, M2, x0, scale):
    from scipy.optimize import minimize

    def fun(x):
        V, G = tree_batch(L, M2, x[:, None])
        return float(V[0])/scale, G[:, 0]/scale
    r = minimize(fun, x0, jac=True, method='L-BFGS-B', options=BC.OPT)
    return float(r.fun*scale), r.x, int(r.nit)


def part_B(kas=None, name='B'):
    E, lXF = build_lams()
    Y0, ker = E['Y0'], E['ker']
    rows = []
    for model in MODELS:
        for kap in (KB if kas is None else kas):
            lam = E['lam_spec'] + kap*(E['lam_X'] if model == 'Honly' else lXF)
            L = BC.Lsparse(lam)
            del lam
            s = scalars(L)
            tc = tuned_case(s, RHO_TREE)
            M2 = tc['mH2']*PH + tc['mu2']*F23.PU
            pl, plr = tc['plane'], tc['plane_rot']
            x_d5 = RHO_TREE*XD5
            starts = list(F23.arena_starts_fd(x_d5, ker, RHO_TREE))
            if 'doublet' in pl['points']:
                starts.append(('doublet_point', np.sqrt(pl['points']['doublet']['P'])*E_U))
            if 'mixed' in plr['points']:
                mp = plr['points']['mixed']
                starts.append(('rotated_mixed', np.sqrt(mp['R'])*XD5R + np.sqrt(mp['P'])*E_U))
            starts.append(('D5_point', x_d5.copy()))
            names = [s_[0] for s_ in starts]
            X0 = np.array([s_[1] for s_ in starts], float).T
            ref = min(p_['V'] for n_, p_ in pl['points'].items() if n_ != 'origin')
            scale = abs(ref)

            def fg(X):
                V, G = tree_batch(L, M2, X)
                return V/scale, G/scale
            Xb, Fb, Gb, info = BC.lbfgs_batch(fg, X0, iters=600, step0=1e-2*RHO_TREE)
            Vb = Fb*scale
            order = np.argsort(Vb)
            pol = []
            for i in order[:12]:
                V, x, nit = tree_polish(L, M2, Xb[:, i], scale)
                pol.append(dict(start=names[i], V=V, x=x, nit=nit))
            pol.sort(key=lambda z: z['V'])
            best = pol[0]
            cls = BC.classify80(best['x'], Y0)
            plane_min = min(pl['global_V'], plr['global_V'])
            lab = 'DEEPER-THAN-PLANES' if best['V'] < plane_min - 1e-9*scale else 'PLANES-GLOBAL'
            rows.append(dict(model=model, kappa=kap, n_starts=len(names), best_V=best['V'], best_start=best['start'],
                             best_cls=cls, plane_min=plane_min, D5_V=pl['points'].get('D5', {}).get('V'),
                             doublet_V=pl['points'].get('doublet', {}).get('V'),
                             rotated_global=(plr['global_name'], plr['global_V']), label=lab,
                             polished=[dict(start=p_['start'], V=p_['V'], phi_share=BC.classify80(p_['x'], Y0)['phi_share'])
                                       for p_ in pol],
                             batch=dict(iterations=info['iterations'], n_converged=int(info['converged'].sum()))))
            log(f"B {model} kappa {kap:.4f}: best V {best['V']:.6e} (start {best['start']}; phi share {cls['phi_share']:.4f}; "
                f"H sigma ratios {(cls['H'] or {}).get('sigma_ratios')}; weak marg {(cls['H'] or {}).get('weak_marg')}); "
                f"D5 {rows[-1]['D5_V']:.4e} doublet {rows[-1]['doublet_V']:.4e} rotated {plr['global_name']} "
                f"{plr['global_V']:.4e}: {lab}")
            del L
    dump(name, dict(rho_tree=RHO_TREE, rows=rows))


# ---------------------------------------------------------------- part C (TV C1-C7)
def state_at(eng, nodes, t):
    """(lam, Y, g, M) at t from the saved node just above t (t_node >= t) by one partial RK4 step (the flow's scheme)."""
    above = [n_ for n_ in nodes if n_['t'] >= t - 1e-15]
    nd = min(above, key=lambda n_: n_['t'])
    d = np.load(nd['file'])
    lam, Y, g, M = d['lam'], d['Y'], d['g'], d['M']
    h = t - nd['t']
    if abs(h) < 1e-15:
        return lam, Y, g, M
    return F23.rk4M_step(eng, lam, Y, g, M, h)


def doublet_at(eng, nodes, t, m0, Y0, loop=False):
    lam, Y, g, M = state_at(eng, nodes, t)
    L = BC.Lsparse(lam)
    del lam
    du = BC.R80(E_U, L)
    M2 = m0*M
    mu2 = float(np.mean(np.diag(M2)[F23.PHI_U]))
    out = dict(t=t, d_u=du, m_u2=mu2)
    if mu2 < 0 and du > 0:
        P = -mu2/(4*du)
        out.update(phi=float(np.sqrt(P)), depth_tree=float(-mu2*mu2/(16*du)))
    if loop:
        pot = BC.Pot80(L, Y, g, t, Y0, M2=M2)
        r = BC.radial80(pot, E_U, float(np.exp(t)))
        out['one_loop'] = dict(radial=r, depth=(r['V'] - pot.V0) if 'V' in r else None)
    return out


def part_C(model, kap):
    S = F23.setup_fd(kap, model=MODELS[model])
    eng, Y0, ker = S['eng'], S['Y0'], S['ker']
    fl = F23.FlowFD(S, M0=F23.PU)
    del S
    ndir = SCR/'tv_nodes'/f'{model}_{kap:.6f}'
    ndir.mkdir(parents=True, exist_ok=True)
    nodes = []
    prev = None
    st = None
    while True:
        Rd = BC.R80(XD5, BC.Lmat(fl.lam))
        f = ndir/f'node_{len(nodes):02d}.npz'
        np.savez_compressed(f, lam=fl.lam, Y=fl.Y, g=fl.g, M=fl.M, t=np.array(fl.t))
        nodes.append(dict(t=fl.t, R_D5=Rd, file=str(f)))
        log(f'C {model} {kap}: node t={fl.t:+.2f} R_D5={Rd:+.6e}')
        if prev is not None and Rd <= 0:
            st = F23.crossing_D5_fd(eng, prev, fl.t - prev[4], Rd)
            break
        if fl.t < F23.T_FLOOR:
            break
        prev = (fl.lam, fl.Y, fl.g, fl.M, fl.t, None, None, Rd)
        fl.step(F23.H_STEP)
    del fl, prev
    if st is None:
        out = dict(model=model, kappa=kap, nodes=[{k: v for k, v in n_.items() if k != 'file'} for n_ in nodes],
                   label='NOCROSS')
        dump(f'C_{model}_{kap:.4f}', out)
        return
    np.savez_compressed(ndir/'tstar.npz', lam=st[0], Y=st[1], g=st[2], M=st[3], t=np.array(st[4]))
    nodes.append(dict(t=st[4], R_D5=st[5], file=str(ndir/'tstar.npz')))
    out = analyse_C(model, kap, eng, Y0, ker, nodes, st)
    dump(f'C_{model}_{kap:.4f}', out)


def analyse_C(model, kap, eng, Y0, ker, nodes, st, ms=None):
    """TV C1-C7 at D5's crossing st = (lam, Y, g, U, t, R, iterations); nodes = the saved flow states (with t*'s)."""
    out = dict(model=model, kappa=kap, nodes=[{k: v for k, v in n_.items() if k != 'file'} for n_ in nodes])
    lam_s, Y_s, g_s, U_s, t_s = st[0], st[1], st[2], st[3], st[4]
    mu_s = float(np.exp(t_s))
    L_s = BC.Lsparse(lam_s)
    del lam_s
    sc = scalars(L_s)
    out.update(t_star=t_s, mu_star=mu_s, scalars_tstar=sc, U=F23.M_summary(U_s))
    # C1: D5's GW point at mu* without masses
    p, _, _ = F23.d5_point_fd(L_s, Y_s, g_s, t_s, Y0, hessians=False)
    out['D5'] = p
    if model == 'Honly' and abs(kap - 1.07) < 1e-12:
        ref = json.loads((BC.HERE/'bd_run1.json').read_text(encoding='utf-8'))['T2']['1.070000']['b']
        out['KT1'] = dict(dt=abs(t_s - ref['t_D5']), drho=abs(p['radial'].get('rho_eq', 0) - ref['ref']['rho_eq'])
                          / ref['ref']['rho_eq'], dV=abs(p['radial'].get('V', 0) - ref['ref']['V'])/abs(ref['ref']['V']))
        out['KT1']['ok'] = bool(out['KT1']['dt'] <= 1e-12 and out['KT1']['drho'] <= 1e-10 and out['KT1']['dV'] <= 1e-10)
        log(f"KT1 (record model, kappa_ref) t* {t_s!r} vs {ref['t_D5']!r}; rho rel {out['KT1']['drho']:.1e}, V rel "
            f"{out['KT1']['dV']:.1e}: {'PASS' if out['KT1']['ok'] else 'FAIL'}")
    if not p['radial']['GW']:
        out['label'] = 'NO-REF'
        return out
    rho = p['radial']['rho_eq']
    V_D5 = p['radial']['V']
    Uuu = out['U']['uu']
    m0 = -sc['k_u']*rho*rho/Uuu                          # C2: the up-type mass at mu0 tuned massless at D5 (tree, mu*)
    out['m_u2_mu0'] = m0
    out['m_u2_mustar'] = m0*Uuu
    xn = float(np.sqrt(2)*rho)
    # C3: the dilaton-induced shift of the tuned doublet's quartic at mu*
    out['d_eff_tstar'] = sc['d_u'] - (sc['k_u']*rho)**2/(2*p['radial']['d2_rho'])
    # C4: the doublet-only vacuum, one scale (mu*) and at its own scale (secant on g(t) = t - t* - ln(phi*(t)/|x_D5|))
    one = doublet_at(eng, nodes, t_s, m0, Y0, loop=True)
    out['doublet_one_scale'] = one

    def gfun(t):
        r = doublet_at(eng, nodes, t, m0, Y0)
        return (None if 'phi' not in r else t - t_s - np.log(r['phi']/xn)), r
    # the bracket: g at every saved node from mu0 down to t* (no RK4: the states are saved); g -> -inf where d_u -> 0+
    hist = []
    gn = []
    for n_ in sorted([n_ for n_ in nodes if n_['t'] >= t_s - 1e-15], key=lambda z: -z['t']):
        gv, rv = gfun(n_['t'])
        hist.append(rv)
        gn.append((n_['t'], gv))
    own = None
    g_top = gn[0][1]
    if g_top is None:
        out['own_scale'] = dict(label='NO-DOUBLET-VACUUM', history=hist)
    elif g_top < 0:
        own = dict(t=0.0)
        out['own_scale'] = dict(label='OWN-SCALE-ABOVE-MU0', t=0.0, history=hist)
    else:
        pair = next(((gn[i], gn[i + 1]) for i in range(len(gn) - 1)
                     if gn[i][1] is not None and gn[i][1] > 0 and (gn[i + 1][1] is None or gn[i + 1][1] < 0)), None)
        if pair is None:
            own = dict(t=t_s)
            out['own_scale'] = dict(label='OWN-SCALE-AT-OR-BELOW-MUSTAR', t=t_s, history=hist)
        else:
            (tb, fb), (ta, fa) = pair
            nb = 0
            while fa is None and nb < 40:           # g undefined at the lower end: bisect to a point with g < 0
                tm = 0.5*(ta + tb)
                fm, rm = gfun(tm)
                hist.append(rm)
                nb += 1
                if fm is None:
                    ta = tm
                elif fm < 0:
                    ta, fa = tm, fm
                else:
                    tb, fb = tm, fm
            if fa is not None:
                for _ in range(30):
                    tc = tb - fb*(tb - ta)/(fb - fa)
                    fc, rc = gfun(tc)
                    hist.append(rc)
                    if fc is None:
                        ta = tc
                        continue
                    if abs(fc) < 1e-3:
                        own = rc
                        break
                    if fc*fb < 0:
                        ta, fa = tb, fb
                    else:
                        fa = fa/2
                    tb, fb = tc, fc
            out['own_scale'] = dict(label=('CONVERGED' if own is not None else 'UNCONVERGED'), history=hist,
                                    t=(own or {}).get('t'), node_scan=gn, bisections=nb)
    if own is not None:
        own = doublet_at(eng, nodes, own['t'], m0, Y0, loop=True)
        out['own_scale']['point'] = own
    # C5: the comparison and the label
    dt_ = (own or {}).get('depth_tree')
    out['ratio_tree_own'] = (abs(dt_)/abs(V_D5) if dt_ is not None else None)
    out['ratio_tree_one_scale'] = (abs(one['depth_tree'])/abs(V_D5) if 'depth_tree' in one else None)
    out['ratio_loop_own'] = (abs(own['one_loop']['depth'])/abs(V_D5)
                             if own and own.get('one_loop', {}).get('depth') is not None else None)
    out['label'] = ('NO-DOUBLET-VACUUM' if dt_ is None else 'DOUBLET-DEEPER' if abs(dt_) > abs(V_D5) else 'D5-DEEPER')
    # C6 (reported): D5 at mu* with the tuned masses (the induced H mass on), as in step 3's B2
    M2s = m0*U_s
    pm, _, _ = F23.d5_point_fd(L_s, Y_s, g_s, t_s, Y0, M2=M2s, hessians=False)
    out['D5_with_tuned_masses'] = dict(GW=pm['radial']['GW'], rho=pm['radial'].get('rho_eq'), depth=pm.get('depth'),
                                       induced_m_D5=float(F23.ND5 @ M2s @ F23.ND5))
    log(f"C {model} {kap}: t* {t_s:+.6f} rho* {rho:.6e} V_D5 {V_D5:+.5e}; k_u {sc['k_u']:+.5f} d_u {sc['d_u']:.5e}; "
        f"m_u2(mu0) {m0:+.4e}; doublet one-scale depth {one.get('depth_tree')}, own scale "
        f"{out['own_scale']['label']} t {out['own_scale'].get('t')} depth {dt_}; ratio {out['ratio_tree_own']}; "
        f"{out['label']}; d_eff(t*) {out['d_eff_tstar']:+.4e}")
    # C7: the one-scale 80-field multi-start at mu* (kappa in KC_MS)
    if (kap in KC_MS) if ms is None else ms:
        pot = BC.Pot80(L_s, Y_s, g_s, t_s, Y0, M2=M2s)
        rd = BC.radial80(pot, E_U, mu_s)
        x_dbl = rd['s']*E_U
        V_ref = rd['V']
        starts = list(F23.arena_starts_fd(rho*np.sqrt(2)*F23.ND5, ker, mu_s))
        starts += [('doublet_point', x_dbl.copy()), ('D5_point', rho*np.sqrt(2)*F23.ND5)]
        ar = BC.arena80(pot, starts, V_ref, lambda x_, c_: BC.same_orbit80(x_, x_dbl), abs(V_ref - pot.V0), Y0)
        out['multistart_mustar'] = dict(doublet_radial=rd, arena=BC.strip(ar),
                                        competitor=(None if ar['_worst_bad_x'] is None else
                                                    dict(cls=ar['worst_bad']['cls'], dV_rel=ar['worst_bad']['dV_rel'],
                                                         norm_over_mu=float(np.linalg.norm(ar['_worst_bad_x'])/mu_s))))
        log(f"C7 {model} {kap}: doublet at mu* V {V_ref:+.5e}; 80-field multi-start: {ar['n_orbit']}/{ar['n']} on the "
            f"doublet orbit, bad {ar['n_bad']} (deepest dV_rel "
            f"{(ar['worst_bad'] or {}).get('dV_rel')})")
    return out


if __name__ == '__main__':
    if not TV_FROZEN:
        raise SystemExit('TV_FROZEN.txt is not pinned: refusing to run')
    part = sys.argv[1]
    log(f'tv_check part {part} {sys.argv[2:]} (TV sha256 {TV_SHA})')
    if part == 'K':
        part_K()
    elif part == 'A':
        part_A()
    elif part == 'B':
        part_B()
    elif part == 'C':
        part_C(sys.argv[2], float(sys.argv[3]))
    log('done')
