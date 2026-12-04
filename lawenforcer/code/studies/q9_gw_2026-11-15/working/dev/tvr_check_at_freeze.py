"""Test Q9-GW, Part C (TVR_FROZEN.txt): a tuned light doublet at the su(16) race's D5 vacua.

Usage: python tvr_check.py K                      the checks KTR4, KTR6, KTR7 (once per run)
       python tvr_check.py C <kappa> <mode>        one kappa; mode 'frame' (C1-C2 only) or 'full' (C1-C6)
Results: tvr_<part>[_<kappa>]_run<k>.json in this folder (k from TVR_RUN, default 1); stdout is captured by the caller
to tvr_<part>[_<kappa>]_run<k>_output.txt. Node states go to GW_SCRATCH/tvr_nodes/ (compressed).

The model is the race's (race_common, unchanged): tree quartic lam_spec + kappa lam_X16 at mu0 = 1, the record's Y0 and
g0, no tree masses, the T2 flow; plus one PS-invariant common bidoublet mass m_Phi^2(mu0), carried linearly through the
flow as the 80 x 80 matrix M(t) per unit m_Phi^2(mu0) (fd23_common.rk4M_step, M(0) = P_Phi), V containing
(1/2) m0 x.M(t).x. Everything is imported unchanged; nothing in the record is edited.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
os.environ.setdefault('GW_SCRATCH', str(_REPO / "scratch/q9gw_tensors"))
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
RACEW = NOTES / 'vacuum_su16_gw_race_2026-10' / 'working'
if str(RACEW) not in sys.path:
    sys.path.insert(0, str(RACEW))
import race_common as RC  # noqa: E402  (frozen race module, unchanged; it verifies RACE_FROZEN.txt and, below it, the rest)
import numpy as np  # noqa: E402
S16 = RC.S16
TV, F23, FD, BC, GC, EC = S16.TV, S16.F23, S16.FD, S16.BC, S16.GC, S16.EC

TVR_PROTOCOL = HERE / 'TVR_FROZEN.txt'
TVR_SHA = 'c37e2c1ccaa309260a66e467c0e53dcfd76772d56c8bdf06689e806dbb88b093'
TVR_FROZEN = TVR_SHA != 'PLACEHOLDER'
try:
    TVR_SHA_NOW = FD.prefix_sha(TVR_PROTOCOL)
except (FileNotFoundError, ValueError):
    TVR_SHA_NOW = None
if TVR_FROZEN and TVR_SHA_NOW != TVR_SHA:
    raise RuntimeError(f'TVR_FROZEN.txt frozen prefix sha256 {TVR_SHA_NOW} != pinned {TVR_SHA}')

RUN = os.environ.get('TVR_RUN', '1')
SCR = BC.SCR
PPHI = S16.PPHI                      # the projector on the 8 bidoublet coordinates: Tr(Phi^dag Phi) = |x[72:]|^2
IU, ID = F23.IU, F23.ID              # up-type (R up) and down-type (R down) columns of Phi, indices within the 8
E_U, E_D = TV.E_U, S16.E_D
XD5, ND5 = BC.XD5, BC.ND5
R_GEN = S16.R_GEN
M_CAP = F23.M_CAP                    # |m0| above mu0^2 is outside the EFT
DEPTH_TOL = BC.GLOB_TOL              # 1e-9 of D5's depth (the brief's tolerance)
UP_PASS = 0.9                        # (b1)
KTR_EXACT = 1e-12                    # KTR1, KTR2 (the flow is the race's, arithmetic unchanged)
KTR3_TOL = 1e-7                      # D5's GW point at t* (canonical ray) against the race's polished vacuum at t1
KTR5_TOL = 1e-6                      # frame invariance of the phi Hessian's eigenvalues
T0 = time.time()


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def dump(name, obj):
    (HERE/f'tvr_{name}_run{RUN}.json').write_text(json.dumps(GC.jsonable(obj), indent=1), encoding='utf-8')


def rel(a, b):
    return abs(a - b)/max(abs(b), 1e-300)


# ---------------------------------------------------------------- the race's records (read only)
def race_ref(kap):
    """The race's result for kappa: race_run1.json if it has the point, else race_run2.json (run 2 = run 1's file
    resumed; its run-1 entries are unchanged)."""
    for f in ('race_run1.json', 'race_run2.json'):
        p = RACEW/f
        if p.exists():
            r = json.loads(p.read_text(encoding='utf-8'))['T2'].get(RC.key(kap))
            if r is not None:
                return f, r
    return None, None


# ---------------------------------------------------------------- reported quantities
def U_summary(M):
    """M per unit m_Phi^2(mu0): its blocks, the leaks that must stay zero, and the closure residual against
    span{P10, P6, P_Phi} (bd_common's three block masses)."""
    mx = max(float(np.max(np.abs(M))), 1e-300)
    Mp = M[72:, 72:]
    c = {}
    R = M.copy()
    for nm, P in (('m10', BC.P10), ('m6', BC.P6), ('mphi', PPHI)):
        c[nm] = float(np.trace(P @ M)/np.trace(P))
        R = R - c[nm]*P
    return dict(phi=float(np.mean(np.diag(Mp))), uu=float(np.mean(np.diag(Mp)[IU])), dd=float(np.mean(np.diag(Mp)[ID])),
                phi_spread=float(np.ptp(np.linalg.eigvalsh(Mp))), ud_leak=float(np.max(np.abs(Mp[np.ix_(IU, ID)])))/mx,
                Hphi_leak=float(np.max(np.abs(M[:72, 72:])))/mx, asym=float(np.max(np.abs(M - M.T)))/mx,
                D5=float(ND5 @ M @ ND5), blocks=c, closure=float(np.max(np.abs(R)))/mx)


def yD_of(Y, Y0):
    """The Dirac Yukawa, as the record's g times the ratio of the bidoublet blocks' largest entries to Y0's."""
    return float(EC.G_COUP*np.max(np.abs(Y[72:, :8, 8:]))/np.max(np.abs(Y0[72:, :8, 8:])))


def quartic_lmax(L):
    """The largest |eigenvalue| of the quartic as the 6400 x 6400 matrix lam_(ab),(cd) (the code's normalisation,
    V_4 = lam(x,x,x,x)/24 on canonical real fields)."""
    from scipy.sparse.linalg import eigsh
    w = eigsh(L, k=4, which='LM', return_eigenvectors=False, tol=1e-10)
    return float(np.max(np.abs(w)))


def frame_shares(pot, x):
    """The phi Hessian of V_eff at x: eigenvalues, each eigenvector's up share (weight on the R-up column IU), and the
    lighter doublet (the 4 lowest eigenvectors). At the canonical D5 point the R-up column is the up-type doublet."""
    Hp = BC.hess80(pot, x, BC.PHI_IDX)
    w, U = np.linalg.eigh(Hp)
    up = [float(np.sum(U[IU, j]**2)) for j in range(8)]
    eu, ed = np.linalg.eigvalsh(Hp[np.ix_(IU, IU)]), np.linalg.eigvalsh(Hp[np.ix_(ID, ID)])
    mx = max(float(np.max(np.abs(Hp))), 1e-300)
    return dict(eig=w.tolist(), up_share=up, u_light=float(np.mean(up[:4])), u_heavy=float(np.mean(up[4:])),
                light=('up' if np.mean(up[:4]) > 0.5 else 'down'), gap_rel=float((w[4] - w[3])/max(abs(w[-1]), 1e-300)),
                block_min=dict(up=float(eu[0]), down=float(ed[0])), block_mix=float(np.max(np.abs(Hp[np.ix_(IU, ID)])))/mx)


# ---------------------------------------------------------------- C1: the flow with the common mass
def run_flow(kap, ndir, rnodes, note):
    """The race's T2 flow (lam_spec + kappa lam_X16, Y0, g0) with M(0) = P_Phi, nodes every H_STEP to D5's crossing.
    Every node state is saved (compressed). Returns (E-like dict, nodes, st), st = (lam, Y, g, M, t, R, iterations)."""
    E = BC.setup()
    eng, Y0, ker, g0 = E['eng'], E['Y0'], E['ker'], E['g0']
    lX = S16.su16_exchange(Y0)
    lam0 = E['lam_spec'] + kap*lX                       # race_common.Flow16's tensor, the same expression
    del E, lX
    fl = F23.FlowFD(dict(eng=eng, lam0=lam0, Y0=Y0, g0=g0), M0=PPHI)
    del lam0
    nodes = []
    ktr1 = 0.0
    prev = None
    st = None
    rmap = {round(n_['t'], 9): n_ for n_ in (rnodes or [])}
    while True:
        L = BC.Lsparse(fl.lam)
        Rd = BC.R80(XD5, L)                              # race_common.task_race's decision value (sparse)
        Rdn = BC.R80(XD5, BC.Lmat(fl.lam))               # the race node's stored R_D5 (slice_values, dense)
        f = ndir/f'node_{len(nodes):02d}.npz'
        np.savez_compressed(f, lam=fl.lam, Y=fl.Y, g=fl.g, M=fl.M, t=np.array(fl.t))
        ps = RC.portals(fl.lam)
        pl = RC.plane_ext(fl.lam)
        nd = dict(t=fl.t, R_D5=Rdn, R_D5_sparse=Rd, file=str(f), portals=ps, plane=pl, U=U_summary(fl.M),
                  g=fl.g.tolist(), yM=GC.yM_of(fl.Y), yD=yD_of(fl.Y, Y0), quartic_lmax=quartic_lmax(L))
        rn = rmap.get(round(fl.t, 9))
        if rn is not None:
            d_ = max(rel(Rdn, rn['R_D5']), rel(ps['k_u'], rn['portals']['k_u']), rel(ps['k_d'], rn['portals']['k_d']),
                     rel(pl['k'], rn['plane']['k']))
            nd['ktr1_rel'] = d_
            ktr1 = max(ktr1, d_)
        nodes.append(nd)
        note(f"node t={fl.t:+.2f} R_D5={Rdn:+.6e} k_u={ps['k_u']:+.5f} k_d={ps['k_d']:+.5f} U_phi={nd['U']['phi']:.5f} "
             f"U_D5={nd['U']['D5']:+.5f} closure={nd['U']['closure']:.1e} |lam|max={nd['quartic_lmax']:.4f} "
             f"yM={nd['yM']:.4f} g={np.round(fl.g, 4).tolist()} race-match={nd.get('ktr1_rel')}")
        del L
        if prev is not None and Rd <= 0:
            st = F23.crossing_D5_fd(eng, prev, fl.t - prev[4], Rd)
            break
        if fl.t < F23.T_FLOOR:
            break
        prev = (fl.lam, fl.Y, fl.g, fl.M, fl.t, None, None, Rd)
        fl.step(F23.H_STEP)
    del fl, prev
    if st is not None:
        f = ndir/'tstar.npz'
        np.savez_compressed(f, lam=st[0], Y=st[1], g=st[2], M=st[3], t=np.array(st[4]))
        nodes.append(dict(t=st[4], R_D5=st[5], file=str(f), tstar=True))
    return dict(eng=eng, Y0=Y0, ker=ker), nodes, st, ktr1


# ---------------------------------------------------------------- C4: the doublet-only (Phi-only) vacuum
def doublet_at(eng, nodes, t, m0, Y0, loop=False):
    """At scale t: couplings and M(t) from the saved node just above t by one partial RK4 step (tv_check.state_at, the
    flow's own scheme). The common mass on Phi is m_phi(t) = m0 mean diag M(t)[Phi]; the Phi-only tree vacuum lies along
    the minimum d(t) of V_4(0, phi) on the unit Phi sphere (fd_common.phi_quartic_min): phi*^2 = -m_phi/(4d), tree depth
    -m_phi^2/(16 d). loop: the one-loop V_eff's radial minimum along that direction (bd_common.radial80)."""
    lam, Y, g, M = TV.state_at(eng, nodes, t)
    mq = FD.phi_quartic_min(lam)
    L = BC.Lsparse(lam)
    del lam
    e = np.concatenate([np.zeros(72), np.asarray(mq['argmin'], float)])
    e /= np.linalg.norm(e)
    d = float(BC.R80(e, L))
    mphi = float(m0*np.mean(np.diag(M)[72:]))
    out = dict(t=t, d_min=d, d_u=float(BC.R80(E_U, L)), Phi_sv_at_min=mq['Phi_sv'], m_phi2=mphi, U_phi=float(np.mean(np.diag(M)[72:])))
    if mphi < 0 and d > 0:
        P = -mphi/(4*d)
        out.update(phi=float(np.sqrt(P)), depth_tree=float(-mphi*mphi/(16*d)))
    if loop:
        pot = BC.Pot80(L, Y, g, t, Y0, M2=m0*M)
        r = BC.radial80(pot, e, float(np.exp(t)))
        out['one_loop'] = dict(radial=r, depth=(r['V'] - pot.V0) if 'V' in r else None)
    out['_e'] = e
    return out


def own_scale(eng, nodes, ndir, t_s, rho_s, m0, Y0, note):
    """tv_check C4's own-scale search, g(t) = t - t* - ln(phi*(t)/(sqrt2 rho*)) = 0, with one change: when g > 0 at every
    saved node down to t* (the own scale lies below mu*), the scan goes on below t*: first the flow's saved node(s) below
    t*, then new states from the lowest one in steps of H_STEP (rk4M_step; saved), until g < 0 or g is undefined, or the
    floor T_FLOOR is passed; the same bisection and secant then run in the last bracket. The clamped value (tv_check's
    OWN-SCALE-AT-OR-BELOW-MUSTAR, t_phi = t*) is reported beside it."""
    xn = float(np.sqrt(2)*rho_s)

    def gfun(t):
        r = doublet_at(eng, nodes, t, m0, Y0)
        return (None if 'phi' not in r else t - t_s - np.log(r['phi']/xn)), r
    hist, gn = [], []
    for n_ in sorted([n_ for n_ in nodes if n_['t'] >= t_s - 1e-15], key=lambda z: -z['t']):
        gv, rv = gfun(n_['t'])
        hist.append({k: v for k, v in rv.items() if not k.startswith('_')})
        gn.append((n_['t'], gv))
    own = None
    res = dict(node_scan=list(gn))
    g_top = gn[0][1]
    pair = None
    if g_top is None:
        res.update(label='NO-DOUBLET-VACUUM')
    elif g_top < 0:
        own = 0.0
        res.update(label='OWN-SCALE-ABOVE-MU0', t=0.0)
    else:
        pair = next(((gn[i], gn[i + 1]) for i in range(len(gn) - 1)
                     if gn[i][1] is not None and gn[i][1] > 0 and (gn[i + 1][1] is None or gn[i + 1][1] < 0)), None)
        if pair is None:
            res['clamped_tv'] = dict(label='OWN-SCALE-AT-OR-BELOW-MUSTAR', t=t_s, g_at_tstar=gn[-1][1])
            ext = []
            for n_ in sorted([n_ for n_ in nodes if n_['t'] < t_s - 1e-15], key=lambda z: -z['t']):
                gv, rv = gfun(n_['t'])                   # the flow's own saved state(s) below t* first
                hist.append({k: v for k, v in rv.items() if not k.startswith('_')})
                gn.append((n_['t'], gv))
                ext.append((n_['t'], gv))
                if gv is None or gv < 0:
                    pair = (gn[-2], gn[-1])
                    break
            while pair is None:
                last = min(nodes, key=lambda z: z['t'])
                if last['t'] < F23.T_FLOOR:
                    break
                d_ = np.load(last['file'])
                lam_, Y_, g_, M_ = F23.rk4M_step(eng, d_['lam'], d_['Y'], d_['g'], d_['M'], F23.H_STEP)
                tn = float(last['t'] + F23.H_STEP)
                f_ = ndir/f'below_{len(ext):02d}.npz'
                np.savez_compressed(f_, lam=lam_, Y=Y_, g=g_, M=M_, t=np.array(tn))
                del lam_, Y_, g_, M_, d_
                nodes.append(dict(t=tn, file=str(f_), below_tstar=True))
                gv, rv = gfun(tn)
                hist.append({k: v for k, v in rv.items() if not k.startswith('_')})
                gn.append((tn, gv))
                ext.append((tn, gv))
                if gv is None or gv < 0:
                    pair = (gn[-2], gn[-1])
            res['extension_below_tstar'] = ext
            if pair is None:
                own = min(n_['t'] for n_ in nodes)
                res.update(label='OWN-SCALE-BELOW-FLOOR', t=own)
    if pair is not None:
        (tb, fb), (ta, fa) = pair
        nb = 0
        while fa is None and nb < 40:
            tm = 0.5*(ta + tb)
            fm, rm = gfun(tm)
            hist.append({k: v for k, v in rm.items() if not k.startswith('_')})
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
                hist.append({k: v for k, v in rc.items() if not k.startswith('_')})
                if fc is None:
                    ta = tc
                    continue
                if abs(fc) < 1e-3:
                    own = tc
                    break
                if fc*fb < 0:
                    ta, fa = tb, fb
                else:
                    fa = fa/2
                tb, fb = tc, fc
        res.update(label=('CONVERGED' if own is not None else 'UNCONVERGED'), t=own, bisections=nb,
                   below_tstar=bool(own is not None and own < t_s - 1e-15))
    res['history'] = hist
    note(f"own scale: {res['label']} t {res.get('t')}" + (f" (below t*; tv_check's clamp would give t* with g(t*) = "
                                                         f"{res['clamped_tv']['g_at_tstar']:+.4f})" if 'clamped_tv' in res else ''))
    return own, res


# ---------------------------------------------------------------- C3: the tuning
def tune(L, Y, g, t, Y0, U, blk, m_tree, note):
    """The one-loop tuning at mu* (C3): m0 < 0 with the lowest eigenvalue of the lighter doublet's block of the phi
    Hessian, at D5's radial minimum of V_eff(t*) with M2 = m0 U(t*), equal to zero (bisection keeping the non-negative
    side, fd23_common._bisect_keep_positive); fd23_common.analyse_t B1-B2's scan and GW-loss logic."""
    key = 'phi_u_eig' if blk == 'up' else 'phi_d_eig'

    def f(m):
        p_, _, _ = F23.d5_point_fd(L, Y, g, t, Y0, M2=m*U, hessians=False)
        return (float(p_[key][0]) if p_['radial']['GW'] else None), p_
    out = dict(block=blk, m_tree=m_tree)
    scan = []
    m_pos, m_neg = 0.0, None
    m = m_tree/8
    for _ in range(40):
        v, p_ = f(m)
        scan.append(dict(m=m, light_min=v, GW=p_['radial']['GW'], rho=p_['radial'].get('rho_eq'),
                         depth=(p_['radial']['V'] - p_['V0']) if p_['radial']['GW'] else None))
        if v is None or v < 0:
            m_neg = m
            break
        m_pos = m
        if abs(m) > M_CAP:
            break
        m *= 2
    out['scan'] = scan
    if m_neg is None:
        out.update(status='NO-TUNE', detail='the lighter doublet stays massive up to the EFT cap')
        return out
    if scan[-1]['light_min'] is None:
        lo, hi = m_pos, m_neg
        found = False
        for _ in range(60):
            if abs(hi - lo) <= 1e-6*abs(hi):
                break
            mid = 0.5*(lo + hi)
            v, _ = f(mid)
            if v is None:
                hi = mid
            elif v < 0:
                m_neg = mid
                found = True
                break
            else:
                lo = mid
        if not found:
            vlo, plo = f(lo)
            out.update(status='GW-LOST', gw_lost_at=[lo, hi],
                       last_gw_point=dict(m=lo, light_min=vlo, rho=plo['radial'].get('rho_eq'),
                                          depth=(plo['radial']['V'] - plo['V0']) if plo['radial']['GW'] else None,
                                          induced_D5=float(lo*(ND5 @ U @ ND5))))
            note(f"tuning: GW-LOST between m0 = {lo:+.6e} and {hi:+.6e} (lighter-doublet eigenvalue still {vlo})")
            return out
        m_pos = lo
    m_t, m_tn, nb = F23._bisect_keep_positive(f, m_pos, m_neg)
    out.update(status='TUNED', m_tune=m_t, bracket=[m_t, m_tn], bisections=nb, m_tune_over_tree=m_t/m_tree)
    note(f"tuning: m0 = {m_t:+.8e} ({m_t/m_tree:.4f} x tree {m_tree:+.6e}; {nb} bisections)")
    return out


# ---------------------------------------------------------------- C5: the multi-starts
def multistart(pot, starts, V_ref, scale, Y0, mu, note, tag):
    ar = BC.arena80(pot, starts, V_ref, lambda x_, c_: c_['D5_orbit80'], scale, Y0)
    out = dict(arena=BC.strip(ar), V_ref=V_ref, scale=scale)
    if ar['_worst_bad_x'] is not None:
        xb = ar['_worst_bad_x']
        cb = ar['worst_bad']['cls']
        Vb = ar['worst_bad']['V']
        out['competitor'] = dict(cls=cb, label=BC.vacuum_label(cb), depth=float(Vb - pot.V0), dV_rel=ar['worst_bad']['dV_rel'],
                                 norm_over_mu=float(np.linalg.norm(xb)/mu), scales=BC.scales_of(xb, pot),
                                 phi_sv=np.linalg.svd(BC.phi_mat(xb[72:]), compute_uv=False).tolist())
    note(f"multi-start {tag}: {ar['n_orbit']}/{ar['n']} on D5's orbit, bad {ar['n_bad']}"
         + (f"; deepest bad {out['competitor']['label']} depth {out['competitor']['depth']:+.5e} (dV_rel "
            f"{out['competitor']['dV_rel']:+.3e}, |x|/mu {out['competitor']['norm_over_mu']:.3f})" if 'competitor' in out else ''))
    return out


# ---------------------------------------------------------------- one kappa
def part_C(kap, mode):
    t0 = time.time()

    def note(s):
        log(f'  k={kap}: {s}')
    rfile, rr = race_ref(kap)
    out = dict(kappa=kap, mode=mode, protocol_sha256=TVR_SHA, race_file=rfile, race_label=(rr or {}).get('label'),
               checks={})
    dev_free = (not TVR_FROZEN) and os.environ.get('TVR_DEV') == '1' and (rr is None)   # dev only, off the race grid
    if not dev_free and (rr is None or rr.get('label') != 'D5-GW'):
        out['label'] = 'NOT-A-D5-GW-POINT'
        dump(f'C_{kap:.6f}', out)
        note(f"race label {(rr or {}).get('label')}: not a D5-GW point; nothing computed")
        return
    ra = rr['a'] if rr else None
    ndir = SCR/'tvr_nodes'/f'{kap:.6f}'
    ndir.mkdir(parents=True, exist_ok=True)
    # C1: the flow
    S, nodes, st, ktr1 = run_flow(kap, ndir, (rr or {}).get('nodes'), note)
    eng, Y0, ker = S['eng'], S['Y0'], S['ker']
    out['nodes'] = [{k: v for k, v in n_.items() if k != 'file'} for n_ in nodes]
    out['checks']['KTR1'] = dict(max_rel=ktr1, n=sum(1 for n_ in nodes if 'ktr1_rel' in n_),
                                 ok=bool(ktr1 <= KTR_EXACT and sum(1 for n_ in nodes if 'ktr1_rel' in n_) >= 2))
    if st is None:
        out['label'] = 'NOCROSS'
        dump(f'C_{kap:.6f}', out)
        return
    lam_s, Y_s, g_s, U_s, t_s = st[0], st[1], st[2], st[3], st[4]
    mu_s = float(np.exp(t_s))
    if rr:
        out['checks']['KTR2'] = dict(t_star=t_s, race_t_D5=rr['d5']['t_D5'], race_t1=ra['t1'], d=abs(t_s - rr['d5']['t_D5']),
                                     ok=bool(abs(t_s - rr['d5']['t_D5']) <= KTR_EXACT))
    ps = FD.portal_summary(FD.K_phi(lam_s))
    L_s = BC.Lsparse(lam_s)
    out.update(t_star=t_s, mu_star=mu_s, secant_iterations=st[6], portals_tstar=ps, U_tstar=U_summary(U_s),
               g_tstar=g_s.tolist(), yM_tstar=GC.yM_of(Y_s), yD_tstar=yD_of(Y_s, Y0), quartic_lmax_tstar=quartic_lmax(L_s),
               slice_tstar=RC.slice_values(lam_s))
    del lam_s, st
    # C2: D5's GW point at mu* (canonical ray, no masses) and the frame
    p0, pot0, x0 = F23.d5_point_fd(L_s, Y_s, g_s, t_s, Y0, hessians=True)
    out['D5'] = p0
    if not p0['radial']['GW']:
        out['label'] = 'NO-REF'
        dump(f'C_{kap:.6f}', out)
        note('no GW point along D5 at t*')
        return
    rho_s, V_s, s_s = p0['radial']['rho_eq'], p0['radial']['V'], p0['radial']['s']
    x_vac = np.asarray(ra['x_vac'], float) if ra else x0.copy()
    s_vac, V_vac = (float(np.linalg.norm(x_vac)), float(ra['vacuum']['V'])) if ra else (s_s, V_s)
    fc = frame_shares(pot0, x0)
    fr = frame_shares(pot0, x_vac)
    ev_c, ev_r = np.array(fc['eig']), np.array(fr['eig'])
    k5 = float(np.max(np.abs(ev_c - ev_r))/np.max(np.abs(ev_c)))
    if ra:
        out['checks']['KTR3'] = dict(dV_rel=rel(V_s, V_vac), ds_rel=rel(s_s, s_vac), V_star=V_s, V_race=V_vac, s_star=s_s,
                                     s_race=s_vac, ok=bool(rel(V_s, V_vac) <= KTR3_TOL and rel(s_s, s_vac) <= KTR3_TOL))
        out['checks']['KTR5'] = dict(max_rel=k5, ok=bool(k5 <= KTR5_TOL))
    ve = (ra or {}).get('vacuum_extras') or {}
    out['frame'] = dict(canonical=fc, race_vacuum_here=fr, raw_up_share_race_json=ve.get('up_share'),
                        raw_u_light_race_json=(float(np.mean(ve['up_share'][:4])) if ve.get('up_share') else None),
                        race_eig_over_s2=ve.get('phi_hess_eig_over_s2'), mixing_rel_tstar=ps['mixing_rel'],
                        tree_light=('up' if ps['k_u'] < ps['k_d'] else 'down'))
    deciding = fc['light'] == 'up'
    out['deciding'] = bool(deciding)
    note(f"t* {t_s:+.10f} (race t_D5 {(rr or {}).get('d5', {}).get('t_D5')}); D5 rho* {rho_s:.8e} V* {V_s:+.6e} (race V {V_vac:+.6e}); "
         f"phi eig/s^2 {np.round(ev_c/s_s**2, 6).tolist()}; frame-corrected up share of the lighter doublet "
         f"{fc['u_light']:.6f} ({fc['light']}), raw (race json) {out['frame']['raw_u_light_race_json']}, raw here "
         f"{fr['u_light']:.6f}; tree portals k_u {ps['k_u']:.5f} k_d {ps['k_d']:.5f} mix {ps['mixing_rel']:.1e}; "
         f"checks {dict((k_, v_.get('ok')) for k_, v_ in out['checks'].items())}; KTR1 {ktr1:.1e} KTR3 "
         f"{rel(V_s, V_vac):.1e}/{rel(s_s, s_vac):.1e} KTR5 {k5:.1e}")
    if mode == 'frame':
        out['label'] = 'FRAME-ONLY'
        out['seconds'] = round(time.time() - t0, 1)
        dump(f'C_{kap:.6f}', out)
        return
    # C3: the tuning at mu*
    blk = fc['light']
    k_l = ps['k_u'] if blk == 'up' else ps['k_d']
    Uphi = out['U_tstar']['phi']
    m_tree = -k_l*rho_s*rho_s/Uphi if (Uphi > 0 and k_l > 0) else None
    f0 = fc['block_min'][blk]
    if m_tree is None or f0 < 0:
        out['tuning'] = dict(status='NO-TUNE', detail=('the lighter doublet is tachyonic at D5 without a mass' if f0 < 0
                                                      else 'no negative tree estimate (U_phi <= 0 or k <= 0)'),
                             m_tree=m_tree, f0=f0)
        out['label'] = 'NO-TUNE'
        out['seconds'] = round(time.time() - t0, 1)
        dump(f'C_{kap:.6f}', out)
        return
    tu = tune(L_s, Y_s, g_s, t_s, Y0, U_s, blk, m_tree, note)
    out['tuning'] = tu
    if tu['status'] != 'TUNED':
        out['label'] = tu['status']
        out['seconds'] = round(time.time() - t0, 1)
        dump(f'C_{kap:.6f}', out)
        return
    m0 = tu['m_tune']
    M2s = m0*U_s
    pt, pot_t, x_t = F23.d5_point_fd(L_s, Y_s, g_s, t_s, Y0, M2=M2s, hessians=True)
    out['D5_tuned'] = pt
    gw_t = bool(pt['radial']['GW'])
    if not gw_t:
        out['label'] = 'GW-LOST'
        out['seconds'] = round(time.time() - t0, 1)
        dump(f'C_{kap:.6f}', out)
        return
    rho_t = pt['radial']['rho_eq']
    depth_t = float(pt['radial']['V'] - pt['V0'])
    ft = frame_shares(pot_t, x_t)
    mD5 = float(ND5 @ M2s @ ND5)
    out['tuned_frame'] = ft
    out['induced'] = dict(m_D5=mD5, m10=float(np.trace(BC.P10 @ M2s)/np.trace(BC.P10)),
                          m6=float(np.trace(BC.P6 @ M2s)/np.trace(BC.P6)), m_phi_origin=float(np.mean(np.diag(M2s)[72:])),
                          term_on_D5=mD5*rho_t*rho_t, ratio_term_to_depth=mD5*rho_t*rho_t/abs(depth_t),
                          rho_tuned_over_rho_star=rho_t/rho_s, depth_tuned=depth_t, depth_star=V_s - p0['V0'],
                          depth_tuned_over_star=depth_t/(V_s - p0['V0']))
    local_ok = bool(pt['H_neg'] == 0 and pt['phi_neg'] == 0)
    out['D5_tuned_local_minimum'] = local_ok
    note(f"tuned D5 point: rho {rho_t:.6e} ({rho_t/rho_s:.4f} rho*), depth {depth_t:+.5e} ({out['induced']['depth_tuned_over_star']:.4f} "
         f"of the untuned); lighter-block min {ft['block_min'][blk]:+.3e}, heavier {ft['block_min']['down' if blk == 'up' else 'up']:+.4e}; "
         f"up share of the lighter doublet {ft['u_light']:.6f}; H_neg {pt['H_neg']} phi_neg {pt['phi_neg']}; induced m_D5^2 "
         f"{mD5:+.4e} (term/depth {out['induced']['ratio_term_to_depth']:+.3f})")
    # C4: the doublet-only vacuum, one scale (mu*) and its own scale
    one = doublet_at(eng, nodes, t_s, m0, Y0, loop=True)
    out['doublet_one_scale'] = {k: v for k, v in one.items() if not k.startswith('_')}
    t_phi, osr = own_scale(eng, nodes, ndir, t_s, rho_s, m0, Y0, note)
    out['own_scale'] = osr
    own = None
    if t_phi is not None:
        own = doublet_at(eng, nodes, t_phi, m0, Y0, loop=True)
        out['own_scale']['point'] = {k: v for k, v in own.items() if not k.startswith('_')}
    dt_ = (own or {}).get('depth_tree')
    out['ratio_tree_own_to_tuned_D5'] = (abs(dt_)/abs(depth_t) if dt_ is not None else None)
    out['ratio_tree_own_to_untuned_D5'] = (abs(dt_)/abs(V_s - p0['V0']) if dt_ is not None else None)
    out['ratio_tree_one_scale_to_tuned_D5'] = (abs(one['depth_tree'])/abs(depth_t) if 'depth_tree' in one else None)
    ol = (own or {}).get('one_loop', {}).get('depth')
    out['ratio_loop_own_to_tuned_D5'] = (abs(ol)/abs(depth_t) if (ol is not None and ol < 0) else None)
    note(f"doublet: one-scale tree depth {one.get('depth_tree')}; own scale {osr['label']} t {t_phi} tree depth {dt_} "
         f"(one loop {ol}); ratio to the tuned D5 depth {out['ratio_tree_own_to_tuned_D5']}")
    # C5: the 80-field multi-starts on the tuned RG-improved potential, at mu* and at the doublet's own scale
    starts = list(F23.arena_starts_fd(x_t, ker, mu_s))
    if 'phi' in one:
        starts.append(('doublet_point_tstar', one['phi']*one['_e']))
    starts += [('D5_point', x_t.copy()), ('D5_rotR', S16.rotation(R_GEN[0], np.pi) @ x_t),
               ('race_vacuum', x_vac*(float(np.linalg.norm(x_t))/s_vac))]
    out['ms_tstar'] = multistart(pot_t, starts, float(pt['radial']['V']), abs(depth_t), Y0, mu_s, note, 'at mu*')
    if t_phi is not None and own is not None and 'phi' in own:
        lam_p, Y_p, g_p, M_p = TV.state_at(eng, nodes, t_phi)
        L_p = BC.Lsparse(lam_p)
        del lam_p
        mu_p = float(np.exp(t_phi))
        pot_p = BC.Pot80(L_p, Y_p, g_p, t_phi, Y0, M2=m0*M_p)
        x_dbl = own['phi']*own['_e']
        sp = list(F23.arena_starts_fd(x_dbl, ker, mu_p))
        sp += [('doublet_point', x_dbl.copy()), ('D5_scaled', s_s*(mu_p/mu_s)*ND5), ('D5_tuned_point', x_t.copy())]
        out['ms_own'] = multistart(pot_p, sp, float(pot_p.V0 + depth_t), abs(depth_t), Y0, mu_p, note, 'at the doublet scale')
        out['ms_own']['t_phi'] = t_phi
        del L_p, pot_p
    # C6: the label
    comps = []
    if dt_ is not None and dt_ < depth_t - DEPTH_TOL*abs(depth_t):
        comps.append(dict(source='doublet tree vacuum at its own scale', depth=dt_, label='PURE-PHI'))
    for key_ in ('ms_tstar', 'ms_own'):
        c_ = (out.get(key_) or {}).get('competitor')
        if c_ is not None:
            comps.append(dict(source=key_, depth=c_['depth'], label=c_['label'], wall=c_['cls']['wall']))
    out['competitors_deeper'] = comps
    if comps:
        worst = min(comps, key=lambda z: z['depth'])
        out['label'] = 'DOUBLET-DEEPER' if worst['label'] == 'PURE-PHI' else 'OTHER-DEEPER'
        out['deepest'] = worst
        out['depth_ratio'] = abs(worst['depth'])/abs(depth_t)
    elif not local_ok:
        out['label'] = 'OTHER-DEEPER'
        out['deepest'] = dict(source='the tuned D5 point is not a local minimum (H_neg or phi_neg > 0)')
        out['depth_ratio'] = None
    else:
        out['label'] = 'D5-STAYS'
        out['depth_ratio'] = out['ratio_tree_own_to_tuned_D5']
    out['b1_up_share'] = ft['u_light']
    out['b1'] = bool(ft['u_light'] >= UP_PASS)
    out['b2'] = bool(out['label'] == 'D5-STAYS')
    out['seconds'] = round(time.time() - t0, 1)
    note(f"LABEL {out['label']}; depth ratio {out['depth_ratio']}; (b1) up share {ft['u_light']:.6f} -> {out['b1']}; "
         f"(b2) {out['b2']}; deciding point {deciding}")
    dump(f'C_{kap:.6f}', out)


# ---------------------------------------------------------------- part K (KTR4, KTR6, KTR7)
def part_K():
    out = dict(protocol_sha256=TVR_SHA, checks={})
    E = BC.setup()
    eng, Y0, g0 = E['eng'], E['Y0'], E['g0']
    lX = S16.su16_exchange(Y0)
    kap = 1.05
    lam0 = E['lam_spec'] + kap*lX
    # KTR7: the tree at mu0 against the su(16) check's closed forms (8b k_u = 4 - 3 kappa, 8b k_d = kappa,
    # d_one = g^2/16 (4 - 2 kappa)) and P_Phi = the record model's P_phi
    ps = FD.portal_summary(FD.K_phi(lam0))
    mq = FD.phi_quartic_min(lam0)
    k7 = max(rel(8*FD.B*ps['k_u'], 4 - 3*kap), rel(8*FD.B*ps['k_d'], kap), rel(mq['min'], EC.GSQ/16*(4 - 2*kap)))
    pp = float(np.max(np.abs(PPHI - BC.PPHI)))
    out['checks']['KTR7'] = dict(rel=k7, pphi=pp, ok=bool(k7 <= 1e-9 and pp == 0.0))
    log(f"KTR7: tree portals and the Phi quartic minimum at mu0 vs closed forms {k7:.2e}; P_Phi vs record {pp}: "
        f"{'PASS' if out['checks']['KTR7']['ok'] else 'FAIL'}")
    # KTR4: one h = -0.5 step with the full mass matrix (fd23_common.rk4M_step, M(0) = P_Phi) against the block
    # masses (bd_common.rk4m_step, m(0) = (0, 0, 1)): (lam, Y, g) bitwise equal, M = M2_of(m) to 1e-12
    t_ = time.time()
    lF, YF, gF, MF = F23.rk4M_step(eng, lam0, Y0, g0, PPHI, F23.H_STEP)
    lB, YB, gB, mB, od = BC.rk4m_step(eng, lam0, Y0, g0, np.array([0.0, 0.0, 1.0]), F23.H_STEP)
    same = bool(np.array_equal(lF, lB) and np.array_equal(YF, YB) and np.array_equal(gF, gB))
    k4 = float(np.max(np.abs(MF - BC.M2_of(mB)))/np.max(np.abs(MF)))
    us = U_summary(MF)
    out['checks']['KTR4'] = dict(bitwise_same=same, M_vs_blocks=k4, block_closure_offd=float(od), U=us,
                                 ok=bool(same and k4 <= 1e-12))
    log(f"KTR4: (lam, Y, g) bitwise equal {same}; M vs block masses {k4:.2e} (closure residual {od:.1e}; U_phi "
        f"{us['phi']:.6f} m10 {us['blocks']['m10']:+.4e} m6 {us['blocks']['m6']:+.4e}) ({time.time() - t_:.0f} s): "
        f"{'PASS' if out['checks']['KTR4']['ok'] else 'FAIL'}")
    del lB, YB, gB
    # KTR6: PS invariance of the one-loop V_eff with a common bidoublet mass (and its induced H masses), at t = -0.5
    pot = BC.Pot80(BC.Lsparse(lF), YF, gF, -0.5, Y0, M2=-0.01*MF)
    rng = np.random.default_rng(20261115)
    k6 = 0.0
    gens = list(R_GEN) + [0, 7, 15]
    for _ in range(3):
        x = rng.normal(size=80)*0.05
        V = pot(x)[0]
        for X in gens:
            for th in (0.4, 1.3):
                k6 = max(k6, rel(pot(S16.rotation(X, th) @ x)[0], V))
    out['checks']['KTR6'] = dict(rel=k6, ok=bool(k6 <= 1e-11))
    log(f"KTR6: PS invariance of the tuned one-loop V_eff {k6:.2e}: {'PASS' if k6 <= 1e-11 else 'FAIL'}")
    dump('K', out)


if __name__ == '__main__':
    part = sys.argv[1]
    if not TVR_FROZEN and os.environ.get('TVR_DEV') != '1':
        raise SystemExit('TVR_FROZEN.txt is not pinned: refusing to run (set TVR_DEV=1 for a dev run, never cited)')
    log(f"tvr_check part {part} {sys.argv[2:]} (TVR sha256 {TVR_SHA}; now {TVR_SHA_NOW}; race {RC.SHA}; threads "
        f"{os.environ.get('OPENBLAS_NUM_THREADS')}; numpy {np.__version__}; scratch {SCR})")
    if part == 'K':
        part_K()
    elif part == 'C':
        part_C(float(sys.argv[2]), sys.argv[3])
    log('done')
