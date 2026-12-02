"""End-to-end vacuum test (E2E_FROZEN.txt): Q1 validation, Q2 windows for R, M1, M2, W, A, Q3 competitors, Q4 (R
without the H loop).

Usage: python e2e_run.py <run_id> [--q1-only]
Writes e2e_run<id>.json (stdout captured to e2e_run<id>_output.txt by the caller).
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from e2e_common import *  # noqa: E402,F401,F403
import e2e_common as EC  # noqa: E402

KAP_REF = 1.07
GRID = [0.97, 0.98, 0.99, 0.995, 1.000, 1.005, 1.01, 1.015, 1.02, 1.03, 1.04, 1.05, 1.07, 1.09, 1.11, 1.12, 1.13,
        1.135, 1.14, 1.145, 1.15, 1.155, 1.16, 1.17]
BISECT_TOL = 5e-4
N_RANDOM = 26
RADII = [0.6, 1.0, 1.6]
PERTURB = 1e-3


def make_starts():
    rng = np.random.default_rng(20261020)
    named = EC.named_points()
    unit = {k: EC.q_of_H(v) for k, v in named.items()}
    pert = rng.normal(size=(len(unit), 72))
    out = []
    for (k, u), p in zip(unit.items(), pert):
        out.append((k, 1.0, u + PERTURB*np.sqrt(2)*p/np.linalg.norm(p)))
    Z = rng.normal(size=(N_RANDOM, 72))
    for i in range(N_RANDOM):
        u = Z[i]*np.sqrt(2)/np.linalg.norm(Z[i])
        out.append((f'random{i:02d}', RADII[i % 3], u))
    return out


STARTS = make_starts()


def tune_m0(cp, kap, loops=True, hloop=True):
    from scipy.optimize import brentq
    r = cp['r_w']
    qd = r*EC.QD5

    def dVdr(m0sq, rr=r):
        V, g = EC.V_and_grad(rr*EC.QD5, m0sq, kap, cp, loops, hloop, wall=False)
        return float(g @ EC.QD5)
    m_tree = -(2/EC.B)*(1 - 7*kap/8)*r*r
    D = max(abs(m_tree), 0.05*r*r/EC.B)
    lo, hi = m_tree - D, m_tree + D
    flo, fhi = dVdr(lo), dVdr(hi)
    k = 0
    while flo*fhi > 0 and k < 40:
        D *= 2
        lo, hi = m_tree - D, m_tree + D
        flo, fhi = dVdr(lo), dVdr(hi)
        k += 1
    if flo*fhi > 0:
        return None
    m0 = brentq(dVdr, lo, hi, xtol=1e-16*max(1.0, abs(m_tree)), rtol=1e-14, maxiter=500)
    h = 1e-5*r
    d2 = (dVdr(m0, r + h) - dVdr(m0, r - h))/(2*h)
    V_D5, _ = EC.V_and_grad(qd, m0, kap, cp, loops, hloop, wall=True)
    return dict(m0sq=float(m0), m_tree=float(m_tree), V_D5=float(V_D5), d2=float(d2), vacuum=bool(d2 > 0))


def minimise(q0, m0sq, kap, cp, loops, hloop, scale):
    from scipy.optimize import minimize

    def fun(q):
        V, g = EC.V_and_grad(q, m0sq, kap, cp, loops, hloop, wall=True)
        return V/scale, g/scale
    res = minimize(fun, q0, jac=True, method='L-BFGS-B',
                   options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
    return res


def decide(task):
    """One (configuration, kappa) point: tune, then 34 starts. Returns a dict (picklable)."""
    cfg, kap, loops, hloop, tag = task
    t0 = time.time()
    cp = EC.cfg_params(cfg)
    tu = tune_m0(cp, kap, loops, hloop)
    if tu is None:
        return dict(cfg=cfg, kappa=kap, tag=tag, tuned=False, D7=False, reason='no m0 root')
    V_D5 = tu['V_D5']
    scale = abs(V_D5) if abs(V_D5) > 0 else 1.0
    rows = []
    for name, rad, u in STARTS:
        q0 = rad*cp['r_w']*u
        res = minimise(q0, tu['m0sq'], kap, cp, loops, hloop, scale)
        Vf = float(res.fun*scale)
        cl = EC.classify(res.x, cp)
        rows.append(dict(start=name, V=Vf, dV_rel=(Vf - V_D5)/scale, nit=int(res.nit), status=int(res.status),
                         msg=str(res.message)[:60], cls=cl))
    tol = 1e-9*scale
    below = [r for r in rows if r['V'] < V_D5 - tol]
    bad = [r for r in below if (not r['cls']['D5_orbit']) or r['cls']['wall']]
    d5_other_radius = [r for r in below if r['cls']['D5_orbit'] and not r['cls']['wall']]
    D7 = bool(tu['vacuum'] and not bad)
    best = min(rows, key=lambda r: r['V'])
    nonD5 = [r for r in rows if not r['cls']['D5_orbit']]
    best_nonD5 = min(nonD5, key=lambda r: r['V']) if nonD5 else None
    return dict(cfg=cfg, kappa=kap, tag=tag, tuned=True, tune=tu, D7=D7, n_below=len(below), n_bad=len(bad),
                n_d5_other_radius=len(d5_other_radius), best=best, best_nonD5=best_nonD5,
                rows=rows, seconds=round(time.time() - t0, 1))


def summarise(r):
    if not r.get('tuned'):
        return f"{r['cfg']} k={r['kappa']:.5f}: NOT TUNED ({r.get('reason')})"
    bn = r['best_nonD5']
    bns = 'none' if bn is None else (f"{bn['start']} dV/|V|={bn['dV_rel']:+.3e} rank1={bn['cls']['rank_one']} "
                                     f"delta={bn['cls']['delta']:.2e} sigma={bn['cls']['sigma_ratios'][:4]} "
                                     f"wall={bn['cls']['wall']}")
    return (f"{r['cfg']}{'' if r['tag'] == 'main' else '[' + r['tag'] + ']'} k={r['kappa']:.5f}: D7={r['D7']} "
            f"vacuum={r['tune']['vacuum']} V_D5={r['tune']['V_D5']:.6e} m0^2={r['tune']['m0sq']:.6e} "
            f"(tree {r['tune']['m_tree']:.6e}) below={r['n_below']} bad={r['n_bad']} "
            f"d5_other_r={r['n_d5_other_radius']} | best non-D5: {bns} | {r['seconds']} s")


# ---------------------------------------------------------------- Q1
def run_Q1(check, OUT):
    print('\n=== Q1: validation ===', flush=True)
    from ro_common import Engine, invariance_residual, quartic_value, quartic_hess
    rng = np.random.default_rng(7)
    m80 = EC.MODEL
    choice = None
    for cp_ in (False, True):
        for ch in (False, True):
            r = invariance_residual(m80.build_Y(EC.G_COUP, EC.YM, cp_, ch), m80.theta, m80.tauF, rng)
            if r < 1e-9 and choice is None:
                choice = (cp_, ch)
    Y0 = m80.build_Y(EC.G_COUP, EC.YM, *choice)
    eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
    lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/EC.GSQ
    ea, eb = [], []
    for _ in range(5):
        qH = rng.normal(size=72)*0.1
        q80 = np.concatenate([qH, np.zeros(8)])
        _, G, T, S = EC.tree_parts(qH)
        ea.append(abs(quartic_value(lam0, q80) - S/EC.B)/abs(S/EC.B))
        Hs = quartic_hess(lam0, q80)
        ev = np.sort(np.linalg.eigvalsh(Hs[72:, 72:]))
        pred = np.sort(np.repeat(np.linalg.eigvalsh(EC.Bc_of(G)/(2*EC.B)), 4))
        eb.append(np.max(np.abs(ev - pred))/np.max(np.abs(pred)))
    check('Q1a H part of lam0 = (1/b) S (5 random q)', max(ea) < 1e-10, f'max rel {max(ea):.2e}; Yukawa convention {choice}')
    check('Q1b lam0 portal: bidoublet masses = eig(B_c)/(2b) x4 (5 random q)', max(eb) < 1e-10, f'max rel {max(eb):.2e}')
    del lam0
    # Q1c: rank-one orbit at the tree vacuum, R, kappa = 1.07
    cpR = EC.cfg_params('R')
    cpA = EC.cfg_params('A')
    r = cpR['r_w']
    m_tree = -(2/EC.B)*(1 - 7*KAP_REF/8)*r*r
    qD = r*EC.rank_one_q(0.0)
    qE = r*EC.rank_one_q(0.25)
    w4 = cpR['w']**4
    pD, pE = EC.pieces(qD, m_tree, KAP_REF, cpR), EC.pieces(qE, m_tree, KAP_REF, cpR)
    pDA, pEA = EC.pieces(qD, m_tree, KAP_REF, cpA), EC.pieces(qE, m_tree, KAP_REF, cpA)
    eta = {k: 4*(pE[k] - pD[k])/w4 for k in pD}
    etaA = {k: 4*(pEA[k] - pDA[k])/w4 for k in pDA}
    OUT['Q1c'] = dict(eta_R=eta, eta_A=etaA)
    ok = (abs(eta['vec'] - 0.0258)/0.0258 < 2e-3 and abs(eta['phi'] - 0.0167)/0.0167 < 2e-3
          and abs(etaA['phi'] - 0.0129)/0.0129 < 2e-3 and abs(eta['ferm']) < 1e-10 and abs(eta['hloop']) < 1e-10
          and abs(eta['tree']) < 1e-10)
    check('Q1c rank-one tilts at the tree vacuum reproduce R3 (vec 0.0258, phi 0.0167 / 0.0129, ferm = hloop = tree = 0)',
          ok, f"vec {eta['vec']:.5f}, phi {eta['phi']:.5f} (a=0) / {etaA['phi']:.5f} (a=sigma), ferm {eta['ferm']:.1e}, "
              f"hloop {eta['hloop']:.1e}, tree {eta['tree']:.1e}; total {eta['vec'] + eta['phi']:.5f}")
    # vector masses agree with ro_common.vector_mass2
    qr = rng.normal(size=72)*0.1
    M_ro = np.linalg.eigvalsh(EC.vector_mass2(EC.MODEL, np.array([EC.G_COUP]*3), np.concatenate([qr, np.zeros(8)])))
    v = np.einsum('xab,b->xa', EC.THH, qr)
    M_me = np.linalg.eigvalsh(EC.GSQ*(v @ v.T))
    dm = np.max(np.abs(np.sort(M_ro)[-18:] - np.sort(M_me)))/np.max(M_me)
    check('Q1c vector masses = ro_common.vector_mass2 (nonzero block)', dm < 1e-12 and np.max(np.abs(np.sort(M_ro)[:3])) < 1e-14,
          f'max rel {dm:.1e}')
    # Q1d gradients per piece
    m0 = m_tree
    errs = {}
    for k_ in range(5):
        q = rng.normal(size=72)*r*0.8
        if k_ == 4:
            q = q*(cpR['mu0']/(EC.YM*np.max(np.linalg.svd(EC.H_of(q), compute_uv=False))))*1.05   # beyond the wall
        funcs = {
            'tree': lambda x: (EC.V_tree(x, m0, KAP_REF), EC.grad_tree(x, m0, KAP_REF)),
            'vec': lambda x: EC.vec_part(x, cpR['mu2']),
            'ferm': lambda x: EC.ferm_part(x, cpR['mu2']),
            'phi': lambda x: EC.phi_part(x, cpA['mu2'], cpA['a']),
            'hloop': lambda x: EC.hloop_part(x, m0, KAP_REF, cpR['mu2']),
            'wall': lambda x: EC.wall_part(x, cpR['mu2']),
        }
        for name, f in funcs.items():
            V0, g0 = f(q)
            h = 1e-6*np.linalg.norm(q)
            fd = np.zeros(72)
            for i in range(72):
                e = np.zeros(72)
                e[i] = h
                fd[i] = (f(q + e)[0] - f(q - e)[0])/(2*h)
            nrm = max(np.max(np.abs(fd)), 1e-300)
            if name == 'wall' and nrm < 1e-200:
                continue
            errs[name] = max(errs.get(name, 0.0), float(np.max(np.abs(fd - g0))/nrm))
    check('Q1d analytic gradients = central differences (5 points, each piece)', all(v_ < 1e-6 for v_ in errs.values()),
          {k: f'{v_:.1e}' for k, v_ in errs.items()})
    # Q1e Hessian
    q = rng.normal(size=72)*r
    Hs = EC.hess_tree(q, m0, KAP_REF)
    h = 1e-6*np.linalg.norm(q)
    fdH = np.zeros((72, 72))
    for i in range(72):
        e = np.zeros(72)
        e[i] = h
        fdH[:, i] = (EC.grad_tree(q + e, m0, KAP_REF) - EC.grad_tree(q - e, m0, KAP_REF))/(2*h)
    eH = np.max(np.abs(fdH - Hs))/np.max(np.abs(Hs))
    check('Q1e analytic tree Hessian = finite differences', eH < 1e-8, f'max rel {eH:.1e}')
    # Q1f invariances
    q = rng.normal(size=72)*r
    H = EC.H_of(q)
    X = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
    U8, R8 = np.linalg.qr(X)
    U8 = U8*(np.diag(R8)/np.abs(np.diag(R8)))
    q8 = EC.q_of_H(U8 @ H @ U8.T)
    inv8 = {k: abs(f2 - f1)/abs(f1) for k, f1, f2 in
            (('tree', EC.V_tree(q, m0, KAP_REF), EC.V_tree(q8, m0, KAP_REF)),
             ('hloop', EC.hloop_part(q, m0, KAP_REF, cpR['mu2'], False)[0], EC.hloop_part(q8, m0, KAP_REF, cpR['mu2'], False)[0]),
             ('ferm', EC.ferm_part(q, cpR['mu2'], False)[0], EC.ferm_part(q8, cpR['mu2'], False)[0]))}
    X4 = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
    U4, R4 = np.linalg.qr(X4)
    U4 = U4*(np.diag(R4)/np.abs(np.diag(R4)))
    U4 = U4/np.linalg.det(U4)**0.25
    X2 = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    U2, R2 = np.linalg.qr(X2)
    U2 = U2*(np.diag(R2)/np.abs(np.diag(R2)))
    U2 = U2/np.linalg.det(U2)**0.5
    UPS = np.kron(U4, U2)
    qps = EC.q_of_H(UPS @ H @ UPS.T)
    invps = {k: abs(f2 - f1)/abs(f1) for k, f1, f2 in
             (('vec', EC.vec_part(q, cpR['mu2'], False)[0], EC.vec_part(qps, cpR['mu2'], False)[0]),
              ('phi', EC.phi_part(q, cpA['mu2'], cpA['a'], False)[0], EC.phi_part(qps, cpA['mu2'], cpA['a'], False)[0]))}
    vec8 = abs(EC.vec_part(q8, cpR['mu2'], False)[0] - EC.vec_part(q, cpR['mu2'], False)[0])/abs(EC.vec_part(q, cpR['mu2'], False)[0])
    check('Q1f U(8) invariance of tree, H loop, fermion loop; PS invariance of vector and bidoublet pieces',
          max(inv8.values()) < 1e-10 and max(invps.values()) < 1e-10,
          f"U(8): {({k: f'{v_:.1e}' for k, v_ in inv8.items()})}; PS: {({k: f'{v_:.1e}' for k, v_ in invps.items()})}; "
          f"vector piece under U(8) (expected to change): {vec8:.2e}")
    # timing
    t = time.time()
    for _ in range(20):
        EC.V_and_grad(q, m0, KAP_REF, cpR)
    tev = (time.time() - t)/20
    OUT['timing_V_and_grad_s'] = tev
    print(f'  timing: V_and_grad {tev*1e3:.2f} ms', flush=True)
    # Q1g tree only
    g_res = {}
    for kap in (0.98, 1.07, 1.16):
        res = decide(('R', kap, False, False, 'Q1g'))
        g_res[kap] = res
        print('  Q1g ' + summarise(res), flush=True)
    r98, r107, r116 = g_res[0.98], g_res[1.07], g_res[1.16]
    ok98 = (not r98['D7']) and r98['best']['cls']['rank_one'] is False
    # degeneracy at 1.07: V_tree(E) = V_tree(D5) at the tree vacuum to 1e-12 relative; no minimiser below D5; best rank one
    mt = r107['tune']['m0sq']
    VD_t = EC.V_tree(cpR['r_w']*EC.rank_one_q(0.0), mt, 1.07)
    VE_t = EC.V_tree(cpR['r_w']*EC.rank_one_q(0.25), mt, 1.07)
    degen = abs(VE_t - VD_t)/abs(VD_t)
    ok107 = (r107['tune']['vacuum'] and degen < 1e-12 and all(x['dV_rel'] > -1e-9 for x in r107['rows'])
             and r107['best']['cls']['rank_one'])
    ok116 = (not r116['D7'])
    OUT['Q1g'] = {str(k): dict(D7=v_['D7'], best=v_['best'], tune=v_.get('tune')) for k, v_ in g_res.items()}
    deltas = sorted(x['cls']['delta'] for x in r107['rows'] if x['cls']['rank_one'])
    check('Q1g tree only: kappa 0.98 non-rank-one minimum; 1.07 rank-one and degenerate along the orbit; 1.16 fails',
          ok98 and ok107 and ok116,
          f"0.98 best rank1={r98['best']['cls']['rank_one']} D7={r98['D7']}; 1.07 |V(E)-V(D5)|/|V| = {degen:.1e}, "
          f"rank-one minimisers' delta from {deltas[0] if deltas else None:.3g} to {deltas[-1] if deltas else None:.3g}; "
          f"1.16 D7={r116['D7']} (vacuum={r116['tune']['vacuum'] if r116.get('tuned') else None})")


# ---------------------------------------------------------------- Q2-Q4
def run_window_scans(check, OUT):
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(cfg, kap, True, True, 'main') for cfg in ('R', 'M1', 'M2', 'W', 'A') for kap in GRID]
    jobs += [('R', kap, True, False, 'Q4') for kap in GRID]
    results = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=10) as ex:
        for res in ex.map(decide, jobs):
            key = (res['cfg'], res['tag'])
            results.setdefault(key, {})[res['kappa']] = res
            print(summarise(res) + f'  [elapsed {round(time.time() - t0)} s]', flush=True)
        # bisection rounds
        for rnd in range(12):
            pending = []
            for key, rs in results.items():
                ks = sorted(rs)
                st = [rs[k]['D7'] for k in ks]
                if KAP_REF not in rs or not rs[KAP_REF]['D7']:
                    continue
                i_ref = ks.index(KAP_REF)
                lo = i_ref
                while lo > 0 and st[lo - 1]:
                    lo -= 1
                hi = i_ref
                while hi < len(ks) - 1 and st[hi + 1]:
                    hi += 1
                if lo > 0 and ks[lo] - ks[lo - 1] > BISECT_TOL:
                    pending.append((key[0], round((ks[lo] + ks[lo - 1])/2, 6), True, key[1] != 'Q4', key[1]))
                if hi < len(ks) - 1 and ks[hi + 1] - ks[hi] > BISECT_TOL:
                    pending.append((key[0], round((ks[hi] + ks[hi + 1])/2, 6), True, key[1] != 'Q4', key[1]))
            if not pending:
                break
            print(f'--- bisection round {rnd + 1}: {len(pending)} points', flush=True)
            for res in ex.map(decide, pending):
                key = (res['cfg'], res['tag'])
                results[key][res['kappa']] = res
                print(summarise(res) + f'  [elapsed {round(time.time() - t0)} s]', flush=True)
    # windows
    windows = {}
    for key, rs in results.items():
        ks = sorted(rs)
        st = [rs[k]['D7'] for k in ks]
        if KAP_REF not in rs or not rs[KAP_REF]['D7']:
            windows[key] = None
            continue
        i_ref = ks.index(KAP_REF)
        lo = i_ref
        while lo > 0 and st[lo - 1]:
            lo -= 1
        hi = i_ref
        while hi < len(ks) - 1 and st[hi + 1]:
            hi += 1
        outside_lo = rs[ks[lo - 1]] if lo > 0 else None
        outside_hi = rs[ks[hi + 1]] if hi < len(ks) - 1 else None
        windows[key] = dict(kappa_low=ks[lo], kappa_high=ks[hi], width=ks[hi] - ks[lo],
                            lower_open_at=ks[lo - 1] if lo > 0 else None, upper_open_at=ks[hi + 1] if hi < len(ks) - 1 else None,
                            competitor_low=None if outside_lo is None else dict(best_nonD5=outside_lo['best_nonD5'],
                                                                                vacuum=outside_lo.get('tune', {}).get('vacuum')),
                            competitor_high=None if outside_hi is None else dict(best_nonD5=outside_hi['best_nonD5'],
                                                                                 vacuum=outside_hi.get('tune', {}).get('vacuum'),
                                                                                 n_bad=outside_hi.get('n_bad')))
    OUT['windows'] = {f'{k[0]}|{k[1]}': v for k, v in windows.items()}
    OUT['scan'] = {f'{k[0]}|{k[1]}': {str(kk): dict(D7=vv['D7'], tune=vv.get('tune'), n_below=vv.get('n_below'),
                                                    n_bad=vv.get('n_bad'), best=vv.get('best'), best_nonD5=vv.get('best_nonD5'))
                                       for kk, vv in rs.items()} for k, rs in results.items()}
    OUT['scan_rows_R'] = {str(kk): vv['rows'] for kk, vv in results[('R', 'main')].items()}
    print('\n=== windows (tree window: 1 < kappa < 8/7 = 1.142857) ===', flush=True)
    for key, wv in windows.items():
        if wv is None:
            print(f'  {key}: NO WINDOW (D7 fails at kappa_ref = {KAP_REF})', flush=True)
        else:
            print(f"  {key}: kappa in [{wv['kappa_low']:.5f}, {wv['kappa_high']:.5f}] (width {wv['width']:.5f}); "
                  f"open below at {wv['lower_open_at']}, above at {wv['upper_open_at']}", flush=True)
            for side in ('competitor_low', 'competitor_high'):
                c = wv[side]
                if c is None or c['best_nonD5'] is None:
                    print(f'      {side}: {c}', flush=True)
                else:
                    b_ = c['best_nonD5']
                    print(f"      {side}: start {b_['start']}, dV/|V_D5| = {b_['dV_rel']:+.3e}, rank1 {b_['cls']['rank_one']}, "
                          f"sigma {b_['cls']['sigma_ratios']}, colour marg {b_['cls']['colour_marg']}, weak marg "
                          f"{b_['cls']['weak_marg']}, sextet {b_['cls']['sextet_frac']:.3f}, wall {b_['cls']['wall']}"
                          f" (D5 vacuum: {c['vacuum']})", flush=True)
    main = {k[0]: v for k, v in windows.items() if k[1] == 'main'}
    okR = main.get('R') is not None and main['R']['width'] >= 0.005
    all5 = all(main.get(c) is not None and main[c]['width'] >= 0.005 for c in ('R', 'M1', 'M2', 'W', 'A'))
    if all5:
        verdict = 'PASS-ROBUST'
    elif okR:
        verdict = 'PASS (failing: ' + ', '.join(c for c in ('M1', 'M2', 'W', 'A') if not (main.get(c) and main[c]['width'] >= 0.005)) + ')'
    else:
        r107 = results[('R', 'main')][KAP_REF]
        if not r107.get('tuned') or not r107['tune']['vacuum']:
            verdict = 'FAIL (c) or (a): D5 not a vacuum at kappa_ref'
        else:
            verdict = 'FAIL (b): D5 not the global minimum at kappa_ref'
    OUT['verdict'] = verdict
    check('Q2 a window of width >= 0.005 at R', okR, main.get('R'))
    print(f'\nVERDICT (frozen rule): {verdict}', flush=True)


def main():
    RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
    q1_only = '--q1-only' in sys.argv
    OUT = {'meta': dict(protocol='E2E_FROZEN.txt', run=RUN, q1_only=q1_only, b=EC.B, yM=EC.YM, g=EC.G_COUP), 'checks': []}
    JS = HERE/f"e2e_{'dev' if q1_only else 'run'}{RUN}.json"
    t0 = time.time()

    def dump():
        JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')

    def check(name, ok, detail=''):
        OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
        print(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail), flush=True)
        dump()
    run_Q1(check, OUT)
    dump()
    q1_ok = all(c['ok'] for c in OUT['checks'])
    if not q1_ok:
        OUT['verdict'] = 'VALIDATION-FAILED'
        print('\nVALIDATION-FAILED: Q2 not run', flush=True)
        dump()
        return
    if q1_only:
        print('\nQ1 only (development run): stop', flush=True)
        return
    run_window_scans(check, OUT)
    dump()
    print(f"\n{sum(c['ok'] for c in OUT['checks'])}/{len(OUT['checks'])} checks passed; total {round(time.time() - t0)} s",
          flush=True)


if __name__ == '__main__':
    main()
