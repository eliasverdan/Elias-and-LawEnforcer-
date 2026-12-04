"""rr4_scan.py - the reduced-arena map of RR4 (PROTOCOL_RR4.txt s.3.5-3.8). Import-safe; main() runs a grid.

Usage: python -B rr4_scan.py <grid name: G1 | G2 | DEV> <output jsonl>
"""
import sys, json, time
import numpy as np
from scipy.integrate import solve_ivp
import rr4_engine as E

MR_GEV = 4.43e13
TOL = 1e-8


class Setup:
    """the three fitted models: full (D, E, Y), light with Y (D, Y), light without Y (D)."""
    def __init__(self, verbose=True):
        t0 = time.time()
        self.MF = E.build_model(['D', 'E', 'Y'], verbose=verbose)
        self.MLY = E.build_model(['D', 'Y'], verbose=verbose)
        self.ML0 = E.build_model(['D'], verbose=verbose)
        self.res = {k: {kk: float(vv) for kk, vv in m.res.items()} for k, m in
                    (('full', self.MF), ('lightY', self.MLY), ('light0', self.ML0))}
        self.sm = E.SphereMin()
        self.F0 = {n: E.fvec(v) for n, v in E.ORBITS.items()}
        if verbose:
            print(f'setup done in {time.time() - t0:.1f}s; worst residuals: '
                  + ', '.join(f"{k} {max(r.values()):.1e}" for k, r in self.res.items()), flush=True)


def _blow(t, y, K):
    return 30.0 - np.max(np.abs(y[:K]))


def integrate(flow, t0, t1, y0, rtol, atol):
    K = flow.K
    ev = lambda t, y: _blow(t, y, K)
    ev.terminal = True
    return solve_ivp(flow.rhs, [t0, t1], y0, method='RK45', dense_output=True, rtol=rtol, atol=atol, events=ev)


def run_point(S, p, rtol=1e-8, atol=1e-10, nrand=24, verbose=False):
    g2, yg, fg, nf, x, w20 = p['g2'], p['yg'], p['fg'], p['nf'], p['x'], p['w20']
    Ms = p.get('Ms', 5e17); sign = p.get('sign', +1); Yvar = p['Y']
    g = np.sqrt(g2); f = fg * g; y2 = (yg * g) ** 2
    Ltot = float(np.log((Ms / MR_GEV) ** 2))
    cos2 = 0.5 * (1 + sign * np.sqrt(x))
    dm2 = nf * f ** 2 / (8 * np.pi ** 2)                       # |dm^2| / M_s^2  (rc6d's convention)
    tH = float(np.clip(np.log(np.sqrt(x) / dm2), 0.0, Ltot))   # ln(M_s^2 / M_H^2), M_H^2 = |dm^2| / sqrt x
    MF = S.MF; ML = S.MLY if Yvar == 'b' else S.ML0
    KF, KL = MF.B.K, ML.B.K
    flowF, flowL = E.Flow(MF, nf), E.Flow(ML, nf)
    Lm = E.light_map(MF.B, ML.B, cos2)
    cF0 = E.boundary_full(MF.B, g2, y2, w20)
    out = dict(p=p, L=Ltot, tH=tH, cos2=float(cos2), flags=[])
    sol1 = sol2 = None
    t_end = Ltot
    yH = np.concatenate([cF0, [g, g, f]])
    if tH > 0:
        sol1 = integrate(flowF, 0.0, tH, yH, rtol, atol)
        yH = sol1.y[:, -1]
        if sol1.status == 1:
            t_end = float(sol1.t[-1]); out['flags'].append(f'stage-1 blow-up at t={t_end:.3f}')
    out['Y4_at_tH'] = float(yH[MF.B.index['|Y|^4']])
    out['g_at_tH'] = [float(yH[KF]), float(yH[KF + 1]), float(yH[KF + 2])]
    if tH < Ltot and t_end == Ltot:
        y0L = np.concatenate([Lm @ yH[:KF], [yH[KF], yH[KF + 1], yH[KF + 2] * np.sqrt(cos2)]])
        sol2 = integrate(flowL, tH, Ltot, y0L, rtol, atol)
        if sol2.status == 1:
            t_end = float(sol2.t[-1]); out['flags'].append(f'stage-2 blow-up at t={t_end:.3f}')
        yE = sol2.y[:, -1]
        out['g_at_end'] = [float(yE[KL]), float(yE[KL + 1]), float(yE[KL + 2])]
        if Yvar == 'b':
            out['Y4_at_end'] = float(yE[ML.B.index['|Y|^4']])
            out['YD_at_end'] = float(yE[ML.B.index['|Y|^2|D|^2']])
    out['t_end'] = t_end

    def c5(t):
        t = np.atleast_1d(np.asarray(t, float))
        res = np.zeros((len(t), 5))
        m1 = t <= tH
        if sol1 is not None and m1.any():
            res[m1] = (Lm @ sol1.sol(t[m1])[:KF])[:5].T
        elif m1.any():
            res[m1] = (Lm @ cF0)[:5]
        if sol2 is not None and (~m1).any():
            res[~m1] = sol2.sol(t[~m1])[:5].T
        return res

    out['c5_0'] = c5(0.0)[0].tolist()
    # Y^4 coupling: first time it is negative (stage 1; and stage 2 in variant Yb)
    T = np.linspace(0.0, t_end, 2001)
    y4 = np.full(len(T), np.nan)
    if sol1 is not None:
        m1 = T <= tH
        y4[m1] = sol1.sol(T[m1])[MF.B.index['|Y|^4']]
    if sol2 is not None and Yvar == 'b':
        m2 = T > tH
        y4[m2] = sol2.sol(T[m2])[ML.B.index['|Y|^4']]
    neg = np.where(y4 < -1e-12)[0]
    out['Y4_first_negative_t'] = float(T[neg[0]]) if len(neg) else None
    out['Y4_min'] = float(np.nanmin(y4)) if np.isfinite(y4).any() else None

    C5 = c5(T)
    pool_F = [S.F0[n] for n in S.F0]; pool_V = [E.ORBITS[n] for n in S.F0]; pool_N = list(S.F0)

    def pool_cross(Fm):
        lam = C5 @ np.array(Fm).T
        mp = lam.min(axis=1)
        idx = np.where(mp <= 0)[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        if i == 0:
            return 0.0
        lo, hi = T[i - 1], T[i]
        Fa = np.array(Fm)
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if (c5(mid)[0] @ Fa.T).min() <= 0:
                hi = mid
            else:
                lo = mid
        return float(hi)

    def first_cross_single(Fv):
        return pool_cross([Fv])

    niter = 0
    while True:
        niter += 1
        tp = pool_cross(pool_F)
        crossing = tp is not None
        tt = tp if crossing else t_end
        added = False
        for frac, nr in ((1.0, nrand), (2 / 3, nrand // 2), (1 / 3, nrand // 2)):
            if frac < 1 and tt <= 0:
                continue
            tq = tt * frac
            cq = c5(tq)[0]
            order = np.argsort(np.array(pool_F) @ cq)[:6]
            val, v = S.sm.minimise(cq, starts=[pool_V[i] for i in order], nrand=nr)
            thresh = -TOL if (crossing or frac < 1) else (np.array(pool_F) @ cq).min() - TOL
            if val < thresh:
                pool_F.append(E.fvec(v)); pool_V.append(v); pool_N.append(f'found{len(pool_F)}')
                added = True
                break
        if not added or niter >= 25:
            break
    if niter >= 25:
        out['flags'].append('cutting-plane search stopped at 25 iterations')
    out['niter'] = niter; out['crossing'] = bool(crossing); out['t_c'] = float(tt)
    out['mu_c_GeV'] = float(Ms * np.exp(-tt / 2))
    # the first direction: global minimiser at t_c (at t = 0.02 if t_c = 0: tree-flat set, most negative slope)
    t_id = tt if tt > 0 else min(0.02, t_end)
    cq = c5(t_id)[0]
    order = np.argsort(np.array(pool_F) @ cq)[:8]
    val, v = S.sm.minimise(cq, starts=[pool_V[i] for i in order], nrand=nrand)
    Fv = E.fvec(v)
    out['first'] = dict(value=val, t_identified=float(t_id), cartan=float(Fv[E.I_CARTAN]), fvec=Fv.tolist(),
                        VD=float(E.dterm(v)), stab=E.stabiliser_dim(v), isD5=bool(Fv[E.I_CARTAN] >= 1 - 1e-6))
    # nearest named orbit by f-vector
    dist = {n: float(np.linalg.norm(S.F0[n] - Fv)) for n in S.F0}
    nb = min(dist, key=dist.get)
    out['first']['nearest_named'] = nb; out['first']['nearest_dist'] = dist[nb]
    out['t_D5'] = first_cross_single(S.F0['D5'])
    out['lam_D5_end'] = float(c5(t_end)[0] @ S.F0['D5'])
    nonD5 = [Fm for Fm in pool_F if Fm[E.I_CARTAN] < 1 - 1e-3]
    out['t_nonD5_pool'] = pool_cross(nonD5)
    out['named_cross'] = {n: first_cross_single(S.F0[n]) for n in S.F0}
    # D5-first points: local minima at 1.1 t_c (protocol's 10 % margin)
    if out['first']['isD5']:
        tm = min(1.1 * tt, t_end) if crossing else t_end
        cq = c5(tm)[0]
        from scipy.optimize import minimize
        Cs = np.einsum('r,rij->ij', cq, E.PSYM)
        worst = None
        for k in range(48):
            v0 = S.sm._rand() if k >= len(pool_V) else pool_V[k] + 0.05 * S.sm._rand()
            v0 = v0 / np.linalg.norm(v0)
            r = minimize(S.sm._fun, np.concatenate([v0.real, v0.imag]), args=(Cs,), jac=True, method='L-BFGS-B',
                         options={'maxiter': 500, 'gtol': 1e-10, 'ftol': 1e-15})
            vv = r.x[:30] + 1j * r.x[30:]; vv = vv / np.linalg.norm(vv)
            Fm = E.fvec(vv)
            if Fm[E.I_CARTAN] < 0.99 and (worst is None or r.fun < worst[0]):
                worst = (float(r.fun), Fm.tolist(), float(E.dterm(vv)), E.stabiliser_dim(vv))
        out['margin_check'] = dict(t=float(tm), best_nonD5_local_min=worst, lam_D5=float(cq @ S.F0['D5']))
        if crossing:
            out['robust_10pct'] = bool(worst is None or worst[0] > 0)
        else:
            out['robust_10pct'] = bool(worst is None or worst[0] > 1.1 * float(cq @ S.F0['D5']))
    out['maxabs_c_end'] = float(np.max(np.abs(C5[-1])))
    return out


def grid(name):
    pts = []
    if name == 'G1':
        for fg, nf in ((1.0, 3), (1.633, 3), (2.83, 1)):
            for Y in ('a', 'b'):
                for w20 in (0.0, 1.0):
                    for x in (1.0, 0.6, 0.3, 0.2, 0.1, 0.05, 0.02):
                        for yg in (0.0, 0.5, 0.75, 1.07, 1.5, 2.0, 3.0):
                            pts.append(dict(g2=0.5, yg=yg, fg=fg, nf=nf, x=x, w20=w20, Y=Y))
    elif name == 'G2':
        for var in (dict(g2=0.3), dict(g2=0.7), dict(g2=0.5, Ms=1e17), dict(g2=0.5, sign=-1)):
            for w20 in (0.0, 1.0):
                for x in (0.3, 0.1, 0.05, 0.02):
                    for yg in (0.75, 1.07, 2.0):
                        q = dict(g2=0.5, yg=yg, fg=1.0, nf=3, x=x, w20=w20, Y='a'); q.update(var)
                        pts.append(q)
    elif name == 'DEV':
        pts = [dict(g2=0.5, yg=1.07, fg=1.0, nf=3, x=0.1, w20=0.0, Y='a'),
               dict(g2=0.5, yg=1.07, fg=1.0, nf=3, x=0.1, w20=0.0, Y='b'),
               dict(g2=0.5, yg=0.0, fg=1.0, nf=3, x=1.0, w20=0.0, Y='a')]
    return pts


def main():
    name, outp = sys.argv[1], sys.argv[2]
    S = Setup()
    pts = grid(name)
    t0 = time.time()
    with open(outp, 'w') as fh:
        fh.write(json.dumps(dict(setup_residuals=S.res, grid=name, npoints=len(pts))) + '\n')
        for i, p in enumerate(pts):
            t1 = time.time()
            try:
                r = run_point(S, p)
            except Exception as ex:            # keep the failure with its reason
                r = dict(p=p, error=repr(ex))
            r['seconds'] = time.time() - t1
            fh.write(json.dumps(r) + '\n'); fh.flush()
            if 'error' in r:
                print(f"[{i + 1}/{len(pts)}] {p} ERROR {r['error']}", flush=True)
            else:
                fr = r['first']
                print(f"[{i + 1}/{len(pts)}] f/g {p['fg']} nf {p['nf']} Y{p['Y']} w20 {p['w20']} x {p['x']} y/g {p['yg']}"
                      f"{' ' + str({k: p[k] for k in p if k in ('Ms', 'sign')}) if ('Ms' in p or 'sign' in p) else ''}"
                      f" g2 {p['g2']}: t_c {r['t_c']:.3f} ({'cross' if r['crossing'] else 'none'}) first "
                      f"{'D5' if fr['isD5'] else 'not-D5'} near {fr['nearest_named']} ({fr['nearest_dist']:.3f}) "
                      f"VD {fr['VD']:.3f} stab {fr['stab']} tD5 {r['t_D5']} Y4neg {r['Y4_first_negative_t']} "
                      f"{r['flags']} {r['seconds']:.1f}s", flush=True)
    print(f'grid {name} done: {len(pts)} points in {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
