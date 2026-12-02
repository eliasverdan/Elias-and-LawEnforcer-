# Referee job Q3: is there a second root of the third-family fit at K1's accepted sAF? RG(a) along the amplitude with
# (y, s) solved at each a (own 2-d Newton on the engine's conditions y_fit = y, s_fit = s), other (y, s) starts at
# selected a, and my 3-d Newton from far starts.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import rg2_lib as RG2
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb = d3['final_boundary']
p = fb['p']; aK, yK, sK = fb['a'], fb['y'], fb['s']; sig = 1
bc = F3.complete(np.array(fb['bhat_src'], float), +1)
res = dict(job=JOBNAME, run=RUN, aK=aK, yK=yK, sK=sK, sAF=p['sAF'], rows=[], alt=[], far=[])
nev = [0]


def ev(a, y, s):
    nev[0] += 1
    lf, r = F3.fit_state(HE, R, p, bc, a, y, s, sig)
    return lf


def newton2(a, y0, s0, itmax=14, tol=1e-10):
    x = np.array([y0, s0], float)
    lf = ev(a, x[0], x[1])
    if lf is None:
        return None, 'inadmissible at start', 0
    r = np.array([lf['y'] - x[0], lf['s'] - x[1]])
    for it in range(itmax):
        if np.abs(r).max() < tol:
            return dict(y=float(x[0]), s=float(x[1]), RG=float(lf['RG']), tb=float(lf['tb']), d_Phi=float(lf['d'][0]),
                        gap=float(lf['gap']), lam_h=float(lf['lam_h']), Enorm=float(lf['Enorm'])), 'ok', it
        h = np.array([1e-5, 1e-6]); J = np.zeros((2, 2))
        for j in range(2):
            xp = x.copy(); xp[j] += h[j]; l2 = ev(a, xp[0], xp[1])
            if l2 is None:
                return None, 'inadmissible in the Jacobian', it
            J[:, j] = (np.array([l2['y'] - xp[0], l2['s'] - xp[1]]) - r) / h[j]
        dx = np.linalg.solve(J, -r)
        dx = dx / max(1.0, float(np.abs(dx / np.array([0.15, 0.004])).max()))
        lam = 1.0
        for _ in range(7):
            xn = x + lam * dx
            ln = ev(a, xn[0], xn[1]) if (0 < xn[0] < 3.5 and abs(xn[1]) < 3.5) else None
            if ln is not None:
                rn = np.array([ln['y'] - xn[0], ln['s'] - xn[1]])
                if np.abs(rn).max() < np.abs(r).max() * 1.0001:
                    break
            lam *= 0.5
        else:
            return None, 'no descent', it
        x, r, lf = xn, rn, ln
    return None, 'noconv', itmax


RG2.setting(d3['f_in'])
try:
    t0 = time.time()
    fr_dn = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2)
    fr_up = (1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0)
    for seq in (fr_dn, fr_up):
        y0, s0 = yK, sK
        for fr in seq:
            sol, why, its = newton2(fr * aK, y0, s0)
            row = dict(a_over_aK=fr, a=fr * aK, why=why, its=its)
            if sol is not None:
                row.update(sol); y0, s0 = sol['y'], sol['s']
            res['rows'].append(row)
            log(f"a/a_K1 {fr:5.2f} (a {fr * aK:.6f}): {why} after {its}: " + ('' if sol is None else
                f"y {sol['y']:.6f} s {sol['s']:.7f} RG {sol['RG']:+.6f} tan beta {sol['tb']:.5f} d_Phi {sol['d_Phi']:.5f} "
                f"gap {sol['gap']:.5f} |E| {sol['Enorm']:.5f}") + f' [{time.time() - t0:.0f} s, {nev[0]} evaluations]')
    rows = sorted([q for q in res['rows'] if 'RG' in q], key=lambda q: q['a'])
    sc = [(u['a_over_aK'], w['a_over_aK']) for u, w in zip(rows[:-1], rows[1:]) if u['RG'] * w['RG'] < 0]
    res['sign_changes_between'] = sc
    res['RG_monotonic'] = bool(all(w['RG'] > u['RG'] for u, w in zip(rows[:-1], rows[1:])) or
                               all(w['RG'] < u['RG'] for u, w in zip(rows[:-1], rows[1:])))
    log(f'RG(a) changes sign between a/a_K1 = {sc}; monotonic {res["RG_monotonic"]}')
    F3.dump(OUT / f'a04_rootscan_part_run{RUN}.json', res)
    # other (y, s) branches at fixed a
    for fr in (0.5, 1.0, 1.75, 3.0):
        for (y0, s0) in ((0.25, sK), (0.9, sK), (yK, 3 * sK), (yK, sK / 3), (1.5, 0.02)):
            sol, why, its = newton2(fr * aK, y0, s0)
            ent = dict(a_over_aK=fr, start=[y0, s0], why=why, its=its)
            if sol is not None:
                ent.update(sol)
            res['alt'].append(ent)
            log(f"alt start a/a_K1 {fr} (y0 {y0:.3f}, s0 {s0:.5f}): {why}: " + ('' if sol is None else
                f"y {sol['y']:.6f} s {sol['s']:.7f} RG {sol['RG']:+.6f}") + f' [{time.time() - t0:.0f} s]')
    # my 3-d Newton from far starts
    for (fa, y0, s0) in ((0.35, yK, sK), (1.8, yK, sK), (3.0, 0.6, 0.006), (1.0, 0.8, 0.004), (0.6, 0.35, 0.012)):
        x, ok, hist = F3.newton_own(HE, R, p, bc, sig, (fa * aK, y0, s0))
        ent = dict(start=[fa * aK, y0, s0], ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]), steps=len(hist),
                   rel=[float(x[0] / aK - 1), float(x[1] / yK - 1), float(x[2] / sK - 1)])
        res['far'].append(ent)
        log(f'3-d Newton from ({fa} a_K1, {y0:.3f}, {s0:.5f}): ok {ok} -> a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f}; '
            f'relative to K1 {ent["rel"]} [{time.time() - t0:.0f} s]')
finally:
    RG2.restore()
F3.dump(OUT / f'a04_rootscan_run{RUN}.json', res)
log('written')
