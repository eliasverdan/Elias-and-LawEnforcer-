"""glnt_search.py -- Test GL-NT: the K0 search (feasibility margin F of glnt_lib.k0_fast / k0_exact) at the CURRENT frame.
Used by glnt_k0.py (decisive, after the freeze) and by glnt_k0_control.py (machinery control at k = 1 in the record's
frame, before the freeze).  It only computes.

k0_search(card, job_idx, sizes, seeds): for every vt > 0 class and seed key: Sobol 2^m chart points (m = M_LOG2, +1 for
FREE cards); fast F; Nelder-Mead polish of -F from the NPOL best samples (no per-decade cap; initial simplex 0.05;
maxiter MAXITER; penalty 1e6 where F is not finite); exact evaluation (k0_exact) of the NEX best polished points per
class and seed, the NOVER best polished points over the classes of a seed, and the NFEAS fast-feasible Sobol samples
with the largest F per class and seed.  Seeds: seeds[key] + 10000 job_idx + 10 class.
"""
import math
import time
import traceback

import glnt_lib as L

B, S, np = L.B, L.S, L.np
DEFAULT_SIZES = dict(M_LOG2=15, NPOL=16, NEX=4, NOVER=8, NFEAS=4, MAXITER=600)


def polish_F(card, cls, u0, maxiter):
    periodic = card.periodic
    npen = [0]

    def to_cube(x):
        y = np.array(x, float)
        for kk, per in enumerate(periodic):
            y[kk] = y[kk] % 1.0 if per else min(max(y[kk], 0.0), 1.0 - 1e-12)
        return y

    def f(x):
        r = L.k0_fast(card, to_cube(x)[None], cls)['F'][0]
        if not np.isfinite(r):
            npen[0] += 1
            return 1e6
        return -r

    x0 = np.array(u0, float)
    sim = [x0]
    for kk in range(len(x0)):
        x = x0.copy()
        x[kk] = x[kk] + 0.05 if (periodic[kk] or x[kk] + 0.05 <= 1.0) else x[kk] - 0.05
        sim.append(x)
    res = B.minimize(f, x0, method='Nelder-Mead', options=dict(maxiter=maxiter, xatol=1e-5, fatol=1e-5,
                                                                initial_simplex=np.array(sim)))
    return to_cube(res.x), (-res.fun if res.fun < 1e5 else -np.inf), npen[0]


def k0_search(card, job_idx, seeds, sizes=None, classes=None, log=print, tag=''):
    sz = dict(DEFAULT_SIZES)
    sz.update(sizes or {})
    t0 = time.time()
    classes = classes if classes is not None else [c for c in card.classes if c[1] > 0]
    m = sz['M_LOG2'] + (1 if card.free_osc else 0)
    stats, exact, done = [], [], set()

    def do_exact(u, cls, how, sk, Ffast):
        key = (tuple(np.round(np.asarray(u, float), 12)), int(cls[0]))
        if key in done:
            return
        done.add(key)
        try:
            e = L.k0_exact(card, u, cls)
        except Exception:
            e = dict(u=list(map(float, u)), cls=int(cls[0]), error=traceback.format_exc().strip().splitlines()[-1],
                     F=-math.inf, fit=False)
        e.update(tag=how, seed_key=sk, F_fast=float(Ffast))
        exact.append(e)

    for sk in sorted(seeds):
        pol_seed = []
        for cls in classes:
            t1 = time.time()
            seed = seeds[sk] + 10000 * job_idx + 10 * cls[0]
            U = B.sobol_points(card.dim, m, seed)
            parts = [L.k0_fast(card, U[a:a + 8192], cls) for a in range(0, len(U), 8192)]
            F = np.concatenate([q['F'] for q in parts])
            fh = np.concatenate([q['f_hi'] for q in parts])
            fc = np.concatenate([q['f_cap'] for q in parts])
            ex = np.concatenate([q['exists'] for q in parts])
            fin = np.isfinite(F)
            half = len(U) // 2
            order = np.argsort(-np.where(fin, F, -np.inf))
            starts = [int(t) for t in order[:sz['NPOL']] if np.isfinite(F[t])]
            pol, npen = [], 0
            for t in starts:
                x, r, pn = polish_F(card, cls, U[t], sz['MAXITER'])
                npen += pn
                pol.append((r, x))
            pol.sort(key=lambda q: -q[0] if np.isfinite(q[0]) else np.inf)
            for r, x in pol[:sz['NEX']]:
                if np.isfinite(r):
                    do_exact(x, cls, 'polish', sk, r)
            pol_seed.extend((r, x, cls) for r, x in pol if np.isfinite(r))
            for t in [int(t) for t in order if np.isfinite(F[t]) and F[t] >= 0][:sz['NFEAS']]:
                do_exact(U[t], cls, 'sobol-feasible', sk, F[t])
            st = dict(seed_key=sk, seed=seed, cls=int(cls[0]), bits=list(cls[2]), n=len(U), n_exist=int(ex.sum()),
                      n_finite=int(fin.sum()), n_feasible_fast=int(np.sum(fin & (F >= 0))),
                      Fmax_all=float(np.max(np.where(fin, F, -np.inf))) if fin.any() else -math.inf,
                      Fmax_half=(float(np.max(np.where(fin[:half], F[:half], -np.inf))) if fin[:half].any()
                                 else -math.inf),
                      fhi_max=float(np.nanmax(np.where(fin, fh, np.nan))) if fin.any() else None,
                      fcap_max=float(np.nanmax(np.where(ex, fc, np.nan))) if ex.any() else None,
                      Fpol_max=float(max([q[0] for q in pol], default=-math.inf)), n_polished=len(pol),
                      n_penalised=npen, seconds=time.time() - t1)
            stats.append(st)
            log('  %s seed %s class %2d bits %s: n %d exist %d finite %d feasible(fast) %d | F max %.4f (half %.4f) '
                'polished %.4f | f_hi max %s f_cap max %s [%.0f s]'
                % (tag, sk, cls[0], cls[2], len(U), st['n_exist'], st['n_finite'], st['n_feasible_fast'],
                   st['Fmax_all'], st['Fmax_half'], st['Fpol_max'],
                   '%.3f' % st['fhi_max'] if st['fhi_max'] is not None else None,
                   '%.3f' % st['fcap_max'] if st['fcap_max'] is not None else None, st['seconds']))
        pol_seed.sort(key=lambda q: -q[0])
        for r, x, cls in pol_seed[:sz['NOVER']]:
            do_exact(x, cls, 'over', sk, r)
    fits = [e for e in exact if e.get('fit')]
    Fex = [e['F'] for e in exact if np.isfinite(e.get('F', -math.inf))]
    best = max(exact, key=lambda e: e.get('F', -math.inf)) if exact else None
    bests = {sk: max([e['F'] for e in exact if e['seed_key'] == sk], default=-math.inf) for sk in sorted(seeds)}
    vals = list(bests.values())
    diag = dict(seed_best=bests,
                seed_agreement=bool(len(vals) >= 2 and ((max(vals) - min(vals) <= 0.1) or max(vals) < -1)),
                prefix=bool(all((s['Fmax_all'] <= s['Fmax_half'] + 0.05) or s['Fmax_all'] < -1 for s in stats)))
    return dict(stats=stats, exact=exact, n_exact=len(exact), n_fits=len(fits),
                F_exact_max=max(Fex) if Fex else -math.inf, best=best, diagnostics=diag, seconds=time.time() - t0,
                sizes=sz)


# ======================================================================================================================
# the H3 search (used by glnt_h3.py after the freeze, and by glnt_h3_control.py at k = 1 in the record's frame before it)
# ======================================================================================================================
H3_SIZES = dict(M_LOG2=14, NPOL=8, NFIT=4, NSEARCH=8, NALL=12, MAXITER=400)


def polish_br(card, cls, u0, p, z, tabs, maxiter):
    """Nelder-Mead on log10 br_fast at a fixed (producer, z_p); penalty 1e6 where the K0 margin F < 0 or br is inf."""
    import glnt_fast as FZ
    periodic = card.periodic

    def to_cube(x):
        y = np.array(x, float)
        for kk, per in enumerate(periodic):
            y[kk] = y[kk] % 1.0 if per else min(max(y[kk], 0.0), 1.0 - 1e-12)
        return y

    def f(x):
        y = to_cube(x)[None]
        F = L.k0_fast(card, y, cls)['F']
        if not (np.isfinite(F[0]) and F[0] >= 0):
            return 1e6
        br, _, _ = FZ.br_fast(card, y, cls, tabs, z_list=(z,), producers=(p,), F=F)
        if not np.isfinite(br[0]):
            return 1e6
        return math.log10(max(br[0], 1e-12))

    x0 = np.array(u0, float)
    sim = [x0]
    for kk in range(len(x0)):
        x = x0.copy()
        x[kk] = x[kk] + 0.05 if (periodic[kk] or x[kk] + 0.05 <= 1.0) else x[kk] - 0.05
        sim.append(x)
    res = B.minimize(f, x0, method='Nelder-Mead', options=dict(maxiter=maxiter, xatol=1e-5, fatol=1e-4,
                                                                initial_simplex=np.array(sim)))
    return to_cube(res.x), res.fun


def exact_h3(card, u, cls, log=None, z_list=None):
    import glnt_engine as E
    pt = card.point(np.atleast_2d(np.asarray(u, float)), cls)
    spec = card.spec(pt, 0, cls)
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, spec, cls[2])
    if not P.get('exists') or not P.get('accepted'):
        return dict(rows=[], prepared=False)
    rows = E.h3_point(P, log=log) if z_list is None else E.h3_point(P, z_list=z_list, log=log)
    adm = [r for r in rows if r.get('admitted')]
    brs = [r['BR_adm'] for r in rows if 'BR_adm' in r and r.get('constraints_ok')]
    brq = [r['BR_req'] for r in rows if 'BR_req' in r and r.get('constraints_ok')]
    return dict(rows=rows, prepared=True, M=[float(x) for x in P['M']], n_admitted=len(adm),
                BR_adm_min=min(brs) if brs else math.inf, BR_req_min=min(brq) if brq else math.inf)


def h3_search(card, job_idx, k0_fits, seeds, tabs, sizes=None, classes=None, log=print, tag='', z_list=None):
    """1. the K0 fits ranked by br_fast; 2. per class and seed: Sobol, F, br_fast on F >= 0, polish of the NPOL best,
    re-score, keep exact fits (k0_exact); 3. exact H3 at the NFIT best K0 fits (every K0 fit if at most NALL) and the
    NSEARCH best confirmed search fits."""
    import glnt_fast as FZ
    sz = dict(H3_SIZES)
    sz.update(sizes or {})
    t0 = time.time()
    classes = classes if classes is not None else [c for c in card.classes if c[1] > 0]
    cmap = {c[0]: c for c in card.classes}
    ranked = []
    for e in k0_fits:
        cls = cmap[int(e['cls'])]
        u = np.asarray(e['u'], float)
        F = L.k0_fast(card, u[None], cls)['F']
        br, bp, bz = FZ.br_fast(card, u[None], cls, tabs, F=np.maximum(F, 0.0))
        ranked.append((float(br[0]), int(bp[0]), float(bz[0]), e))
    ranked.sort(key=lambda q: q[0])
    found, stats = [], []
    m = sz['M_LOG2'] + (1 if card.free_osc else 0)
    for sk in sorted(seeds):
        for cls in classes:
            t1 = time.time()
            seed = seeds[sk] + 10000 * job_idx + 10 * cls[0]
            U = B.sobol_points(card.dim, m, seed)
            F = np.concatenate([L.k0_fast(card, U[a:a + 8192], cls)['F'] for a in range(0, len(U), 8192)])
            feas = np.nonzero(np.isfinite(F) & (F >= 0))[0]
            st = dict(seed_key=sk, cls=int(cls[0]), n=len(U), n_feasible=int(len(feas)))
            if len(feas):
                br, bp, bz = FZ.br_fast(card, U[feas], cls, tabs, F=F[feas])
                order = np.argsort(br)
                st.update(br_min_sobol=float(br[order[0]]), n_br_finite=int(np.sum(np.isfinite(br))))
                for t in order[:sz['NPOL']]:
                    if not np.isfinite(br[t]):
                        continue
                    x, val = polish_br(card, cls, U[feas[t]], int(bp[t]), float(bz[t]), tabs, sz['MAXITER'])
                    Fx = L.k0_fast(card, x[None], cls)['F']
                    if not (np.isfinite(Fx[0]) and Fx[0] >= 0):
                        continue
                    b2, p2, z2 = FZ.br_fast(card, x[None], cls, tabs, F=Fx)
                    found.append((float(b2[0]), int(p2[0]), float(z2[0]), x, cls, sk))
            st['seconds'] = time.time() - t1
            stats.append(st)
            log('  %s seed %s class %2d: feasible %d ; br_fast min (Sobol) %s [%.0f s]'
                % (tag, sk, cls[0], st['n_feasible'], st.get('br_min_sobol'), st['seconds']))
    found.sort(key=lambda q: q[0])
    cand = []
    nk = len(ranked) if len(ranked) <= sz['NALL'] else sz['NFIT']
    for br, bp, bz, e in ranked[:nk]:
        cand.append(dict(src='K0 fit', u=e['u'], cls=int(e['cls']), br_fast=br, p_fast=bp, z_fast=bz, k0=e))
    nconf = 0
    for br, bp, bz, x, cls, sk in found:
        if nconf >= sz['NSEARCH']:
            break
        if not np.isfinite(br):
            continue
        e = L.k0_exact(card, x, cls)
        if not e.get('fit'):
            continue
        nconf += 1
        cand.append(dict(src='H3 search seed %s' % sk, u=list(map(float, x)), cls=int(cls[0]), br_fast=br, p_fast=bp,
                         z_fast=bz, k0=e))
    for c in cand:
        log('  exact H3: %s cls %d br_fast %.3e (p %d, z %s)' % (c['src'], c['cls'], c['br_fast'], c['p_fast'],
                                                               c['z_fast']))
        try:
            r = exact_h3(card, c['u'], cmap[c['cls']], log=log, z_list=z_list)
        except Exception:
            r = dict(error=traceback.format_exc().strip().splitlines()[-1], rows=[])
            log('    ERROR %s' % r['error'])
        c['h3'] = r
        if r.get('prepared'):
            log('    -> M %s ; admitted rows %d ; BR_adm min %.4e ; BR_req min %.4e'
                % (['%.3e' % x for x in r['M']], r['n_admitted'], r['BR_adm_min'], r['BR_req_min']))
    return dict(n_k0_fits=len(k0_fits), stats=stats, n_search_found=len(found), candidates=cand,
                seconds=time.time() - t0, sizes=sz)
