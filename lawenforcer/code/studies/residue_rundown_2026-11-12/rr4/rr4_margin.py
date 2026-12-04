"""rr4_margin.py - the margin of every D5-first point of the scan, by class of competitor (post-scan analysis).

Why: the scan's pool (deviation D2) holds three kinds of directions: the 7 named orbits; 14 "seed" minimisers of
random linear functionals (put in to speed the search; they are not minima of any potential of the model); and the
minimisers the search itself found at crossings. The frozen rule (protocol s.4) compares D5 with "the pool's best
non-D5 direction", the pool of s.3.7 being the named orbits and the minimisers found. A direction that is not a
local minimum of the running quartic on the sphere always exists arbitrarily close to D5 in crossing time, so the
class matters. This script reruns each D5-first point and reports, per point:
  m_named  = margin against the best named non-D5 orbit;
  m_found  = margin against the best of (named + minimisers found by the search, seeds excluded): the frozen rule;
  m_seeded = margin against the best of the whole seeded pool with Cartan weight < 0.99 (the scan's column);
  locmin   = whether any non-D5 LOCAL MINIMUM has a negative quartic at 1.1 t_c (36 starts): the rule's intent;
  and what the binding seeded direction is (Cartan weight, V_D, stabiliser, whether it is a local minimum).
Usage: python -B rr4_margin.py <scan jsonl> [...]   (prints a table)
"""
import sys, json
import numpy as np
from scipy.optimize import minimize
import rr4_engine as E
import rr4_scan as R

paths = sys.argv[1:]
S = R.Setup(verbose=False, with_noY=any('YC' in p for p in paths))
NNAMED = 7; NSEED = len(S.pool_F)
print(f'pool: {NNAMED} named, {NSEED - NNAMED} seeds')
print('seed directions (Cartan weight, V_D, stabiliser, f-vector):')
for k in range(NNAMED, NSEED):
    v = S.pool_V[k]
    print(f"   s{k}: {S.pool_F[k][E.I_CARTAN]:.4f}  {E.dterm(v):.4f}  {E.stabiliser_dim(v)}  {np.round(S.pool_F[k], 4)}")


def first_cross(T, C5, Fa):
    lam = C5 @ np.atleast_2d(Fa).T
    t = np.full(lam.shape[1], np.inf)
    for j in range(lam.shape[1]):
        idx = np.where(lam[:, j] <= 0)[0]
        if len(idx):
            i = idx[0]
            if i == 0:
                t[j] = 0.0
            else:                                   # linear interpolation inside the grid step (2001 points)
                t[j] = T[i - 1] + (T[i] - T[i - 1]) * lam[i - 1, j] / (lam[i - 1, j] - lam[i, j])
    return t


def is_local_min(v, cq):
    Cs = np.einsum('r,rij->ij', cq, E.PSYM_S)
    r = minimize(S.sm._fun, np.concatenate([v.real, v.imag]), args=(Cs,), jac=True, method='L-BFGS-B',
                 options={'maxiter': 400, 'gtol': 1e-10, 'ftol': 1e-15})
    vv = r.x[:30] + 1j * r.x[30:]; vv = vv / np.linalg.norm(vv)
    return np.linalg.norm(E.fvec(vv) - E.fvec(v)) < 1e-4, E.fvec(vv)


for path in paths:
    rows = [json.loads(l) for l in open(path).read().splitlines()][1:]
    d5 = [r for r in rows if 'error' not in r and r['first']['isD5'] and (r['crossing'] or r['t_end'] >= r['L'] - 1e-9)]
    print('=' * 118)
    print(f'{path}: {len(d5)} D5-first points')
    print(' f/g nf Y w20    x  |y|/g  g2 extra |   t_c   mu_c(GeV) | m_named (who)   m_found   m_seeded (who: Cartan, V_D, '
          'locmin?) | negative non-D5 local min at 1.1 t_c')
    stats = []
    # pass 1: rerun the points at which the scan's pool grew, so that the minimisers the search found are in the pool
    prev = NSEED; grew = []
    for r0 in rows:
        if 'error' in r0:
            continue
        if r0["pool_size"] > prev:
            grew.append(r0['p'])
        prev = r0['pool_size']
    for p in grew:
        R.run_point(S, p)
    print(f'   pass 1: {len(grew)} points at which the scan pool grew were rerun; pool now {len(S.pool_F)} '
          f'({len(S.pool_F) - NSEED} found by the search)')
    # pass 2: rerun the D5-first points and keep their flows
    kept = []
    for r0 in d5:
        p = r0['p']
        r = R.run_point(S, p, keep=True)
        if not r['first']['isD5']:
            print(f"  {p}: rerun does not give D5 first (t_c {r['t_c']:.4f} vs {r0['t_c']:.4f}) - FLAG"); continue
        if abs(r['t_c'] - r0['t_c']) > 1e-6:
            print(f"  {p}: rerun t_c {r['t_c']:.6f} differs from the scan's {r0['t_c']:.6f} - FLAG")
        kept.append(r)
    print(f'   pass 2 done; final pool {len(S.pool_F)} ({len(S.pool_F) - NSEED} found by the search)')
    for r in kept:
        p = r['p']
        T, C5, tc = r['_T'], r['_C5'], r['t_c']
        Fall = np.array(S.pool_F)
        tx = first_cross(T, C5, Fall)
        cart = Fall[:, E.I_CARTAN]
        named = [k for k in range(1, NNAMED)]
        found = named + [k for k in range(NSEED, len(Fall)) if cart[k] < 0.99]
        seeded = [k for k in range(1, len(Fall)) if cart[k] < 0.99]
        def best(idx):
            k = min(idx, key=lambda q: tx[q])
            return k, tx[k]
        kn, tn = best(named); kf, tf = best(found); ks, ts = best(seeded)
        m = lambda t: (100 * (t - tc) / tc) if np.isfinite(t) and tc > 0 else float('inf')
        nm = list(S.F0)[kn]
        who = ('named ' + list(S.F0)[ks]) if ks < NNAMED else (f's{ks}' if ks < NSEED else f'found{ks}')
        loc = None
        if np.isfinite(ts):
            loc, _ = is_local_min(S.pool_V[ks], r['_c5'](min(ts * 1.0005 + 1e-6, r['t_end']))[0])
        mc = r['margin_check']; w = mc['best_nonD5_local_min']
        neg = (w is not None) and (w[0] <= 0)
        stats.append(dict(p=p, tc=tc, m_named=m(tn), m_found=m(tf), m_seeded=m(ts), neg=neg, crossing=r['crossing']))
        extra = ''.join(f"{a}={p[a]} " for a in ('Ms', 'sign') if a in p)
        print(f" {p['fg']:<5} {p['nf']} {p['Y']} {p['w20']:.0f}  {p['x']:5.2f} {p['yg']:5.2f}  {p['g2']} {extra:8s}| {tc:6.3f} "
              f"{r['mu_c_GeV']:.2e} | {m(tn):6.1f} % ({nm:11s}) {m(tf):6.1f} %  {m(ts):6.1f} % ({who}: "
              f"{cart[ks]:.3f}, {E.dterm(S.pool_V[ks]):.3f}, {'yes' if loc else 'no'}) | "
              + ('YES ' + f"lam {w[0]:+.5f} V_D {w[2]:.3f} stab {w[3]}" if neg else 'no'))
    json.dump(stats, open(path.replace('.jsonl', '_margins.json'), 'w'))
    if stats:
        n = len(stats)
        print(f"summary: {n} D5-first points; margin > 10 % against named: {sum(s['m_named'] > 10 for s in stats)}; against "
              f"named + found (frozen rule): {sum(s['m_found'] > 10 for s in stats)}; against the seeded pool: "
              f"{sum(s['m_seeded'] > 10 for s in stats)}; no negative non-D5 local minimum at 1.1 t_c: "
              f"{sum(not s['neg'] for s in stats)}")
        # pairs Ya / Yb
        def kk(p):
            return tuple(sorted((a, b) for a, b in p.items() if a != 'Y'))
        A = {kk(s['p']): s for s in stats if s['p']['Y'] == 'a'}; B = {kk(s['p']): s for s in stats if s['p']['Y'] == 'b'}
        both = [k for k in A if k in B]
        if B:
            print(f"   D5 first in both singlet variants: {len(both)} points; of these, frozen rule > 10 % in both: "
                  f"{sum(A[k]['m_found'] > 10 and B[k]['m_found'] > 10 for k in both)}; no negative non-D5 local minimum "
                  f"at 1.1 t_c in both: {sum((not A[k]['neg']) and (not B[k]['neg']) for k in both)}")
            rob = [k for k in both if A[k]['m_found'] > 10 and B[k]['m_found'] > 10 and not A[k]['neg'] and not B[k]['neg']]
            print(f"   robust by both tests in both variants: {len(rob)} points")
            for k in rob:
                d = dict(k)
                print(f"      f/g {d['fg']} n_f {d['nf']} w20 {d['w20']} x {d['x']} |y|/g {d['yg']}: t_c {A[k]['tc']:.3f} (Ya) "
                      f"{B[k]['tc']:.3f} (Yb); m_found {A[k]['m_found']:.1f} % / {B[k]['m_found']:.1f} %")
print('rr4_margin DONE')
