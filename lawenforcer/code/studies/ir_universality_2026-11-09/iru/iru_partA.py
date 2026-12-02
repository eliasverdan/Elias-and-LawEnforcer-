"""Test IRU Part A: fixed rays of the one-loop scalar flow, their stability, boundedness and minimisers.
Usage: python iru_partA.py solve <W>      (W in E0, E, F)  -> partA_<W>.json
       python iru_partA.py analyse <W>    (A3, A4 on the rays of partA_<W>.json; see D1 if restricted)"""
import sys, json, time
import numpy as np
from scipy.optimize import root
from iru_lib import IRU, A0, HERE

sys.stdout.reconfigure(encoding='utf-8')
mode, W = sys.argv[1], sys.argv[2]
u = IRU(); Q = u.Q[W]; d = Q.shape[1]
GW = np.einsum('mkl,mi,kj,lh->ijh', u.Gm, Q, Q, Q, optimize=True)
nN = np.linalg.norm(u.cN)
F = lambda x: 0.5 * np.einsum('ijh,j,h->i', GW, x, x) - A0 * x
J = lambda x: np.einsum('ijh,j->ih', GW, x) - A0 * np.eye(d)
out = HERE / f'partA_{W}.json'

if mode == 'solve':
    seed = 20261109 + {'E0': 0, 'E': 1, 'F': 2}[W]
    rng = np.random.default_rng(seed)
    sols = []; counts = []; nconv = 0; t0 = time.time()
    for k in range(4000):
        v = rng.normal(size=d); v /= np.linalg.norm(v)
        x0 = nN * np.exp(rng.normal()) * v
        r = root(F, x0, jac=J, method='hybr', tol=1e-13)
        r2 = root(F, r.x, jac=J, method='lm', tol=1e-15)
        c = Q @ r2.x
        if np.linalg.norm(c) < 1e-8 * nN:
            continue
        if np.linalg.norm(u.beta(c) - A0 * c) >= 1e-9 * np.linalg.norm(c):
            continue
        nconv += 1
        for i, c2 in enumerate(sols):
            if np.linalg.norm(c - c2) < 1e-6 * np.linalg.norm(c):
                counts[i] += 1; break
        else:
            sols.append(c); counts.append(1)
    print(f'{W}: dim {d}, starts 4000, converged to a nonzero ray {nconv}, distinct rays {len(sols)}, sec {time.time() - t0:.1f}')
    rays = []
    for c, cnt in zip(sols, counts):
        x = Q.T @ c
        ev = np.linalg.eigvals(np.einsum('ijh,j->ih', GW, x) / A0)
        ev = ev[np.argsort(ev.real)]
        i2 = int(np.argmin(np.abs(ev - 2.0)))
        tr = np.delete(ev, i2)
        rays.append(dict(c=c.tolist(), hits=cnt, norm_over_cN=float(np.linalg.norm(c) / nN),
                         ang_y_to_cN=u.ang_y(c, u.cN), m_ray=float(ev[i2].real),
                         m_transverse=[float(z.real) for z in tr], max_imag=float(np.abs(ev.imag).max()),
                         n_below_1=int((tr.real < 1 - 1e-6).sum()), n_above_1=int((tr.real > 1 + 1e-6).sum()),
                         n_marginal=int((np.abs(tr.real - 1) <= 1e-6).sum()),
                         stable_pos=bool((tr.real > 1 + 1e-6).all()), stable_neg=bool((tr.real < 1 - 1e-6).all())))
    rays.sort(key=lambda r: (r['n_below_1'], r['norm_over_cN']))
    json.dump(dict(W=W, dim=d, seed=seed, nconv=nconv, rays=rays), open(out, 'w'))
    print('rays by number of transverse eigenvalues below 1 (unstable directions of the rho>0 branch):')
    hist = {}
    for r in rays:
        hist[r['n_below_1']] = hist.get(r['n_below_1'], 0) + 1
    print(' ', dict(sorted(hist.items())))
    print('stable rho>0 rays:', sum(r['stable_pos'] for r in rays), '; stable rho<0 (runaway) rays:', sum(r['stable_neg'] for r in rays),
          '; marginal:', sum(r['n_marginal'] > 0 for r in rays))
    for r in rays[:12]:
        print('  hits %4d  |c|/|cN| %.4f  ang_y(cN) %.4f  below1 %2d  marg %d  lowest m %s' % (
            r['hits'], r['norm_over_cN'], r['ang_y_to_cN'], r['n_below_1'], r['n_marginal'], np.round(r['m_transverse'][:4], 4)))
    for r in rays:
        if r['stable_neg']:
            print('  RUNAWAY-STABLE hits %4d |c|/|cN| %.4f highest m %s' % (r['hits'], r['norm_over_cN'], np.round(r['m_transverse'][-3:], 4)))

if mode == 'analyse':
    D = json.load(open(out)); rays = D['rays']; rng = np.random.default_rng(777)
    sel = [i for i, r in enumerate(rays) if r['stable_pos'] or r['stable_neg'] or r['n_below_1'] <= 2 or r['ang_y_to_cN'] < 1e-6]
    only = '--all' not in sys.argv
    idx = sel if only else range(len(rays))
    print(f'{W}: analysing {len(list(idx))} of {len(rays)} rays (stable on either branch, at most 2 unstable directions, or cN)')
    for i in idx:
        r = rays[i]; c = np.array(r['c'])
        for sgn, key in ((1, 'pos'), (-1, 'neg')):
            pol = u.gmin(sgn * c, 64, rng)
            v0, x0 = pol[0]; lab, sig, info = u.label(x0)
            scale = np.abs(u.LibI @ c).mean()
            rec = dict(minV=float(v0), scale=float(scale), bounded=bool(v0 > 1e-9 * scale), label=lab, sig=sig,
                       info={k: info[k] for k in ('normR', 'normL', 'normP', 'stab', 'rankR', 'rankL')})
            if sgn == 1:
                others = {}
                for v, x in pol:
                    l2, s2, _ = u.label(x)
                    if (l2, s2) != (lab, sig) and (l2, s2) not in others:
                        others[(l2, s2)] = float(v)
                rec['others'] = sorted([(v, a, b) for (a, b), v in others.items()])[:4]
            r[key] = rec
        print('  ray %3d hits %4d below1 %2d stable_pos %s stable_neg %s | +c*: min %.4e bounded %s %s %s | -c*: min %.4e %s %s' % (
            i, r['hits'], r['n_below_1'], r['stable_pos'], r['stable_neg'], r['pos']['minV'], r['pos']['bounded'],
            r['pos']['label'], r['pos']['sig'], r['neg']['minV'], r['neg']['label'], r['neg']['sig']), flush=True)
        if r['pos'].get('others'):
            print('        next minima of +c*:', [(round(v, 6), a, b) for v, a, b in r['pos']['others']])
    json.dump(D, open(out, 'w'))
