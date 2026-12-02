# Global multistart search on the sphere S^127 of W_c(n; t) = V4 + A - B ln c^2 (the RG-improved potential / phi^4 at
# phi = m_R e^t / c) at several field values ("nodes") per grid point.  min over (phi, n) of V_RG = min_phi phi^4 min_n W_c.
# usage: py -3.11 gsearch.py <tag> <first> <step>
import sys, time, pickle, numpy as np
import dlib as D, scanfull as S
from dlib import rge, MR
JOBS = []
for Lb in [1e16, 2.435e18, 1e17]:
    for lam in [0.001, 0.01, 1.0, 0.1, 0.03]:
        JOBS.append((Lb, lam, 'D', 0.3, '1'))
JOBS += [(1e16, 1.0, 'D', 0.5681, '1'), (1e16, 1.0, 'S', 1e-5, '1'), (3e16, 0.003, 'H', 0.5681, '1'), (1e18, 0.3, 'S', 0.5681, '1'), (3e17, 0.01, 'D', 0.5681, '1'),
         (1e16, 0.001, 'D', 0.3, '0.5'), (1e16, 0.01, 'D', 0.3, '0.5'), (1e16, 1.0, 'D', 0.5681, '0.5'), (2.435e18, 0.03, 'D', 0.3, '0.5'),
         (1e16, 0.003, 'D', 0.5681, '1'), (2.435e18, 0.003, 'S', 1e-5, '1'), (1e16, 0.3, 'H', 0.3, '1'), (1e16, 1.0, 'D', 0.3, '2'),
         (2.435e18, 1.0, 'D', 0.3, '0.5'), (1e16, 1.0, 'S', 1e-5, '0.5'), (1e16, 0.3, 'D', 0.3, '0.5'), (1e17, 1.0, 'D', 0.5681, '0.5')]

def starts_for(lib, rng, n_random, n_each, full=True):
    st = []
    idx = range(len(lib.names)) if full else [i for i, nm in enumerate(lib.names) if not nm.startswith('s:')]
    for i in idx: st.append(('lib:'+lib.names[i], D.unit(lib.X[i]+0.03*rng.normal(size=128)/np.sqrt(128))))
    if n_each:
        for nm, x in rge.structured_starts(rng, n_each): st.append((nm, D.unit(x+0.03*rng.normal(size=128)/np.sqrt(128))))
    for _ in range(n_random): st.append(('random', D.unit(rng.normal(size=128))))
    for _ in range(max(2, n_random//6)):
        x = np.zeros(128); x[:60] = rng.normal(size=60); st.append(('random R-only', D.unit(x)))
        x = np.zeros(128); x[:120] = rng.normal(size=120); st.append(('random R+L', D.unit(x)))
        x = np.zeros(128); x[120:] = rng.normal(size=8); x[:60] = 0.3*rng.normal(size=60); st.append(('random Phi+R', D.unit(x)))
    return st

def node_search(P, L, lib, rng, big=True, log=print):
    st = starts_for(lib, rng, 30 if big else 12, 1 if big else 0, full=big)
    res = []
    for nm, x0 in st:
        v, x, gn, nit = D.min_sphere(P, x0, L, maxiter=70, gtol=1e-8)
        res.append([v, nm, x, gn])
    res.sort(key=lambda r: r[0])
    # distinct candidates: cluster by value
    dist = []
    for r in res:
        if all(abs(r[0]-d[0]) > 2e-4*max(abs(r[0]), 1e-6) for d in dist): dist.append(r)
        if len(dist) >= 6: break
    for d in dist:
        v, x, gn, nit = D.min_sphere(P, d[2], L, maxiter=500, gtol=1e-10)
        d[0], d[2], d[3] = v, x, gn
    dist.sort(key=lambda r: r[0])
    fracD5 = np.mean([rge.is_D5(r[2], tol=3e-2) for r in res])
    return dist, fracD5, len(st)

def run_job(job, lib, log=print):
    Lb, lam, pat, fm, sch = job
    c = float(sch); L = np.log(c**2)
    o = S.analyse(Lb, lam, pat, fm, lib)
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-4.0)
    r3 = o['rg'][(sch, 'R3')]['imin']; tb = fl.tb
    r1p = o['rg'][(sch, 'R1p')]['imin']
    if lam >= 0.3 and np.isfinite(r1p['V_D5']): r3 = r1p      # use the D5 minimum inside the perturbative window (avoid the strong-coupling region near Lambda_b)
    lnD = r3['lnphi_D5'] if np.isfinite(r3['V_D5']) else None       # ln(phi_D5min/Lb), interior minimum (within 3 Lb)
    tp = o['t_pert'][sch]
    nodes = []
    if lnD is not None:
        for d, big in [(0.0, True), (-0.4, False), (0.3, False), (0.7, False), (1.3, False), (2.2, False)]:
            if lnD+d <= np.log(3.0): nodes.append((lnD+d, big, 'phi_D5min*e^%.1f' % d))
    nodes.append((0.0, True, 'phi=Lb'))
    if lnD is None or lnD > -0.7:
        for f in [1.5, 2.0, 3.0]: nodes.append((np.log(f), f == 3.0, 'phi=%.1fLb' % f))
    if np.isfinite(tp) and tp-np.log(c) < tb: nodes.append((tp-np.log(c)-tb-0.01, False, 'perturbative cut'))
    out = dict(job=job, mu_star=o['mu_star'], lnD=lnD, nodes=[], V_D5_R3=r3['V_D5'], t_pert=tp, tb=tb)
    rng = np.random.default_rng(1000+JOBS.index(job))
    seen = set()
    for lnp, big, label in sorted(nodes):
        key = round(lnp, 3)
        if key in seen: continue
        seen.add(key)
        t = lnp+tb+np.log(c)
        if t > o['t_hi'] or t < o['t_lo']:
            log("   node %-22s phi/Lb=%.4f skipped: scale outside the coupling window" % (label, np.exp(lnp))); continue
        t1 = time.time()
        P = D.QPot(fl.c(t), fl.u(t))
        Wlib = np.array([P.W_grad(x, L, grad=False) for x in lib.X])
        jl = int(np.argmin(Wlib)); WD5 = float(Wlib[np.where(lib.isD5)[0][0]])
        dist, fracD5, ns = node_search(P, L, lib, rng, big=big, log=log)
        best = dist[0]
        new = best[0] < Wlib[jl]-1e-6*max(abs(Wlib[jl]), 1e-5)
        nd = dict(label=label, lnphi=lnp, t=t, W_lib=float(Wlib[jl]), lib_dir=lib.names[jl], W_D5=WD5, fracD5=fracD5, nstarts=ns, new=bool(new),
                  minima=[(d[0], d[1], D.cls_str(d[2], fl.u(t)), d[2], d[3], bool(rge.is_D5(d[2], tol=3e-2))) for d in dist],
                  E=float(np.exp(4*lnp)*best[0]), lambar=float(4*(lib.mbar @ fl.c(t))))
        out['nodes'].append(nd)
        log("   node %-22s phi/Lb=%8.4f mu/Lb=%8.4f lambar=%.3f | %d starts, %.0f%% -> D5 | W_min=%.6e [%s]%s | W_D5=%.6e  W_lib=%.6e (%s) | E=phi^4 W_min=%.4e Lb^4 (D5 depth %.4e) [%.0fs]" % (
            label, np.exp(lnp), np.exp(t-tb), nd['lambar'], ns, 100*fracD5, best[0], 'D5' if nd['minima'][0][5] else 'non-D5', ' NEW (below library)' if new else '', WD5, Wlib[jl], lib.names[jl], nd['E'], r3['V_D5'], time.time()-t1))
        for d in nd['minima'][:4]:
            log("        W=%.6e |grad|=%.1e from '%s': %s" % (d[0], d[4], d[1], d[2]))
    return out

if __name__ == '__main__':
    tag = sys.argv[1]
    if sys.argv[2] == 'list':
        todo = [int(a) for a in sys.argv[3:]]; first = todo[0]
    else:
        first, step = int(sys.argv[2]), int(sys.argv[3]); todo = list(range(first, len(JOBS), step))
    lib = S.Library()
    outs = []
    for j in todo:
        t0 = time.time()
        print("=== job %d %s" % (j, JOBS[j]), flush=True)
        try:
            o = run_job(JOBS[j], lib, log=lambda s: print(s, flush=True))
            outs.append(o)
        except Exception as e:
            import traceback; traceback.print_exc(); print("   FAILED", repr(e), flush=True)
        print("   job time %.0fs" % (time.time()-t0), flush=True)
        pickle.dump(outs, open('gs_%s_%d.pkl' % (tag, first), 'wb'))
    print("DONE", flush=True)
