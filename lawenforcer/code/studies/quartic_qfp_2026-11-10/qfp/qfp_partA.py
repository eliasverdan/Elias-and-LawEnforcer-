"""Test QFP Part A: zeros of the one-loop quartic beta function at fixed gauge and Yukawa couplings, their
stability, and a flow search for attractors (protocol s.3), with controls K-J, K-inv, K-res (s.7).
Usage: python qfp_partA.py <point>        point in P1, P2, P3, P4, P0   -> partA_<point>.json
       python qfp_partA.py scan            the f_max scan (reduced)       -> partA_scan.json"""
import sys, json, time
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
from qfp_lib import QFP, POINTS, HERE

sys.stdout.reconfigure(encoding='utf-8')
q = QFP(); nN = q.nN


def control_KJ():
    g, fam = q.couplings('P1'); s, d = q.system(g, fam)
    rng = np.random.default_rng(11); c = 0.1 * nN * rng.normal(size=q.K) / np.sqrt(q.K)
    Ja = q.J(c, d); h = 1e-6 * nN; Jn = np.zeros_like(Ja)
    for k in range(q.K):
        e = np.zeros(q.K); e[k] = h
        Jn[:, k] = (q.Feng(c + e, g, fam) - q.Feng(c - e, g, fam)) / (2 * h)
    err = float(np.abs(Ja - Jn).max() / np.abs(Jn).max())
    errF = float(np.linalg.norm(q.F(c, s, d) - q.Feng(c, g, fam)) / np.linalg.norm(q.Feng(c, g, fam)))
    print(f'K-J: Jacobian against finite differences, relative error {err:.2e}; F formula against the engine {errF:.2e}: '
          f"{'PASS' if err < 1e-6 and errF < 1e-9 else 'FAIL'}", flush=True)
    return err < 1e-6 and errF < 1e-9


def draw(rng, dim):
    v = rng.normal(size=dim); v /= np.linalg.norm(v)
    return nN * 10 ** rng.uniform(-3.0, 0.5) * v


def solve_point(name, pidx, nstarts, nflows, spaces, flowspaces):
    g, fam = q.couplings(name); s, d = q.system(g, fam); ns = float(np.linalg.norm(s))
    out = dict(point=name, g=g, fam=fam, s_norm=ns, s_over_cN=ns / nN, d_min=float(d.min()), d_max=float(d.max()), W={})
    print(f'{name}: g {g}, f {[round(x["f"], 4) for x in fam]}, y {[round(x["y"], 4) for x in fam]}; |s| {ns:.4e}, d in [{d.min():.3f}, {d.max():.3f}]', flush=True)
    for W in spaces:
        Q = q.Q[W]; dim = Q.shape[1]; FW, JW, res_s, res_d = q.reduced(W, s, d)
        inv = res_s < 1e-9 and res_d < 1e-9
        rec = dict(dim=dim, K_inv=dict(res_s=res_s, res_d=res_d, ok=bool(inv)))
        out['W'][W] = rec
        if not inv:
            print(f'  {W}: K-inv FAILS (s {res_s:.1e}, d {res_d:.1e}); subspace dropped at this point', flush=True)
            continue
        acc = lambda x: np.linalg.norm(FW(x)) <= 1e-9 * (ns + np.linalg.norm(x))
        zeros = []; hits = []
        def add(x, src):
            for i, z in enumerate(zeros):
                if np.linalg.norm(x - z) <= 1e-6 * (np.linalg.norm(x) + np.linalg.norm(z)):
                    hits[i][src] += 1; return
            zeros.append(x); hits.append({'A1': 0, 'A3': 0}); hits[-1][src] += 1
        def polish(x0):
            r = root(FW, x0, jac=JW, method='hybr', tol=1e-13)
            r2 = root(FW, r.x, jac=JW, method='lm', tol=1e-15)
            return r2.x
        seed = 20261110 + 10 * pidx + {'E0': 0, 'E': 1, 'F': 2}[W]
        rng = np.random.default_rng(seed); t0 = time.time(); nconv = 0
        for k in range(nstarts):                                            # A1
            x = polish(draw(rng, dim))
            if acc(x):
                nconv += 1; add(x, 'A1')
        rec['A1'] = dict(starts=nstarts, converged=nconv, sec=round(time.time() - t0, 1))
        if W in flowspaces:                                                 # A3
            rng = np.random.default_rng(seed + 5); t0 = time.time(); cnt = {'CONVERGED': 0, 'RUNAWAY': 0, 'UNCONVERGED': 0}
            cap = lambda sg, x: np.linalg.norm(x) - 1e3 * nN
            cap.terminal = True
            for k in range(nflows):
                x0 = draw(rng, dim)
                sol = solve_ivp(lambda sg, x: -FW(x), (0.0, 20.0), x0, method='LSODA', rtol=1e-9, atol=1e-12 * nN, events=cap,
                                jac=lambda sg, x: -JW(x))
                xe = sol.y[:, -1]
                if sol.status == 1:
                    cnt['RUNAWAY'] += 1
                elif np.linalg.norm(FW(xe)) <= 1e-8 * (ns + np.linalg.norm(xe)):
                    cnt['CONVERGED'] += 1; xp = polish(xe)
                    add(xp if acc(xp) else xe, 'A3')
                else:
                    cnt['UNCONVERGED'] += 1
            rec['A3'] = dict(flows=nflows, **cnt, sec=round(time.time() - t0, 1))
        zs = []
        for x, h in zip(zeros, hits):
            c = Q @ x; st = q.stability(c, d, W)
            st_all = {V: q.stability(c, d, V) for V in ('E0', 'E', 'F')}
            rng2 = np.random.default_rng(1234); refound = 0                  # K-res
            for _ in range(2):
                x2 = polish(x * (1 + 1e-3 * rng2.normal(size=dim)))
                refound += int(np.linalg.norm(x2 - x) <= 1e-6 * 2 * np.linalg.norm(x))
            inE = bool(np.linalg.norm(q.u.PT @ c - c) <= 1e-8 * np.linalg.norm(c))
            zs.append(dict(c=c.tolist(), hits=h, in_E=inE, norm_over_cN=float(np.linalg.norm(c) / nN), ang_y_cN=q.u.ang_y(c, q.cN) if np.linalg.norm(c) > 0 else None,
                           residual=float(np.linalg.norm(FW(x)) / (ns + np.linalg.norm(x))), K_res=refound,
                           n_unstable=st['n_unstable'], stable=st['stable'], min_re=st['min_re'], ev_re=st['ev_re'],
                           stable_in={V: st_all[V]['stable'] for V in st_all}, n_unstable_in={V: st_all[V]['n_unstable'] for V in st_all}))
        zs.sort(key=lambda z: (z['n_unstable'], z['norm_over_cN']))
        rec['zeros'] = zs
        hist = {}
        for z in zs:
            hist[z['n_unstable']] = hist.get(z['n_unstable'], 0) + 1
        print(f"  {W} (dim {dim}): A1 {rec['A1']}; A3 {rec.get('A3')}; distinct zeros {len(zs)}; infrared-stable in {W}: "
              f"{sum(z['stable'] for z in zs)}; zeros by number of unstable directions {dict(sorted(hist.items()))}; "
              f"K-res failures {sum(z['K_res'] < 2 for z in zs)}", flush=True)
        for z in zs[:6]:
            print(f"     hits {z['hits']} |c|/|cN| {z['norm_over_cN']:.4f} ang_y(cN) {z['ang_y_cN']:.3f} unstable {z['n_unstable']} "
                  f"(in E0/E/F: {z['n_unstable_in']['E0']}/{z['n_unstable_in']['E']}/{z['n_unstable_in']['F']}) min Re {z['min_re']:.3f} "
                  f"lowest ev {np.round(z['ev_re'][:4], 3)}", flush=True)
    return out


if sys.argv[1] == 'scan':
    res = []
    for fm in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2):
        res.append(solve_point(f'scan:{fm}', 20 + int(round(10 * fm)), 1000, 500, ('E',), ('E',)))
    json.dump(res, open(HERE / 'partA_scan.json', 'w'))
else:
    name = sys.argv[1]
    ns_ = int(sys.argv[2]) if len(sys.argv) > 2 else 4000; nf_ = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    if name == 'P1' and not control_KJ():
        print('VOID: K-J failed'); sys.exit(1)
    res = solve_point(name, POINTS.index(name), ns_, nf_, ('E0', 'E', 'F'), ('E', 'F'))
    stE = [z for W in res['W'] for z in res['W'][W].get('zeros', []) if z['in_E'] and z['stable_in']['E']]
    print(f"{name}: zeros infrared-stable in E (any search space): {len(stE)} -> {'ATTRACTOR' if stE else 'NO-ATTRACTOR'}")
    json.dump(res, open(HERE / f'partA_{name}.json', 'w'))
