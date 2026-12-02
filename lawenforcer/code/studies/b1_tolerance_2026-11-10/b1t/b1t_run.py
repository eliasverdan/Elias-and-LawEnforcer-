"""Test B1T: tolerance of the shape-neutral start along 64 directions (protocol s.3-5, s.7).
Usage: python b1t_run.py controls                 K-M and K-0  -> controls.json
       python b1t_run.py tol <set> <worker> <nworkers>   set in W, L0.1, L0.3, L3, L30, L1e4, V  -> tol_<set>_w<k>.jsonl
       python b1t_run.py mono                     R-mono at W (needs tol_W_*)   -> mono_W.json
       python b1t_run.py kfull                    K-full at W (needs tol_W_*)   -> kfull_W.json"""
import sys, json, time, math, glob
import numpy as np
from b1t_lib import B1T, SETS, HERE, LB, MR

sys.stdout.reconfigure(encoding='utf-8')
mode = sys.argv[1]
b = B1T().setup_metric(); u = b.u
DIRS = b.directions()


def load_tol(name):
    rows = []
    for f in sorted(glob.glob(str(HERE / f'tol_{name}_w*.jsonl'))):
        rows += [json.loads(l) for l in open(f, encoding='utf-8') if l.strip()]
    return {r['dir']: r for r in rows}


if mode == 'controls':
    ok_M = (b.M_eigs[0] > 0 and b.sv[1] >= 1e6 * max(b.sv[0], 1e-300) and b.sym_res < 1e-9 and b.n_un == 18 and b.n_st == 2
            and abs(b.lam.max() - 2.0) < 1e-8)
    print(f'K-M: M eigenvalues {b.M_eigs[0]:.3e} to {b.M_eigs[-1]:.3e}; singular values of the conditions {b.sv[0]:.2e}, {b.sv[1]:.2e}, {b.sv[2]:.2e}; '
          f'symmetry residual {b.sym_res:.1e}; M.L asymmetry {b.S_asym:.1e}; spectrum at cN in E: 24/272 x {b.n_un}, 288/272 x {b.n_st}, '
          f'largest {b.lam.max():.10f}; |cN|_M {b.nNM:.6g}: {"PASS" if ok_M else "FAIL"}', flush=True)
    np.savez(HERE / 'metric_and_directions.npz', M=b.M, basis=np.array(b.basis), dirs=np.array([e for _, e in DIRS]), names=np.array([n for n, _ in DIRS]),
             lam=b.lam)
    res = dict(K_M=bool(ok_M), K0={})
    rng = np.random.default_rng(1)
    for name, (lamN, fm, pat) in SETS.items():
        t0 = time.time(); o = b.outcome(lamN, DIRS[0][1], 0.0, fm, pat, [], rng)
        res['K0'][name] = {k: v for k, v in o.items() if k != 'cert'}
        print(f"K-0 {name} (lambda_N {lamN:g}, ({fm}, {pat})): {o['out']} mu* {o.get('mustar')} x_D5 {o.get('xD5')} sec {time.time() - t0:.1f}", flush=True)
    json.dump(res, open(HERE / 'controls.json', 'w'))
    sys.exit(0)

if mode == 'tol':
    name = sys.argv[2]; worker = int(sys.argv[3]); nw = int(sys.argv[4]); lamN, fm, pat = SETS[name]
    eps0 = 1e-9 if name == 'L1e4' else 1e-6
    fp = HERE / f'tol_{name}_w{worker}.jsonl'; done = set()
    if fp.exists():
        done = {json.loads(l)['dir'] for l in open(fp, encoding='utf-8') if l.strip()}
    fout = open(fp, 'a', encoding='utf-8'); carried = []; rng = np.random.default_rng(900 + worker)
    for j, (dn, e) in enumerate(DIRS):
        if j % nw != worker or dn in done:
            continue
        t0 = time.time(); trail = []; lo = None; hi = None
        # D1 (a): for lambda_N <= 30 the scan starts at 1e-4; if that fails it restarts at the frozen eps_0 = 1e-6.
        eps = eps0 if name == 'L1e4' else 1e-4
        while eps <= 10.0 * (1 + 1e-9):
            o = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o))
            if o['out'] == 'D5-FIRST':
                lo = (eps, o); eps *= 10.0
            elif lo is None and eps > eps0 * (1 + 1e-9):
                top = eps; eps = eps0; hi_top = (top, o); found = False
                while eps < top * (1 - 1e-9):
                    o2 = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o2))
                    if o2['out'] == 'D5-FIRST':
                        lo = (eps, o2); eps *= 10.0
                    else:
                        hi = (eps, o2); found = True; break
                if not found:
                    hi = hi_top
                break
            else:
                hi = (eps, o); break
        if lo is not None and hi is not None:
            a, c = math.log(lo[0]), math.log(hi[0])
            for _ in range(3):                                                  # D1 (b): three bisections, not five
                mid = math.exp(0.5 * (a + c)); o = b.outcome(lamN, e, mid, fm, pat, carried, rng); trail.append((mid, o))
                if o['out'] == 'D5-FIRST':
                    a = math.log(mid); lo = (mid, o)
                else:
                    c = math.log(mid); hi = (mid, o)
        rec = dict(set=name, dir=dn, j=j, eps_star=(lo[0] if lo else None), below_eps0=(lo is None), above_10=(hi is None),
                   mustar_last_pass=(lo[1].get('mustar') if lo else None), first_fail=(None if hi is None else dict(eps=hi[0], **{k: v for k, v in hi[1].items() if k != 'cert'})),
                   cert=(None if hi is None else hi[1].get('cert')), trail=[(x, o['out']) for x, o in trail], sec=round(time.time() - t0, 1))
        fout.write(json.dumps(rec) + '\n'); fout.flush()
        print(f"{name} {dn}: eps* {rec['eps_star']} first fail {None if hi is None else (hi[1]['out'], hi[1].get('label'), hi[1].get('sig'))} "
              f"mu* {rec['mustar_last_pass']} runs {len(trail)} sec {rec['sec']}", flush=True)
    print('worker', worker, 'done'); sys.exit(0)

T = load_tol('W'); lamN, fm, pat = SETS['W']; emap = dict(DIRS)
order = sorted([r for r in T.values() if r['eps_star']], key=lambda r: r['eps_star'])
rng = np.random.default_rng(7)
if mode == 'mono':
    out = []
    for r in order[:6]:
        es = r['eps_star']; grid = np.geomspace(es / 30, es * 30, 25); carried = []
        if r['cert']:
            carried.append(np.array(r['cert']))
        seq = [b.outcome(lamN, emap[r['dir']], float(x), fm, pat, carried, rng)['out'] for x in grid]
        passes = [s == 'D5-FIRST' for s in seq]; first_fail = passes.index(False) if False in passes else len(passes)
        interval = not any(passes[first_fail:])
        out.append(dict(dir=r['dir'], eps_star=es, grid=[float(x) for x in grid], outcomes=seq, interval=bool(interval)))
        print(f"mono {r['dir']}: eps* {es:.3e}; passes {sum(passes)} of 25; the passing set is an interval from below: {interval}; "
              f"pattern {''.join('P' if p else 'f' for p in passes)}", flush=True)
    json.dump(out, open(HERE / 'mono_W.json', 'w'))
if mode == 'kfull':
    from iru_partB import Searcher
    S = Searcher(u, np.random.default_rng(11)); out = []; ndis = 0
    for r in order[:3] + order[-3:]:
        for fac, expect in ((1 / 1.5, True), (1.5, False)):
            eps = r['eps_star'] * fac; c0 = b.start(lamN, emap[r['dir']], eps); t0 = time.time()
            if (u.LibI @ c0).min() <= 0:
                lab = 'UNBOUNDED-START'
            else:
                sol, L = b.flow(c0, fm, pat); xend = float(sol.t[-1])
                ex = S.exit_checked(lambda x: sol.sol(x), np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 200)])), back=0.01, rel=True)
                lab = 'NO-EXIT' if ex is None else '%s %s' % u.label(ex['x'])[:2]
            agree = (lab.startswith('D5')) == expect; ndis += (not agree)
            out.append(dict(dir=r['dir'], eps=eps, expect_D5=expect, full_label=lab, agree=bool(agree)))
            print(f"K-full {r['dir']} eps {eps:.3e} (eps* x {fac:.3f}): full search {lab}; expected {'D5' if expect else 'not D5'}: "
                  f"{'agree' if agree else 'DISAGREE'}; sec {time.time() - t0:.0f}", flush=True)
    print(f'K-full: {ndis} disagreements of {len(out)}')
    json.dump(out, open(HERE / 'kfull_W.json', 'w'))
