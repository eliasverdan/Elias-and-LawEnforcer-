"""Test B1T: summary of the tolerance runs (protocol s.5, s.6). Usage: python b1t_summary.py <set> [<set> ...]"""
import sys, json, glob
import numpy as np
from b1t_lib import B1T, SETS, HERE

sys.stdout.reconfigure(encoding='utf-8')
b = B1T().setup_metric(); u = b.u; emap = dict(b.directions()); names = b.names
K0 = json.load(open(HERE / 'controls.json'))['K0']
for name in sys.argv[1:]:
    rows = []
    for f in sorted(glob.glob(str(HERE / f'tol_{name}_w*.jsonl'))):
        rows += [json.loads(l) for l in open(f, encoding='utf-8') if l.strip()]
    lamN, fm, pat = SETS[name]; mu0 = K0[name]['mustar']
    ok = [r for r in rows if r['eps_star'] is not None and not r['above_10']]
    below = [r for r in rows if r['below_eps0']]; above = [r for r in rows if r['above_10']]
    es = np.array([r['eps_star'] for r in ok])
    print(f"== {name}: lambda_N {lamN:g}, ({fm}, {pat}); directions done {len(rows)} of 64; below eps_0: {len(below)}; above 10: {len(above)}")
    if not len(es):
        continue
    for grp, sel in (('unstable basis (+-e1..e18)', lambda d: d[1] == 'e' and int(d[2:]) <= b.n_un), ('weakly stable basis (+-e19, e20)', lambda d: d[1] == 'e' and int(d[2:]) > b.n_un),
                     ('random in the unstable space', lambda d: d[0] == 'r')):
        g = np.array([r['eps_star'] for r in ok if sel(r['dir'])])
        if len(g):
            print(f"   {grp}: n {len(g)}; eps* min {g.min():.3e}, median {np.median(g):.3e}, max {g.max():.3e}")
    rmin = min(ok, key=lambda r: r['eps_star'])
    print(f"   ALL: eps_min {es.min():.4e} (direction {rmin['dir']}), median {np.median(es):.3e}, max {es.max():.3e}; "
          f"at or above 1e-2: {int((es >= 1e-2).sum())} of {len(es)}; below 1e-3: {int((es < 1e-3).sum())}")
    hist = {}
    for r in ok:
        ff = r['first_fail']; key = ff['out'] if ff['out'] != 'NOT-D5' else f"{ff.get('label')} {ff.get('sig')}"
        hist[key] = hist.get(key, 0) + 1
    print('   first failure by kind:', dict(sorted(hist.items(), key=lambda z: -z[1])))
    mus = np.array([r['mustar_last_pass'] / mu0 for r in ok])
    print(f"   mu*/mu*(0) at the last pass: {mus.min():.3f} to {mus.max():.3f} (median {np.median(mus):.3f}); mu*(0) = {mu0:.4e} GeV")
    # V changes for the minimum direction at eps*
    e = emap[rmin['dir']]; c0 = b.start(lamN, e, rmin['eps_star']); cN = lamN * b.cN
    ratio = (u.LibI @ c0) / (u.LibI @ cN) - 1.0
    sp = {n: float(ratio[names.index(n)]) for n in ('D5_R', 'Sinv_R', 'S8_R', 'Phi_diag', 'Phi_up')}
    print(f"   minimum direction at eps*: V_c0/V_cN - 1 on special directions {{{', '.join(f'{k}: {v:+.3f}' for k, v in sp.items())}}}; "
          f"rms over the random library {np.sqrt((ratio[len(names):] ** 2).mean()):.4f}; Euclidean |delta c|/|cN| {np.linalg.norm(c0 - cN) / np.linalg.norm(cN):.4f}")
    worst = sorted(ok, key=lambda r: r['eps_star'])[:6]
    print('   six smallest:', [(r['dir'], float('%.3g' % r['eps_star']), r['first_fail']['out'], r['first_fail'].get('label')) for r in worst])
    if name == 'W':
        em = es.min(); word = 'B1T-REGION' if em >= 1e-2 else ('B1T-NARROW' if em >= 1e-4 else 'B1T-RAY')
        print(f'   VERDICT (frozen rule, s.6): {word}{" (INCOMPLETE)" if len(rows) < 64 or below else ""}')
