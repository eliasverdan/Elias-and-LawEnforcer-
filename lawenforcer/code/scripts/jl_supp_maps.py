"""jl_supp_maps.py -- supplementary check, NOT pre-registered as a decision (protocol rule 4: it cannot change a
verdict). Written after jl_J_run run 2, whose beta -20 % variant for L2 gave far fewer SM points (50) than the central
L2 map (177). It re-runs the four beta variants of J.2(a) at M^2 = 64 on the same grid, prints their maps, and records
at the SM points of the central L1 and L2 maps a saturation measure of the triplet, s_T = 2 lambda_T tau^2 / M^2
(the ratio of the triplet's quartic to its mass term; s_T << 1 means linear response, as in D1)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import jl_common as J
import math, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from jl_J_run import work


def say(*a):
    print(*a, flush=True)


if __name__ == '__main__':
    J.startup(__file__)
    ctrl = json.loads((J.RESULTS / 'jl_controls.json').read_text(encoding='utf-8'))
    L1a, L1b = J.lock_L1()
    L2a, L2b = J.lock_L2(ctrl['K-J6']['lam_s_mR'])
    LOCKS = {'L1': (L1a, L1b), 'L2': (L2a, L2b)}
    GRID = [0.2 * k for k in range(16)]
    tasks, keys = [], []
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        for tag, be2 in (('central', be), ('beta+20', 1.2 * be), ('beta-20', 0.8 * be)):
            for i, fa in enumerate(GRID):
                for j, ft in enumerate(GRID):
                    p = J.params(alpha=al, beta=be2, mA2=64.0, mT2=64.0, lA1=0.5, lT=0.5,
                                 muA=16 * math.sqrt(fa * lam0), muT=16 * math.sqrt(ft * lam0))
                    keys.append((L, tag, i, j))
                    tasks.append(('J', p, 7919 * len(keys) + 3, 8, False))
    t1 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=10) as ex:
        for key, r in zip(keys, ex.map(work, tasks, chunksize=8)):
            res[key] = r
    say('pool finished in %.0f s' % (time.time() - t1))
    out = {}
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        for tag, be2 in (('central', be), ('beta+20', 1.2 * be), ('beta-20', 0.8 * be)):
            say('\n%s %s (alpha = %.6f, beta = %.6f; grid in units of the central lambda0 = %.6f; D1 lower edge '
                'c_A + c_T > beta, EFT-bounded 0.75 c_A + 0.5 c_T < alpha + beta = %.6f):'
                % (L, tag, al, be2, lam0, al + be2))
            nsm = 0
            sT = []
            for i, fa in enumerate(GRID):
                row = ''
                for j, ft in enumerate(GRID):
                    r = res[(L, tag, i, j)]
                    ch = {'SM': 'S', 'SPREAD': 's', 'ANTI': 'a', 'NONE': 'n'}.get(r['cls'], 'o')
                    if r['amb']:
                        ch = '?'
                    row += ch
                    if r['cls'] == 'SM' and not r['amb']:
                        nsm += 1
                        sT.append(2 * 0.5 * r['tau'] ** 2 / 64.0)
                say('    c_A = %.1f  %s' % (fa, row))
            say('  SM points %d ; triplet saturation s_T on SM points: %s' %
                (nsm, ('[%.3f, %.3f], median %.3f' % (min(sT), max(sT), float(np.median(sT)))) if sT else '-'))
            out['%s|%s' % (L, tag)] = dict(n_SM=nsm, sT=(min(sT), max(sT), float(np.median(sT))) if sT else None,
                                           cls=[[res[(L, tag, i, j)]['cls'] for j in range(16)] for i in range(16)])
    J.save_json('jl_supp_maps.json', out)
