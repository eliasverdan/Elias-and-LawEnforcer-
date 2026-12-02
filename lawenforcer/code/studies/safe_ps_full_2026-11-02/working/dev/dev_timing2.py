# timing of machinery (structures, FamilyRGE, reduced-form build) for the largest content; no LP, no search
import os
os.environ['OMP_NUM_THREADS'] = '1'
import time, numpy as np
import spsf_groups as G, spsf_rge as R
import spsf_run as RUN
spec = ('BSc', tuple((c, 2) for c in RUN.CLASSES))
t = time.time(); c = RUN.make(spec); S = G.structures(c); print('structures', len(S), round(time.time() - t, 1), 's', flush=True)
t = time.time(); fr = R.FamilyRGE(c, S); print('FamilyRGE', round(time.time() - t, 1), 's; chains', len(fr.chains), flush=True)
Eall = ['J' if st['sym'] == -1 else 'I' for st in S]
for rho in (1, 2):
    act = [k for k, st in enumerate(S) if c.N[st['r']] >= rho and c.N[st['s']] >= rho and not (st['sym'] == -1 and rho % 2)]
    t = time.time(); red = RUN.ReducedActive(fr, Eall, rho, act); print('reduced rho', rho, 'active', len(act), 'terms', red.c.size, round(time.time() - t, 1), 's', flush=True)
    y = np.random.default_rng(0).normal(size=len(act)) + 0j; a = np.array([.3, .3, .4])
    t = time.time()
    for _ in range(100): red.beta(y, a)
    t1 = time.time()
    for _ in range(20): red.jac(y, a)
    print('  beta eval', round((t1 - t) / 100 * 1e3, 2), 'ms; jac eval', round((time.time() - t1) / 20 * 1e3, 2), 'ms', flush=True)
