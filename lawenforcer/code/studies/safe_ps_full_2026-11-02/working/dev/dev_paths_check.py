# development harness: run the A1/A2/A3 code paths on a content OUTSIDE the class K (B0 without Delta_L: 'DEV'),
# to catch crashes and time the workers. No test-set content is used.
import time, numpy as np
import spsf_groups as G
G.BASES['DEV'] = ['DR', 'Phi']
import spsf_run as RUN
t0 = time.time()
c = RUN.make(('DEV', ()))
out, D = RUN.lp_solve(c)
print('DEV LP:', {k: out[k] for k in ('status', 'z', 'certified', 'alpha0_certified')}, 'links', D['links'], round(time.time() - t0, 1), 's')
t1 = time.time()
r = RUN.a2_worker(('DEV', ()))
print('DEV A2: best', r['best'], 'nuv', len(r['nuv']), 'undecided', r['undecided'], 'time', round(r['time'], 1))
for rho, v in r['rho'].items():
    print('   rho', rho, {k: v[k] for k in v if k in ('active', 'closure', 'nsol', 'max_minL', 'x2', 'lemP', 'ratioR')})
t2 = time.time()
base, gi, sols = RUN.a3_worker(('DEV', 5))
print('DEV A3 point 5:', len(sols), 'solutions; max minL', max([s['minL'] for s in sols], default=None),
      'x2', max([s['x2'] for s in sols], default=0), 'lemP', max([s['lemP'] for s in sols], default=0), round(time.time() - t2, 1), 's')
