"""GL-J0 control K-A: reproduce GL-HE's point A (M_WR, ORDER) and list the Delta_L spectrum there. No scan."""
import sys, json, math, time
import numpy as np
from gj_lib import GJ, clusters, HE
sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time(); g = GJ(); S = g.S
print('b_nonzero of A:', g.A['b_nonzero'], '| y, s:', g.y, g.s)
print('fields:', {nm: (g.sl[nm].start, g.sl[nm].stop) for nm in g.sl}, '| n', g.C.n, '| K', S.K)
print('RRLL-type neutral invariants:', g.rrll.tolist())
print('S attributes with parity/charge in the name:', [a for a in dir(S) if any(t in a.lower() for t in ('pm', 'par', 'pq', 'charge'))])
o = g.run(g.cA, nrand=16)
print({k: v for k, v in o.items() if not k.startswith('_') and k != 'L_eigs'})
print('A.json: MWR/mR', g.A['MWR_over_mR'], 'ORDER', g.A['ORDER'])
cl = clusters(np.array(o['L_eigs']))
print('Delta_L mass^2 / v^2 at D5 (value, multiplicity):', [(round(a, 6), n) for a, n in cl])
print('  as M/M_WR:', [(round(math.sqrt(max(a, 0)) * o['v_over_MWR'], 4), n) for a, n in cl])
print('sec', round(time.time() - t0, 1))
