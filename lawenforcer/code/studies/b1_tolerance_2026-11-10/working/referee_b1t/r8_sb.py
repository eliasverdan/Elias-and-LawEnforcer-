"""Referee check 5: the comparison with GL-HS's "about 1e-6 in s_b" in GL-HS's own coordinate. At lambda_N = 1e4 (set L1e4)
the start is c = lambda_N (A^2 + P^2 + 2 s AP), s = 1 + ds (the portal multiplier of the bi-O(n) family; here O(120) x O(8),
no (15,2,2)). B1T's own outcome test; scan ds = +-1e-8, x10, ... then four bisections.
Usage: python r8_sb.py -> r8_sb.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, RH
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(certs=False); b = R.b; u = R.u; w = R.w
C = w.C; idx = {}
for nm, nc in C.fields:
    o = C.off[nm]; idx[nm] = np.arange(o, o + 2 * nc)
iA = np.concatenate([idx['R'], idx['L']]); iP = idx['P']
A = lambda p: 0.5 * (p[iA] @ p[iA]); P = lambda p: 0.5 * (p[iP] @ p[iP])
cAP = w.expand(lambda p: A(p) * P(p))
M = b.M; nN = b.nNM; basis = np.array(b.basis)
a = (basis @ M @ cAP) / nN; r = (cAP @ M @ b.cN) / nN ** 2
print(f'2 AP = {2 * r:.5f} cN + |cN|_M x (transverse, |a| = {2 * np.linalg.norm(a):.5f}; unstable part {2 * np.linalg.norm(a[:18]):.5f}, stable part {2 * np.linalg.norm(a[18:]):.5f})')
print('so a change ds of the portal multiplier is an M-departure eps = %.4f ds (to first order)' % (2 * np.linalg.norm(a) / (1 + 0)))
out = {}
for name in ('L1e4',):
    lamN, fm, pat = SETS[name]; rng = np.random.default_rng(3); carried = []
    for sgn in (+1, -1):
        def oc(ds):
            c0 = lamN * (b.cN + 2 * sgn * ds * cAP)
            # same code path as b1t_lib.outcome, with the start vector given directly
            e = (c0 / lamN - b.cN); n_ = math.sqrt(e @ M @ e); return b.outcome(lamN, e / n_, n_ / nN, fm, pat, carried, rng)
        t0 = time.time(); ds = 1e-8; lo = hi = None; trail = []
        while ds <= 1.0:
            o = oc(ds); trail.append((ds, o['out']))
            if o['out'] == 'D5-FIRST':
                lo = ds; ds *= 10
            else:
                hi = (ds, o); break
        if lo and hi:
            x, y = math.log(lo), math.log(hi[0])
            for _ in range(4):
                mid = math.exp(0.5 * (x + y)); o = oc(mid); trail.append((mid, o['out']))
                if o['out'] == 'D5-FIRST':
                    x = math.log(mid); lo = mid
                else:
                    y = math.log(mid); hi = (mid, o)
        out[f'{name} {sgn:+d}'] = dict(last_pass=lo, first_fail=None if hi is None else hi[0], fail=None if hi is None else f"{hi[1]['out']} {hi[1].get('label')} {hi[1].get('sig')}", trail=trail)
        print(f"{name} (lambda_N {lamN:g}) s = 1 {'+' if sgn > 0 else '-'} ds: last pass ds = {lo}, first failure {None if hi is None else hi[0]} ({None if hi is None else out[f'{name} {sgn:+d}']['fail']}); sec {time.time() - t0:.0f}", flush=True)
json.dump(out, open(RH / 'r8_sb.json', 'w'))
