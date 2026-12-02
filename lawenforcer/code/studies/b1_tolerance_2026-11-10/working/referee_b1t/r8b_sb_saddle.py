"""Referee check 5, addendum: on the side s < 1 at lambda_N = 1e4, B1T's test says D5-FIRST down to s = 0 (r8). Is D5 a
local minimum at its own flat point there (the saddle check of r7), and does the larger search agree?
Usage: python r8b_sb_saddle.py"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, STOP, RH
from iru_lib import fmin
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(); b = R.b; u = R.u; w = R.w; n = u.n
C = w.C; idx = {}
for nm, nc in C.fields:
    o = C.off[nm]; idx[nm] = np.arange(o, o + 2 * nc)
iA = np.concatenate([idx['R'], idx['L']]); iP = idx['P']
A = lambda p: 0.5 * (p[iA] @ p[iA]); P = lambda p: 0.5 * (p[iP] @ p[iP])
cAP = w.expand(lambda p: A(p) * P(p))
rng = np.random.default_rng(77)
D5R = u.spS[b.names.index('D5_R')]; D5L = u.spS[b.names.index('D5_L')]
blocks = {'all': np.arange(n), 'P': np.arange(120, 128), 'R': np.arange(0, 60), 'L': np.arange(60, 120)}
for name, ds in (('L1e4', 1e-4), ('L1e4', 1e-2), ('L1e4', 0.3), ('L1e4', 1.0), ('W', 0.5), ('W', 1.0)):
    lamN, fm, pat = SETS[name]; t0 = time.time()
    c0 = lamN * (b.cN - 2 * ds * cAP); sol, L = R.flow(c0, fm, pat); xD = R.xD5(sol)
    if xD is None:
        print(f'{name} s = 1 - {ds:g}: no D5 zero'); continue
    c = sol.sol(xD); starts = []
    for base, other in ((D5R, 'L'), (D5L, 'R')):
        for blk in ('all', 'P', other, 'P'):
            k = np.zeros(n); k[blocks[blk]] = rng.normal(size=len(blocks[blk])); k -= (k @ base) * base
            starts.append(base + 1e-2 * k / np.linalg.norm(k))
    val, x = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-15)[0]; lab, sig, info = u.label(x)
    big = 'none below -1e-6'
    for fr in (0.999, 0.9):
        v2, x2, _ = R.big_search(sol.sol(fr * xD), rng, nlib=16, nrand=24, ncert=16)
        if v2 < STOP:
            vp, xp = R.polish(sol.sol(fr * xD), x2); big = f'negative at {fr}: {u.label(xp)[:2]} {vp:.3e}'; break
    print(f"{name} s = 1 - {ds:g}: x_D5 {xD:.4f} mu* {LB * math.exp(-xD):.3e}; lowest value near D5 at x_D5 {val:+.3e} ({lab} {sig}; |P| {info['normP']:.4f}); "
          f"larger search: {big}; sec {time.time() - t0:.0f}", flush=True)
