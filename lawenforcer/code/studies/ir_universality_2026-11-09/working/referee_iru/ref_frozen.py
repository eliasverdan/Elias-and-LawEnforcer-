"""Referee check 1b: verdict-set trajectories at R = 1 recomputed with the referee's own integration and the FROZEN
minimiser (protocol s.2: 11 special starts + 32 Gaussian starts, sphere_min_lbfgs, gtol 1e-10, ftol 1e-14), with the
referee's own random seeds. At 0.98 x_exit the frozen minimum must be > 0; at 1.002 x_exit it must be < 0 and its
minimiser must carry the recorded label. 'heavy' adds the referee's own search from 150 Gaussian starts, 24 library
directions and the special starts at 0.98 x_exit (a negative value there = a late recorded exit).
Usage: python ref_frozen.py <W> <isig> <i,i,...> [heavy]"""
import sys, json, time, math, re
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, verdict_starts, partC_rows, HERE
sys.stdout.reconfigure(encoding='utf-8')
W = sys.argv[1]; isig = int(sys.argv[2]); idx = [int(a) for a in sys.argv[3].split(',')]; heavy = len(sys.argv) > 4
u = Ref(); rng = np.random.default_rng(8128 + isig)
starts, _ = verdict_starts(W, isig)
rec = {r['i']: r for r in partC_rows() if r['W'] == W and r['isig'] == isig and r['R'] == 1.0 and r['pattern'] == 'D'}
Lc = 1e16; su = u.gauge_yukawa(Lc); L = math.log(Lc / 4.518e13)
canon = lambda s: re.sub(r'([RL])\d+z', r'\g<1>0z', s)
out = []
for i in idx:
    r = rec[i]; xe = r['x_exit']; t0 = time.time()
    sol = u.flow_full(1.0 * starts[i], Lc, su, xmax=min(L, 1.2 * xe))
    res = dict(W=W, isig=isig, i=i, recorded=(r['label'], r['sig']), x_exit=xe, frozen={})
    for fac in (0.98, 1.002):
        c = u.norm_c(sol.sol(fac * xe))
        pol = u.frozen_min(c, rng, 32)
        lab, sig, info = u.label(pol[0][1])
        # the lowest minimum with another label, among the polished starts
        other = None
        for v, x in pol[1:]:
            l2, s2, _ = u.label(x)
            if canon(s2) != canon(sig):
                other = (float(v), l2, s2); break
        res['frozen'][str(fac)] = dict(minV=float(pol[0][0]), label=lab, sig=sig, next_other=other,
                                       VD5=float(min(u.LibI[0] @ c, u.LibI[1] @ c)))
        print(f"  {W}/{isig} #{i} at {fac} x_exit: frozen min {pol[0][0]:.3e} {lab} {sig} | next other {other} | V(D5) {res['frozen'][str(fac)]['VD5']:.3e} | sec {time.time() - t0:.0f}", flush=True)
    f98, f1 = res['frozen']['0.98'], res['frozen']['1.002']
    ok = f98['minV'] > 0 and f1['minV'] < 0 and f1['label'] == r['label'] and canon(f1['sig']) == canon(r['sig'])
    res['ok'] = bool(ok)
    if heavy:
        c = u.norm_c(sol.sol(0.98 * xe))
        S = np.vstack([u.lib_starts(c, 24), u.spS, rng.normal(size=(150, u.n))])
        v, x, fall = u.neg_search(c, S, iters=250, stop=-1e-6)
        res['heavy_098'] = dict(minV=v, n_starts=len(S))
        print(f"  {W}/{isig} #{i} heavy search at 0.98 x_exit: lowest value {v:.3e} from {len(S)} starts", flush=True)
    out.append(res)
    print(f"{W}/{isig} #{i}: recorded {r['label']} {r['sig']} | {'PASS' if ok else 'FAIL'} | sec {time.time() - t0:.0f}", flush=True)
json.dump(out, open(HERE / f"ref_frozen_{W}_{isig}_{sys.argv[3].replace(chr(44), chr(45))}.json", 'w'))
print('frozen recomputation:', sum(o['ok'] for o in out), 'of', len(out), 'pass')
