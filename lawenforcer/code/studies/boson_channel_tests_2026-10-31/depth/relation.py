"""What separates depth-passers from failures inside the window (W and O)? Prior: noSp, log-uniform halfwidth hw."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fast_scan import conds, CH
for hw in (0.15, 0.5):
    rng = np.random.default_rng(5)
    C = 10**rng.uniform(-hw, hw, size=(4000000, 10)); C[:, CH.index('Sp')] = 0
    Wm, O, R, ratio, q = conds(C)
    m = Wm & O
    x10 = C[m, CH.index('X10')]
    rr = (C[m, CH.index('R15')] + C[m, CH.index('R3')] + C[m, CH.index('R153')])/3
    t = x10/rr - 1
    p = R[m]
    print(f'hw={hw}: N={len(C)}, W&O={m.sum()}, W&O&R={p.sum()}  (frac of box {p.sum()/len(C):.2e}; given W&O {p.mean():.3f})')
    for lo, hi in [(-1, 0), (0, 0.05), (0.05, 0.1), (0.1, 0.15), (0.15, 0.25), (0.25, 0.5), (0.5, 0.8), (0.8, 3)]:
        s = (t >= lo) & (t < hi)
        if s.any(): print(f'   c_X10/<c_RR> - 1 in [{lo},{hi}): n={s.sum():6d}  depth pass {p[s].mean():.3f}')
    print('   min (c_X10/<c_RR> - 1) among passers:', round(float(t[p].min()), 4), ' max:', round(float(t[p].max()), 4))
