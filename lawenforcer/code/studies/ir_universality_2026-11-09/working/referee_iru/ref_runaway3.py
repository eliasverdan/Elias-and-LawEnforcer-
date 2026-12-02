"""Referee check 3e: the E0 runaway ray with |c*|/|cN| = 1.3671. Is D5 exactly tied with the frozen minimum?
Prints V at W1's special directions to 10 digits and the frozen minimum (N_rand = 64), in library-mean units."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, HERE, FastV2
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); rng = np.random.default_rng(31)
D = json.load(open(HERE / 'ref_sinks_E0.json'))
for s in D['sinks']:
    if abs(s['norm_over_cN'] - 1.3671) > 1e-3:
        continue
    c = u.norm_c(np.array(s['c'])); fv = FastV2(u.w, c)
    V, _ = fv.val_grad(u.spS)
    print('special directions:', ', '.join(f'{n} {v:.10f}' for n, v in zip(u.spnames, V)))
    pol = u.frozen_min(c, rng, 64)
    for v, x in pol[:6]:
        lab, sig, info = u.label(x)
        print(f'  frozen minimum {v:.10f} {lab} {sig} normR {info["normR"]:.4f} normL {info["normL"]:.4f} takagiL {np.round(info["takagiL"], 4)}')
    print('  V(D5_R) - frozen minimum =', float(V[0] - pol[0][0]))
