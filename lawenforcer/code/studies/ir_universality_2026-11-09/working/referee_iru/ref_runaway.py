"""Referee check 3c: the stable runaway rays (end points of the referee's flow search, ref_sinks_<W>.json): the most
negative direction of the potential on each, with the FROZEN minimiser (N_rand = 64 as in A3), and V(D5) there."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, HERE
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); rng = np.random.default_rng(606)
for W in ('E0', 'E'):
    D = json.load(open(HERE / f'ref_sinks_{W}.json'))
    for s in sorted(D['sinks'], key=lambda s: -s['hits']):
        c = u.norm_c(np.array(s['c']))            # the direction the trajectory ends on (alpha < 0: a runaway potential)
        pol = u.frozen_min(c, rng, 64)
        lab, sig, info = u.label(pol[0][1])
        vD5 = float(min(u.LibI[0] @ c, u.LibI[1] @ c))
        print(f"{W}: |c*|/|cN| {s['norm_over_cN']:.4f} hits {s['hits']} | most negative direction {lab} {sig} V {pol[0][0]:.4f} | V(D5) {vD5:.4f} | "
              f"library fraction with V < 0: {float(((u.LibI @ c) < 0).mean()):.3f}", flush=True)
