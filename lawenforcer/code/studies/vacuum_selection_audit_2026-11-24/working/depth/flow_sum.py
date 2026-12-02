# Summary of the gradient-flow runs (flow_*.pkl): end state of the FLOW itself (before any polishing step).
import glob, pickle, numpy as np
from collections import Counter
import dlib as D
from dlib import rge
for fn in sorted(glob.glob('flow_*.pkl')):
    if 'Ftest' in fn: continue
    d = pickle.load(open(fn, 'rb')); outs = d['outs']; VD = d['VD']; sD = d['sD']
    cnt = Counter(); worst = 0; ang = []
    for o in outs:
        isd = bool(rge.is_D5(o['n'], tol=5e-2)) and abs(o['V']/VD-1) < 2e-3 and abs(o['s']-sD) < 0.02
        if o['status'] == 'floor': cnt['reached the floor'] += 1
        elif isd: cnt['D5 minimum'] += 1; worst = max(worst, abs(o['V']/VD-1))
        else: cnt['other: '+o['status']+' V/V_D5=%.3g phi/Lb=%.3g' % (o['V']/VD, np.exp(o['s']))] += 1
    s0 = [np.exp(o['s0']) for o in outs]
    print("%-22s args=%s : %d trajectories, start phi/Lb in [%.4f, %.3f] (all with W>0: %s); D5 minimum at phi/Lb=%.5f V=%.4e ; flow end states: %s ; max |V_end/V_D5-1| = %.1e ; steps %d-%d" % (
        fn, ' '.join(d['args'][2:]), len(outs), min(s0), max(s0), all(o['W0'] > 0 for o in outs), np.exp(sD), VD, dict(cnt), worst, min(o['steps'] for o in outs), max(o['steps'] for o in outs)))
    pol = Counter()
    for o in outs:
        if o['polished'] is not None: pol['D5' if o['polished'][3] == 'D5' else 'left the D5 basin in the polishing step (phi/Lb=%.2f)' % o['polished'][0]] += 1
    print("        after the L-BFGS polishing step: %s" % dict(pol))
