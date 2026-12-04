"""Control: uniform su(16) class (record SU16) and the record's L-R example."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from depth_scan import *
import depth_scan; depth_scan.WEAK = True  # uniform class: D5 ties E (eta_eff = 0); test rank-one depth only
rng = np.random.default_rng(1)
for k in [0.99, 1.005, 1.01, 1.03, 1.06, 1.07]:
    c = {kk: k for kk in CH if kk != 'Sp'}; c['Sp'] = 0.0
    r = evaluate(c, rng)
    print('uniform', k, {kk: r.get(kk) for kk in ('Q','Ku','Kd','W','O','ratio','d_eff','R','pass')},
          'closed', 2*(4-3*k)**2/((16-15*k)*(4-2*k)))
for dc in [0.05, 0.10, 0.15, 0.30, 0.85]:
    c = {kk: 1.03 for kk in CH if kk != 'Sp'}; c['Sp'] = 0.0; c['X10'] += dc; c['X6'] += dc
    r = evaluate(c, rng)
    print('LR example dc', dc, {kk: r.get(kk) for kk in ('ratio','R','V4min_sphere','B','Vglobal','Q','G','pass')},
          'record', 2*(4-3*1.03-2*dc)**2/((16-15*1.03)*(4-2*1.03)))
